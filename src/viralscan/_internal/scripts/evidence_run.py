"""Orchestrator for ``viralscan evidence``.

Operates on a *completed* ViralScan run directory: traces the reads that drove
the viral calls, extracts them, optionally re-aligns to a viral genome for IGV,
and scores evidence quality (coverage + BLAST identity).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import logging
import math
import os
import re
import subprocess
import sys
from collections.abc import Iterable, Mapping, Sequence
from pathlib import Path
from typing import Any, NoReturn

from viralscan._internal.competitive_plot import plot_competitive_alignment
from viralscan._internal.evidence import (
    _KALLISTO_STRAND_FLAGS,
    COMPETITOR_BLAST_FIELDS,
    MINIMAP2_ALIGN_OPTIONS,
    MOLECULE_COMPETITION_FIELDS,
    _run,
    align_reads_to_viral,
    alignment_qc_table,
    competitive_blast_identity,
    competitor_summary,
    coverage_table,
    deduplicate_bam,
    extract_exact_reads_by_number,
    have_tools,
    interpretation_flags,
    kallisto_technology,
    molecule_competition_rows,
    parse_flagged_target_bus,
    per_cell_alignment_qc,
    plot_coverage_maps,
    read_start_distribution,
    reference_class,
    replay_ec_path,
    replay_exact_target_bus,
    resolve_viral_target,
    validate_competitor_manifest,
    write_competitive_fasta,
    write_competitor_fasta,
    write_igv_session,
    write_tagged_bam,
)
from viralscan._internal.kb_outputs import KbCountOutputs
from viralscan._internal.molecule_verdict import (
    _read_number,
    counted_read_numbers,
    select_representatives,
    write_from_bam,
    write_umi_query_fasta,
)
from viralscan._internal.contract import SCHEMA_VERSION
from viralscan._internal.outputs import V3Outputs, analysis_genes_path, posthoc_dir
from viralscan._internal.read_support import write_molecule_support
from viralscan._internal.run_safety import RunSafetyError, refuse_primary_tree, sha256_file, software_identity
from viralscan._internal.runconfig import RunConfig
from viralscan._internal.igv_html import IgvError, IgvNotEvaluable, write_igv_page
from viralscan._internal.splice import SPLICE_DIR, SpliceError, require_splice_minimap2, run_splice
from viralscan._internal.strand_qc import write_strand_qc
from viralscan._internal.scripts.multimap import load_transcripts, read_ec
from viralscan._internal.utils import configure_logging, to_int
from viralscan._internal.validation import require_schema_valid, tool_provenance
from viralscan._internal.virus_grouping import load_run_identity

log = logging.getLogger("viralscan")


def _die(msg: str) -> NoReturn:
    log.error(msg)
    sys.exit(1)


def _usage_die(msg: str) -> NoReturn:
    """A conflicting or missing flag is a usage error: exit 2 (docs/cli_reference.md, exit codes)."""
    log.error(msg)
    sys.exit(2)


def _replay_ec_map(
    out: Path,
    kb: KbCountOutputs,
    transcripts: list[str],
    t2g_map: dict[str, str],
    gene_ids: list[str],
) -> dict[int, list[int]]:
    """EC map of the replay's own BUS file, not the primary run's.

    kallisto numbers equivalence classes in discovery order, which differs between
    multithreaded runs, so the primary ``matrix.ec`` names the wrong classes in the
    replay's BUS records. Both runs must share one transcript order for the indices to
    mean the same transcripts.
    """
    replay_ec = replay_ec_path(out)
    replay_transcripts = out / "lineage_bus" / "transcripts.txt"
    for path in (replay_ec, replay_transcripts):
        if not path.is_file():
            raise ValueError(f"Replay did not write {path}; exact lineage failed.")
    if replay_transcripts.read_text() != Path(kb.transcripts_txt).read_text():
        raise ValueError(
            "The replay's transcripts.txt differs from the primary run's; the kallisto index "
            "named in config.yaml is not the one kb count used."
        )
    return read_ec(str(replay_ec), transcripts, t2g_map, gene_ids)  # type: ignore[no-untyped-call,no-any-return]


def _write_tsv(
    path: str | Path,
    rows: Sequence[Mapping[str, Any]],
    fallback_fields: Sequence[str] | None = None,
) -> None:
    """Write *rows* as a TSV; an empty table still gets a header from *fallback_fields*."""
    fieldnames = list(rows[0]) if rows else list(fallback_fields or [])
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def _replay_whitelist(config: RunConfig, kb: KbCountOutputs) -> str | None:
    """On-list the primary ``kb count`` corrected against, if it corrected.

    An explicit ``--whitelist`` wins. Otherwise kb leaves the on-list it used in
    ``kb-python/``: the ``bustools whitelist`` output as ``whitelist.txt``, or the
    copied packaged list under its own name (``10x_version3_whitelist.txt``,
    ``10x_version2_whitelist.txt``, ...). Before EVID-ONLIST-01 only ``whitelist.txt``
    was read, so replays of named-10x runs silently skipped correction. No file means
    the run had correction disabled (``-w None``), so the replay must not correct either.
    """
    if config.whitelist:
        return str(config.whitelist)
    candidate = kb.root / "whitelist.txt"
    if candidate.exists():
        return str(candidate)
    named = sorted(kb.root.glob("*_whitelist.txt"))
    if len(named) > 1:
        raise ValueError(
            f"kb-python/ holds {len(named)} on-lists ({', '.join(p.name for p in named)}); "
            "pass --whitelist to say which one the primary run used."
        )
    if named:
        return str(named[0])
    return None


def dedup_layers(bam: str, out: Path, mode: str, cores: int) -> tuple[str, str]:
    """Return (read-start-profile BAM, UMI-deduplicated BAM).

    --dedup picks the first only; every other "deduplicated" output (QC, coverage, flags,
    maps) is the UMI layer.
    """
    profile_bam = deduplicate_bam(bam, str(out / f"competitive_reads.{mode}_dedup.bam"), mode, cores)
    if mode == "umi":
        return profile_bam, profile_bam
    return profile_bam, deduplicate_bam(bam, str(out / "competitive_reads.umi_dedup.bam"), "umi", cores)


def check_replay_matches_matrix(
    lineage: Mapping[int, Mapping[str, Any]],
    kb: KbCountOutputs,
    replay_whitelist: str | None,
) -> None:
    """Fail when the replay did not correct barcodes the way the primary ``kb count`` did.

    The whitelist is inferred from files, so a moved ``kb-python/whitelist.txt`` would silently turn
    correction off. Two checks: the primary left ``output.unfiltered.bus`` (it corrected) but the replay
    has no on-list; or a counted replay molecule has a barcode the primary matrix does not.
    """
    if replay_whitelist is None and kb.kb_corrected_bus.exists():
        raise ValueError(
            f"The primary run corrected barcodes ({kb.kb_corrected_bus} exists) but no on-list was "
            f"found for the replay ({kb.root / 'whitelist.txt'} is missing); pass --whitelist."
        )
    if not kb.barcodes.is_file():
        log.warning(
            "%s is missing; replay barcodes were not checked against the matrix.", kb.barcodes
        )
        return
    matrix_barcodes = set(kb.barcodes.read_text().split())
    counted = {
        str(row["cb"])
        for row in lineage.values()
        if row["assigned_weight"] not in ("", None) and float(row["assigned_weight"]) > 0
    }
    extra = counted - matrix_barcodes
    if extra:
        raise ValueError(
            f"{len(extra)} of {len(counted)} replay barcodes with a counted read are not in the "
            f"primary matrix {kb.barcodes} (for example {sorted(extra)[0]}); the replay corrected "
            "barcodes differently from the primary run."
        )


def replay_fastqs(config: RunConfig) -> tuple[str, str]:
    """Return the FASTQ pair ``kb count`` quantified for this run.

    With a host filter active that is ``host_filtered/R{1,2}.fastq.gz``; replaying
    the raw reads would re-count molecules the filter removed. A config written
    before ``kb_r1``/``kb_r2`` existed is resolved the way ``RunConfig`` does it.
    """
    if config.kb_r1 and config.kb_r2:
        return config.kb_r1, config.kb_r2
    if config.host_index:
        from viralscan._internal.outputs import intermediate_dir

        filtered = intermediate_dir(config.output, "host_filtered")
        return str(filtered / "R1.fastq.gz"), str(filtered / "R2.fastq.gz")
    return config.sample1, config.sample2


def _write_evidence_manifest(
    output: Path,
    *,
    target_label: str,
    target_genes: list[str],
    method: str,
    run_fingerprint: str | None,
    references: dict[str, str | None],
    replay: dict[str, Any],
    competition: dict[str, Any] | None = None,
    used_tools: tuple[str, ...] = ("kallisto", "bustools"),
) -> Path:
    """Write hashes for every completed evidence artifact."""
    outputs: dict[str, str] = {}
    listed = list(output.rglob("*") if competition is not None else output.iterdir())
    if competition is None and (output / SPLICE_DIR).is_dir():
        listed += (output / SPLICE_DIR).rglob("*")  # --splice outputs are hashed with the rest
    for path in sorted(listed):
        if path.name == "evidence_manifest.json" or not path.is_file():
            continue
        outputs[str(path.relative_to(output))] = sha256_file(path)
    reference_hashes = {
        name: sha256_file(path) if path else None for name, path in references.items()
    }
    manifest: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "target": {"label": target_label, "genes": sorted(target_genes)},
        "method": method,
        "run_fingerprint": run_fingerprint,
        "references": reference_hashes,
        "replay": replay,
        "outputs": outputs,
        # REL-16: same-version kallisto/bustools binaries differ; record which ran.
        "tool_binaries": tool_provenance(used_tools),
    }
    if competition is not None:
        manifest["competition"] = competition
        manifest["software"] = software_identity()
    if "minimap2" in used_tools:
        # AUD3-04: a run without --secondary=yes has no ties; the manifest says which policy produced the BAM.
        manifest["minimap2_options"] = list(MINIMAP2_ALIGN_OPTIONS)
    for name in used_tools:
        if name in {"minimap2", "samtools", "blastn", "makeblastdb"}:
            tool = manifest["tool_binaries"].get(name)
            if tool is not None:
                try:
                    proc = subprocess.run(
                        [
                            tool["path"],
                            "--version" if name in {"minimap2", "samtools"} else "-version",
                        ],
                        capture_output=True,
                        text=True,
                        check=False,
                        timeout=10,
                    )
                    tool["version"] = (
                        (proc.stdout or proc.stderr).splitlines()[0]
                        if proc.returncode == 0
                        else None
                    )
                    tool["version_status"] = (
                        "ok" if proc.returncode == 0 else f"exit_{proc.returncode}"
                    )
                except (OSError, subprocess.SubprocessError, IndexError):
                    tool["version_status"] = "unavailable"
    path = output / "evidence_manifest.json"
    require_schema_valid(manifest, "evidence_manifest.schema.json", path)
    path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return path


def _run_splice_check(
    args: argparse.Namespace, config: RunConfig, out: Path, competitor: bool
) -> None:
    """``--splice`` (PLAN EVID-02): write ``<out>/splice/``; a refusal to run is a clean stop."""
    from viralscan._internal.scripts.analysis import locus_gtf_paths

    try:
        row = run_splice(
            out,
            viral_fasta=args.viral_fasta,
            annotation_gtfs=locus_gtf_paths(config),
            competitor_mode=competitor,
            threads=int(args.cores),
        )
    except (SpliceError, OSError) as exc:
        _die(f"--splice failed: {exc}")
    log.info("Splice check: %s %s -> %s", row["status"], row["reason"], out / SPLICE_DIR)


def _run_html_check(args: argparse.Namespace, config: RunConfig, out: Path) -> None:
    """``--html`` (PLAN EVID-04): write ``<out>/igv_browser.html``; no molecule unit is a warning, not a stop."""
    from viralscan._internal.scripts.analysis import locus_gtf_paths

    try:
        path = write_igv_page(
            out, viral_fasta=args.viral_fasta, annotation_gtfs=locus_gtf_paths(config)
        )
    except IgvNotEvaluable as exc:
        log.warning("--html wrote no page: %s", exc)
        return
    except (IgvError, SpliceError, OSError, RuntimeError) as exc:
        _die(f"--html failed: {exc}")
    log.info("Wrote %s", path)


def star_evidence(
    targets: str | Iterable[str], bam_path: str | Path, barcodes: set[str] | None = None
) -> dict[str, Any]:
    """Read source-labelled STAR diagnostics without constructing kallisto molecules."""
    import subprocess

    from viralscan._internal.anello_align import has_reagent, is_complex_body, parse_sam_line

    if not Path(bam_path).is_file():
        return {
            "evidence_source": "none",
            "status": "not_assessed",
            "reason_codes": "alignment_bam_missing",
        }
    targets = {targets} if isinstance(targets, str) else set(targets)
    seen, keys = set(), set()
    complex_count = reagent_count = measured = 0
    missing_tags = False
    # Stream the retained BAM; no FASTQ replay and no alignment filter changes.
    with subprocess.Popen(
        ["samtools", "view", str(bam_path)], stdout=subprocess.PIPE, stderr=None, text=True
    ) as process:
        assert process.stdout is not None
        try:
            for line in process.stdout:
                alignment = parse_sam_line(line)
                if alignment is None or alignment.rname not in targets:
                    continue
                cb, umi = alignment.tags.get("CB", ""), alignment.tags.get("UB", "")
                if barcodes is not None and cb not in barcodes:
                    continue
                if cb and umi and cb != "-" and umi != "-":
                    keys.add((cb, umi))
                else:
                    missing_tags = True
                if alignment.qname in seen:
                    continue
                seen.add(alignment.qname)
                if alignment.seq and alignment.seq != "*":
                    measured += 1
                    sequence = alignment.read_seq()
                    complex_count += is_complex_body(sequence, alignment.query_span())
                    reagent_count += has_reagent(sequence)
        except BaseException:
            process.kill()
            raise
        if process.wait():
            raise RuntimeError(f"samtools view failed for {bam_path}")
    reasons = ["kallisto_ec_not_assessed"]
    if missing_tags:
        reasons.append("corrected_cb_umi_missing")
    return {
        "evidence_source": "star_bam",
        "status": "reviewed",
        "n_reads": len(seen),
        "n_unique_cb_umi": "not_assessed" if missing_tags else len(keys),
        "complex_body_fraction": complex_count / measured if measured else "not_assessed",
        "reagent_fraction": reagent_count / measured if measured else "not_assessed",
        "reason_codes": ";".join(reasons),
    }


def run_evidence(args: argparse.Namespace) -> None:
    configure_logging(
        verbose=bool(getattr(args, "verbose", False)),
        quiet=bool(getattr(args, "quiet", False)),
    )
    if getattr(args, "review_candidates", False):
        from viralscan._internal.scripts.auto_evidence import review_candidates

        out = Path(args.output or posthoc_dir(args.run_dir, "evidence", "review_candidates")).resolve()
        try:
            refuse_primary_tree(out)
        except RunSafetyError as exc:
            _die(str(exc))
        args._posthoc_output = out
        config = RunConfig.load_here(Path(args.run_dir) / "config.yaml")
        review_candidates(
            Path(args.run_dir),
            config,
            out,
            viral_fasta=getattr(args, "viral_fasta", None),
            host_fasta=getattr(args, "host_fasta", None),
        )
        return
    if not getattr(args, "virus", None):
        log.error("--virus is required unless --review-candidates is given.")
        sys.exit(2)
    competitor_fasta = getattr(args, "competitor_fasta", None)
    competitor_manifest = getattr(args, "competitor_manifest", None)
    tie_delta = float(getattr(args, "blast_tie_delta", 0.0))
    if bool(competitor_fasta) != bool(competitor_manifest):
        _usage_die("--competitor-fasta and --competitor-manifest must be supplied together")
    if not math.isfinite(tie_delta) or tie_delta < 0:
        _usage_die("--blast-tie-delta must be finite and >= 0 bitscore units")
    if competitor_fasta and not (
        getattr(args, "viral_fasta", None) and getattr(args, "host_fasta", None)
    ):
        _usage_die("competitor mode requires --viral-fasta and --host-fasta")
    # Validate flag combinations before any work: the replay is expensive, and with 0 reads
    # the trailing checks used to be skipped, silently ignoring the invalid flag (AUD-20 / D-04).
    if not getattr(args, "viral_fasta", None):
        for flag, attr in (
            ("--blast", "blast"),
            ("--read-start-profile", "read_start_profile"),
            ("--cell-tags", "cell_tags"),
        ):
            if getattr(args, attr, False):
                _usage_die(f"{flag} requires --viral-fasta.")
        if getattr(args, "splice", False):
            _usage_die("--splice requires --viral-fasta.")
        if getattr(args, "html", False):
            _usage_die("--html requires --viral-fasta.")
    else:
        if not getattr(args, "host_fasta", None):
            _usage_die(
                "--viral-fasta requires --host-fasta in v3 so evidence is aligned and "
                "BLASTed competitively against the full host genome."
            )
        missing_tools = have_tools(["minimap2", "samtools"])
        if missing_tools:
            _die(f"--viral-fasta given but missing tools: {', '.join(missing_tools)}")
        if getattr(args, "html", False) and competitor_fasta:
            _usage_die(
                "--html draws the molecules of counted virus-best verdicts, which competitor mode does not produce."
            )
        if getattr(args, "blast", False):  # fail before the replay, like --splice below
            blast_missing = have_tools(["blastn", "makeblastdb"])
            if blast_missing:
                _die(f"--blast requires {', '.join(blast_missing)} on PATH (install blast+).")
        if getattr(args, "splice", False) and not competitor_fasta:
            try:  # fail before the replay, which is the expensive step
                require_splice_minimap2()
            except SpliceError as exc:
                _die(str(exc))
    run_dir = Path(args.run_dir).resolve()
    cfg_path = run_dir / "config.yaml"
    if not cfg_path.exists():
        _die(f"No config.yaml in {run_dir}; point --run-dir at a completed ViralScan run.")
    config = RunConfig.load_here(cfg_path)
    kb = KbCountOutputs.from_config_output(os.path.join(str(run_dir), ""))

    bus_text = kb.resolved_bus_txt
    if not bus_text.exists():
        _die(
            f"Missing v3 resolved BUS text {bus_text}. Run or rerun the v3 multimap step; "
            "raw output.bus is not a valid molecule lineage source."
        )

    for required in (kb.genes, kb.transcripts_txt, kb.ec):
        if not Path(required).exists():
            _die(f"Missing kb-python output {required}; --run-dir is not a completed run.")
    with open(kb.genes) as fh:
        gene_ids = [line.strip() for line in fh]
    transcripts, t2g_map = load_transcripts(str(kb.transcripts_txt), config.transcripts)  # type: ignore[no-untyped-call]

    identity = load_run_identity(run_dir)
    if identity is not None:
        viral_ids = set(identity.viral_gene_ids())
    else:
        analysis = analysis_genes_path(run_dir)
        if not analysis.exists():
            _die(
                f"No results/virus_identity.tsv or results/analysis_genes.txt in {run_dir}; was the run completed?"
            )
        with open(analysis) as fh:
            viral_ids = {line.strip() for line in fh}
    summary_path = V3Outputs(run_dir).viral_summary
    summary_rows: list[dict[str, str]] = []
    if summary_path.exists():
        with summary_path.open(newline="") as handle:
            summary_rows = list(csv.DictReader(handle, delimiter="\t"))
    detected_names = [row["virus_name"] for row in summary_rows]
    try:
        target_label, target_genes = resolve_viral_target(
            getattr(args, "virus", "") or "",
            viral_ids,
            detected_virus_names=detected_names,
            identity=identity,
        )
    except ValueError as exc:
        _die(str(exc))
    viral_idx = {i for i, g in enumerate(gene_ids) if g in set(target_genes)}
    log.info("Tracing exact target %s (%d genes) …", target_label, len(viral_idx))
    if not getattr(args, "output", None):
        args.output = str(
            posthoc_dir(run_dir, "evidence", re.sub(r"[^\w.-]+", "_", target_label) or "target")
        )

    competitor_records = None
    competition: dict[str, Any] | None = None
    used_tools = ["kallisto", "bustools"]
    if competitor_fasta:
        assert competitor_manifest is not None
        try:
            competitor_records = validate_competitor_manifest(
                competitor_manifest,
                target_fasta=args.viral_fasta,
                host_fasta=args.host_fasta,
                competitor_fasta=competitor_fasta,
                identity=identity,
                target_genes=target_genes,
            )
        except (OSError, ValueError) as exc:
            _die(str(exc))
        competition = dict(
            mode="explicit_manifest",
            manifest_sha256=sha256_file(competitor_manifest),
            sequence_hash_normalization="uppercase_remove_whitespace_DNA_IUPAC",
            tie_delta=tie_delta,
            sampling_seed=int(getattr(args, "sampling_seed", 42)),
            max_sampled_reads=500,
            molecule_representative="corrected_CB_UMI_reference_rank_v1",
            candidate_search="emitted_alignments_only",
            minimap2_options=list(MINIMAP2_ALIGN_OPTIONS),
            minimap2_candidate_policy="secondary_yes_score_ratio_0.8_limit_5_not_exhaustive",
            blast_status="not_assessed",
            qc_status="not_assessed",
            interpretation="diagnostic_only",
            # two-sided HOST/VIRUS molecule verdicts are undefined with >2 classes
            molecule_verdict="not_produced_in_competitor_mode",
        )
        candidate_out = Path(args.output).resolve()
        if candidate_out.exists() and any(candidate_out.iterdir()):
            _die(
                "competitor mode requires a fresh/empty output directory; existing outputs were preserved"
            )

    technology = config.technology
    if not technology:
        _die("config.yaml has no 'technology'; cannot resolve barcode geometry. Re-run the sample.")
    out = Path(args.output).resolve()
    if not out.is_relative_to(run_dir.resolve() / "results" / "evidence"):  # auto-evidence's home
        try:
            refuse_primary_tree(out)
        except RunSafetyError as exc:
            _die(str(exc))
    run_manifest_path = run_dir / "run_manifest.json"
    if not run_manifest_path.exists():
        # The workflow writes run_manifest.json at the run ROOT, while
        # --run-dir here is the per-sample directory (it holds config.yaml).
        # Look one level up before giving up on the fingerprint.
        alt_manifest_path = run_dir.parent / "run_manifest.json"
        if alt_manifest_path.exists():
            run_manifest_path = alt_manifest_path
    run_fingerprint = None
    if run_manifest_path.exists():
        try:
            run_manifest = json.loads(run_manifest_path.read_text())
            if isinstance(run_manifest, dict):
                run_fingerprint = run_manifest.get("run_fingerprint")
        except (OSError, json.JSONDecodeError):
            run_fingerprint = None
    if out.exists():
        if not out.is_dir():
            _die(f"Evidence output {out} is not a directory; existing output was preserved")
        if any(out.iterdir()):
            try:
                previous = json.loads((out / "evidence_manifest.json").read_text())
            except (OSError, json.JSONDecodeError):
                _die(f"Cannot verify existing evidence output {out}; use a fresh output directory")
            if (
                not isinstance(previous, dict)
                or previous.get("target") != {"label": target_label, "genes": sorted(target_genes)}
                or previous.get("method") != config.multimap_method
                or not isinstance(run_fingerprint, str)
                or not run_fingerprint
                or previous.get("run_fingerprint") != run_fingerprint
            ):
                _die(
                    f"Existing evidence target, method or run provenance does not match {out}; "
                    "use a fresh output directory. Existing outputs were preserved"
                )
            # ARM-10: remove stale optional artifacts from an earlier in-place run whose
            # flags were dropped so _write_evidence_manifest does not hash leftover files.
            import shutil

            for stale_name in (
                "blast_identity.tsv",
                "blast_sampling.json",
                "competitor_summary.tsv",
                "competition_failure.txt",
                "molecule_competition.tsv",
                "read_verdicts.tsv.gz",
                "competitive_host_target.fasta",
                "competitive_reads.bam",
                "competitive_reads.bam.bai",
                "competitive_reads.umi_dedup.bam",
                "competitive_reads.umi_dedup.bam.bai",
                "competitive_reads.deduplicated.tagged.bam",
                "competitive_reads.deduplicated.tagged.bam.bai",
                "competitive_coverage.tsv",
                "competitive_coverage.raw.tsv",
                "competitive_coverage.deduplicated.tsv",
                "competitive_qc.tsv",
                "read_start_profile.tsv",
                "viralscan_evidence.igv.xml",
                "interpretation_flags.tsv",
            ):
                (out / stale_name).unlink(missing_ok=True)
            for stale_html in out.glob("*.html"):
                stale_html.unlink(missing_ok=True)
            for stale_dir in ("blast", SPLICE_DIR):
                cand = out / stale_dir
                if cand.is_dir():
                    shutil.rmtree(cand)
    out.mkdir(parents=True, exist_ok=True)
    if not config.index:
        _die("config.yaml has no kallisto index; exact read-lineage replay is impossible.")
    target_gene_set = set(target_genes)
    target_transcripts = [tx for tx in transcripts if t2g_map.get(tx) in target_gene_set]
    if not target_transcripts:
        _die(f"No transcripts resolve to exact target {target_label!r}.")
    replay_r1, replay_r2 = replay_fastqs(config)
    for path in (replay_r1, replay_r2):
        if not os.path.isfile(path):
            _die(
                f"Replay input {path} is missing; exact lineage must re-read the "
                "FASTQs that kb count quantified."
            )
    competitive_fasta = None
    if competitor_records is not None:
        assert competitor_fasta is not None
        competitive_fasta = write_competitor_fasta(
            args.host_fasta,
            args.viral_fasta,
            competitor_fasta,
            competitor_records,
            str(out / "competitive_host_target.fasta"),
        )
    replay_whitelist = _replay_whitelist(config, kb)
    log.info(
        "Replay barcode correction: %s",
        replay_whitelist or "disabled (the primary run corrected nothing)",
    )
    replay_strand = config.strand
    if replay_strand == "auto":
        # `--strand auto` is resolved to a concrete choice before config.yaml is
        # written; this guard only fires on a hand-edited config.
        log.warning("config.yaml still says strand=auto; replaying without a strand flag.")
        replay_strand = None
    log.info(
        "Replay strand: %s (from config.yaml, what kb count used)",
        replay_strand or "no flag (kallisto's default, as in the primary run)",
    )
    # M-01: record what the replay actually asked kallisto for (strand null = no flag).
    replay_settings = {
        "strand": replay_strand,
        "kallisto_strand_flag": _KALLISTO_STRAND_FLAGS.get(replay_strand)
        if replay_strand
        else None,
        "technology": technology,
        "kallisto_technology": kallisto_technology(technology),
    }
    try:
        flagged_text = replay_exact_target_bus(
            index=config.index,
            technology=technology,
            r1_path=replay_r1,
            r2_path=replay_r2,
            target_transcripts=target_transcripts,
            workdir=str(out),
            threads=int(args.cores),
            whitelist=replay_whitelist,
            strand=replay_strand,
        )
        with flagged_text.open() as handle:
            lineage_by_number = parse_flagged_target_bus(
                handle,
                _replay_ec_map(out, kb, transcripts, t2g_map, gene_ids),
                viral_idx,
                {i for i, gene in enumerate(gene_ids) if gene in viral_ids},
                config.multimap_method,
            )
        check_replay_matches_matrix(lineage_by_number, kb, replay_whitelist)
    except (RuntimeError, ValueError) as exc:
        _die(str(exc))
    log.info("%d exact target read records found by replay", len(lineage_by_number))

    ev_fasta = out / "viral_reads.fasta"
    stats = extract_exact_reads_by_number(
        replay_r1,
        replay_r2,
        lineage_by_number,
        str(ev_fasta),
        str(out / "read_lineage.tsv.gz"),
    )
    log.info(
        "Extracted %d viral-assigned reads (of %d) -> %s",
        stats.viral_reads,
        stats.total_reads,
        ev_fasta,
    )
    if stats.viral_reads == 0:
        log.warning("No reads extracted; nothing to align or BLAST.")
        if competition is not None:
            summary = competitor_summary(
                [], [], target_id=target_label, manifest_sha256=competition["manifest_sha256"]
            )
            _write_tsv(out / "competitor_summary.tsv", [summary])
            _write_tsv(
                out / "molecule_competition.tsv",
                [],
                MOLECULE_COMPETITION_FIELDS,
            )
            _write_tsv(out / "blast_identity.tsv", [], COMPETITOR_BLAST_FIELDS)
            _write_tsv(out / "interpretation_flags.tsv", interpretation_flags([], [], []))
            competition.update(
                extraction_status="empty", n_extracted_reads=0, n_candidate_molecules=0
            )
        if getattr(args, "splice", False):
            _run_splice_check(args, config, out, competition is not None)
        if getattr(args, "html", False):
            _run_html_check(args, config, out)
        _write_evidence_manifest(
            out,
            target_label=target_label,
            target_genes=target_genes,
            method=config.multimap_method,
            run_fingerprint=run_fingerprint,
            replay=replay_settings,
            references={
                "index": config.index,
                "transcripts": config.transcripts,
                **(
                    {
                        "viral_fasta": args.viral_fasta,
                        "host_fasta": args.host_fasta,
                        "competitor_fasta": competitor_fasta,
                        "competitor_manifest": competitor_manifest,
                    }
                    if competition is not None
                    else {}
                ),
            },
            competition=competition,
            used_tools=tuple(used_tools),
        )
        return

    if args.viral_fasta:
        if competitive_fasta is None:
            competitive_fasta = write_competitive_fasta(
                args.host_fasta, args.viral_fasta, str(out / "competitive_host_target.fasta")
            )
        used_tools.extend(["minimap2", "samtools"])
        try:
            bam = align_reads_to_viral(
                str(ev_fasta),
                competitive_fasta,
                str(out / "competitive_reads.raw.bam"),
                int(args.cores),
            )
            umi_fasta = out / "viral_reads.umi_dedup.fasta"
            sam_lines = _run(["samtools", "view", bam], capture=True).decode().splitlines()
            write_umi_query_fasta(sam_lines, ev_fasta, umi_fasta)
            # Every read-level fraction below is taken over these representatives: one read per
            # corrected (CB, UMI), chosen after the competitive alignment.
            support_lineage = [
                lineage_by_number[number]
                for name in select_representatives(sam_lines)[0].values()
                if (number := _read_number(name)) in lineage_by_number
            ]
            if competition is None:
                write_molecule_support(  # Q137 flags, never a filter; counted molecules only
                    Path(bam), out, counted_read_numbers(out / "read_lineage.tsv.gz")
                )
            # VERDICT-01: which side wins per molecule, from the same competitive alignment.
            if competition is None:
                write_from_bam(bam, out / "read_lineage.tsv.gz", out)
            else:
                sam_text = _run(["samtools", "view", bam], capture=True).decode(
                    "utf-8", errors="replace"
                )
                with gzip.open(out / "read_lineage.tsv.gz", "rt") as handle:
                    exact_lineage = list(csv.DictReader(handle, delimiter="\t"))
                _write_tsv(
                    out / "molecule_competition.tsv",
                    molecule_competition_rows(sam_text, exact_lineage),
                    MOLECULE_COMPETITION_FIELDS,
                )
                competition.update(
                    qc_status="assessed",
                    extraction_status="extracted",
                    n_extracted_reads=stats.viral_reads,
                )
            try:  # a new check: its failure must not lose the existing evidence outputs
                from viralscan._internal.scripts.analysis import locus_gtf_paths

                write_strand_qc(
                    bam,
                    out,
                    technology=technology,
                    host_gtf=getattr(args, "host_gtf", None),
                    viral_gtfs=locus_gtf_paths(config),
                    competitor_mode=competition is not None,
                )
            except (OSError, RuntimeError, ValueError, KeyError) as exc:
                log.warning("strand_qc.tsv not written: %s", exc)
            dedup_mode = getattr(args, "dedup", "umi")
            profile_bam, dedup_bam = dedup_layers(bam, out, dedup_mode, int(args.cores))
            raw_cov = coverage_table(bam)
            dedup_cov = coverage_table(dedup_bam)
            raw_qc = alignment_qc_table(bam)
            dedup_qc = alignment_qc_table(dedup_bam)
            dedup_reads = {str(row["reference"]): to_int(row["reads"]) for row in dedup_qc}
            qc_rows: list[dict[str, object]] = []
            for layer, rows in (("raw", raw_qc), ("deduplicated", dedup_qc)):
                for row in rows:
                    raw_reads = to_int(row["reads"])
                    if layer == "raw" and raw_reads:
                        duplicate_fraction = (
                            1 - dedup_reads.get(str(row["reference"]), 0) / raw_reads
                        )
                    else:
                        duplicate_fraction = 0.0
                    qc_rows.append(
                        {"count_layer": layer, "duplicate_fraction": duplicate_fraction, **row}
                    )
            qc_path = out / "alignment_qc.tsv"
            _write_tsv(qc_path, qc_rows, ["count_layer", "reference"])
            cell_qc_rows: list[dict[str, object]] = []
            for layer, layer_bam in (("raw", bam), ("deduplicated", dedup_bam)):
                cell_qc_rows.extend(
                    {"count_layer": layer, **row} for row in per_cell_alignment_qc(layer_bam)
                )
            _write_tsv(
                out / "per_cell_alignment_qc.tsv", cell_qc_rows, ["count_layer", "cell_barcode"]
            )
            coverage_fields = [
                "rname",
                "startpos",
                "endpos",
                "numreads",
                "covbases",
                "coverage",
                "meandepth",
                "meanbaseq",
                "meanmapq",
            ]
            for cov_rows, cov_path in (
                (raw_cov, out / "coverage.raw.tsv"),
                (dedup_cov, out / "coverage.deduplicated.tsv"),
            ):
                if competition is not None:
                    cov_rows = [
                        {**r, "reference_class": reference_class(str(r["rname"]))} for r in cov_rows
                    ]
                _write_tsv(
                    cov_path,
                    cov_rows,
                    coverage_fields + (["reference_class"] if competition is not None else []),
                )
            try:  # diagnostic figure only: a plotting failure must not lose the evidence outputs
                from viralscan._internal.scripts.analysis import locus_gtf_paths

                plot_coverage_maps(
                    {"raw": bam, "deduplicated": dedup_bam}, out, locus_gtf_paths(config)
                )
            except Exception as exc:  # noqa: BLE001
                log.warning("coverage maps not written: %s", exc)
            try:  # diagnostic figure only: a plotting failure must not lose the evidence outputs
                plot_competitive_alignment(out)
            except Exception as exc:  # noqa: BLE001
                log.warning("competitive_alignment figure not written: %s", exc)
            if not raw_cov:
                log.warning(
                    "0 reads aligned to %s — viral call has no competitive support.",
                    competitive_fasta,
                )
            else:
                log.info("Aligned -> %s; deduplicated -> %s", bam, dedup_bam)
                igv_bams = [bam, dedup_bam]

                if getattr(args, "read_start_profile", False):
                    profile = read_start_distribution(
                        profile_bam,
                        dedup="none",
                        bin_size=int(getattr(args, "bin_size", 1)),
                    )
                    prof_path = out / "read_start_profile.tsv"
                    _write_tsv(
                        prof_path, profile, ["reference", "position", "n_read_starts", "n_reads"]
                    )
                    log.info(
                        "Read-start profile (dedup=%s) -> %s (%d positions)",
                        dedup_mode,
                        prof_path,
                        len(profile),
                    )

                if getattr(args, "cell_tags", False):
                    tagged = write_tagged_bam(
                        dedup_bam, str(out / "competitive_reads.deduplicated.tagged.bam")
                    )
                    igv_bams.append(tagged)
                    log.info("Cell-tagged BAM -> %s (IGV: group by tag CB)", tagged)
                session = write_igv_session(
                    competitive_fasta, igv_bams, str(out / "viralscan_evidence.igv.xml")
                )
                log.info("IGV session -> %s", session)
            for r in raw_cov[:10]:
                log.info(
                    "  %s: reads=%s coverage=%s%% meandepth=%s",
                    r.get("rname"),
                    r.get("numreads"),
                    r.get("coverage"),
                    r.get("meandepth"),
                )

            blast_rows: list[dict[str, Any]] = []
            if getattr(args, "blast", False):
                blast_rows = competitive_blast_identity(
                    str(umi_fasta),
                    competitive_fasta,
                    str(out / "blast"),
                    threads=int(args.cores),
                    seed=int(args.sampling_seed),
                    sampling_manifest=str(out / "blast_sampling.json"),
                    multi_class=competition is not None,
                    tie_delta=tie_delta,
                )
                used_tools.extend(["blastn", "makeblastdb"])
                if competition is not None:
                    competition["blast_status"] = (
                        "failed"
                        if any(r.get("diagnostic_class") == "failed" for r in blast_rows)
                        else "assessed"
                    )
                bpath = out / "blast_identity.tsv"
                _write_tsv(
                    bpath,
                    blast_rows,
                    [
                        "read",
                        "top_viral_hit",
                        "viral_identity",
                        "viral_query_coverage",
                        "viral_evalue",
                        "viral_bitscore",
                        "top_host_hit",
                        "host_identity",
                        "host_query_coverage",
                        "host_evalue",
                        "host_bitscore",
                        "viral_minus_host_bitscore",
                        "low_complexity",
                    ],
                )
                log.info("Competitive BLAST: %d reads -> %s", len(blast_rows), bpath)
            if competition is not None:
                summary = competitor_summary(
                    blast_rows,
                    exact_lineage,
                    target_id=target_label,
                    manifest_sha256=competition["manifest_sha256"],
                )
                _write_tsv(out / "competitor_summary.tsv", [summary])
                competition["summary"] = summary
            ambient = next((r for r in summary_rows if r["virus_name"] == target_label), None)
            # BLAST fractions divide by every sampled read, no-hit reads included (EVID-DECISIONS-01).
            # ARM-9: read n_queried whenever blast_sampling.json records sampled reads, even if 0 hit.
            sampling_path = out / "blast_sampling.json"
            sampled_n = (
                int(json.loads(sampling_path.read_text()).get("sampled_reads", 0))
                if sampling_path.is_file()
                else 0
            )
            n_queried = sampled_n if sampled_n > 0 else None
            flag_rows = interpretation_flags(
                [{"count_layer": "deduplicated", **r} for r in dedup_qc],
                blast_rows,
                support_lineage,
                ambient=ambient,
                n_queried=n_queried,
            )
            _write_tsv(out / "interpretation_flags.tsv", flag_rows)
        except (RuntimeError, ValueError) as exc:
            if competition is None:
                raise
            message = str(exc)
            (out / "competition_failure.txt").write_text(message + "\n")
            with gzip.open(out / "read_lineage.tsv.gz", "rt") as handle:
                failed_lineage = list(csv.DictReader(handle, delimiter="\t"))
            failed_molecules = molecule_competition_rows("", failed_lineage)
            for row in failed_molecules:
                row["status"] = "failed"
            _write_tsv(
                out / "molecule_competition.tsv", failed_molecules, MOLECULE_COMPETITION_FIELDS
            )
            summary = competitor_summary(
                [],
                failed_lineage,
                target_id=target_label,
                manifest_sha256=competition["manifest_sha256"],
            )
            _write_tsv(out / "competitor_summary.tsv", [summary])
            competition.update(qc_status="failed", failure=message, summary=summary)
            log.error("Competitive evidence failed; retained lineage/status artifacts: %s", message)

    if getattr(args, "splice", False):
        _run_splice_check(args, config, out, competition is not None)
    if getattr(args, "html", False):
        _run_html_check(args, config, out)
    log.info("Evidence outputs written under %s", out)
    _write_evidence_manifest(
        out,
        target_label=target_label,
        target_genes=target_genes,
        method=config.multimap_method,
        run_fingerprint=run_fingerprint,
        replay=replay_settings,
        references={
            "index": config.index,
            "transcripts": config.transcripts,
            "viral_fasta": args.viral_fasta,
            "host_fasta": getattr(args, "host_fasta", None),
            **({"host_gtf": args.host_gtf} if getattr(args, "host_gtf", None) else {}),
            **(
                {"competitor_fasta": competitor_fasta, "competitor_manifest": competitor_manifest}
                if competition is not None
                else {}
            ),
        },
        competition=competition,
        used_tools=tuple(used_tools),
    )
