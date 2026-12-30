"""Bulk RNA-seq viral quantification and competitive read-level evidence.

Reuses ViralScan's combined host + virus kallisto index (``panel.idx`` + ``panel.t2g``),
:class:`VirusIdentityTable`, :func:`virus_facts`, fragment-level Poisson LOD95
sensitivity, and competitive ``minimap2`` viral-vs-host read evidence without modifying
the single-cell Snakemake pipeline or run fingerprints.
"""

from __future__ import annotations

import csv
import datetime
import html as _html
import json
import logging
import math
import os
import re
import shutil
import subprocess
import tempfile
from collections import defaultdict
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import yaml
from scipy.stats import chi2

from viralscan._internal.fasta_reader import iter_fasta
from viralscan._internal.gtf_reader import gtf_gene_ids
from viralscan._internal.run_safety import DEFAULTS_STATUS, RUN_COMPLETE, RUN_MANIFEST
from viralscan._internal.sensitivity import LOD95_MOLECULES
from viralscan._internal.virus_grouping import (
    group_genes_by_identity,
    host_homology_loci,
    virus_facts,
)
from viralscan._internal.virus_identity import (
    TABLE_FILENAME,
    VirusIdentityTable,
    build_identity_table,
    manifest_path_for_index,
)
from viralscan.errors import ViralScanError

log = logging.getLogger("viralscan")

BULK_STRANDS = ("unstranded", "fr-stranded", "rf-stranded")
DEFAULT_MIN_COUNTS = 10.0
DEFAULT_MIN_GENES = 1
DEFAULT_MIN_RPM = 0.5
DEFAULT_FRAGMENT_LENGTH = 200.0
DEFAULT_FRAGMENT_SD = 20.0
DEFAULT_EVIDENCE_MAX_VIRUSES = 10
DEFAULT_EVIDENCE_TIE_DELTA = 5
MIN_GENE_EXPRESSED_COUNTS = 1.0
DEFAULT_MIN_SUPPORTED_FRAGMENTS = 2

SUMMARY_COLUMNS = (
    "sample",
    "virus_name",
    "virus_key",
    "taxid",
    "detected",
    "est_counts",
    "tpm",
    "rpm",
    "n_genes_expressed",
    "n_genes_indexed",
    "gene_breadth",
    "top_gene",
    "top_gene_counts",
    "lod95_rpm",
    "lod95_is_floor",
    "claim_scope",
    "eve_risk",
    "host_homology_loci",
    "evidence_virus_best",
    "evidence_host_best",
    "evidence_tie",
    "evidence_virus_best_frac",
    "evidence_coverage_breadth",
    "evidence_mean_depth",
    "evidence_status",
)

CORE_SUMMARY_COLUMNS = (
    "sample",
    "virus_name",
    "virus_key",
    "taxid",
    "detected",
    "est_counts",
    "tpm",
    "rpm",
    "n_genes_expressed",
    "n_genes_indexed",
    "lod95_rpm",
    "evidence_status",
)


class BulkError(ViralScanError):
    """Raised when bulk RNA-seq input validation, quantification, or evidence fails."""


@dataclass(frozen=True)
class BulkSample:
    """One bulk RNA-seq sample (paired-end or single-end)."""

    name: str
    r1: Path
    r2: Path | None = None

    @property
    def paired(self) -> bool:
        return self.r2 is not None


@dataclass(frozen=True)
class BulkOptions:
    """Validated options for ``viralscan bulk``."""

    output: Path
    index: Path
    transcripts: Path
    samples: tuple[BulkSample, ...]
    gtf: Path | None = None
    strand: str = "unstranded"
    cores: int = 4
    single: bool = False
    fragment_length: float = DEFAULT_FRAGMENT_LENGTH
    fragment_sd: float = DEFAULT_FRAGMENT_SD
    min_counts: float = DEFAULT_MIN_COUNTS
    min_genes: int = DEFAULT_MIN_GENES
    min_rpm: float = DEFAULT_MIN_RPM
    force: bool = False
    evidence: bool = False
    viral_fasta: Path | None = None
    host_fasta: Path | None = None
    evidence_max_viruses: int = DEFAULT_EVIDENCE_MAX_VIRUSES


def _validate_sample_name(name: str) -> str:
    cleaned = name.strip()
    if not cleaned or cleaned in (".", "..", "index") or "/" in cleaned or "\\" in cleaned:
        raise BulkError(f"Unsafe or invalid sample name: {name!r}")
    return cleaned


def _default_sample_name(r1: Path) -> str:
    stem = r1.name
    for suffix in (".fastq.gz", ".fq.gz", ".fastq", ".fq"):
        if stem.endswith(suffix):
            stem = stem[: -len(suffix)]
            break
    for tail in ("_R1_001", "_R1", "_1"):
        if stem.endswith(tail) and len(stem) > len(tail):
            stem = stem[: -len(tail)]
            break
    cleaned = re.sub(r"[^\w.-]+", "_", stem).strip("._") or "sample"
    return _validate_sample_name(cleaned)


def parse_bulk_samplesheet(path: Path) -> tuple[BulkSample, ...]:
    """Read a TSV/CSV bulk samplesheet with columns ``sample``, ``r1``, optional ``r2``."""
    if not path.is_file():
        raise BulkError(f"Samplesheet not found: {path}")
    text = path.read_text(encoding="utf-8")
    lines = [
        line for line in text.splitlines() if line.strip() and not line.lstrip().startswith("#")
    ]
    if len(lines) < 2:
        raise BulkError(f"Samplesheet {path} must have a header and at least one sample row.")
    delim = "\t" if "\t" in lines[0] else ","
    reader = csv.DictReader(lines, delimiter=delim)
    if not reader.fieldnames:
        raise BulkError(f"Samplesheet {path} has an empty header.")
    fields = {f.strip().lower(): f for f in reader.fieldnames}
    if "sample" not in fields or "r1" not in fields:
        raise BulkError(f"Samplesheet {path} must contain 'sample' and 'r1' columns.")

    seen: set[str] = set()
    samples: list[BulkSample] = []
    base_dir = path.resolve().parent
    for idx, row in enumerate(reader, start=2):
        name = _validate_sample_name(row.get(fields["sample"]) or "")
        if name in seen:
            raise BulkError(f"Duplicate sample name {name!r} in {path} (row {idx}).")
        seen.add(name)
        r1_raw = (row.get(fields["r1"]) or "").strip()
        if not r1_raw:
            raise BulkError(f"Missing r1 path for sample {name!r} in {path} (row {idx}).")
        r1 = Path(r1_raw)
        if not r1.is_absolute():
            r1 = (base_dir / r1).resolve()
        r2_raw = (row.get(fields["r2"]) or "").strip() if "r2" in fields else ""
        r2: Path | None = None
        if r2_raw:
            r2 = Path(r2_raw)
            if not r2.is_absolute():
                r2 = (base_dir / r2).resolve()
        samples.append(BulkSample(name=name, r1=r1, r2=r2))
    return tuple(samples)


def resolve_kallisto_bin() -> str:
    """Locate ``kallisto``, preferring ``kb_python``'s bundled binary to match ``build ref``."""
    try:
        from kb_python.config import get_kallisto_binary_path

        bundled = get_kallisto_binary_path()
        if bundled and Path(bundled).is_file():
            return str(bundled)
    except Exception:
        pass
    found = shutil.which("kallisto")
    if found:
        return found
    raise BulkError(
        "kallisto executable not found in kb_python or on PATH. "
        "Install kb-python or kallisto before running `viralscan bulk`."
    )


def resolve_viral_fasta_for_index(index: Path) -> Path | None:
    """Look for a viral FASTA alongside ``index`` (matching ``build ref`` layout)."""
    parent = index.resolve().parent
    for rel in (
        "viral.fa",
        "viral.masked.fa",
        "viral/viral.masked.fa",
        "viral/viral.fa",
        "viral/reference.fasta",
    ):
        cand = parent / rel
        if cand.is_file():
            return cand
    return None


def _write_json_atomic(path: Path, payload: dict[str, Any]) -> None:
    staging = path.parent / f".{path.name}.tmp"
    staging.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    staging.replace(path)


def _check_output_dir(
    output: Path,
    *,
    force: bool,
    input_paths: Iterable[Path] = (),
) -> None:
    from viralscan._internal.run_safety import _is_litter

    resolved_out = output.resolve()
    if resolved_out.is_symlink() and not resolved_out.exists():
        raise BulkError(f"Output path is a dangling symlink: {resolved_out}")
    if resolved_out.exists() and not resolved_out.is_dir():
        raise BulkError(f"Output path exists and is not a directory: {resolved_out}")
    for raw_in in input_paths:
        resolved_in = raw_in.resolve()
        if resolved_in == resolved_out or resolved_out in resolved_in.parents:
            raise BulkError(
                f"Refusing to write to {resolved_out}: input path {resolved_in} lies inside it."
            )
    if resolved_out.exists() and any(not _is_litter(p) for p in resolved_out.iterdir()):
        if not force:
            raise BulkError(
                f"Output directory {resolved_out} is not empty. Pass --force to overwrite an "
                "existing ViralScan bulk run."
            )
        manifest_path = resolved_out / RUN_MANIFEST
        if not manifest_path.is_file():
            raise BulkError(
                f"Refusing --force on {resolved_out}: directory is non-empty and has no "
                f"{RUN_MANIFEST}."
            )
        try:
            prev_manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        except (ValueError, OSError) as exc:
            raise BulkError(
                f"Refusing --force on {resolved_out}: unreadable {RUN_MANIFEST}: {exc}"
            ) from exc
        if not isinstance(prev_manifest, dict) or prev_manifest.get("modality") != "bulk":
            raise BulkError(
                f"Refusing --force on {resolved_out}: existing {RUN_MANIFEST} is not a "
                "ViralScan bulk run."
            )
        # Remove completion marker, combined table, and previous sample directories so a
        # failed rerun cannot look completed and removed samples cannot linger.
        for stale_file in (resolved_out / RUN_COMPLETE, resolved_out / "combined_summary.tsv"):
            if stale_file.is_file():
                stale_file.unlink()
        stale_dirs: set[Path] = {p.parent for p in resolved_out.glob("*/config.yaml")}
        prev_samples = prev_manifest.get("samples")
        if isinstance(prev_samples, dict):
            for sname in prev_samples:
                cand = (resolved_out / str(sname)).resolve()
                if resolved_out in cand.parents and cand.is_dir():
                    stale_dirs.add(cand)
        for sdir in sorted(stale_dirs):
            shutil.rmtree(sdir)
    resolved_out.mkdir(parents=True, exist_ok=True)


def run_kallisto_quant(
    sample: BulkSample,
    *,
    index: Path,
    out_dir: Path,
    strand: str,
    cores: int,
    fragment_length: float,
    fragment_sd: float,
    kallisto_bin: str | None = None,
) -> tuple[Path, Path]:
    """Run ``kallisto quant`` for one bulk sample; return ``(abundance_tsv, run_info_json)``."""
    exe = kallisto_bin or resolve_kallisto_bin()
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = [exe, "quant", "-i", str(index), "-o", str(out_dir), "-t", str(max(1, cores))]
    if strand == "fr-stranded":
        cmd.append("--fr-stranded")
    elif strand == "rf-stranded":
        cmd.append("--rf-stranded")
    elif strand != "unstranded":
        raise BulkError(f"Unsupported bulk strand {strand!r}; expected one of {BULK_STRANDS}.")

    if sample.paired:
        assert sample.r2 is not None
        cmd.extend([str(sample.r1), str(sample.r2)])
    else:
        if fragment_length <= 0 or fragment_sd <= 0:
            raise BulkError("fragment_length and fragment_sd must be positive for single-end.")
        cmd.extend(
            [
                "--single",
                "-l",
                str(fragment_length),
                "-s",
                str(fragment_sd),
                str(sample.r1),
            ]
        )

    log.info(
        "Running kallisto quant for %s (%s)", sample.name, "paired" if sample.paired else "single"
    )
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        tail = "\n".join((proc.stderr or proc.stdout or "").splitlines()[-15:])
        raise BulkError(
            f"kallisto quant failed for {sample.name} (exit {proc.returncode}):\n{tail}"
        )

    abundance = out_dir / "abundance.tsv"
    run_info = out_dir / "run_info.json"
    if not abundance.is_file() or not run_info.is_file():
        raise BulkError(f"kallisto quant did not produce abundance.tsv/run_info.json in {out_dir}")
    return abundance, run_info


def read_tx_to_gene(t2g_path: Path) -> dict[str, str]:
    """Map column-0 transcript ID to column-1 gene ID from a kb/kallisto ``t2g`` file."""
    mapping: dict[str, str] = {}
    with t2g_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t") if "\t" in line else line.split()
            if len(cols) >= 2:
                mapping[cols[0]] = cols[1]
    return mapping


def aggregate_abundance_by_gene(
    abundance_tsv: Path,
    t2g_map: Mapping[str, str],
) -> tuple[dict[str, float], dict[str, float]]:
    """Sum kallisto transcript ``est_counts`` and ``tpm`` to gene level using ``t2g_map``."""
    gene_counts: dict[str, float] = defaultdict(float)
    gene_tpm: dict[str, float] = defaultdict(float)
    with abundance_tsv.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        required = {"target_id", "est_counts", "tpm"}
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise BulkError(f"Malformed kallisto abundance.tsv: {abundance_tsv}")
        for row in reader:
            tid = row["target_id"]
            gid = t2g_map.get(tid, tid)
            counts = float(row["est_counts"])
            tpm = float(row["tpm"])
            if counts > 0.0:
                gene_counts[gid] += counts
            if tpm > 0.0:
                gene_tpm[gid] += tpm
    return dict(gene_counts), dict(gene_tpm)


def read_kallisto_run_info(run_info_json: Path) -> dict[str, Any]:
    """Parse kallisto ``run_info.json`` and return key depth metrics."""
    data: dict[str, Any] = json.loads(run_info_json.read_text(encoding="utf-8"))
    return {
        "n_processed": int(data.get("n_processed", 0)),
        "n_pseudoaligned": int(data.get("n_pseudoaligned", 0)),
        "n_unique": int(data.get("n_unique", 0)),
        "p_pseudoaligned": float(data.get("p_pseudoaligned", 0.0)),
        "kallisto_version": str(data.get("kallisto_version", "")),
    }


def _bulk_lod95_fragments(min_counts: float, min_rpm: float, n_pseudoaligned: int) -> float:
    """Gate-consistent Poisson 95% detection limit in expected observed fragments.

    Returns ``mu`` such that ``P(Poisson(mu) >= K) = 0.95`` where ``K`` is the minimum
    integer fragment count required to pass both ``min_counts`` and ``min_rpm``.
    For ``K = 1``, ``0.5 * chi2.ppf(0.95, 2) == -ln(0.05) == LOD95_MOLECULES``.
    """
    rpm_req = (min_rpm * float(n_pseudoaligned) / 1_000_000.0) if n_pseudoaligned > 0 else 0.0
    required_k = max(1, math.ceil(min_counts), math.ceil(rpm_req))
    if required_k == 1:
        return float(LOD95_MOLECULES)
    return float(0.5 * chi2.ppf(0.95, 2 * required_k))


def compute_bulk_virus_tables(
    *,
    sample_name: str,
    gene_counts: Mapping[str, float],
    gene_tpm: Mapping[str, float],
    identity_table: VirusIdentityTable,
    n_pseudoaligned: int,
    min_counts: float,
    min_genes: int,
    min_rpm: float = DEFAULT_MIN_RPM,
    index_path: Path | None = None,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]]]:
    """Build per-virus summary, expressed viral genes, and fragment-level sensitivity rows."""
    viral_gene_ids = identity_table.viral_gene_ids()
    groups, _ = group_genes_by_identity(viral_gene_ids, identity_table)
    facts_by_virus = virus_facts(identity_table)
    homology_loci_counts: dict[str, int] = {}
    for locus in host_homology_loci(identity_table, index_path):
        vname = str(locus.get("virus_name", ""))
        homology_loci_counts[vname] = homology_loci_counts.get(vname, 0) + 1
    by_gene = identity_table.by_gene()
    has_host_genes = any(not rec.viral for rec in identity_table.genes)

    lod95_frags = _bulk_lod95_fragments(min_counts, min_rpm, n_pseudoaligned)
    lod95_rpm = (
        (lod95_frags / float(n_pseudoaligned)) * 1_000_000.0
        if (n_pseudoaligned > 0 and has_host_genes)
        else float("nan")
    )
    lod95_is_floor = min_genes > 1 or not has_host_genes

    summary_rows: list[dict[str, Any]] = []
    gene_rows: list[dict[str, Any]] = []
    sensitivity_rows: list[dict[str, Any]] = []

    for virus_name, genes in sorted(groups.items()):
        expressed: list[tuple[str, float, float]] = []
        total_counts = 0.0
        total_tpm = 0.0
        for gid in genes:
            c = float(gene_counts.get(gid, 0.0))
            t = float(gene_tpm.get(gid, 0.0))
            if c > 0.0:
                total_counts += c
                total_tpm += t
            if c >= MIN_GENE_EXPRESSED_COUNTS:
                expressed.append((gid, c, t))
        n_indexed = len(genes)
        n_expr = len(expressed)
        facts = facts_by_virus.get(virus_name)
        first_rec = by_gene[genes[0]]
        virus_key = first_rec.virus_key
        taxid = first_rec.taxid
        claim_scope = facts.claim_scope if facts else ""
        eve_risk = bool(facts.eve_risk) if facts else False
        hom_loci = homology_loci_counts.get(virus_name, 0)
        rpm = (total_counts / float(n_pseudoaligned)) * 1_000_000.0 if n_pseudoaligned > 0 else 0.0
        detected = total_counts >= min_counts and n_expr >= min_genes and rpm >= min_rpm

        sensitivity_rows.append(
            {
                "sample": sample_name,
                "virus_name": virus_name,
                "virus_key": virus_key,
                "unit": "fragments",
                "depth_fragments": n_pseudoaligned if has_host_genes else "",
                "observed_fragments": round(total_counts, 4),
                "lod95_fragments": round(lod95_frags, 6),
                "lod95_rpm": f"{lod95_rpm:.6f}" if math.isfinite(lod95_rpm) else "",
                "lod95_is_floor": lod95_is_floor,
                "informative_negative": False,
                "detected": detected,
            }
        )

        if total_counts <= 0.0:
            continue

        expressed.sort(key=lambda item: (-item[1], item[0]))
        if expressed:
            top_gene, top_counts, _ = expressed[0]
        else:
            top_gene, top_counts = max(
                ((gid, float(gene_counts.get(gid, 0.0))) for gid in genes),
                key=lambda item: (item[1], item[0]),
            )
        for gid, c, t in expressed:
            rec = by_gene[gid]
            gene_rows.append(
                {
                    "sample": sample_name,
                    "virus_name": virus_name,
                    "virus_key": virus_key,
                    "taxid": taxid,
                    "gene_id": gid,
                    "accession": rec.genome_accession,
                    "est_counts": round(c, 4),
                    "tpm": round(t, 4),
                    "rpm": round(
                        (c / float(n_pseudoaligned)) * 1_000_000.0 if n_pseudoaligned > 0 else 0.0,
                        4,
                    ),
                }
            )

        summary_rows.append(
            {
                "sample": sample_name,
                "virus_name": virus_name,
                "virus_key": virus_key,
                "taxid": taxid,
                "detected": detected,
                "est_counts": round(total_counts, 4),
                "tpm": round(total_tpm, 4),
                "rpm": round(rpm, 4),
                "n_genes_expressed": n_expr,
                "n_genes_indexed": n_indexed,
                "gene_breadth": round(n_expr / n_indexed, 4) if n_indexed else 0.0,
                "top_gene": top_gene,
                "top_gene_counts": round(top_counts, 4),
                "lod95_rpm": f"{lod95_rpm:.6f}" if math.isfinite(lod95_rpm) else "",
                "lod95_is_floor": lod95_is_floor,
                "claim_scope": claim_scope,
                "eve_risk": eve_risk,
                "host_homology_loci": hom_loci,
                "evidence_virus_best": "",
                "evidence_host_best": "",
                "evidence_tie": "",
                "evidence_virus_best_frac": "",
                "evidence_coverage_breadth": "",
                "evidence_mean_depth": "",
                "evidence_status": "not_run",
            }
        )

    summary_rows.sort(
        key=lambda r: (not bool(r["detected"]), -float(r["est_counts"]), r["virus_name"])
    )
    gene_rows.sort(key=lambda r: (-float(r["est_counts"]), r["virus_name"], r["gene_id"]))
    return summary_rows, gene_rows, sensitivity_rows


def _slug(name: str) -> str:
    return re.sub(r"[^\w.-]+", "_", name).strip("_") or "target"


def _parse_as_tag(fields: Sequence[str]) -> int | None:
    for token in fields[11:]:
        if token.startswith("AS:i:"):
            try:
                return int(token[5:])
            except ValueError:
                return None
    return None


def _extract_target_contigs(
    viral_fasta: Path,
    accessions: set[str],
    out_fasta: Path,
) -> dict[str, int]:
    """Write target viral contigs from ``viral_fasta`` to ``out_fasta``; return contig lengths."""
    bare = {acc.split(".")[0] for acc in accessions}
    lengths: dict[str, int] = {}
    with out_fasta.open("w", encoding="utf-8") as out:
        for header, seq in iter_fasta(viral_fasta):
            contig = header.split()[0]
            if contig in accessions or contig.split(".")[0] in bare:
                lengths[contig] = len(seq)
                out.write(f">{contig}\n{seq}\n")
    return lengths


def _normalize_qname(qname: str, *, paired: bool) -> str:
    if paired and (qname.endswith("/1") or qname.endswith("/2")):
        return qname[:-2]
    return qname


def run_bulk_competitive_evidence(
    *,
    sample: BulkSample,
    virus_name: str,
    accessions: set[str],
    viral_fasta: Path,
    host_fasta: Path,
    out_dir: Path,
    cores: int = 4,
    tie_delta: int = DEFAULT_EVIDENCE_TIE_DELTA,
) -> dict[str, Any]:
    """Two-stage competitive ``minimap2`` read evidence for one bulk-detected virus.

    Stage 1 aligns sample FASTQ(s) to the target virus contig(s) and extracts mapped
    candidate fragments (for paired-end libraries, both mates of any fragment with at
    least one viral-mapped mate are kept with preserved fragment IDs via ``samtools
    fastq -n``).
    Stage 2 aligns those candidate fragments directly against the target viral contigs
    (writing ``viral_reads.bam`` for coverage/depth) and streams alignments directly
    against ``host_fasta`` (without copying the host FASTA), then classifies each unique
    fragment as ``virus_best``, ``host_best``, ``tie``, or ``unaligned``.
    """
    for tool in ("minimap2", "samtools"):
        if not shutil.which(tool):
            raise BulkError(f"--evidence requires '{tool}' on PATH.")

    out_dir.mkdir(parents=True, exist_ok=True)
    threads = str(max(1, cores))
    with tempfile.TemporaryDirectory(prefix="vs_bulk_ev_") as tmp_raw:
        tmp = Path(tmp_raw)
        target_fa = tmp / "target.fa"
        contig_lengths = _extract_target_contigs(viral_fasta, accessions, target_fa)
        if not contig_lengths:
            _write_tsv(
                out_dir / "interpretation_flags.tsv",
                ["flag", "triggered", "value", "detail"],
                [
                    {
                        "flag": "target_contig_missing",
                        "triggered": True,
                        "value": ",".join(sorted(accessions)),
                        "detail": f"No matching contig in {viral_fasta}",
                    }
                ],
            )
            return {
                "evidence_virus_best": 0,
                "evidence_host_best": 0,
                "evidence_tie": 0,
                "evidence_virus_best_frac": "",
                "evidence_coverage_breadth": 0.0,
                "evidence_mean_depth": 0.0,
                "evidence_status": "contig_missing",
            }

        # Stage 1: pre-screen FASTQs against target virus contigs to keep only candidate
        # fragments. For paired-end reads, `-G 12 -F 2304` retains both mates whenever
        # either mate maps to the target virus (so a host-homologous second mate still
        # competes in Stage 2); `samtools collate` + `samtools fastq -1/-2` keeps R1 and
        # R2 paired in sync for paired-end Stage-2 competitive alignment.
        cand_fq = tmp / "viral_candidates.fq"
        cand_r1 = tmp / "viral_candidates_R1.fq"
        cand_r2 = tmp / "viral_candidates_R2.fq"
        is_pe = bool(sample.paired and sample.r2 is not None)
        mm1_cmd = ["minimap2", "-ax", "sr", "-t", threads, str(target_fa), str(sample.r1)]
        if is_pe:
            mm1_cmd.append(str(sample.r2))
            view1_cmd = ["samtools", "view", "-b", "-G", "12", "-F", "2304", "-"]
        else:
            view1_cmd = ["samtools", "view", "-b", "-F", "2308", "-"]

        mm1_err = tmp / "mm1.err"
        with mm1_err.open("wb") as err_fh:
            mm1 = subprocess.Popen(mm1_cmd, stdout=subprocess.PIPE, stderr=err_fh)
            view1 = subprocess.Popen(
                view1_cmd,
                stdin=mm1.stdout,
                stdout=subprocess.PIPE,
                stderr=subprocess.DEVNULL,
            )
            assert mm1.stdout is not None and view1.stdout is not None
            mm1.stdout.close()
            if is_pe:
                collate = subprocess.Popen(
                    ["samtools", "collate", "-u", "-O", "-", str(tmp / "col")],
                    stdin=view1.stdout,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.DEVNULL,
                )
                assert collate.stdout is not None
                view1.stdout.close()
                fq_proc = subprocess.Popen(
                    [
                        "samtools",
                        "fastq",
                        "-n",
                        "-1",
                        str(cand_r1),
                        "-2",
                        str(cand_r2),
                        "-0",
                        os.devnull,
                        "-s",
                        os.devnull,
                        "-",
                    ],
                    stdin=collate.stdout,
                    stderr=subprocess.DEVNULL,
                )
                collate.stdout.close()
                fq_rc = fq_proc.wait()
                col_rc = collate.wait()
            else:
                with cand_fq.open("wb") as fq_out:
                    fq_proc = subprocess.Popen(
                        ["samtools", "fastq", "-n", "-"],
                        stdin=view1.stdout,
                        stdout=fq_out,
                        stderr=subprocess.DEVNULL,
                    )
                    view1.stdout.close()
                    fq_rc = fq_proc.wait()
                col_rc = 0
            view1_rc = view1.wait()
            mm1_rc = mm1.wait()
        if mm1_rc != 0 or view1_rc != 0 or col_rc != 0 or fq_rc != 0:
            err_tail = "\n".join(mm1_err.read_text(errors="replace").splitlines()[-10:])
            raise BulkError(
                f"Stage-1 viral read extraction failed for {virus_name} "
                f"(minimap2={mm1_rc}, view={view1_rc}, collate={col_rc}, fastq={fq_rc}).\n{err_tail}"
            )

        has_candidates = (
            (cand_r1.is_file() and cand_r1.stat().st_size > 0)
            if is_pe
            else (cand_fq.is_file() and cand_fq.stat().st_size > 0)
        )
        if not has_candidates:
            _write_tsv(
                out_dir / "interpretation_flags.tsv",
                ["flag", "triggered", "value", "detail"],
                [
                    {
                        "flag": "no_minimap2_reads",
                        "triggered": True,
                        "value": 0,
                        "detail": "0 sample reads aligned to target viral contigs with minimap2",
                    }
                ],
            )
            return {
                "evidence_virus_best": 0,
                "evidence_host_best": 0,
                "evidence_tie": 0,
                "evidence_virus_best_frac": 0.0,
                "evidence_coverage_breadth": 0.0,
                "evidence_mean_depth": 0.0,
                "evidence_status": "no_reads",
            }

        stage2_inputs = [str(cand_r1), str(cand_r2)] if is_pe else [str(cand_fq)]

        # Stage 2a: align candidate fragments to target viral contigs (writes viral_reads.bam
        # for coverage/depth and viral AS scoring; symmetric primary-only filter `-F 2308`).
        bam_path = out_dir / "viral_reads.bam"
        mm2_v_err = tmp / "mm2_viral.err"
        with mm2_v_err.open("wb") as err_fh:
            mm2_v = subprocess.Popen(
                ["minimap2", "-ax", "sr", "-t", threads, str(target_fa), *stage2_inputs],
                stdout=subprocess.PIPE,
                stderr=err_fh,
            )
            view2_v = subprocess.Popen(
                ["samtools", "view", "-b", "-F", "2308", "-"],
                stdin=mm2_v.stdout,
                stdout=subprocess.PIPE,
                stderr=subprocess.DEVNULL,
            )
            assert mm2_v.stdout is not None and view2_v.stdout is not None
            mm2_v.stdout.close()
            sort_proc = subprocess.Popen(
                ["samtools", "sort", "-@", threads, "-o", str(bam_path), "-"],
                stdin=view2_v.stdout,
                stderr=subprocess.DEVNULL,
            )
            view2_v.stdout.close()
            sort_rc = sort_proc.wait()
            view2_rc = view2_v.wait()
            mm2_v_rc = mm2_v.wait()
        if mm2_v_rc != 0 or view2_rc != 0 or sort_rc != 0:
            err_tail = "\n".join(mm2_v_err.read_text(errors="replace").splitlines()[-10:])
            raise BulkError(
                f"Stage-2 viral alignment failed for {virus_name} "
                f"(minimap2={mm2_v_rc}, view={view2_rc}, sort={sort_rc}).\n{err_tail}"
            )
        subprocess.run(["samtools", "index", str(bam_path)], check=True, stderr=subprocess.DEVNULL)

        # Track best primary alignment score per (fragment, mate) so paired-end mates are
        # summed symmetrically across viral vs host instead of conflating mate-1 with mate-2.
        best_virus_mate: dict[tuple[str, int], int] = {}
        best_host_mate: dict[tuple[str, int], int] = {}
        all_qnames: set[str] = set()

        def _mate_index(flag: int) -> int:
            if not is_pe:
                return 0
            if flag & 0x40:
                return 1
            if flag & 0x80:
                return 2
            return 0

        view_err = tmp / "samtools_view_viral.err"
        with view_err.open("wb") as err_fh:
            view_proc = subprocess.Popen(
                ["samtools", "view", str(bam_path)],
                stdout=subprocess.PIPE,
                stderr=err_fh,
                text=True,
            )
            assert view_proc.stdout is not None
            for line in view_proc.stdout:
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) < 11:
                    continue
                qname = _normalize_qname(parts[0], paired=is_pe)
                flag = int(parts[1])
                rname = parts[2]
                all_qnames.add(qname)
                if flag & 2308 or rname == "*":
                    continue
                score = _parse_as_tag(parts)
                if score is None:
                    continue
                key = (qname, _mate_index(flag))
                prev = best_virus_mate.get(key)
                if prev is None or score > prev:
                    best_virus_mate[key] = score
            view_proc.stdout.close()
            view_rc = view_proc.wait()
        if view_rc != 0:
            err_tail = "\n".join(view_err.read_text(errors="replace").splitlines()[-10:])
            raise BulkError(
                f"Stage-2 viral BAM read failed for {virus_name} (samtools view={view_rc}).\n{err_tail}"
            )

        # Stage 2b: stream alignments directly against read-only host_fasta (supports .fa,
        # .fa.gz, and prebuilt .mmi without copying the host reference). Applies the exact
        # same primary-only flag filter (`flag & 2308`) as Stage 2a.
        mm2_h_err = tmp / "mm2_host.err"
        with mm2_h_err.open("wb") as err_fh:
            mm2_h = subprocess.Popen(
                ["minimap2", "-ax", "sr", "-t", threads, str(host_fasta), *stage2_inputs],
                stdout=subprocess.PIPE,
                stderr=err_fh,
                text=True,
            )
            assert mm2_h.stdout is not None
            for line in mm2_h.stdout:
                if not line or line[0] == "@":
                    continue
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) < 11:
                    continue
                qname = _normalize_qname(parts[0], paired=is_pe)
                flag = int(parts[1])
                rname = parts[2]
                all_qnames.add(qname)
                if flag & 2308 or rname == "*":
                    continue
                score = _parse_as_tag(parts)
                if score is None:
                    continue
                key = (qname, _mate_index(flag))
                prev = best_host_mate.get(key)
                if prev is None or score > prev:
                    best_host_mate[key] = score
            mm2_h.stdout.close()
            mm2_h_rc = mm2_h.wait()
        if mm2_h_rc != 0:
            err_tail = "\n".join(mm2_h_err.read_text(errors="replace").splitlines()[-10:])
            raise BulkError(
                f"Stage-2 host competitive alignment failed for {virus_name} "
                f"(minimap2={mm2_h_rc}).\n{err_tail}"
            )

        best_virus: dict[str, int] = {}
        best_host: dict[str, int] = {}
        for (qname, _mate), sc in best_virus_mate.items():
            best_virus[qname] = best_virus.get(qname, 0) + sc
        for (qname, _mate), sc in best_host_mate.items():
            best_host[qname] = best_host.get(qname, 0) + sc

        verdict_rows: list[dict[str, Any]] = []
        counts = {"virus_best": 0, "host_best": 0, "tie": 0, "unaligned": 0}
        for qname in sorted(all_qnames):
            vs = best_virus.get(qname)
            hs = best_host.get(qname)
            if vs is None and hs is None:
                verdict = "unaligned"
            elif hs is None:
                verdict = "virus_best"
            elif vs is None:
                verdict = "host_best"
            elif vs - hs >= tie_delta:
                verdict = "virus_best"
            elif hs - vs >= tie_delta:
                verdict = "host_best"
            else:
                verdict = "tie"
            counts[verdict] += 1
            verdict_rows.append(
                {
                    "fragment_id": qname,
                    "virus_as": "" if vs is None else vs,
                    "host_as": "" if hs is None else hs,
                    "verdict": verdict,
                }
            )

        # Compute viral contig coverage breadth and uncapped (-d 0) mean depth from
        # primary viral alignments by streaming `samtools depth`.
        covered_bp: dict[str, int] = defaultdict(int)
        depth_sum: dict[str, int] = defaultdict(int)
        depth_err = tmp / "samtools_depth_viral.err"
        with depth_err.open("wb") as err_fh:
            depth_proc = subprocess.Popen(
                ["samtools", "depth", "-d", "0", str(bam_path)],
                stdout=subprocess.PIPE,
                stderr=err_fh,
                text=True,
            )
            assert depth_proc.stdout is not None
            for line in depth_proc.stdout:
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) < 3:
                    continue
                contig = parts[0]
                if contig not in contig_lengths:
                    continue
                dp = int(parts[2])
                if dp > 0:
                    covered_bp[contig] += 1
                    depth_sum[contig] += dp
            depth_proc.stdout.close()
            depth_rc = depth_proc.wait()
        if depth_rc != 0:
            err_tail = "\n".join(depth_err.read_text(errors="replace").splitlines()[-10:])
            raise BulkError(
                f"Stage-2 depth calculation failed for {virus_name} (samtools depth={depth_rc}).\n{err_tail}"
            )

        cov_rows: list[dict[str, Any]] = []
        total_len = sum(contig_lengths.values())
        total_cov = 0
        total_dp = 0
        for contig, clen in sorted(contig_lengths.items()):
            cbp = covered_bp.get(contig, 0)
            dsum = depth_sum.get(contig, 0)
            total_cov += cbp
            total_dp += dsum
            cov_rows.append(
                {
                    "contig": contig,
                    "length_bp": clen,
                    "covered_bp": cbp,
                    "breadth": round(cbp / clen, 6) if clen else 0.0,
                    "mean_depth": round(dsum / clen, 4) if clen else 0.0,
                }
            )

        breadth = round(total_cov / total_len, 6) if total_len else 0.0
        mean_depth = round(total_dp / total_len, 4) if total_len else 0.0
        assessed = counts["virus_best"] + counts["host_best"] + counts["tie"]
        virus_frac = round(counts["virus_best"] / assessed, 4) if assessed else 0.0
        host_frac = round(counts["host_best"] / assessed, 4) if assessed else 0.0

        _write_tsv(
            out_dir / "fragment_verdicts.tsv",
            ["fragment_id", "virus_as", "host_as", "verdict"],
            verdict_rows,
        )
        _write_tsv(
            out_dir / "coverage.tsv",
            ["contig", "length_bp", "covered_bp", "breadth", "mean_depth"],
            cov_rows,
        )
        _write_tsv(
            out_dir / "alignment_qc.tsv",
            [
                "virus_name",
                "virus_best",
                "host_best",
                "tie",
                "unaligned",
                "virus_best_frac",
                "host_best_frac",
                "coverage_breadth",
                "mean_depth",
            ],
            [
                {
                    "virus_name": virus_name,
                    "virus_best": counts["virus_best"],
                    "host_best": counts["host_best"],
                    "tie": counts["tie"],
                    "unaligned": counts["unaligned"],
                    "virus_best_frac": virus_frac,
                    "host_best_frac": host_frac,
                    "coverage_breadth": breadth,
                    "mean_depth": mean_depth,
                }
            ],
        )

        host_flag = assessed > 0 and host_frac >= 0.5
        low_breadth = total_len > 0 and breadth < 0.05
        low_fragments = counts["virus_best"] < DEFAULT_MIN_SUPPORTED_FRAGMENTS
        _write_tsv(
            out_dir / "interpretation_flags.tsv",
            ["flag", "triggered", "value", "detail"],
            [
                {
                    "flag": "host_homology",
                    "triggered": host_flag,
                    "value": host_frac,
                    "detail": (
                        f"{counts['host_best']}/{assessed} assessed fragments aligned better to host"
                    ),
                },
                {
                    "flag": "low_coverage_breadth",
                    "triggered": low_breadth,
                    "value": breadth,
                    "detail": f"{total_cov}/{total_len} bp covered across target viral contig(s)",
                },
                {
                    "flag": "low_fragment_support",
                    "triggered": low_fragments,
                    "value": counts["virus_best"],
                    "detail": (
                        f"{counts['virus_best']} virus-best fragment(s) "
                        f"(minimum {DEFAULT_MIN_SUPPORTED_FRAGMENTS} required for 'supported')"
                    ),
                },
            ],
        )

        if host_flag:
            status = "host_dominated"
        elif counts["virus_best"] >= DEFAULT_MIN_SUPPORTED_FRAGMENTS and virus_frac >= 0.5:
            status = "supported"
        elif counts["tie"] > 0:
            status = "ambiguous"
        else:
            status = "weak"
        return {
            "evidence_virus_best": counts["virus_best"],
            "evidence_host_best": counts["host_best"],
            "evidence_tie": counts["tie"],
            "evidence_virus_best_frac": virus_frac,
            "evidence_coverage_breadth": breadth,
            "evidence_mean_depth": mean_depth,
            "evidence_status": status,
        }


def _write_tsv(path: Path, columns: Sequence[str], rows: Iterable[Mapping[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=list(columns),
            delimiter="\t",
            extrasaction="ignore",
            lineterminator="\n",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def _write_report_html(
    path: Path,
    *,
    sample: BulkSample,
    run_info: Mapping[str, Any],
    summary_rows: Sequence[Mapping[str, Any]],
    gene_rows: Sequence[Mapping[str, Any]],
    min_counts: float,
    min_genes: int,
    min_rpm: float = DEFAULT_MIN_RPM,
) -> None:
    """Write a self-contained HTML summary report for one bulk RNA-seq sample."""
    detected = [r for r in summary_rows if r["detected"]]
    esc = _html.escape

    def _td(val: Any) -> str:
        return f"<td>{esc(str(val))}</td>"

    virus_trs = []
    for r in summary_rows:
        badge = "DETECTED" if r["detected"] else "below-threshold"
        virus_trs.append(
            "<tr>"
            + "".join(
                _td(x)
                for x in (
                    r["virus_name"],
                    badge,
                    r["est_counts"],
                    r["tpm"],
                    r["rpm"],
                    f"{r['n_genes_expressed']}/{r['n_genes_indexed']}",
                    r["lod95_rpm"],
                    r["evidence_status"],
                    r["evidence_virus_best"],
                    r["evidence_host_best"],
                    r["evidence_coverage_breadth"],
                )
            )
            + "</tr>"
        )
    gene_trs = [
        "<tr>"
        + "".join(
            _td(g[c]) for c in ("virus_name", "gene_id", "accession", "est_counts", "tpm", "rpm")
        )
        + "</tr>"
        for g in gene_rows[:50]
    ]

    html_doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>ViralScan Bulk Report (Experimental) — {esc(sample.name)}</title>
<style>
body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; margin: 2rem; color: #222; }}
h1, h2 {{ color: #1b365d; }}
.meta {{ background: #f4f6f9; padding: 1rem; border-radius: 6px; margin-bottom: 1.5rem; }}
table {{ border-collapse: collapse; width: 100%; margin-bottom: 1.5rem; font-size: 0.9rem; }}
th, td {{ border: 1px solid #d0d7de; padding: 0.45rem 0.6rem; text-align: left; }}
th {{ background: #eaeef2; }}
</style>
</head>
<body>
<h1>ViralScan Bulk RNA-seq Report (Experimental) — {esc(sample.name)}</h1>
<div class="meta">
  <strong>Status:</strong> experimental (provisional thresholds; unconstrained kallisto EM; negatives not certified) &nbsp;|&nbsp;
  <strong>Layout:</strong> {"paired-end" if sample.paired else "single-end"} &nbsp;|&nbsp;
  <strong>Processed reads:</strong> {run_info["n_processed"]:,} &nbsp;|&nbsp;
  <strong>Pseudoaligned:</strong> {run_info["n_pseudoaligned"]:,} ({run_info["p_pseudoaligned"]:.2f}%) &nbsp;|&nbsp;
  <strong>Rule:</strong> est_counts &ge; {min_counts}, genes &ge; {min_genes}, RPM &ge; {min_rpm} &nbsp;|&nbsp;
  <strong>Detected viruses:</strong> {len(detected)}
</div>
<h2>Virus Summary</h2>
<table>
  <thead><tr>
    <th>Virus</th><th>Status</th><th>Est. Counts</th><th>TPM</th><th>RPM</th>
    <th>Genes</th><th>LOD95 RPM</th><th>Evidence</th><th>Virus-best</th><th>Host-best</th><th>Breadth</th>
  </tr></thead>
  <tbody>{"".join(virus_trs) if virus_trs else '<tr><td colspan="11">No viral counts observed.</td></tr>'}</tbody>
</table>
<h2>Top Expressed Viral Genes (up to 50)</h2>
<table>
  <thead><tr><th>Virus</th><th>Gene ID</th><th>Accession</th><th>Est. Counts</th><th>TPM</th><th>RPM</th></tr></thead>
  <tbody>{"".join(gene_trs) if gene_trs else '<tr><td colspan="6">No expressed viral genes.</td></tr>'}</tbody>
</table>
</body>
</html>
"""
    path.write_text(html_doc, encoding="utf-8")


def _write_summary_txt(
    path: Path,
    *,
    sample: BulkSample,
    run_info: Mapping[str, Any],
    summary_rows: Sequence[Mapping[str, Any]],
    min_counts: float,
    min_genes: int,
    min_rpm: float = DEFAULT_MIN_RPM,
) -> None:
    detected = [r for r in summary_rows if r["detected"]]
    lines = [
        f"ViralScan Bulk RNA-seq Summary (experimental) — {sample.name}",
        "=" * 60,
        f"Status:            experimental (defaults_status={DEFAULTS_STATUS}; negatives not certified)",
        f"Layout:            {'paired-end' if sample.paired else 'single-end'}",
        f"Processed reads:   {run_info['n_processed']:,}",
        f"Pseudoaligned:     {run_info['n_pseudoaligned']:,} ({run_info['p_pseudoaligned']:.2f}%)",
        f"Detection rule:    est_counts >= {min_counts}, expressed_genes >= {min_genes}, RPM >= {min_rpm}",
        f"Detected viruses:  {len(detected)}",
        "",
    ]
    if detected:
        lines.append("Detected viruses:")
        for row in detected:
            ev = (
                f" | evidence={row['evidence_status']}"
                if row["evidence_status"] != "not_run"
                else ""
            )
            lines.append(
                f"  - {row['virus_name']}: est_counts={row['est_counts']} "
                f"TPM={row['tpm']} RPM={row['rpm']} "
                f"genes={row['n_genes_expressed']}/{row['n_genes_indexed']}{ev}"
            )
    else:
        lines.append("No viruses met the detection thresholds.")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _validate_options(options: BulkOptions) -> Path | None:
    """Validate bulk options before touching the output directory; return resolved viral_fasta."""
    if options.strand not in BULK_STRANDS:
        raise BulkError(f"Unsupported bulk strand {options.strand!r}; expected {BULK_STRANDS}.")
    if options.cores < 1:
        raise BulkError(f"--cores must be >= 1, got {options.cores}.")
    if not math.isfinite(options.min_counts) or options.min_counts < 0.0:
        raise BulkError(f"--min-counts must be finite and >= 0, got {options.min_counts}.")
    if options.min_genes < 1:
        raise BulkError(f"--min-genes must be >= 1, got {options.min_genes}.")
    if not math.isfinite(options.min_rpm) or options.min_rpm < 0.0:
        raise BulkError(f"--min-rpm must be finite and >= 0, got {options.min_rpm}.")
    if options.evidence_max_viruses < 1:
        raise BulkError(f"evidence_max_viruses must be >= 1, got {options.evidence_max_viruses}.")
    if not options.index.is_file():
        raise BulkError(f"kallisto index not found: {options.index}")
    if not options.transcripts.is_file():
        raise BulkError(f"t2g file not found: {options.transcripts}")
    if options.gtf is not None and not options.gtf.is_file():
        raise BulkError(f"GTF file not found: {options.gtf}")
    if not options.samples:
        raise BulkError("No bulk samples provided.")

    seen_names: set[str] = set()
    has_single = False
    for s in options.samples:
        clean_name = _validate_sample_name(s.name)
        if clean_name in seen_names:
            raise BulkError(f"Duplicate sample name: {clean_name!r}")
        seen_names.add(clean_name)
        if not s.r1.is_file():
            raise BulkError(f"R1 FASTQ not found for sample {s.name}: {s.r1}")
        if s.r2 is not None:
            if not s.r2.is_file():
                raise BulkError(f"R2 FASTQ not found for sample {s.name}: {s.r2}")
            if s.r1.resolve() == s.r2.resolve():
                raise BulkError(f"R1 and R2 cannot be the same file for sample {s.name}: {s.r1}")
        else:
            has_single = True

    if has_single and (
        not math.isfinite(options.fragment_length)
        or options.fragment_length <= 0.0
        or not math.isfinite(options.fragment_sd)
        or options.fragment_sd <= 0.0
    ):
        raise BulkError(
            "fragment_length and fragment_sd must be finite and positive for single-end."
        )

    viral_fasta = options.viral_fasta
    if options.evidence:
        for tool in ("minimap2", "samtools"):
            if not shutil.which(tool):
                raise BulkError(f"--evidence requires '{tool}' on PATH.")
        if viral_fasta is None:
            viral_fasta = resolve_viral_fasta_for_index(options.index)
        if viral_fasta is None or not viral_fasta.is_file():
            raise BulkError(
                "--evidence requires --viral-fasta (or viral.fa / viral.masked.fa next to --index)."
            )
        if options.host_fasta is None or not options.host_fasta.is_file():
            raise BulkError("--evidence requires --host-fasta pointing to the host genome FASTA.")
    return viral_fasta


def run_bulk(options: BulkOptions) -> Path:
    """Execute bulk RNA-seq quantification, virus rollup, LOD95, and optional evidence."""
    from viralscan import __version__
    from viralscan._internal.run_safety import RunSafetyError, acquire_run_lock, release_run_lock
    from viralscan._internal.virus_identity import load_build_manifest

    viral_fasta = _validate_options(options)
    output = options.output.resolve()

    input_paths: list[Path] = [options.index, options.transcripts]
    if options.gtf is not None:
        input_paths.append(options.gtf)
    if viral_fasta is not None:
        input_paths.append(viral_fasta)
    if options.host_fasta is not None:
        input_paths.append(options.host_fasta)
    for s in options.samples:
        input_paths.append(s.r1)
        if s.r2 is not None:
            input_paths.append(s.r2)
    if output.is_symlink() and not output.exists():
        raise BulkError(f"Output path is a dangling symlink: {output}")
    if output.exists() and not output.is_dir():
        raise BulkError(f"Output path exists and is not a directory: {output}")
    try:
        acquire_run_lock(output)
    except RunSafetyError as exc:
        raise BulkError(str(exc)) from exc

    try:
        _check_output_dir(output, force=options.force, input_paths=input_paths)

        tx_to_gene = read_tx_to_gene(options.transcripts)
        bmanifest = manifest_path_for_index(options.index)
        try:
            if options.gtf is not None:
                gtf_ids: set[str] = gtf_gene_ids(options.gtf)
            elif bmanifest.is_file():
                # ARM-5: when --gtf is omitted on a build-manifest index, seed gtf_ids
                # from the build manifest so uncatalogued/self-named genes do not trigger
                # a spurious BuildManifestContradiction.
                gtf_ids = set(load_build_manifest(bmanifest).viral_gene_ids)
            else:
                gtf_ids = set()
            identity_table = build_identity_table(
                options.transcripts,
                gtf_ids,
                build_manifest=bmanifest if bmanifest.is_file() else None,
            )
        except (ValueError, OSError) as exc:
            raise BulkError(f"Failed to resolve viral gene identities: {exc}") from exc

        manifest_options = {
            "index": str(options.index.resolve()),
            "transcripts": str(options.transcripts.resolve()),
            "gtf": str(options.gtf.resolve()) if options.gtf else None,
            "strand": options.strand,
            "single": options.single,
            "fragment_length": options.fragment_length,
            "fragment_sd": options.fragment_sd,
            "min_counts": options.min_counts,
            "min_genes": options.min_genes,
            "min_rpm": options.min_rpm,
            "evidence": options.evidence,
            "evidence_max_viruses": options.evidence_max_viruses,
        }
        # ARM-6: write bulk run_manifest.json atomically BEFORE creating sample directories
        # so an early crash leaves a recognizable bulk run that --force can recover.
        start_utc = datetime.datetime.now(datetime.timezone.utc).isoformat()
        _write_json_atomic(
            output / RUN_MANIFEST,
            {
                "schema_version": "1.0.0",
                "viralscan_version": __version__,
                "modality": "bulk",
                "arm_status": "experimental",
                "defaults_status": DEFAULTS_STATUS,
                "created_utc": start_utc,
                "options": manifest_options,
                "samples": {},
            },
        )

        accessions_by_virus: dict[str, set[str]] = defaultdict(set)
        for rec in identity_table.genes:
            if rec.viral and rec.genome_accession:
                accessions_by_virus[rec.virus_name].add(rec.genome_accession)

        all_combined_rows: list[dict[str, Any]] = []
        sample_manifests: dict[str, Any] = {}

        for sample in options.samples:
            sample_dir = output / sample.name
            results_dir = sample_dir / "results"
            kallisto_dir = sample_dir / "intermediate" / "kallisto"
            results_dir.mkdir(parents=True, exist_ok=True)

            abundance_tsv, run_info_json = run_kallisto_quant(
                sample,
                index=options.index,
                out_dir=kallisto_dir,
                strand=options.strand,
                cores=options.cores,
                fragment_length=options.fragment_length,
                fragment_sd=options.fragment_sd,
            )
            run_info = read_kallisto_run_info(run_info_json)
            gene_counts, gene_tpm = aggregate_abundance_by_gene(abundance_tsv, tx_to_gene)

            summary_rows, gene_rows, sensitivity_rows = compute_bulk_virus_tables(
                sample_name=sample.name,
                gene_counts=gene_counts,
                gene_tpm=gene_tpm,
                identity_table=identity_table,
                n_pseudoaligned=run_info["n_pseudoaligned"],
                min_counts=options.min_counts,
                min_genes=options.min_genes,
                min_rpm=options.min_rpm,
                index_path=options.index,
            )

            if options.evidence:
                assert viral_fasta is not None and options.host_fasta is not None
                detected_rows = [r for r in summary_rows if r["detected"]][
                    : options.evidence_max_viruses
                ]
                for row in detected_rows:
                    vname = str(row["virus_name"])
                    accs = accessions_by_virus.get(vname, set())
                    ev_dir = sample_dir / "posthoc" / "evidence" / _slug(vname)
                    ev_metrics = run_bulk_competitive_evidence(
                        sample=sample,
                        virus_name=vname,
                        accessions=accs,
                        viral_fasta=viral_fasta,
                        host_fasta=options.host_fasta,
                        out_dir=ev_dir,
                        cores=options.cores,
                    )
                    row.update(ev_metrics)

            identity_table.write_tsv(results_dir / TABLE_FILENAME)
            _write_tsv(results_dir / "viral_summary.tsv", SUMMARY_COLUMNS, summary_rows)
            _write_tsv(results_dir / "viral_summary_core.tsv", CORE_SUMMARY_COLUMNS, summary_rows)
            _write_tsv(
                results_dir / "viral_genes.tsv",
                [
                    "sample",
                    "virus_name",
                    "virus_key",
                    "taxid",
                    "gene_id",
                    "accession",
                    "est_counts",
                    "tpm",
                    "rpm",
                ],
                gene_rows,
            )
            _write_tsv(
                results_dir / "sensitivity.tsv",
                [
                    "sample",
                    "virus_name",
                    "virus_key",
                    "unit",
                    "depth_fragments",
                    "observed_fragments",
                    "lod95_fragments",
                    "lod95_rpm",
                    "lod95_is_floor",
                    "informative_negative",
                    "detected",
                ],
                sensitivity_rows,
            )
            _write_summary_txt(
                sample_dir / "summary.txt",
                sample=sample,
                run_info=run_info,
                summary_rows=summary_rows,
                min_counts=options.min_counts,
                min_genes=options.min_genes,
                min_rpm=options.min_rpm,
            )
            _write_report_html(
                sample_dir / "report.html",
                sample=sample,
                run_info=run_info,
                summary_rows=summary_rows,
                gene_rows=gene_rows,
                min_counts=options.min_counts,
                min_genes=options.min_genes,
                min_rpm=options.min_rpm,
            )

            sample_cfg = {
                "modality": "bulk",
                "sample": sample.name,
                "index": str(options.index.resolve()),
                "transcripts": str(options.transcripts.resolve()),
                "gtf": str(options.gtf.resolve()) if options.gtf else None,
                "r1": str(sample.r1.resolve()),
                "r2": str(sample.r2.resolve()) if sample.r2 else None,
                "paired": sample.paired,
                "strand": options.strand,
                "min_counts": options.min_counts,
                "min_genes": options.min_genes,
                "min_rpm": options.min_rpm,
                "evidence": options.evidence,
                "kallisto_run_info": run_info,
            }
            (sample_dir / "config.yaml").write_text(
                yaml.safe_dump(sample_cfg, sort_keys=False), encoding="utf-8"
            )
            all_combined_rows.extend(summary_rows)
            sample_manifests[sample.name] = {
                "paired": sample.paired,
                "n_processed": run_info["n_processed"],
                "n_pseudoaligned": run_info["n_pseudoaligned"],
                "n_detected_viruses": sum(1 for r in summary_rows if r["detected"]),
            }

        _write_tsv(output / "combined_summary.tsv", SUMMARY_COLUMNS, all_combined_rows)

        now_utc = datetime.datetime.now(datetime.timezone.utc).isoformat()
        manifest = {
            "schema_version": "1.0.0",
            "viralscan_version": __version__,
            "modality": "bulk",
            "arm_status": "experimental",
            "defaults_status": DEFAULTS_STATUS,
            "created_utc": now_utc,
            "options": manifest_options,
            "samples": sample_manifests,
        }
        _write_json_atomic(output / RUN_MANIFEST, manifest)
        _write_json_atomic(
            output / RUN_COMPLETE,
            {"completed_utc": now_utc, "modality": "bulk", "viralscan_version": __version__},
        )
        total_detected = sum(s["n_detected_viruses"] for s in sample_manifests.values())
        log.info(
            "Bulk run completed: %s (%d sample(s), %d detected virus call(s))",
            output,
            len(sample_manifests),
            total_detected,
        )
        return output
    finally:
        release_run_lock(output)


def options_from_args(args: Any) -> BulkOptions:
    """Build :class:`BulkOptions` from parsed CLI arguments."""
    if args.samplesheet:
        if args.r1 or args.r2:
            raise BulkError("Pass either --samplesheet or --r1/--r2, not both.")
        samples = parse_bulk_samplesheet(Path(args.samplesheet))
        if args.single and any(s.paired for s in samples):
            raise BulkError("Do not pass --single with a samplesheet containing r2 paths.")
    else:
        if not args.r1:
            raise BulkError("Provide --r1 (and --r2 for paired-end) or --samplesheet.")
        r1 = Path(args.r1)
        if args.single:
            if args.r2:
                raise BulkError("Do not pass --r2 together with --single.")
            r2 = None
        else:
            if not args.r2:
                raise BulkError("Paired-end bulk requires --r2 (or pass --single for single-end).")
            r2 = Path(args.r2)
        name = _validate_sample_name(args.sample) if args.sample else _default_sample_name(r1)
        samples = (BulkSample(name=name, r1=r1, r2=r2),)

    return BulkOptions(
        output=Path(args.output).resolve(),
        index=Path(args.index),
        transcripts=Path(args.transcripts),
        samples=samples,
        gtf=Path(args.gtf) if args.gtf else None,
        strand=str(args.strand),
        cores=int(args.cores),
        single=bool(args.single),
        fragment_length=float(args.fragment_length),
        fragment_sd=float(args.fragment_sd),
        min_counts=float(args.min_counts),
        min_genes=int(args.min_genes),
        min_rpm=float(getattr(args, "min_rpm", DEFAULT_MIN_RPM)),
        force=bool(args.force),
        evidence=bool(args.evidence),
        viral_fasta=Path(args.viral_fasta) if args.viral_fasta else None,
        host_fasta=Path(args.host_fasta) if args.host_fasta else None,
        evidence_max_viruses=int(args.evidence_max_viruses),
    )
