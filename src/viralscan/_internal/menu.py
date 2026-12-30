"""
This file is the backbone of the framework. It checks users' input and calls
the snakemake workflow. It handles the Argument Parser, showing the help function.
"""

from __future__ import annotations

import argparse
import gzip
import json
import logging
import os
import re
import shutil
import socket
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, NoReturn, Optional

from viralscan._internal.artifact_inventory import write_start_docs
from viralscan._internal.cli.parsers import (  # noqa: F401  (private builders re-exported for tests and callers)
    _add_hostresponse_evaluation_args,
    _add_verbosity_args,
    _build_check_chemistry_parser,
    _build_check_whitelist_parser,
    _build_data_fetch_parser,
    _build_doctor_parser,
    _build_evidence_parser,
    _build_evidence_plot_parser,
    _build_hostresponse_parser,
    _build_ref_parser,
    _build_rerun_multimap_parser,
    _build_rerun_programs_parser,
    _build_run_parser,
    _build_validate_run_parser,
    build_parser,
    parse_args,
)
from viralscan._internal.contract import COUNT_SCHEMA_VERSION, LAYOUT_VERSION
from viralscan._internal.defaults import (
    AF_RESOLUTION_METHODS,
    AF_SMALL_THRESH_METHODS,
    DEFAULT_AF_RESOLUTION,
    DEFAULTS,
    EM_MULTIMAP_METHODS,
)
from viralscan._internal.outputs import (
    ANALYSIS_GENES,
    INTERMEDIATE_DIRNAME,
    INTERMEDIATE_SUBDIRS,
    POSTHOC_DIRNAME,
    V3Outputs,
    analysis_genes_path,
    is_posthoc,
    posthoc_dir,
)
from viralscan._internal.resources import KB_WORKERS, bounded_workers
from viralscan._internal.run_safety import (
    COMBINED_SUMMARY,
    LOCK_NAME,
    RUN_MANIFEST,
    RunSafetyError,
    acquire_run_lock,
    clear_run_complete,
    record_manifest_block,
    record_resume_attempt,
    record_strand_inference,
    recorded_strand_inference,
    release_run_lock,
    require_fresh_output,
    run_in_group,
    write_run_complete,
)
from viralscan._internal.runconfig import CheckedOptions, RunConfig
from viralscan._internal.utils import configure_logging, split_comma_paths
from viralscan.errors import ViralScanError

log = logging.getLogger("viralscan")


REQUIRED_TOOLS = ("kb", "snakemake")
FASTQ_SUFFIXES = (".fastq", ".fq", ".fastq.gz", ".fq.gz")


def _swap_multimap_layer(adata_path: Path, new_method: str) -> bool:
    """Swap counts_ambiguous_allocated in a multimap h5ad to a pre-stored layer for new_method.

    All non-EM layers are computed on every multimap run and stored as named layers.
    This updates the complete v3 matrix and its two compositional layers without
    touching the BUS file. Pre-v3 H5AD files are never numerically migrated.

    Returns True on success, False when the target layer is absent (e.g. h5ad was
    produced by an older ViralScan version without pre-stored layers).  Callers
    should fall back to a full multimap rerun when False is returned.
    """
    import anndata as _ad  # heavy import; keep lazy

    from viralscan._internal.utils import get_layer

    layer_name = {
        "equal": "counts_multimap_equal",
        "host-conservative": "counts_multimap_host_conservative",
        "unique-weighted": "counts_multimap_unique_weighted",
        "sibling-weighted": "counts_multimap_sibling_weighted",
    }[new_method]
    # counts_host_viral_selected is method-dependent (0 for host-conservative,
    # equal/weighted shares otherwise), so it must be swapped from the matching
    # per-method layer too; leaving it behind mislabels the evidence tiers.
    host_viral_layer_name = {
        "equal": "counts_host_viral_selected_equal",
        "host-conservative": "counts_host_viral_selected_host_conservative",
        "unique-weighted": "counts_host_viral_selected_unique_weighted",
        # Mixed host-virus molecules keep equal splits under sibling-weighted.
        "sibling-weighted": "counts_host_viral_selected_equal",
    }[new_method]
    adata = _ad.read_h5ad(str(adata_path))
    if new_method == "sibling-weighted" and not (
        adata.uns.get("multimap_diagnostics", {}).get("sibling_identity_available", False)
    ):
        return False
    unique = get_layer(adata, "counts_unique")
    selected = adata.layers.get(layer_name)
    host_viral = get_layer(adata, host_viral_layer_name)
    if (
        adata.uns.get("count_schema_version") != COUNT_SCHEMA_VERSION
        or unique is None
        or selected is None
        or host_viral is None
    ):
        return False
    adata.layers["counts_ambiguous_allocated"] = selected
    adata.X = unique + selected
    for stale in ("counts_corrected", "counts_combined"):  # aliases of an older run go stale
        adata.layers.pop(stale, None)
    adata.layers["counts_host_viral_selected"] = host_viral
    adata.uns["multimap_method"] = new_method
    # new_method is deterministic: write what a fresh run writes (EM-only fields drop out).
    diagnostics = dict(adata.uns.get("multimap_diagnostics", {}))
    diagnostics.update(
        method=new_method, model_scope="deterministic", max_iter=None, tolerance=None
    )
    for em_only in ("global_model", "cell_models"):
        diagnostics.pop(em_only, None)
    adata.uns["multimap_diagnostics"] = diagnostics
    adata.write_h5ad(str(adata_path))
    return True


def _require_fresh(output: Path, args: argparse.Namespace, *, forceable: bool = True) -> None:
    """``require_fresh_output`` for a post-hoc verb: a clean ``_die`` instead of a traceback."""
    try:
        require_fresh_output(output, force=getattr(args, "force", False), forceable=forceable)
    except RunSafetyError as exc:
        _die(str(exc))


def _run_host_loss(args: argparse.Namespace) -> None:
    """``host-loss``: D15/D16 truth loss at the host filter into ``posthoc/host_loss`` (HOST-05a)."""
    from viralscan._internal.outputs import intermediate_dir
    from viralscan._internal.scripts.host_filter import lost_truth_counts

    configure_logging(verbose=args.verbose, quiet=args.quiet)
    run_dir = Path(args.run_dir).resolve()
    lineage = intermediate_dir(run_dir, "host_filtered") / "fragment_lineage.tsv.gz"
    if not lineage.is_file():
        _die(f"{lineage} is missing: the run was not made with --host-filter starsolo.")
    if not Path(args.truth).is_file():
        _die(f"--truth file does not exist: {args.truth}")
    out = Path(args.output).resolve() if args.output else posthoc_dir(run_dir, "host_loss")
    args._posthoc_output = out
    _require_fresh(out, args)  # before the heavy read: a refusal must not cost minutes
    counts = lost_truth_counts(args.truth, str(lineage), args.viral_label, args.mixed_manifest)
    out.mkdir(parents=True, exist_ok=True)
    payload = {
        "schema_version": 1,
        "lineage": str(lineage),
        "truth": str(Path(args.truth).resolve()),
        "viral_label": args.viral_label,
        "mixed_manifest": str(Path(args.mixed_manifest).resolve()) if args.mixed_manifest else None,
        "lower_bound": True,  # the lineage sees host-filter input only; outside-truth loss is invisible
        "not_estimable": counts["not_in_lineage"] > 0,
        **counts,
    }
    (out / "host_loss.json").write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    log.info(
        "host-loss: D15 %s/%s removed, D16 %s/%s lost (lower bound) -> %s",
        counts["d15_removed_fragments"], counts["d15_truth_fragments"],
        counts["d16_lost_molecules"], counts["d16_truth_molecules"], out / "host_loss.json",
    )  # fmt: skip


def _run_rerun_programs(args: argparse.Namespace) -> None:
    """Run layer 2 in place on a completed run directory."""
    from viralscan._internal.kb_outputs import KbCountOutputs
    from viralscan._internal.runconfig import RunConfig
    from viralscan._internal.scripts import gene_programs as gp_script

    configure_logging(verbose=args.verbose, quiet=args.quiet)

    run_dir = Path(args.run_dir).resolve()
    if not run_dir.is_dir():
        _die(f"Run directory does not exist: {run_dir}")
    config_path = run_dir / "config.yaml"
    if not config_path.is_file():
        _die(
            f"No config.yaml in {run_dir}. Point --run-dir at a viralscan run "
            "directory, not its parent."
        )
    if not (run_dir / "log" / "detection.done").exists():
        _die(
            f"No log/detection.done in {run_dir}, so layer 1 has not finished and "
            "its viral_summary.tsv does not exist yet. Run viralscan first, or "
            "enable --gene-programs on the original run."
        )
    if args.programme_min_breadth is not None and args.programme_min_breadth < 1:
        _die("--program-min-breadth must be >= 1.", 2)
    if args.programme_latent_min_breadth is not None and args.programme_latent_min_breadth < 1:
        _die("--program-latent-min-breadth must be >= 1.", 2)
    if args.programme_min_umi is not None and args.programme_min_umi < 0:
        _die("--program-min-molecules must be >= 0.", 2)
    pmm = args.programme_productive_min_molecules
    if pmm is not None and pmm < 1:
        _die("--program-productive-min-molecules must be >= 1.", 2)
    alpha = args.programme_mixed_veto_alpha
    if alpha is not None and not 0 < alpha < 1:
        _die("--program-mixed-veto-alpha must be in (0, 1).", 2)

    config = RunConfig.load_here(config_path)
    # Layer 2 reads the H5AD and layer 1's summary. It never re-derives counts
    # from the BUS, so the pre-v3 primary-call guard — which exists to stop
    # multimap re-derivation producing a matrix the v3 count contract cannot
    # describe — does not apply here. Override it explicitly, with a log line,
    # rather than letting a legacy run directory block a read-only analysis or
    # silently bypassing the guard for the paths where it does matter.
    overrides: dict[str, Any] = {}
    if config.multimap_primary_call not in (None, "selected-method"):
        log.info(
            "Run directory declares multimap_primary_call=%r. Overriding to "
            "'selected-method' for gene-programme inference only: layer 2 reads "
            "the existing count matrix and does not re-derive counts from the BUS.",
            config.multimap_primary_call,
        )
        overrides["multimap_primary_call"] = "selected-method"
    # An explicit flag overrides the run's own config.yaml; absent, the run's value stands.
    for key in (
        "programme_min_breadth",
        "programme_latent_min_breadth",
        "programme_min_umi",
        "programme_productive_min_molecules",
        "programme_mixed_veto",
        "programme_mixed_veto_alpha",
    ):
        if getattr(args, key) is not None:
            overrides[key] = getattr(args, key)
    config = config.with_overrides(**overrides)
    outputs = KbCountOutputs.from_config_output(config.output)
    adata_path = Path(str(outputs.adata_multimap))
    if not adata_path.is_file():
        _die(
            f"Multimap H5AD not found at {adata_path}. Layer 2 reads the "
            "counts_unique_viral layer, which only exists when multimapping ran."
        )

    gp_script_out = Path(args.output).resolve() if args.output else posthoc_dir(run_dir, "programs")
    args._posthoc_output = gp_script_out
    _require_fresh(gp_script_out, args)
    gp_script.main(
        config,
        str(run_dir),
        str(adata_path),
        str(V3Outputs(run_dir).viral_summary),
        "",  # the run's own log/gene_programs.done and run_complete.json stay untouched
        results_root=str(gp_script_out),
    )
    log.info("rerun-programs complete; results under %s", gp_script_out)


def _write_run_config(run_config: RunConfig, *, keep_mtime: bool = False) -> Path:
    """The one writer of a sample's ``config.yaml`` (PLAN ``MECH-C``).

    ``main`` and ``rerun-multimap`` both end here: the validated :class:`RunConfig` is written to
    ``<output>config.yaml`` and Snakemake reads that file (``--configfile``), so there is no
    ``k=v`` wire to coerce back from strings. The file is rewritten only when its content
    changes, and ``keep_mtime`` restores its old mtime: ``config.yaml`` is an input of
    ``kb_count``, ``host_filter`` and ``analysis``, so a fresh mtime would re-run kallisto and
    STAR on the FASTQs for what should be a layer swap (SW-22).
    """
    import yaml as _yaml

    path = Path(run_config.output) / "config.yaml"
    path.parent.mkdir(parents=True, exist_ok=True)
    (path.parent / "log").mkdir(exist_ok=True)
    if path.is_file() and path.read_text(encoding="utf-8") == _yaml.dump(run_config.to_dict()):
        return path
    stat = path.stat() if path.is_file() else None
    run_config.to_yaml(path)
    if keep_mtime and stat is not None:
        os.utime(path, (stat.st_atime, stat.st_mtime))
    return path


def _snakemake_run_command(snakefile_path: str, cores: int, config_file: str | Path) -> list[str]:
    """The one ``snakemake`` invocation used by ``main`` and ``rerun-multimap`` (SW-14).

    The ``all`` target precedes ``--quiet``: snakemake 9 declares
    ``--quiet [{all,host,progress,reason,rules} ...]``, which consumes a
    following ``all``. No ``--use-conda``: the rules need no conda environments,
    and the flag made a run fail on hosts without ``conda`` on PATH.
    """
    return [
        "snakemake",
        "--snakefile",
        snakefile_path,
        "all",
        # A job killed mid-write (OOM, walltime) leaves an incomplete marker; without this
        # flag the next --resume stops with IncompleteFilesException.
        "--rerun-incomplete",
        "--cores",
        str(cores),
        "--quiet",
        "--configfile",
        str(config_file),
    ]


def _snakemake_unlock_command(snakefile_path: str, config_file: str | Path) -> list[str]:
    """``snakemake --unlock`` for the same Snakefile and config as the run just finished."""
    return [
        "snakemake",
        "--snakefile",
        snakefile_path,
        "--unlock",
        "--configfile",
        str(config_file),
    ]


def _snakemake_env() -> dict[str, str]:
    """Ensure ``getpass.getuser()`` succeeds for container UIDs absent from ``/etc/passwd``."""
    env = dict(os.environ)
    if not any(env.get(k) for k in ("LOGNAME", "USER", "LNAME", "USERNAME")):
        import getpass

        try:
            getpass.getuser()
        except (KeyError, OSError):
            fallback = f"uid{os.getuid()}" if hasattr(os, "getuid") else "viralscan"
            env["USER"] = fallback
            env["LOGNAME"] = fallback
    return env


def _run_snakemake(command: list[str], *, what: str, hint: str) -> None:
    """Run a snakemake command; a non-zero exit is a clean error, not a traceback (C-08).

    snakemake runs in its own process group; SIGINT/SIGTERM is forwarded to it.
    """
    returncode = run_in_group(command, check=False, env=_snakemake_env()).returncode
    if returncode:
        _die(f"{what} failed (exit {returncode}); {hint}")


def _run_rerun_multimap(args: argparse.Namespace) -> None:
    """Re-run multimap → detection → umap with a different method, skipping kb_count."""
    from viralscan._internal.kb_outputs import KbCountOutputs
    from viralscan._internal.runconfig import RunConfig

    configure_logging(verbose=args.verbose, quiet=args.quiet)
    _check_required_tools()

    source_dir = Path(args.run_dir).resolve()
    new_method = args.multimap_method
    output_dir = Path(
        args.output or posthoc_dir(source_dir, f"multimap_{new_method.replace('-', '_')}")
    ).resolve()
    args._posthoc_output = output_dir
    if not source_dir.is_dir():
        _die(f"Source run directory does not exist: {source_dir}")
    # Refuse copying a source run currently held by an active ViralScan process (CLI-3).
    source_lock = source_dir / LOCK_NAME
    if source_lock.is_file():
        from viralscan._internal.run_safety import _pid_alive

        holder = source_lock.read_text(encoding="utf-8", errors="replace").split()
        pid = int(holder[0]) if holder and holder[0].isdigit() else None
        same_host = len(holder) > 1 and holder[1] == socket.gethostname()
        if pid is None or not same_host or (pid != os.getpid() and _pid_alive(pid)):
            _die(
                f"Source run {source_dir} holds {source_lock} "
                f"({' on '.join(holder[:2]) or 'unreadable'}). "
                "Wait for the active run to finish or remove a stale lock before rerunning."
            )
    _require_fresh(output_dir, args, forceable=False)
    if output_dir == source_dir or (
        source_dir in output_dir.parents and not is_posthoc(output_dir, source_dir)
    ):
        _die(
            "Rerun output must be separate from the source run directory "
            "(only <run-dir>/posthoc/... may be inside it)."
        )

    all_configs = sorted(path.relative_to(source_dir) for path in source_dir.glob("*/config.yaml"))
    source_config_rels = [
        rel for rel in all_configs if (source_dir / rel.parent / "log" / "multimap.done").exists()
    ]
    unfinished = [rel.parent.name for rel in all_configs if rel not in source_config_rels]
    if source_config_rels and unfinished:
        # The copy would carry these samples unchanged, with a config that points at the
        # source, and the new run_complete.json would list them as finished.
        _die(
            f"Source run {source_dir} has samples without a completed multimap step: "
            f"{', '.join(unfinished)}. Finish them with --resume first."
        )
    if not source_config_rels:
        _die(
            f"No samples with a completed multimap step found under {source_dir}. "
            "Run viralscan first so the multimap checkpoint exists."
        )

    # Validate every merged config before anything is copied: a bad override must not
    # leave a half-built result tree that refuses a retry.
    for rel in source_config_rels:
        try:
            checked = RunConfig.load(source_dir / rel).with_overrides(**_rerun_overrides(args))
        except ValueError as exc:
            _die(f"Invalid rerun-multimap options for {rel.parent.name}: {exc}", 2)
        # Detection reruns with the same fail-closed cell caller (REVIEW cli-5).
        _check_cell_caller_tools(
            _resolve_cell_calling(
                str(checked.cell_calling or DEFAULTS["cell_calling"]).lower(),
                checked.called_cells_file,
            ),
            checked.cell_caller_rscript or DEFAULTS["cell_caller_rscript"],
        )

    if output_dir.exists():
        output_dir.rmdir()
    # posthoc/ and .viralscan.lock are never copied (run level or <sample>/posthoc/): a rerun
    # must not carry other post-hoc results, which describe the source's counts, nor nest itself
    # or inherit the source's lock file.
    def _ignore_copy(d: str, names: list[str]) -> list[str]:
        ignored: list[str] = []
        path = Path(d)
        if (path == source_dir or path.parent == source_dir) and POSTHOC_DIRNAME in names:
            ignored.append(POSTHOC_DIRNAME)
        if LOCK_NAME in names:
            ignored.append(LOCK_NAME)
        return ignored

    shutil.copytree(source_dir, output_dir, ignore=_ignore_copy)
    try:
        acquire_run_lock(output_dir)
    except RunSafetyError as exc:
        _die(str(exc))
    # The copy is a new, unfinished run; the source's marker must not vouch for it.
    clear_run_complete(output_dir)
    # The copied READMEs say "finished" and the inventory/summary describe the source's counts;
    # a failure from here on must leave an honest NOT FINISHED tree.
    write_start_docs(output_dir, [rel.parent.name for rel in source_config_rels])
    (output_dir / COMBINED_SUMMARY).unlink(missing_ok=True)
    for rel in source_config_rels:
        V3Outputs(output_dir / rel.parent).artifact_inventory.unlink(missing_ok=True)

    snakefile_path = str(Path(__file__).resolve().parents[1] / "Snakefile")

    # Find all sample subdirs with a completed multimap checkpoint.
    sample_configs = [output_dir / rel for rel in source_config_rels]

    log.info(
        "Switching %d sample(s) to --multimap-method %s",
        len(sample_configs),
        new_method,
    )

    for config_yaml_path in sample_configs:
        sample_dir = config_yaml_path.parent
        rel = config_yaml_path.parent.relative_to(output_dir)
        log.info("[%s] Re-running multimap …", rel)

        cfg = RunConfig.load(config_yaml_path)

        # Update multimap parameters in the working copy. The trailing separator
        # matters: the Snakefile builds paths as f"{config['output']}log/...".
        run_config = cfg.with_overrides(
            output=str(output_dir / rel) + os.sep, **_rerun_overrides(args)
        )

        use_em = new_method in EM_MULTIMAP_METHODS
        swapped = False
        if not use_em and (sample_dir / "results" / "molecule_assignments.tsv.gz").exists():
            # Its per-molecule weights belong to the old method and a layer swap never re-reads
            # the BUS file, so only a full multimap pass can rewrite them (SW-03).
            log.info("[%s] molecule_assignments.tsv.gz present: full multimap rerun", rel)
            use_em = True

        # EMAF-PARSIMONY-01: the stored layers were built from the source's molecules, so a
        # changed resolution needs the BUS file again.
        if run_config.multimap_af_resolution != cfg.multimap_af_resolution:
            log.info("[%s] molecule resolution changes: full multimap rerun", rel)
            use_em = True

        _migrate_intermediate_dirs(sample_dir)

        if not use_em:
            # Fast path: layers pre-stored; just overwrite counts_ambiguous_allocated in h5ad.
            # Resolve the h5ad inside the *copy*. The copied config.yaml still
            # names the source run as `output` until it is rewritten below, so
            # reading the path from it swapped the SOURCE run's h5ad (SW-19).
            adata_path = KbCountOutputs(sample_dir).adata_multimap
            if not adata_path.exists():
                log.warning(
                    "[%s] No multimap h5ad at %s — falling back to full multimap rerun",
                    rel,
                    adata_path,
                )
                use_em = True  # trigger the full-rerun path below
            else:
                swapped = _swap_multimap_layer(adata_path, new_method)
                if swapped:
                    log.info("[%s] Layer swapped (instant — no bus-file reprocessing)", rel)
                else:
                    log.warning(
                        "[%s] Pre-stored layer not found in h5ad (older run?) — full multimap rerun",
                        rel,
                    )
                    use_em = True

        # Persist updated config (after any use_em adjustment), keeping its
        # mtime (SW-22): config.yaml is an input of kb_count, host_filter and
        # analysis, so a fresh mtime made snakemake re-run kallisto and STAR on
        # the FASTQs. The sentinels below choose what reruns.
        _write_run_config(run_config, keep_mtime=True)
        _migrate_gene_list(sample_dir)
        _drop_legacy_outputs(sample_dir)
        _backfill_identity_table(run_config)

        # Drop sentinels so snakemake re-runs every method-dependent downstream rule (CLI-3).
        sentinels = [
            "log/detection.done",
            "log/umap.done",
            "log/hostresponse.done",
            "log/gene_programs.done",
            "log/auto_evidence.done",
            "log/scautoqc.done",
        ]
        if not swapped:
            # EM or fallback: re-run multimap itself too.
            sentinels.insert(0, "log/multimap.done")
        for sentinel in sentinels:
            p = sample_dir / sentinel
            if p.exists():
                p.unlink()

        hint = (
            f"see {Path.cwd() / '.snakemake' / 'log'}. The partially written result "
            f"directory {output_dir} was left in place; remove it before retrying."
        )
        _run_snakemake(
            _snakemake_run_command(snakefile_path, args.cores, config_yaml_path),
            what="snakemake",
            hint=hint,
        )
        _run_snakemake(
            _snakemake_unlock_command(snakefile_path, config_yaml_path),
            what="snakemake --unlock",
            hint=hint,
        )

    if not _rewrite_run_manifest(
        output_dir,
        source_dir=source_dir,
        new_method=new_method,
        af_small_thresh=getattr(args, "multimap_af_small_thresh", None),
        af_resolution=_rerun_overrides(args).get("multimap_af_resolution"),
        em_max_iter=args.multimap_em_max_iter,
        em_tol=args.multimap_em_tol,
    ):
        log.warning(
            "no %s at %s to re-stamp; provenance still names the source run's allocation method",
            RUN_MANIFEST,
            output_dir,
        )
    else:
        write_run_complete(output_dir)
    release_run_lock(output_dir)
    log.info("rerun-multimap complete in new result directory %s.", output_dir)


def _rerun_overrides(args: argparse.Namespace) -> dict[str, Any]:
    """The rerun's method, cores and EM options, as ``RunConfig.with_overrides`` keywords."""
    overrides: dict[str, Any] = {"multimap_method": args.multimap_method, "cores": args.cores}
    if args.multimap_em_max_iter is not None:
        overrides["multimap_em_max_iter"] = args.multimap_em_max_iter
    if args.multimap_em_tol is not None:
        overrides["multimap_em_tol"] = args.multimap_em_tol
    if getattr(args, "multimap_af_small_thresh", None) is not None:
        overrides["multimap_af_small_thresh"] = args.multimap_af_small_thresh or None
    if getattr(args, "multimap_af_resolution", None) is not None:
        overrides["multimap_af_resolution"] = args.multimap_af_resolution
    elif args.multimap_method not in AF_RESOLUTION_METHODS:
        # A parsimony source run rerun with another method falls back to cb-umi (EMAF-PARSIMONY-01).
        overrides["multimap_af_resolution"] = DEFAULT_AF_RESOLUTION
    return overrides


def _drop_legacy_outputs(sample_dir: Path) -> None:
    """On a v1/v2 copy, delete the old-method gene lists and plots the rerun regenerates.

    Run after ``_migrate_gene_list`` has copied ``log/analysis.txt``: the v3 rules write
    ``results/``, so these would sit in the new tree describing the source's method and
    be listed in its inventory.
    """
    if not (sample_dir / "log" / "analysis.txt").is_file():
        return
    (sample_dir / "log" / "analysis.txt").unlink()
    (sample_dir / "log" / "found_genes.txt").unlink(missing_ok=True)
    for stale in (sample_dir / "plots").glob("SuperExpressor_*"):
        stale.unlink()


def _migrate_gene_list(sample_dir: Path) -> None:
    """Copy a v1/v2 ``log/analysis.txt`` to ``results/analysis_genes.txt`` (mtime kept).

    The rules now take the gene list from the new path; without the copy snakemake would
    rerun ``analysis`` and everything after it on a resumed or re-run older run.
    """
    legacy, new = sample_dir / "log" / "analysis.txt", sample_dir / ANALYSIS_GENES
    if legacy.is_file() and not new.exists():
        new.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(legacy, new)


def _migrate_intermediate_dirs(sample_dir: Path) -> None:
    """Move legacy v1-v3 intermediate directories under ``<sample>/intermediate/``.

    Only runs on a resumed sample or inside the copied destination of ``rerun multimap``
    so v4 Snakemake rules see the harmonized ``intermediate/`` paths without touching
    the original source run directory.
    """
    for name in INTERMEDIATE_SUBDIRS:
        legacy = sample_dir / name
        new = sample_dir / INTERMEDIATE_DIRNAME / name
        if legacy.is_dir() and not new.exists():
            new.parent.mkdir(parents=True, exist_ok=True)
            shutil.move(str(legacy), str(new))


def _backfill_identity_table(run_config: RunConfig) -> None:
    """Give a pre-35940ec Run its ``virus_identity.tsv`` so ``analysis`` does not rerun."""
    from viralscan._internal.virus_identity import backfill_identity_table

    try:
        backfill_identity_table(run_config)
    except ValueError as exc:
        _die(f"Cannot build the Virus Identity table for {run_config.output}: {exc}")


def _rewrite_run_manifest(
    run_root: Path,
    *,
    source_dir: Path,
    new_method: str,
    af_small_thresh: int | None = None,
    af_resolution: str | None = None,
    em_max_iter: int | None = None,
    em_tol: float | None = None,
) -> bool:
    """Re-stamp the run manifest for the method the rerun just applied.

    The manifest sits at the **root** of the result tree, one level above the
    per-sample directories: ``prepare_output_directory`` writes it into
    ``--output``, and ``_write_run_config`` then creates a subdirectory per sample
    beneath it. A completed run of ``viralscan -o out`` yields
    ``out/run_manifest.json`` alongside ``out/<sample>/config.yaml``.

    This was briefly changed to rewrite per sample, on a review finding that
    claimed the manifest lived beside ``config.yaml``. It does not. The finding
    was wrong and the change was a regression: it moved the rewrite to a path
    that never exists, so the manifest stopped being updated at all. Confirmed by
    running the pipeline end to end (SW-10) and listing the result tree.
    """
    import json as _json

    manifest_path = run_root / RUN_MANIFEST
    if not manifest_path.is_file():
        return False
    manifest = _json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest["derived_from"] = str(source_dir)
    manifest["parent_run_fingerprint"] = manifest.get("run_fingerprint")
    manifest["allocation_method"] = new_method
    # Keep the recorded option in step with the allocation the copy now holds.
    if isinstance(manifest.get("options"), dict) and "multimap_method" in manifest["options"]:
        manifest["options"]["multimap_method"] = new_method
    # A rerun --multimap-af-small-thresh N replaces the source's value; 0 means off, so drop the key.
    if af_small_thresh is not None and isinstance(manifest.get("options"), dict):
        if af_small_thresh:
            manifest["options"]["multimap_af_small_thresh"] = af_small_thresh
        else:
            manifest["options"].pop("multimap_af_small_thresh", None)
    # REVIEW cli-4: a rerun --multimap-em-max-iter / --multimap-em-tol replaces the source's value.
    if isinstance(manifest.get("options"), dict):
        if em_max_iter is not None:
            manifest["options"]["multimap_em_max_iter"] = em_max_iter
        if em_tol is not None:
            manifest["options"]["multimap_em_tol"] = em_tol
    if af_resolution is not None and isinstance(manifest.get("options"), dict):
        # EMAF-PARSIMONY-01: the default resolution is recorded as no key, like an unset flag.
        if af_resolution == DEFAULT_AF_RESOLUTION:
            manifest["options"].pop("multimap_af_resolution", None)
        else:
            manifest["options"]["multimap_af_resolution"] = af_resolution
    manifest["layout_version"] = LAYOUT_VERSION  # the copy is rewritten by this version
    manifest["completion_marker"] = True
    # CLI-3: compute the canonical fingerprint via run_safety._fingerprint so the
    # derived run remains compatible with --resume and check run integrity checks.
    from viralscan._internal.run_safety import _fingerprint

    manifest["run_fingerprint"] = _fingerprint(manifest)
    staging = run_root / f".{RUN_MANIFEST}.tmp"
    staging.write_text(_json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    staging.replace(manifest_path)
    return True


def _hostresponse_evaluation_kwargs(args: argparse.Namespace, cfg: RunConfig) -> dict[str, Any]:
    mapping = {
        "cv": "cv_mode",
        "groups": "groups_column",
        "cv_folds": "cv_folds",
        "cell_type_column": "cell_type_column",
        "cell_types": "cell_types",
        "panel_in_fold": "panel_in_fold",
        "permutations": "permutations",
        "permutation_unit": "permutation_unit",
        "permutation_block": "permutation_block",
        "min_negative_cells": "min_negative_cells",
        "min_groups": "min_groups",
    }
    result = {}
    for name, keyword in mapping.items():
        value = getattr(args, name, None)
        result[keyword] = getattr(cfg, f"hostresponse_{name}") if value is None else value
    return result


def _hostresponse_viral_file(output_dir: Path, analysis_txt: Path) -> Path:
    """The Virus Identity table when the run has one (as the Snakemake rule does), else analysis.txt."""
    from viralscan._internal.virus_grouping import identity_path

    table = identity_path(output_dir)
    return table if table.is_file() else analysis_txt


def _run_hostresponse_subcommand(args: argparse.Namespace) -> None:
    """Run host-response analysis on an existing viralscan output directory."""
    from viralscan._internal.hostresponse_contract import validate_evaluation
    from viralscan._internal.kb_outputs import KbCountOutputs
    from viralscan._internal.runconfig import RunConfig
    from viralscan._internal.scripts.cellcalling import CALLED_CELLS_TSV
    from viralscan._internal.scripts.hostresponse import resolve_seeds, run_hostresponse

    configure_logging(verbose=args.verbose, quiet=args.quiet)

    output_dir = Path(args.run_dir).resolve()
    config_yaml = output_dir / "config.yaml"
    if not config_yaml.exists():
        _die(f"config.yaml not found in {output_dir}. Is this a viralscan output directory?")

    analysis_txt = analysis_genes_path(output_dir)
    if not analysis_txt.exists():
        _die(
            f"results/analysis_genes.txt not found in {output_dir}. "
            "The viralscan run must be complete (at least through the analysis step)."
        )

    cfg = RunConfig.load_here(config_yaml)
    kb = KbCountOutputs.from_config_output(cfg.output)
    virus_h5ad = str(kb.current_adata(multimapping=cfg.multimapping))
    if not Path(virus_h5ad).exists():
        _die(f"Virus h5ad not found at {virus_h5ad}. Ensure the multimap step has completed.")

    n_seeds = args.n_seeds if args.n_seeds is not None else cfg.hostresponse_n_seeds
    try:
        seeds = resolve_seeds(n_seeds)
    except ValueError as exc:
        _die(str(exc))
    n_stab_iter = args.n_stab_iter if args.n_stab_iter is not None else cfg.hostresponse_n_stab_iter
    stab_min_prob = (
        args.stab_min_prob if args.stab_min_prob is not None else cfg.hostresponse_stab_min_prob
    )
    top_n_genes = args.top_n_genes if args.top_n_genes is not None else cfg.hostresponse_top_n_genes
    # B-16: the per-cell positive label has its own threshold; the sample gate
    # (cfg.detection_threshold) is never used for it.
    if args.hostresponse_min_umi is not None:
        min_umi = args.hostresponse_min_umi
    else:
        min_umi = cfg.hostresponse_min_umi
    enrichment_db = (
        args.enrichment_db or cfg.hostresponse_enrichment_db or "GO_Biological_Process_2023"
    )
    evaluation = _hostresponse_evaluation_kwargs(args, cfg)
    try:
        validate_evaluation(
            cv_mode=evaluation["cv_mode"],
            groups_column=evaluation["groups_column"],
            permutations=evaluation["permutations"],
            permutation_unit=evaluation["permutation_unit"],
            permutation_block=evaluation["permutation_block"],
            cell_type_column=evaluation["cell_type_column"],
            cell_types=evaluation["cell_types"],
            panel_in_fold=evaluation["panel_in_fold"],
        )
    except ValueError as exc:
        _die(str(exc), 2)

    out_dir = str(
        Path(args.output).resolve() if args.output else posthoc_dir(output_dir, "hostresponse")
    )
    args._posthoc_output = out_dir
    _require_fresh(Path(out_dir), args)
    # run_hostresponse clears the old per-virus CSVs before it models. Keep a copy so a
    # failed --force re-run restores them instead of leaving a half-empty tree.
    backup = Path(out_dir).with_name(f".{Path(out_dir).name}.prev")
    shutil.rmtree(backup, ignore_errors=True)
    if Path(out_dir).is_dir() and any(Path(out_dir).iterdir()):
        shutil.copytree(out_dir, backup, symlinks=True)
    try:
        provenance = run_hostresponse(
            virus_h5ad=virus_h5ad,
            host_h5ad=args.host_h5ad,
            viral_accessions_file=str(_hostresponse_viral_file(output_dir, analysis_txt)),
            out_dir=out_dir,
            called_cells_file=str(output_dir / CALLED_CELLS_TSV),
            use_hvg=args.use_hvg,
            seeds=seeds,
            n_stab_iter=n_stab_iter,
            stab_min_prob=stab_min_prob,
            top_n_genes=top_n_genes,
            detection_threshold=min_umi,
            do_enrichment=args.enrichment,
            enrichment_db=enrichment_db,
            label=args.label,
            depth_match=args.depth_match,
            control_mito=args.mito_control,
            annotate_symbols=args.gene_symbols,
            differential=args.differential,
            **evaluation,
        )
    except BaseException:
        if backup.is_dir():
            shutil.rmtree(out_dir, ignore_errors=True)
            backup.rename(out_dir)
        raise
    if provenance and provenance.get("status") == "too_few_shared_barcodes":
        if backup.is_dir():  # the run cleared the old results before it gave up
            shutil.rmtree(out_dir, ignore_errors=True)
            backup.rename(out_dir)
        _die(f"hostresponse did not run: too few shared barcodes (see {out_dir}).")
    shutil.rmtree(backup, ignore_errors=True)
    log.info("hostresponse complete. Results in %s", out_dir)


def _run_check_whitelist_subcommand(args: argparse.Namespace) -> None:
    """Run the barcode/whitelist match-rate preflight and exit non-zero on mismatch."""
    from viralscan._internal.chemistry import check_whitelist

    configure_logging(verbose=args.verbose, quiet=args.quiet)
    if not os.path.exists(args.sample1):
        _die(f"R1 FASTQ not found: {args.sample1}")
    if not os.path.exists(args.whitelist):
        _die(f"Whitelist not found: {args.whitelist}")
    try:
        result = check_whitelist(
            args.sample1,
            args.whitelist,
            args.technology,
            min_match_rate=args.min_match_rate,
            n_sample=args.n_sample,
        )
    except ValueError as exc:
        _die(str(exc))
    if result.ok:
        log.info("%s", result.message)
    else:
        log.error("%s", result.message)
        sys.exit(1)


def _require_files(*named: tuple[str, str | None]) -> None:
    """Refuse a path that does not exist before any minute-long work starts."""
    for flag, path in named:
        if path and not os.path.isfile(path):
            _die(f"{flag} file not found: {path}")


def _run_fetch_sra_subcommand(args: argparse.Namespace) -> None:
    """Fetch an accession's reads; every refusal or failure is one ERROR line, exit 1."""
    from viralscan._internal import sra

    configure_logging(verbose=args.verbose, quiet=args.quiet)
    _require_files(("--index", args.index), ("--transcripts", args.t2g))
    manifest = sra.fetch_sra(
        args.accession,
        Path(args.output),
        index=args.index,
        t2g=args.t2g,
        cores=args.cores,
        max_sra_gb=args.max_sra_gb,
        tmp_dir=Path(args.tmp_dir) if args.tmp_dir else None,
        force=args.force,
        tchem_mode=args.tchem,
        tchem_bin=args.tchem_bin,
        tchem_whitelists=args.tchem_whitelists,
    )
    log.info(
        "Fetched %d FASTQ files; manifest %s",
        len(manifest["files"]),
        Path(args.output) / sra.MANIFEST,
    )
    print(manifest["run_command"])


def _run_check_chemistry_subcommand(args: argparse.Namespace) -> None:
    """Print the library diagnosis; exit 1 when it is unresolved or conflicting."""
    from viralscan._internal import chemistry, chemistry_check

    configure_logging(verbose=args.verbose, quiet=args.quiet)
    if not os.path.exists(args.sample1):
        _die(f"R1 FASTQ not found: {args.sample1}")
    _require_files(
        ("R2 FASTQ", args.sample2), ("--index", args.index), ("--transcripts", args.transcripts)
    )
    report = chemistry_check.diagnose(
        args.sample1,
        args.sample2,
        whitelist=args.whitelist,
        index=args.index,
        t2g=args.transcripts,
        technology=args.technology,
        cores=args.cores,
    )
    ok = report["library_kind"]["call"] != "unclear" and "conflict" not in report["end"]["basis"]
    if args.technology and report["chemistry"]["chemistry"]:
        try:
            chemistry.resolve(args.technology, [chemistry.Detection(**report["chemistry"])])
        except chemistry.ChemistryError as exc:
            report["advice"].insert(0, f"-x {args.technology} is contradicted: {exc}")
            ok = False
    if report["library_kind"]["call"] == "single-cell" and not report["chemistry"]["chemistry"]:
        ok = False
    from viralscan._internal import tchem

    try:
        op = tchem.second_opinion(
            args.technology or report["chemistry"]["chemistry"],
            args.sample1,
            args.sample2,
            mode=args.tchem,
            binary=args.tchem_bin,
            whitelists=args.tchem_whitelists,
        )
    except tchem.TchemError as exc:
        _die(str(exc))
    report["tchem"] = op.as_block()
    if op.status in ("disagree", "no_call"):
        report["advice"].append(op.reason)
        # tchem could not back the call; the exit code follows the same rule as the run
        ok = False
    elif op.status == "info":
        report["advice"].append(op.reason)
    print(f"library:   {report['library_kind']['call']} ({report['library_kind']['reason']})")
    print(f"chemistry: {report['chemistry']['chemistry']} ({report['chemistry']['reason']})")
    print(f"end:       {report['end']['call']} ({report['end']['basis']})")
    print(f"tchem:     {op.status} ({op.reason})")
    for line in report["advice"]:
        print(f"advice:    {line}")
    if args.json:
        _write_json_report(args.json, json.dumps(report, indent=2))
    sys.exit(0 if ok else 1)


def create_help() -> argparse.Namespace:
    """Parse the command line. Returns the namespace of all user-given arguments."""
    return parse_args()


def _die(message: str, code: int = 1) -> NoReturn:
    log.error(message)
    sys.exit(code)


def _write_json_report(path: str, text: str) -> None:
    """Write a ``--json`` report; an unwritable path is a usage error, not a traceback."""
    try:
        Path(path).write_text(text, encoding="utf-8")
    except OSError as exc:
        _die(f"Cannot write --json {path}: {exc}", 2)


def _has_valid_fastq_suffix(path: str) -> bool:
    return any(path.endswith(suf) for suf in FASTQ_SUFFIXES)


def errorhandler(args: argparse.Namespace) -> None:
    """
    Validate user input and abort with a clear message if anything is wrong.
    """
    if getattr(args, "reference_host_species", None) and not args.reference:
        _die("--reference-host-species only applies together with --reference.", 2)
    if args.ncbi_accession:
        if args.reference or args.gtf or args.fasta:
            _die("--ncbi-accession is mutually exclusive with --reference / --gtf / --fasta.", 2)
        given = [
            flag
            for flag, value in (("-i", args.index), ("-t", args.transcripts))
            if value is not None
        ]
        if given:
            _die(
                f"--ncbi-accession builds its own reference, so {'/'.join(given)} "
                "cannot be combined with it.",
                2,
            )
    elif args.reference:
        if args.gtf is None:
            _die("--reference requires --gtf.", 2)
        if args.fasta is None:
            _die("--reference requires --fasta.", 2)
        for fasta in split_comma_paths(args.fasta):
            if not os.path.exists(fasta):
                _die(f"FASTA path does not exist: {fasta}.")
        for gtf in split_comma_paths(args.gtf):
            if not os.path.exists(gtf):
                _die(f"GTF path does not exist: {gtf}.")
        if args.transcripts is not None or args.index is not None:
            if getattr(args, "yes", False):
                log.warning(
                    "-i/-t are ignored: the reference is built into the output directory (--yes)."
                )
            else:
                try:
                    answer = (
                        input(
                            "\033[33mYou have provided a path to the index or transcripts file "
                            "but want to create a reference. The reference will be written to "
                            "the output directory. Continue? (yes/y/no/n): \033[0m"
                        )
                        .strip()
                        .lower()
                    )
                except EOFError:
                    _die(
                        "--reference builds a new reference, so -i/-t are ignored, and there "
                        "is no terminal to confirm. Pass --yes to continue, or drop -i/-t."
                    )
                if answer in ("no", "n"):
                    _die("Not continuing: -i/-t given with --reference.")
                if answer not in ("yes", "y"):
                    _die(f"This is not a valid answer: {answer}.")
    else:
        if args.index is None or not os.path.exists(args.index):
            _die(f"Path to index does not exist: {args.index}.")
        if args.transcripts is None or not os.path.exists(args.transcripts):
            _die(f"Path to transcripts does not exist: {args.transcripts}.")

    samples1 = split_comma_paths(args.sample1)
    samples2 = split_comma_paths(args.sample2)
    if len(samples1) != len(samples2):
        _die("--r1 and --r2 must have the same number of comma-separated entries.", 2)
    for s1, s2 in zip(samples1, samples2):
        if not os.path.exists(s1) or not os.path.exists(s2):
            _die(f"Sample path does not exist: {s1} or {s2}.")
        if not _has_valid_fastq_suffix(s1):
            _die(f"The forward sample is not in FASTQ format: {s1}.")
        if not _has_valid_fastq_suffix(s2):
            _die(f"The backward sample is not in FASTQ format: {s2}.")

    # Numeric ranges and host-response settings are checked once, by RunConfig, in
    # ``_precheck_run_config`` (VALIDATE-ONCE-01); ``validate_run_request`` runs it after this function.
    # CPUs this process may use (a Slurm allocation), not the whole node.
    max_cores = (
        len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count() or 1
    )
    if getattr(args, "cores", None) is not None and args.cores > max_cores:
        log.warning(
            "--cores %d exceeds the %d CPUs available; using %d.", args.cores, max_cores, max_cores
        )
        args.cores = max_cores

    # C-09: fail before kb count, not after it.
    for flag, attr in (
        ("-w/--whitelist", "whitelist"),
        ("--host-h5ad", "host_h5ad"),
        ("--cell-type-labels", "cell_types"),
        ("--called-cells-file", "called_cells_file"),
        ("--positive-control-receipt", "positive_control_receipt"),
    ):
        value = getattr(args, attr, None)
        if value and not os.path.exists(value):
            _die(f"{flag} path does not exist: {value}.")
    cell_calling = getattr(args, "cell_calling", None)
    called_cells_file = getattr(args, "called_cells_file", None)
    if cell_calling == "external" and not called_cells_file:
        _die("--cell-calling external requires --called-cells-file.", 2)
    if called_cells_file and cell_calling not in (None, "auto", "external"):
        log.warning(
            "--called-cells-file is ignored with --cell-calling %s; use auto or external.",
            cell_calling,
        )

    if getattr(args, "gene_programs", False) and not getattr(args, "multimapping", True):
        _die("--gene-programs needs multimapping; drop --no-multimapping.", 2)
    alpha = getattr(args, "programme_mixed_veto_alpha", None)
    if alpha is not None and not 0 < alpha < 1:
        _die("--program-mixed-veto-alpha must be in (0, 1).", 2)
    if getattr(args, "programme_mixed_veto", None) == "betabinomial":
        from viralscan._internal.gene_programs import load_veto_settings

        # Fail before hours of quantification, not at layer 2 (PROG-MIXED-VETO-01).
        if not any(v.fitted for v in load_veto_settings().values()):
            _die(
                "--program-mixed-veto betabinomial needs a fitted veto, and "
                "gene_program_vetoes.tsv has none for any virus.",
                2,
            )

    host_filter = getattr(args, "host_filter", None)
    host_index = getattr(args, "host_index", None)
    if host_index and not host_filter:
        _die("--host-index requires --host-filter.", 2)
    if host_filter and not host_index:
        _die("--host-filter requires --host-index.", 2)
    if getattr(args, "host_filter_star_params", None) and not host_filter:
        _die("--host-filter-star-params requires --host-filter.", 2)
    if host_index and cell_calling in ("none", "knee"):
        # CELLCALL-PCT-01: the kb matrix of a host-filtered run holds only barcodes with a
        # non-host read, so every rate would read 100 % against this denominator.
        _die(
            f"--cell-calling {cell_calling} cannot be used with --host-index: the matrix then "
            "holds only barcodes with a non-host read, so the infected rates would all read "
            "100 %. Use auto, emptydrops or external.",
            2,
        )
    if host_filter:
        host_index_path = str(host_index)
        if not os.path.exists(host_index_path):
            _die(f"Host index path does not exist: {host_index_path}.")

    star_index_path = getattr(args, "star_hostvirus_index", None)
    if getattr(args, "star_confirm", False):
        if not star_index_path:
            _die("--star-confirm requires --star-hostvirus-index.", 2)
        if not host_filter:
            _die("--star-confirm requires --host-filter (it aligns the host-filtered reads).", 2)
        from viralscan._internal import star_hostvirus

        resolved_star_index = star_hostvirus.resolve_index_dir(star_index_path)
        problems = star_hostvirus.validate_index_manifest(resolved_star_index)
        if problems:
            _die(
                f"--star-hostvirus-index {star_index_path} is not a finished viralscan "
                f"star-index: {'; '.join(problems)}."
            )
        args.star_hostvirus_index = str(resolved_star_index)
    elif star_index_path:
        _die("--star-hostvirus-index requires --star-confirm.", 2)

    if getattr(args, "discover", False):
        if not getattr(args, "kraken2_db", None):
            _die("--discover requires --kraken2-db.", 2)
        if not host_filter:
            _die(
                "--discover requires --host-filter (Kraken2 classifies the host-unmapped reads).",
                2,
            )
        if not os.path.isdir(str(args.kraken2_db)):
            _die(f"Kraken2 database directory does not exist: {args.kraken2_db}.")
    elif getattr(args, "kraken2_db", None):
        _die("--kraken2-db requires --discover.", 2)

    technology = getattr(args, "technology", None)
    if (
        technology
        and ":" in technology
        and (
            host_filter
            or getattr(args, "auto_evidence", None)
            or getattr(args, "read_filter", None)
        )
    ):
        from viralscan._internal import chemistry

        try:
            chemistry.cb_umi_geometry(technology)  # P4-06
        except ValueError as exc:
            _die(str(exc))

    if getattr(args, "auto_evidence", None):
        host_fasta = getattr(args, "host_fasta", None)
        viral_fasta = getattr(args, "viral_fasta", None)
        if not host_fasta:
            _die("--auto-evidence requires --host-fasta.", 2)
        if not os.path.isfile(host_fasta):
            _die(f"Host FASTA does not exist: {host_fasta}.")
        if viral_fasta and not os.path.isfile(viral_fasta):
            _die(f"Viral FASTA does not exist: {viral_fasta}.")
        # Only a viral-only FASTA beside the index (bundled panel `viral.fa` or
        # `build ref`'s `viral/viral.masked.fa`) is usable; a freshly built reference has none.
        from viralscan._internal.runconfig import default_viral_fasta_for_index

        built_here = args.reference or args.ncbi_accession
        beside_index = (
            None if built_here or not args.index else default_viral_fasta_for_index(args.index)
        )
        if not viral_fasta and beside_index is None:
            _die(
                "--auto-evidence requires --viral-fasta "
                "(no viral.fa or viral/viral.masked.fa next to the index).",
                2,
            )
        if not args.multimapping:
            _die("--auto-evidence needs multimapping; drop --no-multimapping.", 2)
        from viralscan._internal.validation import missing_tools

        missing = missing_tools(("minimap2", "samtools"))
        if missing:
            _die(f"--auto-evidence needs {', '.join(missing)} on PATH.")


def _warn_ignored_flags(args: argparse.Namespace) -> None:
    """One WARNING per option that has no effect in this mode (ponytail: non-default values only)."""

    def changed(*names: str) -> list[str]:
        return [
            "--" + n.replace("_", "-")
            for n in names
            if getattr(args, n, DEFAULTS.get(n)) != DEFAULTS.get(n)
        ]

    def warn(flags: list[str], why: str) -> None:
        if flags:
            log.warning("%s ignored: %s.", ", ".join(flags), why)

    warn(
        [
            f
            for f, v in (("--ncbi-email", args.ncbi_email), ("--ncbi-api-key", args.ncbi_api_key))
            if v
        ]
        if not args.ncbi_accession
        else [],
        "they only apply with --ncbi-accession",
    )
    if not getattr(args, "auto_evidence", None):
        warn(
            [
                f
                for f, v in (("--host-fasta", args.host_fasta), ("--viral-fasta", args.viral_fasta))
                if v
            ],
            "they only apply with --auto-evidence",
        )
    method = getattr(args, "multimap_method", DEFAULTS["multimap_method"])
    multimap_flags = (
        "multimap_method",
        "multimap_pseudocount",
        "multimap_em_max_iter",
        "multimap_em_tol",
        "multimap_af_small_thresh",
        "multimap_af_resolution",
        "multimap_molecule_assignments",
    )
    if not args.multimapping:
        warn(changed(*multimap_flags), "--no-multimapping skips the multimap step")
    elif str(method) not in EM_MULTIMAP_METHODS:
        warn(
            changed("multimap_em_max_iter", "multimap_em_tol"),
            "they only apply to the EM methods "
            f"({', '.join(sorted(EM_MULTIMAP_METHODS))}), not {method}",
        )
    if args.multimapping and method not in AF_SMALL_THRESH_METHODS:
        warn(
            changed("multimap_af_small_thresh"),
            f"it only applies to --multimap-method {', '.join(AF_SMALL_THRESH_METHODS)}, not {method}",
        )
    resolved = _resolve_cell_calling(
        getattr(args, "cell_calling", DEFAULTS["cell_calling"]),
        getattr(args, "called_cells_file", None),
    )
    if resolved != "emptydrops":
        warn(
            changed(
                "emptydrops_seed",
                "emptydrops_niters",
                "emptydrops_fdr",
                "emptydrops_lower",
                "cell_caller_rscript",
            ),
            f"cell calling is {resolved}, not emptydrops",
        )
    if resolved != "knee":
        warn(changed("knee_min_umi"), f"cell calling is {resolved}, not knee")


def validate_run_request(args: argparse.Namespace) -> CheckedOptions:
    """The one validation of a ``run`` request, before the output directory is touched.

    ``errorhandler`` checks what a typed config cannot (paths, flag pairs, tools on PATH);
    ``_precheck_run_config`` then runs :meth:`RunConfig.check_options`, which owns every numeric
    range and host-response rule. It returns the checked values; the per-sample builds in ``main``
    pass them to :func:`_build_run_config`, so the flag rules run once per ``run``.
    """
    errorhandler(args)
    checked = _precheck_run_config(args)
    log.info("All input data has been checked and is correct.")
    return checked


def _precheck_run_config(args: argparse.Namespace) -> CheckedOptions:
    """Check RunConfig's option rules on the parsed flags now, before any network or FASTQ read.

    Only the rules that depend on the options run here. The two checks that need the built index
    (anello_align, auto_evidence; ``errorhandler`` covers auto_evidence) stay in the per-sample
    build, because the index does not exist yet with --reference.
    """
    s1, s2 = split_comma_paths(args.sample1)[0], split_comma_paths(args.sample2)[0]
    try:
        return RunConfig.check_options(
            _run_config_options(args, "", args.index or "", args.transcripts or "", s1, s2)
        )
    except ValueError as exc:
        _die(str(exc), 2)


def _kb_params_require(rec: Any, params: tuple[str, ...], sample: str) -> None:
    """Stop the run unless each named parameter of ``rec`` is ``accepted`` (``--kb-params auto``)."""
    from viralscan._internal import kbparams

    for name in params:
        p = getattr(rec, name)
        if p.status != kbparams.ACCEPTED:
            _die(f"--kb-params auto: {name} for {sample} is {p.status}: {'; '.join(p.notes)}")


def _kb_params_technology(args: argparse.Namespace) -> None:
    """Set ``args.technology`` from the advice when ``-x`` is absent; samples must agree."""
    from viralscan._internal import kbparams

    samples = split_comma_paths(args.sample1)
    mates = split_comma_paths(args.sample2)
    values = set()
    for s1, r2 in zip(samples, mates):
        rec = kbparams.recommend_kb_parameters(
            s1,
            r2,
            tchem_mode=getattr(args, "tchem", "auto"),
            tchem_bin=getattr(args, "tchem_bin", None),
            tchem_whitelists=getattr(args, "tchem_whitelists", None),
        )
        _kb_params_require(rec, ("technology", "whitelist"), _sample_id(s1))
        values.add(rec.technology.value)
    if len(values) != 1:
        _die(f"--kb-params auto: samples differ in chemistry ({sorted(map(str, values))}); pass -x")
    args.technology = values.pop()
    log.info("--kb-params auto: -x %s", args.technology)


def _resolve_chemistry(args: argparse.Namespace) -> dict[str, dict[str, Any]]:
    """Detect each sample's chemistry and set ``args.technology`` (WP1E Q6, F-005).

    Returns the per-sample detection blocks for ``run_manifest.json``. Fails the
    run on ambiguity or a mismatch with ``-x`` unless ``--force-technology``.
    """
    from viralscan._internal import chemistry

    samples = split_comma_paths(args.sample1)
    log.info("Checking the chemistry of %d sample(s) from their R1 reads...", len(samples))
    try:
        detections = chemistry.detect(samples, args.whitelist)
    except chemistry.ChemistryError as exc:
        if not args.force_technology:
            _die(str(exc))
        log.warning("Chemistry check skipped: %s", exc)
        detections = []
    try:
        args.technology = chemistry.resolve(args.technology, detections, args.force_technology)
    except chemistry.ChemistryError as exc:
        _die(str(exc))
    for s1, d in zip(samples, detections):
        level = logging.INFO if d.chemistry == args.technology else logging.WARNING
        log.log(level, "Chemistry of %s: %s (%s)", _sample_id(s1), d.chemistry, d.reason)
    blocks = {_sample_id(s1): d.as_block() for s1, d in zip(samples, detections)}
    _tchem_second_opinion(args, samples, blocks)
    log.info("Running with -x %s", args.technology)
    return blocks


def _tchem_second_opinion(
    args: argparse.Namespace, samples: list[str], blocks: dict[str, dict[str, Any]]
) -> None:
    """Compare each sample with TusslChemistry's call (CHEM-02); record it in ``blocks``.

    A disagreement or a ``no_match``/``ambiguous`` verdict stops the run unless
    ``--force-technology``; a missing or unusable tchem never does (``--tchem auto``).
    """
    from viralscan._internal import chemistry, tchem

    mode = getattr(args, "tchem", "auto")
    if mode == "off":
        return
    mates = split_comma_paths(args.sample2) if getattr(args, "sample2", None) else []
    r2s = mates if len(mates) == len(samples) else [None] * len(samples)
    opinions = []
    try:
        for s1, r2 in zip(samples, r2s):
            op = tchem.second_opinion(
                args.technology,
                s1,
                r2,
                mode=mode,
                binary=getattr(args, "tchem_bin", None),
                whitelists=getattr(args, "tchem_whitelists", None),
            )
            opinions.append(op)
            if (
                _sample_id(s1) in blocks
            ):  # no block when the built-in detector could not run (forced -x)
                blocks[_sample_id(s1)]["tchem"] = op.as_block()
            level = logging.WARNING if op.status in ("disagree", "no_call") else logging.INFO
            log.log(level, "tchem on %s: %s - %s", _sample_id(s1), op.status, op.reason)
        tchem.enforce(opinions, args.force_technology)
    except (tchem.TchemError, chemistry.ChemistryError) as exc:
        _die(str(exc))


def _kb_done(output_dir: Path, sample: str) -> bool:
    return (output_dir / sample / "log" / "kb.done").is_file()


def _advice_kwargs(args: argparse.Namespace, block: dict[str, Any] | None) -> dict[str, Any]:
    """``recommend_kb_parameters`` keywords; reuse a saved detection and tchem call if any.

    ``block`` is the sample's ``chemistry_detection`` block. With its ``tchem`` entry the
    advice neither re-reads the reads nor re-runs tchem (KBPARAMS-02).
    """
    from viralscan._internal import chemistry, tchem

    kwargs: dict[str, Any] = {
        "tchem_mode": getattr(args, "tchem", "auto"),
        "tchem_bin": getattr(args, "tchem_bin", None),
        "tchem_whitelists": getattr(args, "tchem_whitelists", None),
    }
    if block is not None and "tchem" in block:
        det = chemistry.Detection(**{k: v for k, v in block.items() if k != "tchem"})
        saved = block["tchem"]
        call = tchem.TchemCall(**saved["call"]) if saved.get("call") else None
        op = tchem.Opinion(saved["status"], saved["reason"], call)
        kwargs["detect"] = lambda _paths: [det]
        kwargs["second_opinion"] = lambda *_a, **_k: op
    return kwargs


def _strand_advice(
    args: argparse.Namespace, s1: str, s2: str | None, block: dict[str, Any] | None
) -> str:
    """The ``kbparams`` advice for one sample, reusing the detection and tchem call already made."""
    from viralscan._internal import chemistry, kbparams, tchem

    kwargs = _advice_kwargs(args, block)
    try:
        rec = kbparams.recommend_kb_parameters(s1, s2, **kwargs)
    except (chemistry.ChemistryError, tchem.TchemError, OSError) as exc:
        return f"no advice available ({exc})."
    p = rec.strand
    note = "; ".join(p.notes)
    if p.value is None:
        return f"advice: no safe value from the reads ({note})."
    return f"advice: --strand {p.value} ({p.status}; {note})."


def _require_explicit_strand(
    args: argparse.Namespace, output_dir: Path, blocks: dict[str, dict[str, Any]]
) -> None:
    """Stop a run with no ``--strand`` unless tchem confirms a 3' chemistry (STRAND-EXPLICIT-01).

    ``-x 10xv2`` names 3' and 5' libraries alike, so only a tchem match with a 3' layout
    counts. On ``--resume`` the gate is skipped when the manifest records a strand (the
    fingerprint check then reports any mismatch) or when kb already finished for every
    unconfirmed sample, so an old unstranded run can still finish its later steps.
    """
    from viralscan._internal import kbparams

    # --kb-params auto pilots the strand itself and stops unless it is accepted (KBPARAMS-01).
    if args.strand is not None or getattr(args, "kb_params", "off") == "auto":
        return
    unconfirmed = [
        (s1, s2)
        for s1, s2 in zip(split_comma_paths(args.sample1), split_comma_paths(args.sample2))
        if not kbparams.is_confirmed_three_prime((blocks.get(_sample_id(s1)) or {}).get("tchem"))
    ]
    if not unconfirmed:
        return
    manifest = output_dir / "run_manifest.json"
    if args.resume and manifest.is_file():
        options = json.loads(manifest.read_text(encoding="utf-8")).get("options") or {}
        if options.get("strand") is not None:
            return
        if all(_kb_done(output_dir, _sample_id(s1)) for s1, _ in unconfirmed):
            return
    lines = []
    for s1, s2 in unconfirmed:
        sid = _sample_id(s1)
        layout = (((blocks.get(sid) or {}).get("tchem") or {}).get("call") or {}).get("layout")
        lines.append(
            f"{sid}: chemistry {args.technology}, tchem layout "
            f"{layout or 'not confirmed'}; {_strand_advice(args, s1, s2, blocks.get(sid))}"
        )
    _die(
        "--strand is required unless tchem confirms a 3' chemistry (10x 5' and unknown "
        "chemistries lose reads under the wrong strand). Pass --strand "
        "forward|reverse|unstranded|auto.\n  " + "\n  ".join(lines),
        2,
    )


def _check_required_tools() -> None:
    from viralscan._internal.validation import missing_tools

    missing = missing_tools(REQUIRED_TOOLS)
    if missing:
        _die(
            "The following required external tools are not on PATH: "
            f"{', '.join(missing)}. The full workflow needs kb-python (provides 'kb', kallisto "
            "and bustools), STAR and snakemake 9, on Python 3.11 and linux-64. Create the "
            "environment from environment.yml (conda or pixi). pip can add snakemake only "
            '(pip install "viralscan[full]", Python 3.11+); kb, kallisto, bustools and STAR '
            "always come from conda (see docs/installation.md)."
        )


def _preflight_bundled_annotations(args: argparse.Namespace) -> None:
    """Fail before kb count when the ``analysis`` rule will need annotations that are absent.

    The rule reads the bundled panel GTFs unless the index has a build manifest or a
    ``--gtf`` is given (``scripts/analysis.py``). A fresh ``--reference`` or
    ``--ncbi-accession`` build writes its own manifest. The check reuses
    ``ensure_viral_data``, so the error text is the one the rule would raise
    (PLAN PREFLIGHT-GTF-01).
    """
    from viralscan._internal.data_fetch import ensure_viral_data
    from viralscan._internal.virus_identity import manifest_path_for_index

    if args.gtf or args.reference or args.ncbi_accession:
        return
    if args.index and manifest_path_for_index(args.index).is_file():
        return
    ensure_viral_data(args.data_cache_dir)


def _check_scautoqc_deps() -> None:
    """Fail before a long run, not after multimap, when --scautoqc lacks SCTK."""
    import importlib.util

    if importlib.util.find_spec("sctk") is None:
        _die("--scautoqc requires the optional dependency sctk: pip install 'viralscan[scautoqc]'.")


def _resolve_cell_calling(method: str, called_cells_file: Optional[str]) -> str:
    """Resolve ``auto`` the same way :func:`viralscan._internal.scripts.cellcalling.call_cells` does."""
    if method == "auto":
        return "external" if called_cells_file else "emptydrops"
    return method


def _check_cell_caller_tools(method: str, rscript: str) -> None:
    """Verify the resolved cell caller's tools are on PATH.

    Cell calling now fails closed, and it runs after kb_count, analysis, and
    multimap. Without this check a missing R turns a several-hour run into a
    late abort for a reason that was knowable before it started.
    """
    if method != "emptydrops":
        return
    if shutil.which(rscript) is None:
        _die(
            f"--cell-calling {method} requires '{rscript}' on PATH (it runs "
            "DropletUtils::emptyDrops). Install R plus DropletUtils, point at "
            "another interpreter, or choose a different --cell-calling method."
        )


def _check_host_filter_tools(aligner: str) -> None:
    """Verify that tools required by the chosen host-filter aligner are on PATH."""
    if aligner == "starsolo":
        from viralscan._internal.validation import missing_tools

        if missing_tools(("STAR",)):
            _die(
                "--host-filter starsolo requires 'STAR' on PATH. "
                "Install STARsolo: https://github.com/alexdobin/STAR"
            )
    else:
        _die("ViralScan v3 supports only --host-filter starsolo.")


def _run_star_index(args: argparse.Namespace) -> None:
    from viralscan._internal import star_hostvirus

    configure_logging(verbose=args.verbose, quiet=args.quiet)
    from viralscan._internal.validation import missing_tools

    if not args.prepare_only and missing_tools(("STAR",)):
        _die(
            "'viralscan build star-index' requires 'STAR' on PATH. See https://github.com/alexdobin/STAR"
        )
    try:
        index = star_hostvirus.star_index(
            args.host_fasta, args.host_gtf, args.viral_fasta, args.viral_gtf, args.out_dir,
            args.threads, args.ram_bytes, args.force,
            kb_t2g=args.kb_t2g, prepare_only=args.prepare_only,
        )  # fmt: skip
    except (FileExistsError, FileNotFoundError, ValueError) as exc:
        _die(str(exc))
    if args.prepare_only:
        log.info("STAR host+virus reference written to %s (no index built)", index)
    else:
        log.info("STAR host+virus index written to %s", index)


def _count_lines(path: str) -> int:
    with open(path, encoding="utf-8", errors="replace") as f:
        return sum(1 for _ in f)


def _count_unique_genes(t2g_path: str) -> int:
    """Count unique (col2, col3) pairs in a t2g.txt file."""
    seen: set[tuple[str, str]] = set()
    with open(t2g_path, encoding="utf-8", errors="replace") as f:
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if len(cols) >= 3:
                seen.add((cols[1], cols[2]))
    return len(seen)


#: Chunk size for streaming reference-input concatenation; peak memory is one
#: chunk plus the trailing CR/LF run, independent of input size (PERF wave-2 B25).
_REFERENCE_COPY_CHUNK = 1 << 20

#: Separators discarded by ``bytes.rstrip(b"\r\n")`` in the byte contract above.
_REFERENCE_COPY_TRAILING = (13, 10)


def _materialize_reference_input(paths: list[str], destination: Path) -> str:
    """Concatenate reference input files with one newline between files.

    PERF wave-2 B25: the concatenation is streamed in fixed-size chunks and only a
    *trailing* run of CR/LF is held back, so peak memory is one chunk plus that run
    instead of the whole file plus its stripped copy. The emitted bytes are
    unchanged: every byte except each input's trailing CR/LF run, followed by
    exactly one LF when the stripped content is non-empty.
    """
    destination.parent.mkdir(parents=True, exist_ok=True)
    with open(destination, "wb") as out:
        for path in paths:
            wrote_content = False
            trailing = b""  # the trailing CR/LF run seen so far, carried across chunks
            with open(path, "rb") as probe:
                gzipped = probe.read(2) == b"\x1f\x8b"  # gzip is read as its decompressed bytes
            with (gzip.open if gzipped else open)(path, "rb") as src:
                for chunk in iter(lambda: src.read(_REFERENCE_COPY_CHUNK), b""):
                    merged = trailing + chunk
                    end = len(merged)
                    while end and merged[end - 1] in _REFERENCE_COPY_TRAILING:
                        end -= 1
                    if end:
                        out.write(merged[:end])
                        wrote_content = True
                    trailing = merged[end:]
            if wrote_content:
                out.write(b"\n")
    return str(destination)


def _prepare_kb_ref_inputs(output_dir: Path, fasta_arg: str, gtf_arg: str) -> tuple[str, str]:
    """Return FASTA/GTF paths safe to pass to ``kb ref``."""
    fasta_paths = split_comma_paths(fasta_arg)
    gtf_paths = split_comma_paths(gtf_arg)
    if not fasta_paths:
        raise ValueError("At least one FASTA path is required to build a reference.")
    if not gtf_paths:
        raise ValueError("At least one GTF path is required to build a reference.")

    index_dir = output_dir / "index"
    fasta = (
        fasta_paths[0]
        if len(fasta_paths) == 1
        else _materialize_reference_input(fasta_paths, index_dir / "input.fasta")
    )
    gtf = (
        gtf_paths[0]
        if len(gtf_paths) == 1
        else _materialize_reference_input(gtf_paths, index_dir / "input.gtf")
    )
    return fasta, gtf


def _build_run_config(
    args: argparse.Namespace,
    outs: str,
    index: str,
    transcripts: str,
    s1: str,
    s2: str,
    checked: CheckedOptions | None = None,
) -> RunConfig:
    """Build the validated :class:`RunConfig` for one sample.

    Constructs a :class:`~viralscan._internal.runconfig.RunConfig` via
    :meth:`~viralscan._internal.runconfig.RunConfig.from_snakemake_config` (the single
    validation checkpoint); :func:`_write_run_config` writes it as ``config.yaml``, which
    Snakemake reads. There is no hand-maintained key list, so CLI flags like
    ``--multimap-em-max-iter`` cannot be omitted from the Snakemake invocation.
    *checked* is the result of :func:`validate_run_request`; with it the option rules are not
    run again and only the checks that need the index run here.
    """
    return RunConfig.from_snakemake_config(
        _run_config_options(args, outs, index, transcripts, s1, s2), checked=checked
    )


def _run_config_options(
    args: argparse.Namespace,
    outs: str,
    index: str,
    transcripts: str,
    s1: str,
    s2: str,
) -> dict[str, Any]:
    """The ``config`` mapping :class:`RunConfig` reads, from the parsed ``run`` flags."""
    return {
        "output": outs,
        "index": index,
        "transcripts": transcripts,
        "sample1": s1,
        "sample2": s2,
        "cores": args.cores,
        "gtf": args.gtf,
        "fasta": args.fasta,
        "visual": args.visual,
        "umap": args.umap,
        "scautoqc": getattr(args, "scautoqc", False),
        "technology": args.technology,
        "require_chemistry_sanity": getattr(args, "require_chemistry_sanity", False),
        "whitelist": args.whitelist,
        "strand": getattr(args, "strand", None),
        "multimapping": args.multimapping,
        "se_threshold": args.se_threshold,
        "detection_threshold": args.detection_threshold,
        # None = not given; RunConfig resolves it to the default (AUD-06/AUD-07/B-16).
        # `infected_min_molecules` always has a value from the CLI (default 2.0).
        "infected_min_molecules": getattr(args, "infected_min_molecules", None),
        "detection_min_cells": getattr(args, "detection_min_cells", None),
        "hostresponse_min_umi": getattr(args, "hostresponse_min_umi", None),
        "positive_control_gene": getattr(args, "positive_control_gene", None),
        "positive_control_receipt": getattr(args, "positive_control_receipt", None),
        "positive_control_expected_molecules": getattr(args, "positive_control_molecules", None),
        "positive_control_scope": getattr(args, "positive_control_scope", None),
        "positive_control_virus_key": getattr(args, "positive_control_virus_key", None),
        "require_positive_control": getattr(
            args, "require_positive_control", DEFAULTS["require_positive_control"]
        ),
        "gene_programs": getattr(args, "gene_programs", DEFAULTS["gene_programs"]),
        "anello_align": getattr(args, "anello_align", DEFAULTS["anello_align"]),
        "star_confirm": getattr(args, "star_confirm", DEFAULTS["star_confirm"]),
        "star_hostvirus_index": getattr(args, "star_hostvirus_index", None),
        "auto_evidence": getattr(args, "auto_evidence", None),
        "host_fasta": getattr(args, "host_fasta", None),
        "viral_fasta": getattr(args, "viral_fasta", None),
        "programme_min_breadth": getattr(
            args, "programme_min_breadth", DEFAULTS["programme_min_breadth"]
        ),
        "programme_latent_min_breadth": getattr(
            args, "programme_latent_min_breadth", DEFAULTS["programme_latent_min_breadth"]
        ),
        "programme_min_umi": getattr(args, "programme_min_umi", DEFAULTS["programme_min_umi"]),
        "programme_productive_min_molecules": getattr(
            args,
            "programme_productive_min_molecules",
            DEFAULTS["programme_productive_min_molecules"],
        ),
        # PROG-MIXED-VETO-01: the CLI leaves these None when unset (fingerprint), the
        # config records the value used.
        "programme_mixed_veto": getattr(args, "programme_mixed_veto", None)
        or DEFAULTS["programme_mixed_veto"],
        "programme_mixed_veto_alpha": DEFAULTS["programme_mixed_veto_alpha"]
        if getattr(args, "programme_mixed_veto_alpha", None) is None
        else args.programme_mixed_veto_alpha,
        # getattr matches the existing convention for args that older
        # callers may not set (see the host_filter handling below).
        "anellovirus_gene_ids": getattr(
            args, "anellovirus_gene_ids", DEFAULTS["anellovirus_gene_ids"]
        ),
        "min_counts": args.min_counts,
        "min_genes": args.min_genes,
        "hvg_min_mean": args.hvg_min_mean,
        "hvg_max_mean": args.hvg_max_mean,
        "hvg_min_disp": args.hvg_min_disp,
        "umap_n_neighbors": args.umap_n_neighbors,
        "multimap_method": args.multimap_method,
        "multimap_pseudocount": args.multimap_pseudocount,
        "multimap_primary_call": args.multimap_primary_call,
        "multimap_em_max_iter": args.multimap_em_max_iter,
        "multimap_em_tol": args.multimap_em_tol,
        "multimap_af_small_thresh": getattr(args, "multimap_af_small_thresh", None),
        # EMAF-PARSIMONY-01: unset means cb-umi; RunConfig.to_dict leaves the default out of config.yaml.
        "multimap_af_resolution": getattr(args, "multimap_af_resolution", None)
        or DEFAULT_AF_RESOLUTION,
        "multimap_molecule_assignments": getattr(
            args, "multimap_molecule_assignments", DEFAULTS["multimap_molecule_assignments"]
        ),
        "cell_types": args.cell_types,
        "data_cache_dir": args.data_cache_dir,
        "host_filter_aligner": getattr(args, "host_filter", None),
        "host_filter_star_params": getattr(args, "host_filter_star_params", None),
        "read_filter": getattr(args, "read_filter", None),
        "host_index": getattr(args, "host_index", None),
        "host_h5ad": getattr(args, "host_h5ad", None),
        "hostresponse_cv": getattr(args, "hostresponse_cv", None),
        "hostresponse_groups": getattr(args, "hostresponse_groups", None),
        "hostresponse_cv_folds": getattr(args, "hostresponse_cv_folds", None),
        "hostresponse_cell_type_column": getattr(args, "hostresponse_cell_type_column", None),
        "hostresponse_cell_types": getattr(args, "hostresponse_cell_types", None),
        "hostresponse_panel_in_fold": getattr(args, "hostresponse_panel_in_fold", None),
        "hostresponse_permutations": getattr(args, "hostresponse_permutations", None),
        "hostresponse_permutation_unit": getattr(args, "hostresponse_permutation_unit", None),
        "hostresponse_permutation_block": getattr(args, "hostresponse_permutation_block", None),
        "hostresponse_min_negative_cells": getattr(args, "hostresponse_min_negative_cells", None),
        "hostresponse_min_groups": getattr(args, "hostresponse_min_groups", None),
        "hostresponse_n_seeds": getattr(args, "hostresponse_n_seeds", None),
        "hostresponse_n_stab_iter": getattr(args, "hostresponse_n_stab_iter", None),
        "hostresponse_use_hvg": getattr(args, "hostresponse_use_hvg", True),
        "hostresponse_stab_min_prob": getattr(args, "hostresponse_stab_min_prob", None),
        "hostresponse_top_n_genes": getattr(args, "hostresponse_top_n_genes", None),
        "hostresponse_enrichment": getattr(args, "enrichment", False),
        "hostresponse_enrichment_db": getattr(args, "enrichment_db", None),
        "hostresponse_label": getattr(args, "hostresponse_label", None),
        "hostresponse_depth_match": getattr(
            args, "hostresponse_depth_match", DEFAULTS["hostresponse_depth_match"]
        ),
        "hostresponse_control_mito": getattr(args, "hostresponse_control_mito", True),
        "hostresponse_differential": getattr(args, "hostresponse_differential", False),
        "cell_calling": getattr(args, "cell_calling", None),
        "called_cells_file": getattr(args, "called_cells_file", None),
        "emptydrops_seed": getattr(args, "emptydrops_seed", None),
        "emptydrops_niters": getattr(args, "emptydrops_niters", None),
        "emptydrops_fdr": getattr(args, "emptydrops_fdr", None),
        "emptydrops_lower": getattr(args, "emptydrops_lower", None),
        "knee_min_umi": getattr(args, "knee_min_umi", None),
        "cell_caller_rscript": getattr(args, "cell_caller_rscript", None),
    }


def _write_sample_summary(
    outs: str,
    elapsed: float,
    n_transcripts: int,
    n_genes: int,
) -> None:
    """Append per-sample runtime and reference stats to the sample's summary.txt."""
    summary_path = Path(outs) / "summary.txt"
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    text = summary_path.read_text(encoding="utf-8") if summary_path.is_file() else ""
    # --resume appends to a summary.txt that may still hold the last attempt's footer.
    # Runtime is cumulative over finished attempts, so a no-op resume cannot erase it.
    text, _, old_footer = text.partition("\nRuntime: ")
    if match := re.match(r"([\d.]+) seconds", old_footer):
        elapsed += float(match.group(1))
    footer = (
        f"\nRuntime: {elapsed:.4f} seconds.\n\n"
        f"Amount of transcripts in data: {n_transcripts}\n"
        f"Amount of genes in data: {n_genes}\n"
    )
    summary_path.write_text(text + footer, encoding="utf-8")


def _sample_id(s1_path: str) -> str:
    """Derive a per-sample output-directory name from the forward FASTQ path.

    Convention: the stem before the first ``_`` in the filename.
    Example: ``/data/SRR123_R1.fastq.gz`` → ``SRR123``.
    """
    return Path(s1_path).name.split("_")[0]


# Run-level folders: ``index`` is built by --reference. (An id never holds "_", so the
# ``ncbi_reference`` folder cannot collide.)
_RESERVED_SAMPLE_IDS = (POSTHOC_DIRNAME, "index")


def _check_sample_ids(samples1: list[str]) -> None:
    """Fail fast on a duplicate, empty or reserved derived sample ID, before anything runs."""
    seen_ids: set[str] = set()
    for s1 in samples1:
        sid = _sample_id(s1)
        if not sid or sid.startswith("."):
            _die(
                f"Cannot derive a sample ID from {Path(s1).name}: the name before the "
                "first '_' is empty or starts with '.'. Rename the file."
            )
        if sid in _RESERVED_SAMPLE_IDS:
            _die(
                f"Derived sample ID '{sid}' is reserved for run-level folders "
                f"({', '.join(_RESERVED_SAMPLE_IDS)}). Rename {Path(s1).name} so its prefix "
                f"before the first '_' is not '{sid}'."
            )
        if sid in seen_ids:
            _die(
                f"Duplicate derived sample ID '{sid}'. Two --r1 paths share the same "
                f"filename prefix before the first '_'. Rename your input files or supply "
                f"unique prefixes so each sample gets its own output directory."
            )
        seen_ids.add(sid)


def _write_reference_manifest(index: str, t2g: str, fasta: str, gtf: str) -> None:
    """Record the index's host/viral gene sets next to it (PLAN ``DEF-03``)."""
    from viralscan._internal.run_safety import sha256_file, software_identity
    from viralscan._internal.virus_identity import gtf_gene_ids, write_build_manifest_from_t2g

    path = write_build_manifest_from_t2g(
        index,
        t2g,
        gtf_gene_ids(gtf),
        provenance={
            "builder": "viralscan --reference",
            "software_identity": software_identity(),
            "fasta": {"path": str(Path(fasta).resolve()), "sha256": sha256_file(Path(fasta))},
            "gtf": {"path": str(Path(gtf).resolve()), "sha256": sha256_file(Path(gtf))},
        },
    )
    log.info("Index build manifest: %s", path)


def _normalise_kb_ref_gtf(gtf: str, out: Path) -> Path:
    """Write the REF-13 normalised copy of *gtf* to *out*; the user's file is never touched.

    Host cDNA rows (seqname == transcript_id != gene_id, the rule ``prepare_reference_inputs``
    uses) are copied verbatim; only the remaining rows go through ``normalise_viral_gtf``.
    """
    import tempfile

    from viralscan._internal.gtf_normalise import normalise_gtf_file
    from viralscan._internal.utils import open_maybe_gzip

    host_re = re.compile(r'transcript_id "([^"]+)"')
    host: list[str] = []
    rest: list[str] = []
    with open_maybe_gzip(gtf, encoding="utf-8", errors="replace") as handle:
        for line in handle.read().splitlines():
            cols = line.split("\t")
            tx = host_re.search(cols[8]) if len(cols) >= 9 else None
            is_host = (
                tx is not None and cols[0] == tx.group(1) and f'gene_id "{cols[0]}"' not in line
            )
            (host if is_host else rest).append(line)
    with tempfile.TemporaryDirectory(dir=out.parent) as work:
        viral = Path(work) / "viral.gtf"
        viral.write_text("\n".join(rest) + "\n" if rest else "")
        normalised = normalise_gtf_file(viral) if rest else []
    out.write_text("\n".join(host + normalised) + "\n")
    return out


def _build_kb_ref(
    output_dir: Path,
    fasta: str,
    gtf: str,
    cores: int | None = None,
    host_species: str | None = None,
) -> tuple[str, str, str]:
    """Run ``kb ref`` to build an index. Returns (transcripts, index, f1) paths.

    *host_species* is a manifest label only (REF-03); ``None`` records ``"unspecified"``.
    """
    from viralscan._internal.scripts.build_reference import (
        _run_kb_ref,
        prepare_reference_inputs,
        record_reference_build,
    )
    from viralscan._internal.virus_identity import gtf_gene_ids

    index_dir = output_dir / "index"
    index_dir.mkdir(parents=True, exist_ok=True)
    fasta_input, gtf_input = _prepare_kb_ref_inputs(output_dir, fasta, gtf)
    # REF-13: kb ignores CDS rows; index a normalised copy and keep the user's GTF as given.
    kb_gtf = _normalise_kb_ref_gtf(gtf_input, index_dir / "reference.normalised.gtf")
    prepared, sequence_manifest = prepare_reference_inputs(
        Path(fasta_input),
        kb_gtf,
        index_dir,
        viral_gene_ids=gtf_gene_ids(gtf_input),
        mask=True,
        host_species=host_species or "unspecified",
    )
    transcripts = str(index_dir / "t2g.txt")
    index = str(index_dir / "index.idx")
    f1 = str(index_dir / "cdna.fa")
    log.info("Building kb ref index. Depending on the genome this can take a while...")
    command = [
        "kb",
        "ref",
        "-t",
        str(bounded_workers(KB_WORKERS, cores)),
        "-i",
        index,
        "-g",
        transcripts,
        "-f1",
        f1,
        "--overwrite",
        str(prepared),
        str(kb_gtf),
    ]
    try:
        resources = _run_kb_ref(command, index_dir)
    except subprocess.CalledProcessError as exc:
        _die(f"kb ref failed (exit {exc.returncode}): {' '.join(command)}")
    record_reference_build(
        sequence_manifest,
        fasta=prepared,
        gtf=Path(gtf_input),
        normalised_gtf=kb_gtf,
        t2g=Path(transcripts),
        command=command,
        resources=resources,
        index=Path(index),
    )
    log.info("Reference index is done!")
    _write_reference_manifest(index, transcripts, str(prepared), gtf_input)
    return transcripts, index, f1


def _kb_params_strand(
    args: argparse.Namespace,
    output_dir: Path,
    sample: str,
    s1: str,
    s2: str,
    rates: dict[str, float],
    block: dict[str, Any] | None,
) -> str:
    """The ``--kb-params auto`` strand for one sample; records the advice in the manifest.

    Reuses the run's chemistry detection and tchem call (``block``), so neither runs
    again. The advice goes to ``run_manifest.json`` under ``kb_params`` before the run
    stops on anything but ``accepted`` (KBPARAMS-02).
    """
    from viralscan._internal import kbparams

    rec = kbparams.recommend_kb_parameters(s1, s2, pilot_rates=rates, **_advice_kwargs(args, block))
    record_manifest_block(output_dir, "kb_params", sample, rec.as_block())
    _kb_params_require(rec, ("strand",), sample)
    return str(rec.strand.value)


def _resolve_auto_strand(
    args: argparse.Namespace, output_dir: Path, sample: str, s1: str, s2: str, index: str, t2g: str
) -> tuple[str, dict[str, float]]:
    """Strand and pilot rates for ``--strand auto``: reuse the recorded choice on resume, else pilot."""
    from viralscan._internal import strand as _strand

    block = recorded_strand_inference(output_dir, sample) if args.resume else None
    if block is None:
        log.info("Piloting strandedness for %s (first %d pairs)...", sample, _strand.PILOT_READS)
        rates = _strand.run_pilot(s1, s2, index, t2g, args.technology, args.whitelist, args.cores)
        block = _strand.inference_block(rates)
        record_strand_inference(output_dir, sample, block)
    choice = str(block["choice"])
    log.info("Strand for %s: %s (pilot rates %s)", sample, choice, block["rates"])
    return choice, block["rates"]


def main() -> None:
    try:
        _main()
    except KeyboardInterrupt:
        print("viralscan: interrupted.", file=sys.stderr)
        sys.exit(130)
    except (
        OSError,
        EOFError,
    ) as exc:  # bad path, permissions, truncated gz (BadGzipFile is OSError)
        print(f"ERROR  {exc}", file=sys.stderr)
        if log.isEnabledFor(logging.DEBUG):  # --verbose
            raise
        sys.exit(1)


def _main() -> None:
    args = create_help()
    verb = getattr(args, "_subcommand", None)
    from viralscan._internal import posthoc_record

    if verb in posthoc_record.VERBS:  # keyed on the canonical verb name, never the group path
        # every post-hoc invocation leaves a record (PLAN EVID-01), whatever its outcome
        with posthoc_record.attempt(verb, args):
            _dispatch(args)
        return
    _dispatch(args)


def _dispatch(args: argparse.Namespace) -> None:
    """Run the subcommand. A ``ViralScanError`` ends as one ``ERROR`` line and exit 1 (ERRORS-01).

    Handlers that need another exit code (usage errors, 2) or a message prefix catch the error
    where it is raised, so it never reaches this one.
    """
    try:
        _run_subcommand(args)
    except ViralScanError as exc:
        _die(str(exc))


def _run_subcommand(args: argparse.Namespace) -> None:
    from viralscan._internal import rundir

    if getattr(args, "_subcommand", None) in rundir.SAMPLE_VERBS:
        rundir.use_sample_dir(args)  # --run-dir (+ --sample) -> the sample directory (RUNDIR-01)
    # Dispatch to build-ref subcommand if requested.
    if getattr(args, "_subcommand", None) == "data-fetch":
        configure_logging(verbose=args.verbose, quiet=args.quiet)
        from viralscan._internal.data_fetch import fetch_viral_data

        data_dir = fetch_viral_data(
            cache_dir=args.cache_dir,
            url=args.url,
            sha256=args.sha256,
            force=args.force,
        )
        log.info("Viral annotation data is available at %s", data_dir)
        return

    if getattr(args, "_subcommand", None) == "install-tchem":
        configure_logging(verbose=args.verbose, quiet=args.quiet)
        from viralscan._internal.tchem import PINNED_VERSION, install_tchem

        link = install_tchem(args.prefix, target=args.target)
        log.info("tchem %s installed at %s", PINNED_VERSION, link)
        return

    if getattr(args, "_subcommand", None) == "fetch-sra":
        _run_fetch_sra_subcommand(args)
        return

    from viralscan._internal.cli.parsers import COMMAND_GROUPS

    group = getattr(args, "_missing_group", None)
    if group and getattr(args, "_subcommand", None) is None:
        _die(f"Missing {group} command. Use one of: {', '.join(COMMAND_GROUPS[group])}.", 2)

    if getattr(args, "_subcommand", None) == "build-ref":
        from viralscan._internal.scripts.build_reference import build_ref_main

        build_ref_main(args)
        return

    if getattr(args, "_subcommand", None) == "star-index":
        _run_star_index(args)
        return

    if getattr(args, "_subcommand", None) in ("translated-index", "translated"):
        from viralscan._internal import translated

        configure_logging(verbose=args.verbose, quiet=args.quiet)
        try:
            if args._subcommand == "translated-index":
                translated.run_translated_index(args)
            else:
                translated.run_translated(args)
        except subprocess.CalledProcessError as exc:
            _die(str(exc))
        return

    if getattr(args, "_subcommand", None) == "evidence":
        from viralscan._internal.scripts.evidence_run import run_evidence

        run_evidence(args)
        return

    if getattr(args, "_subcommand", None) == "evidence-plot":
        from viralscan._internal.competitive_plot import run_evidence_plot

        configure_logging(verbose=args.verbose, quiet=args.quiet)
        try:
            run_evidence_plot(args)
        except (ValueError, FileNotFoundError) as exc:  # bad flags or a missing evidence dir
            _die(str(exc), 2)
        return

    if getattr(args, "_subcommand", None) == "rerun-programs":
        _run_rerun_programs(args)
        return

    if getattr(args, "_subcommand", None) == "host-loss":
        _run_host_loss(args)
        return

    if getattr(args, "_subcommand", None) == "rerun-multimap":
        _run_rerun_multimap(args)
        return

    if getattr(args, "_subcommand", None) == "discover":
        from viralscan._internal.discovery import run_discover

        configure_logging(verbose=args.verbose, quiet=args.quiet)
        run_discover(args)
        return

    if getattr(args, "_subcommand", None) == "discover-states":
        from viralscan._internal.discovery import run_discover_states

        configure_logging(verbose=args.verbose, quiet=args.quiet)
        if args.minimap2 and not (args.host_fasta and args.candidate_fasta):
            _die("--minimap2 requires --host-fasta and at least one --candidate-fasta TAXID=FASTA.")
        run_discover_states(args)
        return

    if getattr(args, "_subcommand", None) == "discover-collapse":
        from viralscan._internal.discovery import collapse_rank, resolve_discovery_dir

        configure_logging(verbose=args.verbose, quiet=args.quiet)
        disc_dir = resolve_discovery_dir(
            getattr(args, "discovery_dir", None),
            getattr(args, "run_dir", None),
            getattr(args, "sample", None),
        )
        collapsed = collapse_rank(
            disc_dir,
            args.rank,
            Path(args.output_file) if args.output_file else None,
        )
        args._posthoc_output = collapsed
        print(collapsed)
        return

    if getattr(args, "_subcommand", None) == "demo":
        from viralscan._internal.demo import run_demo

        configure_logging(verbose=args.verbose, quiet=args.quiet)

        if args.cores < 1:
            _die("--cores must be at least 1.", 2)
        sys.exit(run_demo(Path(args.output), cores=args.cores, keep=args.keep, force=args.force))

    if getattr(args, "_subcommand", None) == "status":
        from viralscan._internal.posthoc_record import find_source_root, status_table

        status_dir = Path(args.run_dir).resolve()
        if not status_dir.exists():
            _die(f"Run directory does not exist: {status_dir}", 2)
        if not status_dir.is_dir():
            _die(f"Not a directory: {status_dir}", 2)
        if find_source_root(status_dir) is None and not rundir.is_sample_dir(status_dir):
            _die(
                f"No run_manifest.json in {status_dir} or above it. "
                "Point --run-dir at a viralscan run directory.",
                2,
            )
        if rundir.is_sample_dir(status_dir):
            rundir.warn_sample_dir(status_dir)
        print(status_table(status_dir), end="")
        return

    if getattr(args, "_subcommand", None) in ("doctor", "validate-run"):
        import json as _json

        from viralscan._internal.validation import doctor_report, validate_run

        configure_logging(verbose=args.verbose, quiet=args.quiet)
        if args._subcommand == "doctor":
            report = doctor_report(args.profile)
            if report["tchem"]["warning"]:
                print(f"warning: {report['tchem']['warning']}", file=sys.stderr)
            if report["viral_annotations"]["warning"]:
                print(f"warning: {report['viral_annotations']['warning']}", file=sys.stderr)
        else:
            report = validate_run(Path(args.run_dir), verify_inputs=not args.no_verify_inputs)
        rendered = _json.dumps(report, indent=2, sort_keys=True) + "\n"
        if args.json:
            _write_json_report(args.json, rendered)
        print(rendered, end="")
        if not report["ok"]:
            sys.exit(1)
        return

    if getattr(args, "_subcommand", None) == "hostresponse":
        _run_hostresponse_subcommand(args)
        return

    if getattr(args, "_subcommand", None) == "check-whitelist":
        _run_check_whitelist_subcommand(args)
        return

    if getattr(args, "_subcommand", None) == "bulk":
        from viralscan._internal.bulk import BulkError, options_from_args, run_bulk

        configure_logging(verbose=args.verbose, quiet=args.quiet)
        try:
            opts = options_from_args(args)
            run_bulk(opts)
        except BulkError as exc:
            _die(str(exc), 2)
        return

    if getattr(args, "_subcommand", None) == "check-chemistry":
        _run_check_chemistry_subcommand(args)
        return

    if getattr(args, "_subcommand", None) != "run":
        build_parser().print_help(sys.stderr)
        sys.exit(2)

    configure_logging(verbose=args.verbose, quiet=args.quiet)
    _check_required_tools()
    checked_options = validate_run_request(args)
    _warn_ignored_flags(args)
    _preflight_bundled_annotations(args)

    if args.host_filter:
        _check_host_filter_tools(args.host_filter)
    if getattr(args, "scautoqc", False):
        _check_scautoqc_deps()
    if getattr(args, "star_confirm", False):
        from viralscan._internal.validation import missing_tools

        missing = missing_tools(("STAR", "samtools"))
        if missing:
            _die(f"--star-confirm requires {', '.join(missing)} on PATH.")
    if getattr(args, "discover", False):
        from viralscan._internal.discovery import DiscoveryError, check_tools

        try:
            check_tools()
        except DiscoveryError as exc:
            _die(f"--discover: {exc}")

    _check_cell_caller_tools(
        _resolve_cell_calling(
            getattr(args, "cell_calling", DEFAULTS["cell_calling"]),
            getattr(args, "called_cells_file", None),
        ),
        getattr(args, "cell_caller_rscript", DEFAULTS["cell_caller_rscript"]),
    )

    from viralscan._internal.run_safety import (
        build_run_manifest,
        prepare_output_directory,
        record_fetched_reference,
        record_manifest_block,
    )

    if getattr(args, "kb_params", "off") == "auto" and not args.technology:
        _kb_params_technology(args)
    chemistry_blocks = _resolve_chemistry(args)
    output_dir = Path(args.output).resolve()
    samples1 = split_comma_paths(args.sample1)
    _require_explicit_strand(args, output_dir, chemistry_blocks)
    _check_sample_ids(samples1)
    acquire_run_lock(output_dir)  # before prepare: --overwrite must not wipe a live run
    status = prepare_output_directory(
        output_dir,
        build_run_manifest(args),
        resume=args.resume,
        overwrite=args.overwrite,
        yes=args.yes,
    )
    # The marker is gone (resume) or never existed: say NOT FINISHED now, not after the
    # NCBI fetch / index build / strand pilot below, which can fail.
    write_start_docs(output_dir, [_sample_id(s1) for s1 in samples1])
    # REL-16: same-version kallisto/bustools binaries differ, so record which ran.
    from viralscan._internal.validation import tool_provenance

    tool_block = {"run": tool_provenance()}
    if status == "resume":
        record_resume_attempt(
            output_dir, {"chemistry_detection": chemistry_blocks, "tool_binaries": tool_block}
        )
    else:
        for sample, block in chemistry_blocks.items():
            record_manifest_block(output_dir, "chemistry_detection", sample, block)
        record_manifest_block(output_dir, "tool_binaries", "run", tool_block["run"])

    existing_idx = output_dir / "index" / "index.idx"
    existing_t2g = output_dir / "index" / "t2g.txt"
    reusing_resumed_index = (
        status == "resume"
        and (bool(args.ncbi_accession) or bool(args.reference))
        and existing_idx.is_file()
        and existing_idx.stat().st_size > 0
        and existing_t2g.is_file()
        and existing_t2g.stat().st_size > 0
    )

    if reusing_resumed_index:
        # CLI-2: on --resume, reuse the completed in-run index instead of re-fetching
        # NCBI and rebuilding kb ref --overwrite on every resume attempt.
        index = str(existing_idx)
        transcripts = str(existing_t2g)
        log.info("Reusing existing resumed reference index: %s", index)
    else:
        if args.ncbi_accession:
            from viralscan._internal.scripts.ncbi_fetch import NCBIFetchError, fetch_reference

            accessions = split_comma_paths(args.ncbi_accession)
            ref_dir = output_dir / "ncbi_reference"
            try:
                fasta_path, gtf_path = fetch_reference(
                    accessions=accessions,
                    out_dir=ref_dir,
                    email=args.ncbi_email,
                    api_key=args.ncbi_api_key,
                )
            except NCBIFetchError as exc:
                _die(f"NCBI download failed: {exc}")
            record_fetched_reference(output_dir, accessions, fasta_path, gtf_path)
            args.fasta = str(fasta_path)
            args.gtf = str(gtf_path)
            args.reference = True
            log.info("Fetched NCBI reference for: %s", ", ".join(accessions))

        if args.reference:
            transcripts, index, _cdna_fasta = _build_kb_ref(
                output_dir,
                args.fasta,
                args.gtf,
                args.cores,
                getattr(args, "reference_host_species", None),
            )
        else:
            transcripts = args.transcripts
            index = args.index

    snakefile_path = str(Path(__file__).resolve().parents[1] / "Snakefile")
    samples2 = split_comma_paths(args.sample2)
    output = str(output_dir)

    # Hoist loop-invariant transcript counts (they depend only on the reference).
    n_transcripts = _count_lines(transcripts)
    n_genes = _count_unique_genes(transcripts)

    for s1, s2 in zip(samples1, samples2):
        sample_start = time.time()
        out = _sample_id(s1)
        outs = os.path.join(output, out) + os.sep
        sample_args = args
        kb_auto = getattr(args, "kb_params", "off") == "auto" and args.strand in (None, "auto")
        if args.strand == "auto" or kb_auto:
            chosen, rates = _resolve_auto_strand(args, output_dir, out, s1, s2, index, transcripts)
            if kb_auto:
                chosen = _kb_params_strand(
                    args, output_dir, out, s1, s2, rates, chemistry_blocks.get(out)
                )
            sample_args = argparse.Namespace(**{**vars(args), "strand": chosen})
        run_config = _build_run_config(
            sample_args, outs, index, transcripts, s1, s2, checked=checked_options
        )
        # A resume must not touch config.yaml's mtime: it is an input of kb_count, so a
        # changed --cores (informational, not fingerprinted) would rerun every rule.
        config_file = _write_run_config(run_config, keep_mtime=bool(args.resume))
        if args.resume:
            _migrate_gene_list(Path(outs))
            _migrate_intermediate_dirs(Path(outs))
            _backfill_identity_table(run_config)
        hint = f"see {Path.cwd() / '.snakemake' / 'log'}"
        if args.resume:
            # We hold the run lock, so no live viralscan run owns snakemake's lock: a lock
            # left by a killed run is stale. Clear it instead of failing with LockException.
            _run_snakemake(
                _snakemake_unlock_command(snakefile_path, config_file),
                what="snakemake --unlock",
                hint=hint,
            )
        _run_snakemake(
            _snakemake_run_command(snakefile_path, args.cores, config_file),
            what="snakemake",
            hint=hint,
        )

        _write_sample_summary(outs, time.time() - sample_start, n_transcripts, n_genes)

        _run_snakemake(
            _snakemake_unlock_command(snakefile_path, config_file),
            what="snakemake --unlock",
            hint=hint,
        )

    # Every sample finished (check=True above): the run is complete.
    write_run_complete(output_dir)

    if getattr(args, "discover", False):
        _discover_after_run(args, output_dir, [_sample_id(s1) for s1 in samples1])


def _discover_after_run(args: argparse.Namespace, output_dir: Path, samples: list[str]) -> None:
    """``--discover``: Kraken2 discovery per sample into ``<sample>/posthoc/discovery`` (DISC-14).

    Runs after ``run_complete.json`` exists because discovery resolves a completed run. A failure
    leaves the primary run valid (``validate-run`` ignores ``posthoc/``) and exits non-zero.
    """
    from viralscan._internal.discovery import DiscoveryError, run_discover

    for sample in samples:
        discover_args = argparse.Namespace(
            run_dir=str(output_dir),
            sample=sample,
            output=None,
            kraken2_db=args.kraken2_db,
            confidence=0.05,
            minimum_hit_groups=4,
            memory_mapping=False,
            polya_trim=True,
            host_subtract=None,
            host_index=None,
            called_cells=None,
            host_filter_star_params="pinned",
            force=False,
            threads=args.cores,
        )
        try:
            run_discover(discover_args)
        except DiscoveryError as exc:
            _die(f"discovery failed for sample {sample} (the primary run is complete): {exc}")


if __name__ == "__main__":
    main()
