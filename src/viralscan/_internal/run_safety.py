"""V3 run fingerprints and non-destructive output-directory handling."""

from __future__ import annotations

import atexit
import csv
import hashlib
import json
import logging
import os
import shutil
import signal
import socket
import subprocess
import sys
from collections.abc import Callable, Mapping
from contextlib import suppress
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Optional

from viralscan import __version__
from viralscan._internal import virus_catalog, virus_identity
from viralscan._internal.contract import LAYOUT_VERSION, SCHEMA_VERSION
from viralscan._internal.defaults import DEFAULT_AF_RESOLUTION, DEFAULTS
from viralscan._internal.manifest_io import (
    RUN_MANIFEST as RUN_MANIFEST,
)
from viralscan._internal.manifest_io import (
    record_manifest_block as record_manifest_block,
)
from viralscan._internal.manifest_io import (
    sha256_file as sha256_file,
)
from viralscan._internal.manifest_io import (
    sha256_path as sha256_path,
)
from viralscan._internal.manifest_io import write_manifest_atomic as _write_manifest_atomic
from viralscan._internal.outputs import POSTHOC_DIRNAME, V3Outputs
from viralscan._internal.utils import split_comma_paths
from viralscan.errors import ViralScanError

log = logging.getLogger(__name__)


def run_in_group(
    command: list[str],
    *,
    check: bool = True,
    capture_output: bool = False,
    env: Mapping[str, str] | None = None,
) -> subprocess.CompletedProcess[bytes]:
    """Run *command* in its own session, like ``subprocess.run``.

    SIGINT/SIGTERM reaching viralscan is forwarded to that whole process group (the
    tool and every child it started, e.g. kallisto under kb), so none is orphaned.
    SIGTERM exits 143 and SIGHUP exits 129. Call from the main thread only (``signal.signal``).
    """
    pipe = subprocess.PIPE if capture_output else None
    proc = subprocess.Popen(command, start_new_session=True, stdout=pipe, stderr=pipe, env=env)

    def _on_sigterm(_signum: int, _frame: Any) -> None:
        sys.exit(143)

    def _on_sighup(_signum: int, _frame: Any) -> None:
        sys.exit(129)

    previous = signal.signal(signal.SIGTERM, _on_sigterm)
    # A dropped ssh session sends SIGHUP; the child has its own session and would be orphaned.
    # Under nohup SIGHUP is ignored; keep it ignored so the run survives the drop.
    previous_hup = signal.getsignal(signal.SIGHUP)
    if previous_hup is not signal.SIG_IGN:
        signal.signal(signal.SIGHUP, _on_sighup)
    try:
        stdout, stderr = proc.communicate()
    except (KeyboardInterrupt, SystemExit) as exc:
        sent = signal.SIGINT if isinstance(exc, KeyboardInterrupt) else signal.SIGTERM
        try:
            os.killpg(proc.pid, sent)
            proc.wait(timeout=10)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
        except ProcessLookupError:
            pass
        raise
    finally:
        signal.signal(signal.SIGTERM, previous)
        if previous_hup is not signal.SIG_IGN:
            signal.signal(signal.SIGHUP, previous_hup)
    if check and proc.returncode:
        raise subprocess.CalledProcessError(proc.returncode, command, stdout, stderr)
    return subprocess.CompletedProcess(command, proc.returncode, stdout, stderr)


RUN_COMPLETE = "run_complete.json"
LOCK_NAME = ".viralscan.lock"
COMBINED_SUMMARY = "combined_summary.tsv"
#: Per-sample artifacts whose sha256 the completion marker records (each only if
#: present). Deliberately narrow: the headline tables and the count matrix, not
#: logs, plots, or every intermediate file.
MARKER_ARTIFACTS = (
    "results/viral_summary.tsv",
    "results/virus_identity.tsv",
    "results/multimap_evidence.tsv",
    "intermediate/kb-python/counts_unfiltered/adata_multimap.h5ad",
    "kb-python/counts_unfiltered/adata_multimap.h5ad",
)


#: Per-sample count matrix every downstream rule reads; log/kb.done alone does not prove it.
KB_COUNTS = "intermediate/kb-python/counts_unfiltered/adata.h5ad"


class RunSafetyError(ViralScanError, RuntimeError):
    """Raised when output reuse would be unsafe or irreproducible."""


#: "provisional" until G5 closes and the defaults are approved (DEF-FREEZE-01), whatever the version.
DEFAULTS_STATUS = "provisional"


def software_identity() -> dict[str, Any]:
    """Describe the executing package bytes and, in its own checkout, Git revision.

    Runtime files are hashed in relative-path order; ignored local GTFs and bytecode
    are excluded because they are reference inputs, not the installed software.
    Provenance failure is explicit and never prevents a run.
    """
    package = Path(__file__).resolve().parents[1]
    identity: dict[str, Any] = {"version": __version__, "kind": "installed"}
    digest = hashlib.sha256()
    try:
        for path in sorted(package.rglob("*")):
            if path.is_file() and (
                path.suffix in {".py", ".tsv", ".json", ".j2", ".R"} or path.name == "Snakefile"
            ):
                digest.update(path.relative_to(package).as_posix().encode() + b"\0")
                digest.update(bytes.fromhex(sha256_file(path)))
        identity["build_sha256"] = digest.hexdigest()
    except OSError as exc:
        identity["build_status"] = f"unavailable: {type(exc).__name__}"
    root = package.parent.parent
    if (root / ".git").exists() and (root / "src" / "viralscan").resolve() == package:
        try:
            commit = subprocess.run(
                ["git", "-C", str(root), "rev-parse", "HEAD"],
                check=True,
                capture_output=True,
                text=True,
                timeout=5,
            ).stdout.strip()
            dirty = subprocess.run(
                ["git", "-C", str(root), "status", "--porcelain", "--", "src/viralscan"],
                check=True,
                capture_output=True,
                text=True,
                timeout=5,
            ).stdout.strip()
            identity.update(kind="checkout", git_commit=commit, source_dirty=bool(dirty))
        except (OSError, subprocess.SubprocessError):
            identity["git_status"] = "unavailable"
    return identity


# Options recorded in the manifest but never hashed. C-12: resource options, so a SLURM
# resubmission with another allocation can still --resume. `kb_params` only fills -x and
# --strand. -x is filled before the manifest is built, so it is hashed. The strand is chosen
# per sample after that, so it is not hashed: the recorded `strand_inference` pilot pins it
# on --resume (`recorded_strand_inference`, KBPARAMS-02).
_INFORMATIONAL_OPTIONS = frozenset({"cores", "kb_params"})
_HASHED_KEYS = (
    "schema_version",
    "viralscan_version",
    "quantification_unit",
    "allocation_method",
    "reference_fingerprint",
    "cell_calling",
    "input_fingerprints",
    "options",
)


def _resolved_option(key: str, value: Any) -> Any:
    """The value a run actually uses: an unset option takes its ``DEFAULTS`` entry.

    So ``--detection-min-cells 1`` and leaving the flag out hash the same, and a later
    change of a default is a different run (the version is hashed too). Options with no
    ``DEFAULTS`` entry keep ``None``: unset is a distinct state for them (``--strand``).
    """
    return DEFAULTS[key] if value is None and key in DEFAULTS else value


def _fingerprint(manifest: dict[str, Any]) -> str:
    """Hash the fingerprinted fields, leaving out the informational options."""
    payload = {key: manifest[key] for key in _HASHED_KEYS if key in manifest}
    payload["options"] = {
        k: v for k, v in (payload.get("options") or {}).items() if k not in _INFORMATIONAL_OPTIONS
    }
    canonical = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(canonical).hexdigest()


def _fingerprint_matches(previous: dict[str, Any], manifest: dict[str, Any]) -> bool:
    """True when ``previous`` is the same run made by the same ViralScan version."""
    return previous.get("run_fingerprint") == manifest.get("run_fingerprint")


def build_run_manifest(args: Any) -> dict[str, Any]:
    """Build a canonical manifest from scientific options and input bytes."""
    path_fields = (
        "sample1",
        "sample2",
        "index",
        "transcripts",
        "gtf",
        "fasta",
        "whitelist",
        "called_cells_file",
        "host_index",
        "star_hostvirus_index",
        "positive_control_receipt",
        # C-13: previously only path strings (host_index, a STAR directory, was skipped).
        "host_h5ad",
        "cell_types",
        "host_fasta",
        "viral_fasta",
    )
    input_fingerprints: dict[str, str] = {}
    input_paths: dict[str, str] = {}
    for field in path_fields:
        raw = getattr(args, field, None)
        if not raw:
            continue
        # Same split as validation (strip, drop empties), so every sample is hashed.
        for i, value in enumerate(split_comma_paths(str(raw))):
            path = Path(value).expanduser().resolve()
            if path.is_file() or (
                field in {"host_index", "star_hostvirus_index"} and path.is_dir()
            ):
                input_fingerprints[f"{field}:{i}"] = sha256_path(path)
                input_paths[f"{field}:{i}"] = str(path)

    excluded = {
        "output",
        "yes",
        "resume",
        "overwrite",
        "verbose",
        "quiet",
        "_subcommand",
        # Overrides the chemistry check only; the technology itself is fingerprinted.
        "force_technology",
        "require_chemistry_sanity",
        # Credentials: never written to the manifest (AUD-09 / C-02).
        "ncbi_api_key",
        "ncbi_email",
    }
    options = {
        key: _resolved_option(key, value)
        for key, value in sorted(vars(args).items())
        if key not in excluded
        and not (key == "scautoqc" and value is False)
        # 0 means off, the same as unset: the outputs are identical (EMAF-SMALL-01).
        and not (key == "multimap_af_small_thresh" and value == 0)
        # An unset option with no DEFAULTS entry (--strand, --read-filter, ...) adds no key.
        and not (value is None and key not in DEFAULTS)
        # An explicit default UMI resolution is the same run as an unset flag (EMAF-PARSIMONY-01).
        and not (key == "multimap_af_resolution" and value == DEFAULT_AF_RESOLUTION)
        and (
            isinstance(value, (str, int, float, bool, type(None)))
            or (
                key == "hostresponse_cell_types"
                and isinstance(value, list)
                and all(isinstance(v, str) for v in value)
            )
        )
    }
    reference_hashes = {
        key: value
        for key, value in input_fingerprints.items()
        if key.split(":", 1)[0]
        in {"index", "transcripts", "gtf", "fasta", "host_index", "star_hostvirus_index"}
    }
    reference_fingerprint = hashlib.sha256(
        json.dumps(reference_hashes, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()
    payload = {
        "schema_version": SCHEMA_VERSION,
        "viralscan_version": __version__,
        "quantification_unit": "bustools-resolved-cb-umi-molecule",
        "allocation_method": getattr(args, "multimap_method", None),
        "reference_fingerprint": reference_fingerprint,
        "cell_calling": {
            "method": getattr(args, "cell_calling", None),
            "external_file": getattr(args, "called_cells_file", None),
        },
        "input_fingerprints": input_fingerprints,
        "options": options,
    }
    payload["run_fingerprint"] = _fingerprint(payload)
    # Added after hashing so --resume still matches manifests written without them.
    payload["completion_marker"] = True
    payload["layout_version"] = LAYOUT_VERSION
    # Resolved at build time so validate-run finds the inputs from any cwd (C-04).
    payload["input_paths"] = input_paths
    payload["defaults_status"] = DEFAULTS_STATUS
    payload["software_identity"] = software_identity()
    catalogue = virus_catalog.catalogue_path()
    observed = sha256_file(catalogue) if catalogue.is_file() else None
    expected = None
    index = getattr(args, "index", None)
    if index:
        # Analysis validates the build manifest; absence cannot establish a match.
        with suppress(OSError, ValueError):
            expected = virus_identity.load_build_manifest(
                virus_identity.manifest_path_for_index(index)
            ).catalogue_sha256
    payload["reference_catalogue"] = {
        "expected_sha256": expected,
        "observed_sha256": observed,
        "matches": expected == observed if expected and observed else None,
    }
    return payload


def build_run_complete(run_root: Path) -> dict[str, Any]:
    """Describe a finished run: its fingerprint and the hashes of MARKER_ARTIFACTS."""
    run_root = Path(run_root)
    manifest = json.loads((run_root / RUN_MANIFEST).read_text(encoding="utf-8"))
    samples = sorted(p.parent.name for p in run_root.glob("*/config.yaml"))
    artifacts = {
        f"{sample}/{rel}": sha256_file(run_root / sample / rel)
        for sample in samples
        for rel in MARKER_ARTIFACTS
        if (run_root / sample / rel).is_file()
    }
    return {
        "schema_version": SCHEMA_VERSION,
        "run_fingerprint": manifest.get("run_fingerprint"),
        "viralscan_version": __version__,
        "samples": samples,
        "artifacts": artifacts,
        "completed_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }


def write_combined_summary(run_root: Path) -> bool:
    """Stack every sample's ``results/viral_summary.tsv`` into ``combined_summary.tsv``.

    A ``sample`` column leads; no value is recomputed. A valid no-virus run has
    summaries with a header and no rows; it still gets a header-only file. Returns
    False (and writes nothing) only when no sample has a viral summary file.
    """
    run_root = Path(run_root)
    rows: list[dict[str, str]] = []
    columns: list[str] = []
    seen = False
    for config in sorted(run_root.glob("*/config.yaml")):
        sample = config.parent.name
        path = V3Outputs(config.parent).viral_summary
        if not path.is_file():
            continue
        seen = True
        with path.open(encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            columns += [c for c in reader.fieldnames or [] if c not in columns and c != "sample"]
            rows += [{"sample": sample, **row} for row in reader]
    if not seen:
        return False
    staging = run_root / f".{COMBINED_SUMMARY}.tmp"
    with staging.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["sample", *columns], delimiter="\t", restval="")
        writer.writeheader()
        writer.writerows(rows)
    staging.replace(run_root / COMBINED_SUMMARY)
    return True


def write_run_complete(run_root: Path) -> None:
    """Atomically (re)write ``run_complete.json`` at the run root."""
    from viralscan._internal.artifact_inventory import write_layout_docs

    run_root = Path(run_root)
    write_layout_docs(run_root)  # README.txt files + results/artifact_inventory.json per sample
    staging = run_root / f".{RUN_COMPLETE}.tmp"
    staging.write_text(
        json.dumps(build_run_complete(run_root), indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    staging.replace(run_root / RUN_COMPLETE)
    write_combined_summary(run_root)


def refuse_primary_tree(output: Path) -> None:
    """Refuse an ``output`` inside a run's or sample's tree unless it sits under ``posthoc/``."""
    from viralscan._internal.outputs import intermediate_dir

    out = Path(output).resolve()
    for root in (out, *out.parents):
        # A bare config.yaml is common in any project dir; a sample also has kb-python/.
        sample = (root / "config.yaml").is_file() and intermediate_dir(root, "kb-python").is_dir()
        is_run_root = (root / RUN_MANIFEST).is_file()
        if sample or is_run_root:
            rel_parts = out.relative_to(root).parts
            # Anchor posthoc/ at the run root (<run>/posthoc/...) or sample root
            # (<run>/<sample>/posthoc/...), never under results/posthoc or intermediate/.../posthoc.
            allowed = rel_parts[:1] == (POSTHOC_DIRNAME,) or (
                not sample
                and len(rel_parts) >= 2
                and rel_parts[1] == POSTHOC_DIRNAME
                and (root / rel_parts[0] / "config.yaml").is_file()
            )
            if not allowed:
                raise RunSafetyError(
                    f"Output {output} is inside the ViralScan run {root}. Post-hoc results go "
                    f"under {root / POSTHOC_DIRNAME}/ or in a directory outside the run."
                )
            return


def require_fresh_output(output: Path, *, force: bool = False, forceable: bool = True) -> None:
    """The one overwrite guard of the post-hoc verbs: refuse a non-empty ``output``.

    ``force`` lets the verb write into it (same-named files are replaced). The verb
    itself decides what else it clears; ``hostresponse`` backs the old tree up and
    restores it on failure. ``forceable=False`` is for a verb that has no ``--force``.
    Any ``output`` inside a run's own tree (outside ``posthoc/``) is refused, forced or not.
    Existing regular files and dangling symlinks are refused even when ``force=True``.
    """
    refuse_primary_tree(output)
    if output.is_symlink() and not output.exists():
        raise RunSafetyError(
            f"Output {output} is a dangling symlink. Remove it or use a new --output."
        )
    if output.exists() and not output.is_dir():
        raise RunSafetyError(
            f"Output {output} exists and is not a directory. Use a new --output."
        )
    if force or not output.exists() or not any(output.iterdir()):
        return
    way = ", or pass --force to write into it (same-named files are replaced)" if forceable else ""
    raise RunSafetyError(f"Output {output} already holds files. Use a new --output{way}.")


def clear_run_complete(run_root: Path) -> None:
    (Path(run_root) / RUN_COMPLETE).unlink(missing_ok=True)


def restamp_run_complete(run_root: Path) -> bool:
    """Recompute the marker after an in-place mutation; no-op if the run had none."""
    if not (Path(run_root) / RUN_COMPLETE).is_file():
        return False
    write_run_complete(run_root)
    return True


def recorded_strand_inference(output_dir: Path, sample: str) -> Optional[dict[str, Any]]:
    """Return the recorded ``--strand auto`` block for a sample, if any."""
    path = Path(output_dir) / RUN_MANIFEST
    if not path.is_file():
        return None
    manifest = json.loads(path.read_text(encoding="utf-8"))
    options = manifest.get("options") or {}
    # --kb-params auto leaves --strand unset and pilots per sample, so its recorded pilot
    # pins the strand on --resume just as --strand auto's does (KBPARAMS-02).
    auto = options.get("strand") == "auto" or (
        options.get("kb_params") == "auto" and options.get("strand") in (None, "")
    )
    if not auto:
        return None
    return (manifest.get("strand_inference") or {}).get(sample)


def record_resume_attempt(output_dir: Path, blocks: dict[str, dict[str, Any]]) -> None:
    """Log a ``--resume`` in ``resume_attempts`` and keep the first attempt's per-sample blocks.

    ``blocks`` maps a manifest key (``chemistry_detection``, ``tool_binaries``) to
    ``{sample: block}``. A block is only written where the manifest has none yet.
    """
    output_dir = Path(output_dir)
    manifest = json.loads((output_dir / RUN_MANIFEST).read_text(encoding="utf-8"))
    for key, per_sample in blocks.items():
        for sample, block in per_sample.items():
            manifest.setdefault(key, {}).setdefault(sample, block)
    manifest.setdefault("resume_attempts", []).append(
        {"at": datetime.now(timezone.utc).isoformat(timespec="seconds"), **blocks}
    )
    _write_manifest_atomic(output_dir, manifest)


def record_fetched_reference(
    output_dir: Path, accessions: list[str], fasta: Path, gtf: Path
) -> None:
    """Record the sha256 of an ``-acc`` run's fetched FASTA/GTF (C-13).

    These bytes do not exist when the fingerprint is computed. On ``--resume`` a
    hash that differs from the one recorded by the first attempt means the
    accession's content changed upstream, so existing counts are not reusable.
    """
    block = {
        "accessions": list(accessions),
        "fasta_sha256": sha256_file(fasta),
        "gtf_sha256": sha256_file(gtf),
    }
    manifest = json.loads((Path(output_dir) / RUN_MANIFEST).read_text(encoding="utf-8"))
    previous = (manifest.get("fetched_reference") or {}).get("run")
    if previous and (
        previous.get("fasta_sha256") != block["fasta_sha256"]
        or previous.get("gtf_sha256") != block["gtf_sha256"]
    ):
        raise RunSafetyError(
            "Cannot resume: the fetched NCBI reference differs from the one this run was "
            "started with (the accession changed upstream). Re-run with --force."
        )
    record_manifest_block(output_dir, "fetched_reference", "run", block)


def record_strand_inference(output_dir: Path, sample: str, block: dict[str, Any]) -> None:
    """Add a sample's strand_inference block (outside the run fingerprint)."""
    record_manifest_block(output_dir, "strand_inference", sample, block)


def _is_litter(path: Path) -> bool:
    """Our own bookkeeping: the run lock and ``.<name>.tmp`` staging files left by a crash."""
    return path.name == LOCK_NAME or (path.name.startswith(".") and path.name.endswith(".tmp"))


def _pid_alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    return True


def acquire_run_lock(output_dir: Path) -> None:
    """Take ``<output_dir>/.viralscan.lock`` (pid + host); removed again at interpreter exit.

    A lock whose pid is dead on this host is replaced with a warning; any other existing
    lock is refused. A lock held by this very process is taken over (tests, re-entry).
    ponytail: a stale lock from another host needs a manual delete; no network liveness check.
    """
    output_dir = Path(output_dir).resolve()
    try:
        output_dir.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        raise RunSafetyError(f"Cannot create output directory {output_dir}: {exc}") from exc
    lock = output_dir / LOCK_NAME
    host = socket.gethostname()
    for _attempt in range(3):
        try:
            fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
        except FileExistsError:
            try:
                rfd = os.open(lock, os.O_RDONLY)
            except FileNotFoundError:
                continue
            try:
                st = os.fstat(rfd)
                with os.fdopen(rfd, "r", encoding="utf-8", errors="replace") as rh:
                    holder = rh.read().split()
            except OSError:
                continue
            pid = int(holder[0]) if holder and holder[0].isdigit() else None
            same_host = len(holder) > 1 and holder[1] == host
            if pid is not None and same_host and (pid == os.getpid() or not _pid_alive(pid)):
                if pid != os.getpid():
                    log.warning("Replacing stale lock %s (pid %d is not running).", lock, pid)
                # Guard against unlinking a brand-new lock created between read and unlink.
                with suppress(FileNotFoundError):
                    if os.stat(lock).st_ino == st.st_ino:
                        lock.unlink(missing_ok=True)
                continue
            raise RunSafetyError(
                f"Another viralscan run holds {lock} ({' on '.join(holder[:2]) or 'unreadable'}). "
                f"If no run is active, delete that file and retry."
            ) from None
        except OSError as exc:
            raise RunSafetyError(f"Cannot lock output directory {output_dir}: {exc}") from exc
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            handle.write(f"{os.getpid()}\n{host}\n")
        atexit.register(_release_run_lock, lock, os.getpid())
        return
    raise RunSafetyError(f"Cannot take {lock}: it keeps reappearing.")


def release_run_lock(output_dir: Path) -> None:
    """Release ``<output_dir>/.viralscan.lock`` if owned by the current process."""
    _release_run_lock(Path(output_dir).resolve() / LOCK_NAME, os.getpid())


def _release_run_lock(lock: Path, pid: int) -> None:
    with suppress(OSError, IndexError):
        if lock.read_text(encoding="utf-8").split()[0] == str(pid):
            lock.unlink()


def _refuse_unsafe_overwrite(output_dir: Path, manifest: dict[str, Any]) -> None:
    """Refuse a ``--force`` wipe of a directory that is not a run or holds its inputs."""
    if not (output_dir / RUN_MANIFEST).is_file():
        raise RunSafetyError(
            f"Refusing --force: {output_dir} has no {RUN_MANIFEST}, so it is not a "
            "ViralScan run and its contents would be lost. Choose another --output "
            "or empty the directory by hand."
        )
    inside = sorted(
        f"{key} ({value})"
        for key, value in (manifest.get("input_paths") or {}).items()
        if Path(value).resolve().is_relative_to(output_dir)
    )
    if inside:
        raise RunSafetyError(
            f"Refusing --force: input files lie inside {output_dir} and would be "
            f"deleted: {', '.join(inside)}. Move them out or choose another --output."
        )


def prepare_output_directory(
    output_dir: Path,
    manifest: dict[str, Any],
    *,
    resume: bool,
    overwrite: bool,
    yes: bool,
    confirm: Callable[[str], str] = input,
) -> str:
    """Create, resume, or explicitly replace one resolved output directory."""
    output_dir = output_dir.resolve()
    if output_dir.exists() and not output_dir.is_dir():
        raise RunSafetyError(f"--output {output_dir} is a file, not a directory.")

    nonempty = output_dir.is_dir() and any(not _is_litter(p) for p in output_dir.iterdir())
    if not nonempty:
        try:
            output_dir.mkdir(parents=True, exist_ok=True)
            _write_manifest_atomic(output_dir, manifest)
        except OSError as exc:
            raise RunSafetyError(f"Cannot write to output directory {output_dir}: {exc}") from exc
        return "new"

    if resume:
        manifest_path = output_dir / RUN_MANIFEST
        if not manifest_path.is_file():
            raise RunSafetyError("Cannot resume: run_manifest.json is missing.")
        previous = json.loads(manifest_path.read_text(encoding="utf-8"))
        if not _fingerprint_matches(previous, manifest):
            old_opts = previous.get("options") or {}
            new_opts = manifest.get("options") or {}
            old_strand = old_opts.get("strand")
            new_strand = new_opts.get("strand")
            reason = ""
            old_version = previous.get("viralscan_version")
            if old_version != manifest.get("viralscan_version"):
                reason = (
                    f" (the run was made by ViralScan {old_version}; this is "
                    f"{manifest.get('viralscan_version')}, and --resume needs the same version)"
                )
            elif old_strand != new_strand:
                reason = (
                    f" (--strand differs: previous run used {old_strand or 'the kb default'!r}, "
                    f"this invocation uses {new_strand or 'the kb default'!r}; "
                    "existing counts are not reusable)"
                )
            # C-12: name every option / input whose value changed, not just --strand.
            changed = sorted(
                k
                for k in old_opts.keys() | new_opts.keys()
                if old_opts.get(k) != new_opts.get(k) and k not in _INFORMATIONAL_OPTIONS
            )
            old_in = previous.get("input_fingerprints") or {}
            new_in = manifest.get("input_fingerprints") or {}
            changed_in = sorted(
                k for k in old_in.keys() | new_in.keys() if old_in.get(k) != new_in.get(k)
            )
            detail = ""
            if changed:
                detail += (
                    " Options that differ: "
                    + ", ".join("--" + k.replace("_", "-") for k in changed)
                    + "."
                )
            if changed_in:
                detail += " Input files that differ: " + ", ".join(changed_in) + "."
            raise RunSafetyError(
                f"Cannot resume: run fingerprint does not match this invocation{reason}.{detail}"
            )
        # AUD3-08: the Snakefile's kb_count declares only log/kb.done, so a purged
        # kb-python/ would be skipped silently and the run "completes" without counts.
        from viralscan._internal.kb_outputs import KbCountOutputs

        purged = sorted(
            p.parent.parent.name
            for p in output_dir.glob("*/log/kb.done")
            if not KbCountOutputs(p.parent.parent).adata.is_file()
        )
        if purged:
            raise RunSafetyError(
                f"Cannot resume: {KB_COUNTS} is missing for {', '.join(purged)} although "
                "log/kb.done exists (kb-python/ was deleted?). Delete that sample's "
                "log/kb.done to recount it, or use --force."
            )
        # A resumed run is in progress again: the old marker no longer vouches
        # for it. (New and overwrite starts have no marker: empty dir / wiped.)
        clear_run_complete(output_dir)
        return "resume"

    if not overwrite:
        raise RunSafetyError(
            "Output directory is non-empty. Use --resume for an identical run or "
            "--force to replace it."
        )
    _refuse_unsafe_overwrite(output_dir, manifest)
    if not yes:
        answer = (
            confirm(f"Overwrite all contents of {output_dir}? Type 'yes' to continue: ")
            .strip()
            .lower()
        )
        if answer != "yes":
            raise RunSafetyError("Overwrite cancelled; output directory was not changed.")

    # Keep RUN_MANIFEST intact until every old child is removed, then replace it atomically
    # so a mid-wipe failure never bricks a subsequent --force retry (SAFE-1).
    for child in output_dir.iterdir():
        if child.name in {LOCK_NAME, RUN_MANIFEST}:
            continue
        if child.is_dir() and not child.is_symlink():
            shutil.rmtree(child)
        else:
            child.unlink()
    _write_manifest_atomic(output_dir, manifest)
    return "overwrite"
