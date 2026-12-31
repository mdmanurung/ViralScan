"""TusslChemistry (``tchem``) as a second opinion on the chemistry (PLAN CHEM-02).

``tchem`` (https://github.com/Tussl-Co/TusslChemistry, Apache-2.0, a Rust binary)
names the single-cell kit from the first reads of a run. ViralScan's own detector
(:mod:`viralscan._internal.chemistry`) knows 10xv2, 10xv3, 10xv4 and Drop-seq; ``tchem``
knows about 25 layouts, among them Multiome GEX, 5' kits and the non-10x kits.
It is run beside the built-in detector and never replaces it: the two are
compared on the barcode/UMI geometry (the part kb's ``-x`` encodes), and a
disagreement stops the run exactly like a mismatch with ``-x`` does.

``tchem`` is optional. It is looked up by ``--tchem-bin``, ``$VIRALSCAN_TCHEM``
and ``PATH``; without it the check is skipped (``--tchem auto``) or stops the run
(``--tchem require``). Its barcode lists are fetched with the package's
``scripts/fetch_whitelists.sh`` and found through ``--tchem-whitelists`` or
``$VIRALSCAN_TCHEM_WHITELISTS``.

Two calls per sample, because the JSON report (``--format json``, schema 1.x)
carries the verdict and the confidence while the kb ``-x`` string comes from
``--emit kb``, which writes the technology as a ``bc:umi:seq`` geometry such as
``0,0,16:0,16,26:1,0,0``. :func:`viralscan._internal.chemistry.cb_umi_geometry` already
reads that form. The report keys used are the documented ones (``verdict``,
``confidence``, ``layout.name``, ``layout.validation.level``, ``cdna_strand``,
``candidates``, ``hint``); unknown keys are ignored and a major schema version
other than 1 is refused, as the tool's own docs ask of consumers.
"""

from __future__ import annotations

import json
import os
import platform
import re
import shlex
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.error
import urllib.request
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Optional

from viralscan._internal import chemistry
from viralscan._internal.manifest_io import sha256_file
from viralscan.errors import ViralScanError

ENV_BIN = "VIRALSCAN_TCHEM"
ENV_LISTS = "VIRALSCAN_TCHEM_WHITELISTS"
ENV_TCHEM_LISTS = "TUSSL_CHEMISTRY_WHITELISTS"  # the variable tchem itself reads
SCHEMA_MAJOR = 1
#: ``tchem`` exits 0 whenever it read the reads, whatever the verdict.
EXIT_OK = 0
MODES = ("auto", "require", "off")
#: The release CHEM-02 was validated against and the one the container recipes pin (TCHEM-SOURCE-01).
PINNED_VERSION = "0.1.0"
RELEASE_URL = f"https://github.com/Tussl-Co/TusslChemistry/releases/download/v{PINNED_VERSION}"
SHA256 = {
    "x86_64-unknown-linux-musl": "9112e5018c26868317fa6547490094b59915927ef1482bb361f0b60ce5fe488e",
    "aarch64-unknown-linux-musl": "df31fd49bfdc3c8ec64cdc54b4cf1c0e62e5078cb9a909234600891d7a19159f",
    "x86_64-apple-darwin": "98478f308a8bdbbc3472fdd625ef3cbc833bf1623fde01dac1975ca3a3802a09",
    "aarch64-apple-darwin": "05e3ed8c74a477b9ea9330cd1b69af1b914ece131b9cac49c01f8c7a432ca639",
}
TIMEOUT_S = 900


class TchemError(ViralScanError, RuntimeError):
    """``tchem`` is missing, failed, or wrote something this code cannot read."""


@dataclass
class TchemCall:
    verdict: str  # "match", "ambiguous" or "no_match"
    confidence: Optional[str]  # "high", "medium", "low" for a match
    layout: Optional[str]
    validation: Optional[str]  # tchem's own evidence level for the layout
    technology: Optional[str]  # kb -x from --emit kb, a bc:umi:seq string
    whitelist: Optional[str]  # kb -w from --emit kb
    strand: Optional[str]  # forward / reverse
    reason: str
    version: Optional[str] = None
    geometry: Optional[str] = None  # layout.geometry, e.g. 1{b[16]u[10]x:}2{r:}

    def as_block(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class Opinion:
    """How the ``tchem`` call compares with the technology the run will use."""

    status: str  # "agree", "disagree", "no_call", "unavailable"
    reason: str
    call: Optional[TchemCall] = None

    def as_block(self) -> dict[str, Any]:
        return {
            "status": self.status,
            "reason": self.reason,
            "call": self.call.as_block() if self.call else None,
        }


def find_binary(explicit: Optional[str] = None) -> Optional[str]:
    """The ``tchem`` executable: ``--tchem-bin``, then ``$VIRALSCAN_TCHEM``, then ``PATH``."""
    for cand in (explicit, os.environ.get(ENV_BIN)):
        if cand:
            return cand if Path(cand).is_file() and os.access(cand, os.X_OK) else None
    return shutil.which("tchem")


def find_whitelists(explicit: Optional[str] = None) -> Optional[str]:
    """``--tchem-whitelists``, then ``$VIRALSCAN_TCHEM_WHITELISTS``, then tchem's own variable."""
    return explicit or os.environ.get(ENV_LISTS) or os.environ.get(ENV_TCHEM_LISTS) or None


def _major(version: Any) -> int:
    try:
        return int(str(version).split(".")[0])
    except ValueError as exc:
        raise TchemError(f"tchem schema_version {version!r} is not 'MAJOR.MINOR'") from exc


def parse_emit(stdout: str) -> tuple[Optional[str], Optional[str], Optional[str]]:
    """``(-x, -w, --strand)`` read from the command ``tchem --emit kb`` prints.

    The command may span lines with ``\\`` continuations and carry ``$VAR``
    placeholders for the index; only the three options ViralScan cares about
    are taken from it.
    """
    text = stdout.replace("\\\n", " ")
    try:
        tokens = shlex.split(text, comments=True)
    except ValueError as exc:
        raise TchemError(f"cannot read the kb command tchem printed: {exc}") from exc

    def after(flag: str) -> Optional[str]:
        for i, tok in enumerate(tokens[:-1]):
            if tok == flag:
                return tokens[i + 1]
            if tok.startswith(flag + "="):
                return tok.split("=", 1)[1]
        return None

    return after("-x"), after("-w"), after("--strand")


def parse_report(report: dict[str, Any], emit_stdout: Optional[str] = None) -> TchemCall:
    """Turn the JSON report (and the ``--emit kb`` text) into a :class:`TchemCall`."""
    if report.get("tool") != "tussl-chemistry":
        raise TchemError("the report is not from tussl-chemistry")
    if _major(report.get("schema_version")) != SCHEMA_MAJOR:
        raise TchemError(
            f"tchem report schema {report.get('schema_version')} is not 1.x; update ViralScan "
            "or pin an older tchem"
        )
    verdict = str(report.get("verdict"))
    if verdict not in ("match", "ambiguous", "no_match"):
        raise TchemError(f"unknown tchem verdict {verdict!r}")
    layout = report.get("layout") or {}
    technology = whitelist = emit_strand = None
    if emit_stdout:
        technology, whitelist, emit_strand = parse_emit(emit_stdout)
    if verdict == "match":
        reason = f"{layout.get('name')} ({report.get('confidence')} confidence)"
    elif verdict == "ambiguous":
        reason = "ambiguous between " + ", ".join(report.get("candidates") or ["?"])
    else:
        reason = str(report.get("hint") or "no layout fits these reads")
    return TchemCall(
        verdict=verdict,
        confidence=report.get("confidence"),
        layout=layout.get("name"),
        validation=(layout.get("validation") or {}).get("level"),
        technology=technology,
        whitelist=whitelist,
        strand=report.get("cdna_strand") or emit_strand,
        reason=reason,
        version=report.get("version"),
        geometry=layout.get("geometry"),
    )


def binary_version(exe: str) -> Optional[str]:
    """The version ``<exe> --version`` prints (``tchem 0.1.0`` gives ``0.1.0``), else ``None``."""
    try:
        proc = _run([exe, "--version"])
    except TchemError:
        return None
    words = proc.stdout.split()
    return words[-1] if proc.returncode == EXIT_OK and words else None


def environment_status(binary: Optional[str] = None) -> dict[str, Any]:
    """What ``check env`` reports about tchem; informational, it never fails the check."""
    exe = find_binary(binary)
    status: dict[str, Any] = {
        "path": exe,
        "version": None,
        "expected": PINNED_VERSION,
        "whitelists": find_whitelists(),
        "warning": None,
    }
    if exe is None:
        status["warning"] = (
            "tchem is not installed: `run` without --strand will stop (STRAND-EXPLICIT-01). "
            f"Install v{PINNED_VERSION} as docs/installation.md describes."
        )
        return status
    status["version"] = binary_version(exe)
    if status["version"] != PINNED_VERSION:
        status["warning"] = (
            f"tchem {status['version'] or 'of unknown version'} at {exe}; ViralScan was "
            f"validated with {PINNED_VERSION}"
        )
    return status


def _run(cmd: list[str]) -> subprocess.CompletedProcess[str]:
    try:
        return subprocess.run(cmd, check=False, capture_output=True, text=True, timeout=TIMEOUT_S)
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise TchemError(f"could not run {cmd[0]}: {exc}") from exc


def call(r1: str, r2: Optional[str], *, binary: str, whitelists: Optional[str]) -> TchemCall:
    """Run ``tchem`` on one sample's reads and parse what it says."""
    base = [binary]
    if whitelists:
        base += ["--whitelists", whitelists]
    base += ["--r1", r1]
    if r2:
        base += ["--r2", r2]
    proc = _run(base + ["--format", "json"])
    if proc.returncode != EXIT_OK:
        raise TchemError(f"tchem exited {proc.returncode}: {proc.stderr.strip()[:300]}")
    try:
        report = json.loads(proc.stdout)
    except ValueError as exc:
        raise TchemError(f"tchem did not write JSON: {exc}") from exc
    if not isinstance(report, dict):
        raise TchemError("tchem did not write a JSON object")
    emit = None
    if report.get("verdict") == "match":
        proc = _run(base + ["--emit", "kb"])
        # exit 3 = a match with no kb command (e.g. no single barcode + UMI): not an error here
        if proc.returncode == EXIT_OK:
            emit = proc.stdout
        elif proc.returncode != 3:
            raise TchemError(
                f"tchem --emit kb exited {proc.returncode}: {proc.stderr.strip()[:300]}"
            )
    return parse_report(report, emit)


def _slug(name: Optional[str]) -> str:
    """Lower-case letters and digits only: "Drop-seq" and "dropseq" both give "dropseq"."""
    return "".join(c for c in (name or "").lower() if c.isalnum())


_R1_GEOMETRY = re.compile(r"1\{b\[(\d+)\]u\[(\d+)\]")


def _layout_lengths(geometry: Optional[str]) -> Optional[tuple[int, int]]:
    """``(cb_len, umi_len)`` from tchem's layout geometry when R1 starts barcode then UMI."""
    m = _R1_GEOMETRY.match(geometry or "")
    return (int(m[1]), int(m[2])) if m else None


def compare(technology: Optional[str], tc: TchemCall) -> Opinion:
    """Compare ``tchem``'s call with the technology the run will use (``-x``).

    With no technology (``check-chemistry`` on a library neither ``-x`` nor the
    built-in detector can name) the call is reported as ``info`` instead.
    """
    if tc.verdict != "match":
        return Opinion("no_call", f"tchem: {tc.verdict} ({tc.reason})", tc)
    if not tc.technology:
        # No kb command (10x 5' kits, Drop-seq): compare the layout's own barcode+UMI lengths,
        # else agree by name when -x is the same chemistry.
        theirs = _layout_lengths(tc.geometry)
        if technology and theirs:
            try:
                ours = chemistry.cb_umi_geometry(technology)
            except ValueError as exc:
                return Opinion("no_call", f"geometry not comparable: {exc}", tc)
            if theirs == ours:
                return Opinion(
                    "agree", f"tchem: {tc.layout} ({tc.confidence}); same barcode+UMI geometry", tc
                )
            return Opinion(
                "disagree",
                f"-x {technology} is {ours[0]} bp barcode + {ours[1]} bp UMI but tchem reads "
                f"{tc.layout} ({tc.confidence}) as {theirs[0]} + {theirs[1]}",
                tc,
            )
        if technology and _slug(tc.layout) == _slug(technology):
            return Opinion(
                "agree", f"tchem: {tc.layout} ({tc.confidence}); same chemistry as -x by name", tc
            )
        return Opinion(
            "no_call",
            f"tchem names {tc.layout} but gives no kb technology for it, so the geometry "
            "cannot be compared",
            tc,
        )
    if not technology:
        return Opinion(
            "info",
            f"tchem: {tc.layout} ({tc.confidence}); kb -x {tc.technology}"
            + (f" -w {tc.whitelist}" if tc.whitelist else "")
            + (f" --strand {tc.strand}" if tc.strand else ""),
            tc,
        )
    try:
        theirs = chemistry.cb_umi_geometry(tc.technology)
        ours = chemistry.cb_umi_geometry(technology)
    except ValueError as exc:
        return Opinion("no_call", f"geometry not comparable: {exc}", tc)
    if theirs == ours:
        return Opinion(
            "agree", f"tchem: {tc.layout} ({tc.confidence}); same barcode+UMI geometry", tc
        )
    return Opinion(
        "disagree",
        f"-x {technology} is {ours[0]} bp barcode + {ours[1]} bp UMI but tchem reads "
        f"{tc.layout} ({tc.confidence}) as {theirs[0]} + {theirs[1]} (kb -x {tc.technology})",
        tc,
    )


def second_opinion(
    technology: Optional[str],
    r1: str,
    r2: Optional[str],
    *,
    mode: str = "auto",
    binary: Optional[str] = None,
    whitelists: Optional[str] = None,
) -> Opinion:
    """One sample's :class:`Opinion`; raises :class:`TchemError` only for ``mode == "require"``."""
    if mode not in MODES:
        raise ValueError(f"--tchem must be one of {MODES}")
    if mode == "off":
        return Opinion("unavailable", "tchem check is off")
    exe = find_binary(binary)
    if exe is None:
        given = binary or os.environ.get(ENV_BIN)
        if given:  # an explicit path that is not an executable file is a typo, not "absent"
            reason = f"tchem binary {given!r} is not an executable file"
            if mode == "require":
                raise TchemError(reason)
            return Opinion("unavailable", reason)
        if mode == "require":
            raise TchemError(
                f"--tchem require but no tchem binary was found (--tchem-bin, ${ENV_BIN}, PATH)"
            )
        return Opinion("unavailable", "tchem is not installed")
    try:
        return compare(technology, call(r1, r2, binary=exe, whitelists=find_whitelists(whitelists)))
    except TchemError as exc:
        if mode == "require":
            raise
        return Opinion("unavailable", f"tchem could not be used: {exc}")


def enforce(opinions: list[Opinion], force: bool = False) -> None:
    """Stop the run on a disagreement or a ``no_call`` unless the technology is forced.

    ``unavailable`` (not installed, off, or failed in ``auto`` mode) never stops it.
    """
    bad = [o.reason for o in opinions if o.status in ("disagree", "no_call")]
    if bad and not force:
        raise chemistry.ChemistryError(
            "tchem second opinion failed: " + "; ".join(bad) + ". Fix -x/-w, or pass -x with "
            "--force-technology to run anyway, or --tchem off to skip this check."
        )


def host_triple() -> str:
    """Return the pinned ``tchem`` release target triple for this host."""
    machine = platform.machine().lower().replace("amd64", "x86_64").replace("arm64", "aarch64")
    system = platform.system()
    if system == "Linux":
        return f"{machine}-unknown-linux-musl"
    if system == "Darwin":
        return f"{machine}-apple-darwin"
    raise ViralScanError(f"No prebuilt tchem release asset for {system} {machine}.")


def install_tchem(
    prefix: str | os.PathLike[str] | None = None,
    *,
    target: str | None = None,
) -> Path:
    """Download, verify (SHA-256), and install the pinned ``tchem`` binary into ``prefix``.

    Defaults ``prefix`` to ``$CONDA_PREFIX`` or ``sys.prefix``; installs under
    ``<prefix>/opt/tchem/`` and symlinks ``<prefix>/bin/tchem``.
    """
    chosen_target = target or host_triple()
    expected = SHA256.get(chosen_target)
    if expected is None:
        raise ViralScanError(
            f"Unsupported tchem target {chosen_target!r}; choose from {', '.join(sorted(SHA256))}."
        )
    resolved_prefix = Path(prefix or os.environ.get("CONDA_PREFIX") or sys.prefix).resolve()
    dest = resolved_prefix / "opt" / "tchem"
    asset = f"tchem-v{PINNED_VERSION}-{chosen_target}.tar.gz"
    url = f"{RELEASE_URL}/{asset}"
    with tempfile.TemporaryDirectory() as tmp:
        archive = Path(tmp) / asset
        try:
            urllib.request.urlretrieve(url, archive)  # nosec B310 - fixed pinned GitHub release URL
        except (OSError, urllib.error.URLError) as exc:
            raise ViralScanError(f"Failed to download {url}: {exc}") from exc
        got = sha256_file(archive)
        if got != expected:
            raise ViralScanError(f"{asset}: sha256 {got} does not match pinned {expected}.")
        if not hasattr(tarfile, "data_filter"):
            # Python 3.11.0-3.11.3 extract without path or link checks; do not fall back.
            raise ViralScanError(
                "Installing tchem needs tarfile.data_filter (Python 3.11.4 or newer)."
            )
        dest.mkdir(parents=True, exist_ok=True)
        try:
            with tarfile.open(archive) as tar:
                for member in tar.getmembers():
                    member.name = member.name.split("/", 1)[1] if "/" in member.name else ""
                    if member.name:
                        tar.extract(member, dest, filter="data")
        except (OSError, tarfile.TarError) as exc:
            raise ViralScanError(f"Failed to extract {asset}: {exc}") from exc
    link = resolved_prefix / "bin" / "tchem"
    try:
        link.parent.mkdir(parents=True, exist_ok=True)
        link.unlink(missing_ok=True)
        link.symlink_to(dest / "bin" / "tchem")
    except OSError as exc:
        raise ViralScanError(f"Failed to link {link}: {exc}") from exc
    return link
