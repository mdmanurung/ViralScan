"""Shared STAR helpers: gunzipped whitelist and the exit-139 Solo fallback (ANDET-09-STAR139).

Used by ``scripts/anello_align``, ``scripts/host_filter`` and ``star_hostvirus``.
Python standard library plus ``viralscan._internal.chemistry``.
"""

import gzip
import logging
import re
import shutil
import signal
import subprocess
from pathlib import Path

from viralscan._internal.chemistry import cb_umi_geometry
from viralscan._internal.utils import strip_gem_group

log = logging.getLogger(__name__)

_MAPPED_LINE = re.compile(
    r"(?:Uniquely mapped reads number|Number of reads mapped to multiple loci)\s*\|\s*(\d+)"
)

#: viralscan strand -> ``--soloStrand``. STAR's own help: ``Forward`` = "read strand same as the
#: original RNA molecule", ``Reverse`` = "opposite to the original RNA molecule". The cDNA read
#: (R2, STAR mate 1) is what is aligned, so viralscan ``forward`` (R2 sense, 10x 3', kb
#: ``--strand forward``) is ``Forward`` and ``reverse`` (R2 antisense, 10x 5' kits; forward there
#: pseudoaligns only 6.5-8.9 % of reads, F-020) is ``Reverse``.
SOLO_STRAND: dict[str, str] = {
    "forward": "Forward",
    "reverse": "Reverse",
    "unstranded": "Unstranded",
}


def solo_strand_arg(strand: str | None) -> str:
    """Map ViralScan ``--strand`` (or None -> ``Forward``) to STARsolo ``--soloStrand``."""
    if not strand:
        return "Forward"
    key = str(strand).strip().lower()
    if key not in SOLO_STRAND:
        raise ValueError(
            f"Unknown strand {strand!r}; expected one of {', '.join(sorted(SOLO_STRAND))}."
        )
    return SOLO_STRAND[key]


def starsolo_barcode_args(technology: str, whitelist: str | Path | None) -> list[str]:
    """STARsolo barcode/UMI arguments, the one builder (pure; SW-15, TOOLCHECK-01).

    ``--soloBarcodeReadLength 0`` disables STAR's check that the barcode read is
    exactly CB+UMI long. 10x 5' libraries ship a 150 bp R1 (barcode, UMI, TSO,
    then cDNA), and without it STAR aborts with "barcode read length 150 not
    equal to expected 28". *whitelist* must already be plain text; ``None`` (or an
    empty value) passes STAR's literal ``None`` (accept every barcode). Callers
    resolve a named chemistry's on-list first, so ``None`` reaches STAR only for
    Drop-seq and custom geometries.
    """
    cb_len, umi_len = cb_umi_geometry(technology)
    return [
        "--soloType",
        "CB_UMI_Simple",
        "--soloCBstart",
        "1",
        "--soloCBlen",
        str(cb_len),
        "--soloUMIstart",
        str(cb_len + 1),
        "--soloUMIlen",
        str(umi_len),
        "--soloBarcodeReadLength",
        "0",
        "--soloCBwhitelist",
        str(whitelist) if whitelist else "None",
    ]


def _is_gzip_file(path: Path) -> bool:
    if str(path).endswith(".gz"):
        return True
    try:
        with path.open("rb") as fh:
            return fh.read(2) == b"\x1f\x8b"
    except OSError:
        return False


def _plain_whitelist_needs_normalization(path: Path) -> bool:
    """True if a plain-text whitelist contains GEM suffixes (-N), CRLF, whitespace, or blanks."""
    prev_newline = True
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(1 << 20)
            if not chunk:
                break
            if b"-" in chunk or b"\r" in chunk or b" " in chunk or b"\t" in chunk:
                return True
            if (prev_newline and chunk.startswith(b"\n")) or b"\n\n" in chunk:
                return True
            prev_newline = chunk.endswith(b"\n")
    return False


def plain_whitelist(
    whitelist: str | None, work_dir: Path, name: str = "whitelist.txt"
) -> str | None:
    """Return a plain-text, bare-barcode copy of *whitelist* for STAR/bustools/kb.

    Decompresses ``.gz`` (or gzip-magic) files and strips Cell Ranger GEM-group suffixes
    (``-1``, ``-2``, ...) matching ``chemistry._barcode``, skipping blank lines and
    deduplicating while preserving order. Already-clean plain-text whitelists (and
    unmaterialized placeholder paths) are returned as-is without copying.
    """
    if not whitelist or whitelist == "None":
        return whitelist
    src = Path(whitelist)
    gzipped = _is_gzip_file(src)
    if not gzipped and (not src.is_file() or not _plain_whitelist_needs_normalization(src)):
        return whitelist
    work_dir.mkdir(parents=True, exist_ok=True)
    plain = work_dir / name
    seen: set[str] = set()
    opener = gzip.open if gzipped else open
    with opener(src, "rt", encoding="utf-8", errors="replace") as source, open(
        plain, "w", encoding="utf-8", newline="\n"
    ) as target:
        for line in source:
            bc = strip_gem_group(line.strip())
            if not bc or bc in seen:
                continue
            seen.add(bc)
            target.write(bc + "\n")
    return str(plain)


def clear_star_leftovers(work: Path) -> None:
    """Remove the scratch STAR leaves when killed; it aborts if ``_STARtmp`` exists.

    ``Solo.out`` stays: STAR overwrites it, and the cell caller reads it after a run.
    """
    for leftover in ("_STARtmp", "_STARgenome", "_STARpass1"):
        shutil.rmtree(work / leftover, ignore_errors=True)


def run_star(cmd: list[str], work: Path, cb_len: int = 12) -> None:
    """Run STAR; recover from its Solo crash on a no-whitelist run that mapped nothing.

    STAR 2.7.11b segfaults (exit 139) in the Solo step with ``--soloCBwhitelist None``
    when no read maps. The retry gives it a one-barcode dummy whitelist (``cb_len`` As,
    which must equal ``--soloCBlen``) and is accepted only if ``Log.final.out`` reports
    zero mapped reads, so no barcode is dropped from a library that has alignments. A
    retry is recorded in ``star139_fallback.txt``. *work* is the ``--outFileNamePrefix``
    directory.
    """
    clear_star_leftovers(work)
    try:
        subprocess.run(cmd, check=True)
        return
    except subprocess.CalledProcessError as exc:
        no_whitelist = (
            "--soloCBwhitelist" in cmd and cmd[cmd.index("--soloCBwhitelist") + 1] == "None"
        )
        if exc.returncode not in (139, -signal.SIGSEGV) or not no_whitelist:
            raise
    for leftover in ("_STARtmp", "_STARgenome", "_STARpass1", "Solo.out"):
        shutil.rmtree(work / leftover, ignore_errors=True)
    dummy = work / "dummy_whitelist.txt"
    dummy.write_text("A" * cb_len + "\n", encoding="utf-8")
    retry = list(cmd)
    retry[retry.index("--soloCBwhitelist") + 1] = str(dummy)
    subprocess.run(retry, check=True)
    mapped = sum(
        int(n) for n in _MAPPED_LINE.findall((work / "Log.final.out").read_text(encoding="utf-8"))
    )
    if mapped:
        raise RuntimeError(
            f"STAR exited 139 with no whitelist and the dummy-whitelist retry mapped {mapped} "
            "reads; refusing to drop barcodes"
        )
    (work / "star139_fallback.txt").write_text(
        "STAR exited 139 with --soloCBwhitelist None; retried with a dummy whitelist; "
        "zero reads mapped, so the result is empty\n",
        encoding="utf-8",
    )
    log.warning("STAR crashed with no whitelist and no mapped reads; empty result")
