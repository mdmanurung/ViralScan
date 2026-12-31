"""``viralscan fetch-sra``: resolve an accession, advise ``kb count`` parameters, download reads (PLAN FETCH-SRA-01).

Steps, in order:

1. :func:`resolve` turns an SRR/SRX/SRP/SRS/PRJ (ENA) or GSM/GSE (NCBI E-utils) accession into runs.
2. :func:`fetch_subset` pulls the first ``strand.PILOT_READS`` spots of one run per experiment.
   ENA files are streamed and cut early, so nothing is downloaded in full. SRA runs use
   ``fastq-dump -X``.
3. :func:`assign_roles` names the barcode read R1 and the cDNA read R2 from mean read length.
4. :func:`advise` runs the existing advice (:mod:`viralscan._internal.kbparams`). Anything but
   ``accepted`` refuses the fetch, so no parameter is picked silently.
5. :func:`download_run` downloads every run in full (ENA over HTTPS with the ENA md5, else
   ``prefetch`` + ``vdb-validate`` + ``fasterq-dump``). A failed run removes its partial
   FASTQs; there is no truncated fallback. Each run is checked against its experiment's
   read roles (file keys and mean read lengths) and refused on a mismatch.
6. :func:`fetch_sra` writes ``fetch_manifest.json``: run accessions, URLs, ENA md5, tool
   versions and the sha256 of each DECOMPRESSED FASTQ (never the ``.gz`` bytes).

The R1/R2 role rule (shorter read is the barcode read, reads under 26 bp are technical) and the
prefetch/validate/fasterq-dump sequence follow the approach of scRecounter (Arc Institute, MIT).
No scRecounter code is copied.

Limits: a failed multi-run fetch removes the files of every run it had finished in that
attempt (no resume); a rerun downloads all runs again. FASTQs of an earlier finished fetch
that ``--force`` is replacing are set aside first and put back when the new fetch fails.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import importlib.metadata
import io
import json
import logging
import os
import re
import shlex
import shutil
import subprocess
import tempfile
import time
import zlib
from collections.abc import Callable, Iterable
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Optional

import requests

from viralscan._internal import kbparams, strand
from viralscan._internal.contract import SCHEMA_VERSION
from viralscan.errors import ViralScanError

log = logging.getLogger("viralscan")

ENA_FILEREPORT = "https://www.ebi.ac.uk/ena/portal/api/filereport"
ENA_FIELDS = (
    "run_accession,experiment_accession,sample_accession,study_accession,fastq_ftp,fastq_md5,"
    "fastq_bytes,read_count,base_count,library_layout,instrument_platform,scientific_name"
)
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
SRA_TOOLS = ("prefetch", "vdb-validate", "fasterq-dump", "fastq-dump")
#: A read file whose mean length is below this is a technical (index) read.
MIN_BIOLOGICAL_READ_LEN = 26
RETRIES = 3
#: Free space must reach this multiple of the expected download before temp files are written.
SPACE_FACTOR = 3
MANIFEST = "fetch_manifest.json"

_ENA_ACCESSION = re.compile(r"^([SED]R[RXPS]\d{6,}|PRJ[EDN][A-Z]\d+|SAM[NED]A?\d+)$")
_GEO_ACCESSION = re.compile(r"^(GSM|GSE)\d+$")
_RUN_ID = re.compile(r"^[SED]RR\d+$")
_EXPERIMENT_ID = re.compile(r"^[SED]RX\d+$")
_FILE_KEY = re.compile(r"_(\d)\.f(?:ast)?q(?:\.gz)?$")


class SraError(ViralScanError, RuntimeError):
    """An accession cannot be resolved, advised on or downloaded."""


@dataclass
class RunRecord:
    run: str
    experiment: str = ""
    sample: str = ""
    study: str = ""
    urls: list[str] = field(default_factory=list)  # https URLs, ENA file order
    md5: list[str] = field(default_factory=list)
    bytes: list[int] = field(default_factory=list)
    read_count: Optional[int] = None  # spots
    base_count: Optional[int] = None
    layout: str = ""
    platform: str = ""
    organism: str = ""
    sra_size_bytes: Optional[int] = None  # NCBI size_MB, only for runs without an ENA FASTQ

    @property
    def has_ena_fastq(self) -> bool:
        return bool(self.urls)

    @property
    def expected_bytes(self) -> int:
        """Compressed FASTQ bytes from ENA, else the SRA object size, else a base-count guess."""
        if self.bytes:
            return sum(self.bytes)
        if self.sra_size_bytes:
            return self.sra_size_bytes
        return (self.base_count or 0) // 2


# --------------------------------------------------------------------------------------
# Parsing (pure)
# --------------------------------------------------------------------------------------


def _int(text: Optional[str]) -> Optional[int]:
    text = (text or "").strip()
    return int(text) if text.isdigit() else None


def _checked_ids(run: str, experiment: str) -> None:
    """Refuse ids that could escape a path or reach a command line."""
    if not _RUN_ID.match(run) or (experiment and not _EXPERIMENT_ID.match(experiment)):
        raise SraError(f"unexpected run or experiment accession {run!r} / {experiment!r}")


def _https(url: str) -> str:
    clean = url.strip()
    if clean.startswith("https://"):
        return clean
    if clean.startswith("http://"):
        return "https://" + clean[len("http://") :]
    if clean.startswith("ftp://"):
        return "https://" + clean[len("ftp://") :]
    return f"https://{clean}"


def parse_ena_filereport(text: str) -> list[RunRecord]:
    """Runs from an ENA portal ``filereport`` TSV (``result=read_run``)."""
    runs = []
    for row in csv.DictReader(io.StringIO(text), delimiter="\t"):
        if not (row.get("run_accession") or "").strip():
            continue
        _checked_ids(row["run_accession"].strip(), (row.get("experiment_accession") or "").strip())
        urls = [_https(u) for u in (row.get("fastq_ftp") or "").split(";") if u]
        md5 = [m for m in (row.get("fastq_md5") or "").split(";") if m]
        sizes = [int(b) for b in (row.get("fastq_bytes") or "").split(";") if b.isdigit()]
        if urls and not (len(urls) == len(md5) == len(sizes)):
            raise SraError(
                f"ENA lists {len(urls)} FASTQ URLs but {len(md5)} md5 and {len(sizes)} sizes "
                f"for {row['run_accession']}"
            )
        runs.append(
            RunRecord(
                run=row["run_accession"].strip(),
                experiment=(row.get("experiment_accession") or "").strip(),
                sample=(row.get("sample_accession") or "").strip(),
                study=(row.get("study_accession") or "").strip(),
                urls=urls,
                md5=md5,
                bytes=sizes,
                read_count=_int(row.get("read_count")),
                base_count=_int(row.get("base_count")),
                layout=(row.get("library_layout") or "").strip(),
                platform=(row.get("instrument_platform") or "").strip(),
                organism=(row.get("scientific_name") or "").strip(),
            )
        )
    return runs


def parse_runinfo(text: str) -> list[RunRecord]:
    """Runs from an NCBI ``efetch db=sra rettype=runinfo`` CSV (no FASTQ URLs)."""
    runs = []
    for row in csv.DictReader(io.StringIO(text)):
        run = (row.get("Run") or "").strip()
        if not run:
            continue
        _checked_ids(run, (row.get("Experiment") or "").strip())
        size_mb = _int(row.get("size_MB"))
        runs.append(
            RunRecord(
                run=run,
                experiment=(row.get("Experiment") or "").strip(),
                sample=(row.get("Sample") or "").strip(),
                study=(row.get("SRAStudy") or "").strip(),
                read_count=_int(row.get("spots")),
                base_count=_int(row.get("bases")),
                layout=(row.get("LibraryLayout") or "").strip(),
                platform=(row.get("Platform") or "").strip(),
                organism=(row.get("ScientificName") or "").strip(),
                sra_size_bytes=size_mb * 1_000_000 if size_mb else None,
            )
        )
    return runs


def parse_esearch_ids(payload: dict[str, Any]) -> list[str]:
    """Ids of an esearch answer; refuse when the hit count exceeds the ids returned."""
    result = payload.get("esearchresult", {})
    ids = [str(i) for i in result.get("idlist", [])]
    count = _int(str(result.get("count", "")))
    if count is not None and count > len(ids):
        raise SraError(
            f"NCBI lists {count} SRA records but returned {len(ids)}; the result would be "
            "truncated. Fetch a narrower accession (one SRX or SRR at a time)"
        )
    return ids


# --------------------------------------------------------------------------------------
# Resolve (network)
# --------------------------------------------------------------------------------------


def _get_text(url: str, params: dict[str, str], sleep: Callable[[float], None] = time.sleep) -> str:
    """GET with 3 retries and backoff on network errors, 429 and 5xx."""
    if url.startswith(EUTILS):
        from viralscan._internal.scripts.ncbi_fetch import _throttle, redact_key

        key = os.environ.get("NCBI_API_KEY", "").strip()
        if key:
            params = {**params, "api_key": key}
        params = {**params, "tool": "ViralScan"}
    last = ""
    for attempt in range(RETRIES + 1):
        if url.startswith(EUTILS):
            _throttle(params.get("api_key"))
        try:
            resp = requests.get(url, params=params, timeout=60)
        except requests.RequestException as exc:  # str(exc) carries the URL and any key
            last = f"network error ({type(exc).__name__})"
        else:
            if resp.status_code == 200:
                return resp.text
            if resp.status_code not in (429, 500, 502, 503, 504):
                body = resp.text
                if url.startswith(EUTILS):
                    body = redact_key(body, params.get("api_key"))
                raise SraError(f"{url} answered HTTP {resp.status_code}: {body[:200]}")
            last = f"HTTP {resp.status_code}"
        if attempt < RETRIES:
            sleep(2**attempt)
    raise SraError(f"{url} failed after {RETRIES} retries: {last}")


def _ena_runs(accession: str, get_text: Callable[..., str]) -> list[RunRecord]:
    text = get_text(
        ENA_FILEREPORT,
        {"accession": accession, "result": "read_run", "fields": ENA_FIELDS, "format": "tsv"},
    )
    return parse_ena_filereport(text)


def resolve(accession: str, get_text: Callable[..., str] = _get_text) -> list[RunRecord]:
    """Runs of an accession, sorted by run accession.

    SRR/ERR/DRR, SRX, SRP, SRS, PRJ and SAMN go to ENA. GSM and GSE go to NCBI E-utils
    (run list), then each run is described by ENA; a run ENA does not hold keeps its NCBI record.
    """
    accession = accession.strip()
    if _ENA_ACCESSION.match(accession):
        runs = _ena_runs(accession, get_text)
    elif _GEO_ACCESSION.match(accession):
        found = json.loads(
            get_text(
                EUTILS + "esearch.fcgi",
                {"db": "sra", "term": accession, "retmax": "500", "retmode": "json"},
            )
        )
        ids = parse_esearch_ids(found)
        if not ids:
            raise SraError(f"NCBI SRA has no runs for {accession}")
        info = parse_runinfo(
            get_text(
                EUTILS + "efetch.fcgi",
                {"db": "sra", "id": ",".join(ids), "rettype": "runinfo", "retmode": "text"},
            )
        )
        runs = []
        for rec in info:
            ena = _ena_runs(rec.run, get_text)
            runs.append(ena[0] if ena else rec)
    else:
        raise SraError(
            f"{accession!r} is not a supported accession (SRR/ERR/DRR, SRX, SRP, SRS, PRJ, SAMN, GSM, GSE)"
        )
    if not runs:
        raise SraError(f"no runs found for {accession}")
    return sorted(runs, key=lambda r: r.run)


def check_size_cap(runs: list[RunRecord], max_sra_gb: Optional[float]) -> int:
    """Total expected bytes; refuse when ``max_sra_gb`` is set and exceeded."""
    total = sum(r.expected_bytes for r in runs)
    if max_sra_gb is not None and total > max_sra_gb * 1e9:
        raise SraError(
            f"expected download {total / 1e9:.1f} GB exceeds --max-sra-gb {max_sra_gb:g} "
            f"({len(runs)} run(s)); raise the cap or fetch a single run"
        )
    return total


def check_free_space(
    path: Path, needed_bytes: int, *, label: str, force: bool, factor: float = 1.0
) -> None:
    free = shutil.disk_usage(path).free
    if free < factor * needed_bytes and not force:
        raise SraError(
            f"{label} {path} has {free / 1e9:.1f} GB free; need {factor:g} x "
            f"{needed_bytes / 1e9:.1f} GB. Free space, pick another --tmp-dir, or pass --force"
        )


# --------------------------------------------------------------------------------------
# Subset
# --------------------------------------------------------------------------------------


def file_key(name: str) -> str:
    """The read-file suffix (``1``, ``2``, ``3``) of ``SRR_1.fastq.gz``; ``0`` when unnumbered."""
    found = _FILE_KEY.search(name)
    return found.group(1) if found else "0"


def _cut_after_lines(chunk: bytes, k: int) -> bytes:
    pos = -1
    for _ in range(k):
        pos = chunk.find(b"\n", pos + 1)
    return chunk[: pos + 1]


def stream_head(url: str, dest: Path, n_spots: int, get: Callable[..., Any] = requests.get) -> int:
    """Write the first ``n_spots`` records of a remote ``.fastq.gz`` to ``dest`` as plain FASTQ.

    The connection closes once enough lines arrive, so a large file is never downloaded in full.
    Supports both single-member gzip and multi-member / BGZF ``.fastq.gz`` streams (ARM-4).
    """
    need = 4 * n_spots
    inflater = zlib.decompressobj(16 + zlib.MAX_WBITS)
    seen = 0
    with get(url, stream=True, timeout=60) as resp, open(dest, "wb") as out:
        if resp.status_code != 200:
            raise SraError(f"{url} answered HTTP {resp.status_code}")
        for raw in resp.iter_content(1 << 16):
            buf = raw
            while buf and seen < need:
                chunk = inflater.decompress(buf)
                if chunk:
                    lines = chunk.count(b"\n")
                    if seen + lines >= need:
                        out.write(_cut_after_lines(chunk, need - seen))
                        seen = need
                        break
                    out.write(chunk)
                    seen += lines
                if inflater.eof:
                    buf = inflater.unused_data
                    inflater = zlib.decompressobj(16 + zlib.MAX_WBITS)
                else:
                    break
            if seen >= need:
                break
    return seen // 4


def mean_read_length(path: Path) -> float:
    total = n = 0
    with open(path, "rb") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                total += len(line.rstrip(b"\r\n"))
                n += 1
    if n == 0:
        raise SraError(f"{path} holds no reads")
    return total / n


@dataclass
class Roles:
    r1: str
    r2: str
    technical: list[str]
    mean_lengths: dict[str, float]
    basis: str

    def as_block(self) -> dict[str, Any]:
        return asdict(self)


def assign_roles(lengths: dict[str, float], min_len: int = MIN_BIOLOGICAL_READ_LEN) -> Roles:
    """Name the barcode read R1 and the cDNA read R2 from mean read length.

    With more than two files, those under ``min_len`` bp are technical (index) reads and must
    leave exactly two. With two files of the same length the file order (``_1`` is R1) decides
    and the basis says so; the chemistry check then confirms it, because a wrong R1 matches no
    on-list. Fewer than two files (single-end) is refused.
    """
    if len(lengths) < 2:
        raise SraError("single-end run: ViralScan needs a barcode read and a cDNA read")
    ordered = sorted(lengths.items(), key=lambda kv: (kv[1], kv[0]))
    technical: list[str] = []
    keep = ordered
    if len(ordered) > 2:
        keep = [kv for kv in ordered if kv[1] >= min_len]
        technical = [k for k, v in ordered if v < min_len]
        if len(keep) != 2:
            raise SraError(
                f"cannot assign R1/R2: {len(ordered)} read files with mean lengths "
                f"{ {k: round(v, 1) for k, v in lengths.items()} } leave {len(keep)} biological reads "
                f"(need 2 of at least {min_len} bp)"
            )
    (k1, l1), (k2, l2) = keep
    basis = "mean read length (shorter is R1)"
    if abs(l2 - l1) < 1.0:
        k1, k2 = sorted((k1, k2))
        basis = "file order (equal mean read length)"
    return Roles(k1, k2, technical, {k: round(v, 2) for k, v in lengths.items()}, basis)


def _versions(tools: Iterable[str]) -> dict[str, Optional[str]]:
    out: dict[str, Optional[str]] = {}
    for tool in tools:
        exe = shutil.which(tool)
        if exe is None:
            out[tool] = None
            continue
        try:
            text = subprocess.run(
                [exe, "--version"], capture_output=True, text=True, timeout=30, check=False
            )
            found = re.search(r"(\d+\.\d+\.\d+)", text.stdout + text.stderr)
            out[tool] = found.group(1) if found else "unknown"
        except (OSError, subprocess.SubprocessError):
            out[tool] = "unknown"
    return out


def _run_tool(cmd: list[str]) -> None:
    from viralscan._internal.run_safety import run_in_group

    try:
        run_in_group(cmd, capture_output=True)
    except subprocess.CalledProcessError as exc:
        tail = (exc.stderr or b"").decode(errors="replace").strip().splitlines()[-1:]
        raise SraError(
            f"{cmd[0]} exited {exc.returncode}" + (f": {tail[0]}" if tail else "")
        ) from exc
    except OSError as exc:
        raise SraError(f"{cmd[0]} could not run: {exc}") from exc


def fetch_subset(
    rec: RunRecord,
    dest: Path,
    n_spots: int = strand.PILOT_READS,
    *,
    stream: Callable[..., int] = stream_head,
    tool: Callable[[list[str]], None] = _run_tool,
) -> dict[str, Path]:
    """The first ``n_spots`` of ``rec`` as plain FASTQ files in ``dest``, keyed by file suffix."""
    dest.mkdir(parents=True, exist_ok=True)
    if rec.has_ena_fastq:
        files: dict[str, Path] = {}
        for url in rec.urls:
            key = file_key(url)
            path = dest / f"{rec.run}_{key}.fastq"
            got = stream(url, path, n_spots)
            if got == 0:
                raise SraError(f"{url} gave no reads")
            files[key] = path
        return files
    tool(
        [
            "fastq-dump",
            "--split-files",
            "--include-technical",
            "-X",
            str(n_spots),
            "--outdir",
            str(dest),
            rec.run,
        ]  # fmt: skip
    )
    files = {file_key(p.name): p for p in sorted(dest.glob(f"{rec.run}_*.fastq"))}
    if not files:
        raise SraError(f"fastq-dump wrote no FASTQ for {rec.run}")
    return files


# --------------------------------------------------------------------------------------
# Advice
# --------------------------------------------------------------------------------------

_UNSUPPORTED = re.compile(r"multiome|gem-?x.{0,12}5", re.IGNORECASE)


def advise(
    r1: Path,
    r2: Path,
    *,
    index: Optional[str],
    t2g: Optional[str],
    cores: int = 4,
    tchem_mode: str = "auto",
    tchem_bin: Optional[str] = None,
    tchem_whitelists: Optional[str] = None,
) -> tuple[kbparams.KbRecommendation, bool]:
    """``(advice, pilot_ran)`` for one subset. The strand pilot needs ``index`` and ``t2g``."""
    kwargs: dict[str, Any] = {
        "tchem_mode": tchem_mode,
        "tchem_bin": tchem_bin,
        "tchem_whitelists": tchem_whitelists,
    }
    rec = kbparams.recommend_kb_parameters(str(r1), str(r2), **kwargs)
    technology = rec.technology
    if technology.value is None or technology.status == kbparams.CONFLICT:
        return rec, False
    if not (index and t2g):
        return rec, False
    wl = rec.whitelist.value or None
    rates = strand.run_pilot(str(r1), str(r2), index, t2g, technology.value, wl, cores)
    return kbparams.recommend_kb_parameters(str(r1), str(r2), pilot_rates=rates, **kwargs), True


def refusal_reasons(rec: kbparams.KbRecommendation, pilot_ran: bool) -> list[str]:
    """Why the advice cannot be used as is; empty when every parameter is ``accepted``."""
    reasons = []
    for name in ("technology", "whitelist", "strand"):
        p = getattr(rec, name)
        if p.status != kbparams.ACCEPTED:
            reasons.append(f"{name} is {p.status}: {'; '.join(p.notes)}")
    text = " ".join(
        str((rec.evidence.get("tchem") or {}).get("call") or "") + " ".join(rec.technology.notes)
    )
    if _UNSUPPORTED.search(text):
        reasons.append(
            "this chemistry (GEM-X 5' or Multiome) has no kb-bundled on-list; fetch the reads "
            "another way and pass your own -w to `viralscan run`"
        )
    elif rec.technology.value is None:
        reasons.append(
            "no chemistry with a kb-bundled on-list matched (GEM-X 5' and Multiome are not "
            "supported here); pass your own -w to `viralscan run` if you know the chemistry"
        )
    if not pilot_ran:
        reasons.append("strand needs a kallisto index: pass -i/--index and -t/--transcripts")
    return reasons


# --------------------------------------------------------------------------------------
# Full download
# --------------------------------------------------------------------------------------


def sha256_decompressed(path: Path) -> tuple[str, int]:
    """``(sha256 of the decompressed bytes, line count)``; plain files are read as they are."""
    from viralscan._internal.utils import open_maybe_gzip

    digest = hashlib.sha256()
    lines = 0
    with open_maybe_gzip(path, "rb") as fh:
        while chunk := fh.read(1 << 20):
            digest.update(chunk)
            lines += chunk.count(b"\n")
    return digest.hexdigest(), lines


def _download_file(
    url: str,
    dest: Path,
    md5: str,
    *,
    get: Callable[..., Any] = requests.get,
    sleep: Callable[[float], None] = time.sleep,
) -> None:
    """Download ``url`` to ``dest`` and check the ENA md5; 3 retries with backoff."""
    last = ""
    part = dest.with_name(dest.name + ".part")
    for attempt in range(RETRIES + 1):
        try:
            digest = hashlib.md5(usedforsecurity=False)  # noqa: S324 (ENA publishes md5)
            with get(url, stream=True, timeout=60) as resp, open(part, "wb") as out:
                if resp.status_code != 200:
                    last = f"HTTP {resp.status_code}"
                    if resp.status_code not in (429, 500, 502, 503, 504):
                        part.unlink(missing_ok=True)
                        raise SraError(f"download of {url} failed: {last} (not retried)")
                else:
                    for chunk in resp.iter_content(1 << 20):
                        digest.update(chunk)
                        out.write(chunk)
                    if digest.hexdigest() == md5.strip().lower():
                        part.replace(dest)
                        return
                    last = f"md5 {digest.hexdigest()} differs from ENA {md5}"
        except requests.RequestException as exc:
            last = f"network error ({type(exc).__name__})"
        part.unlink(missing_ok=True)
        if attempt < RETRIES:
            sleep(2**attempt * 5)
    part.unlink(missing_ok=True)
    raise SraError(f"download of {url} failed after {RETRIES} retries: {last}")


def _gzip_to(src: Path, dest: Path) -> None:
    """Gzip ``src`` to ``dest`` with a fixed timestamp, then delete ``src``."""
    with open(src, "rb") as fin, open(dest, "wb") as raw:
        with gzip.GzipFile(fileobj=raw, mode="wb", mtime=0, filename="") as out:
            shutil.copyfileobj(fin, out, 1 << 20)
    src.unlink()


def _file_record(path: Path, role: str, source: str, **extra: Any) -> dict[str, Any]:
    sha, lines = sha256_decompressed(path)
    return {
        "role": role,
        "path": str(path),
        "source": source,
        "compressed_bytes": path.stat().st_size,
        "sha256_decompressed": sha,
        "n_spots": lines // 4,
        **extra,
    }


def download_run(
    rec: RunRecord,
    roles: Roles,
    run_dir: Path,
    tmp_root: Path,
    *,
    download: Callable[..., None] = _download_file,
    tool: Callable[[list[str]], None] = _run_tool,
    sleep: Callable[[float], None] = time.sleep,
) -> list[dict[str, Any]]:
    """:func:`_download_run` with file-system errors reported as :class:`SraError`."""
    try:
        return _download_run(rec, roles, run_dir, tmp_root, download, tool, sleep)
    except OSError as exc:
        raise SraError(f"{rec.run}: {type(exc).__name__}: {exc}") from exc


def _download_run(
    rec: RunRecord,
    roles: Roles,
    run_dir: Path,
    tmp_root: Path,
    download: Callable[..., None],
    tool: Callable[[list[str]], None],
    sleep: Callable[[float], None],
) -> list[dict[str, Any]]:
    """Download one run in full into ``run_dir/fastq`` and return its file records.

    ENA first; if ENA has no FASTQ, or its download fails after the retries, the SRA Toolkit
    route. If that fails too the run's files are removed and :class:`SraError` is raised: there
    is no truncated result.
    """
    fastq = run_dir / "fastq"
    fastq.mkdir(parents=True, exist_ok=True)
    created: list[Path] = []
    names = {
        roles.r1: "R1",
        roles.r2: "R2",
        **{k: f"I{i + 1}" for i, k in enumerate(roles.technical)},
    }
    try:
        if rec.has_ena_fastq:
            try:
                return _from_ena(rec, names, fastq, created, download, sleep, roles)
            except (SraError, OSError) as exc:
                for p in created:
                    p.unlink(missing_ok=True)
                created.clear()
                log.warning("ENA download of %s failed (%s); trying the SRA Toolkit", rec.run, exc)
                _need_sra_tools(f"ENA failed for {rec.run}: {exc}")
        return _from_sra(rec, names, fastq, tmp_root, created, tool, roles)
    except BaseException:
        for p in created:
            p.unlink(missing_ok=True)
        for p in fastq.glob("*.part"):
            p.unlink(missing_ok=True)
        raise


def _need_sra_tools(why: str) -> None:
    from viralscan._internal.validation import missing_tools

    missing = missing_tools(SRA_TOOLS)
    if missing:
        raise SraError(f"{why}; the SRA Toolkit route needs {', '.join(missing)} on PATH")


def _from_ena(
    rec: RunRecord,
    names: dict[str, str],
    fastq: Path,
    created: list[Path],
    download: Callable[..., None],
    sleep: Callable[[float], None],
    roles: Roles,
) -> list[dict[str, Any]]:
    keys = {file_key(u) for u in rec.urls}
    if keys != set(names):
        raise SraError(
            f"{rec.run} has read files {sorted(keys)} but its experiment has {sorted(names)}"
        )
    records = []
    for url, md5 in zip(rec.urls, rec.md5, strict=True):
        role = names[file_key(url)]
        dest = fastq / f"{rec.run}_{role}.fastq.gz"
        created.append(dest)
        download(url, dest, md5, sleep=sleep)
        records.append(_file_record(dest, role, "ena", url=url, ena_md5=md5))
    _check_spots(rec, records, exact=True)
    _check_roles(rec, records, names, roles)
    return records


def _from_sra(
    rec: RunRecord,
    names: dict[str, str],
    fastq: Path,
    tmp_root: Path,
    created: list[Path],
    tool: Callable[[list[str]], None],
    roles: Roles,
) -> list[dict[str, Any]]:
    _need_sra_tools(f"{rec.run} has no usable ENA FASTQ")
    with tempfile.TemporaryDirectory(prefix=f"viralscan_{rec.run}_", dir=tmp_root) as tmp:
        work = Path(tmp)
        tool(["prefetch", "--max-size", "u", "-O", str(work), rec.run])
        sra = work / rec.run / f"{rec.run}.sra"
        if not sra.exists():
            sra = next(work.rglob(f"{rec.run}.sra*"), sra)
        tool(["vdb-validate", str(sra)])
        out = work / "fastq"
        tool(["fasterq-dump", "--split-files", "--include-technical", "--temp", str(work),
              "--outdir", str(out), str(sra)])  # fmt: skip
        found = {file_key(p.name): p for p in sorted(out.glob("*.fastq"))}
        if set(found) != set(names):
            raise SraError(
                f"fasterq-dump wrote read files {sorted(found)} for {rec.run}; "
                f"its experiment has {sorted(names)}"
            )
        records = []
        for key, src in found.items():
            role = names.get(key)
            if role is None:
                raise SraError(f"fasterq-dump wrote an unexpected file {src.name} for {rec.run}")
            dest = fastq / f"{rec.run}_{role}.fastq.gz"
            created.append(dest)
            _gzip_to(src, dest)
            records.append(_file_record(dest, role, "sra-toolkit", accession=rec.run))
    _check_spots(rec, records, exact=False)
    _check_roles(rec, records, names, roles)
    return records


def _head_mean_length(path: Path, n_spots: int = strand.PILOT_READS) -> float:
    """Mean read length of the first ``n_spots`` reads of a (gzipped) FASTQ."""
    total = n = 0
    with gzip.open(path, "rb") as fh:
        for i, line in enumerate(fh):
            if i >= 4 * n_spots:
                break
            if i % 4 == 1:
                total += len(line.rstrip(b"\r\n"))
                n += 1
    if n == 0:
        raise SraError(f"{path} holds no reads")
    return total / n


def _check_roles(
    rec: RunRecord, records: list[dict[str, Any]], names: dict[str, str], roles: Roles
) -> None:
    """The run's own read lengths must give the roles its experiment's subset gave."""
    key_of = {role: key for key, role in names.items()}
    lengths = {key_of[r["role"]]: _head_mean_length(Path(r["path"])) for r in records}
    mine = assign_roles(lengths)
    if (mine.r1, mine.r2, sorted(mine.technical)) != (
        roles.r1,
        roles.r2,
        sorted(roles.technical),
    ):
        raise SraError(
            f"{rec.run} has mean read lengths {mine.mean_lengths} but its experiment's "
            f"roles came from {roles.mean_lengths}; refusing to name R1/R2 for it"
        )


def _check_spots(rec: RunRecord, records: list[dict[str, Any]], *, exact: bool) -> None:
    """A file with fewer reads than the archive lists is a truncated download."""
    if rec.read_count is None:
        return
    for r in records:
        short = r["n_spots"] < rec.read_count
        if short or (exact and r["n_spots"] != rec.read_count):
            raise SraError(
                f"{r['path']} has {r['n_spots']} reads; the archive lists {rec.read_count}"
            )


# --------------------------------------------------------------------------------------
# Command
# --------------------------------------------------------------------------------------


def run_command(
    run_files: list[dict[str, Any]],
    rec: kbparams.KbRecommendation,
    index: str,
    t2g: str,
    experiments: Optional[dict[str, list[str]]] = None,
) -> str:
    """One ``viralscan run`` line per experiment.

    ``experiments`` maps experiment to run accessions; without it all files form one line.
    When an experiment has multiple runs, comma-separated ``--r1``/``--r2`` quantifies each
    run as its own sample directory under ``<output-dir>/<exp>/``; concatenate lane FASTQs
    first if multiple SRRs are sequencing lanes of one single-cell library.
    Paths are shell-quoted. ``<output-dir>`` is a placeholder the reader replaces.
    """
    groups = experiments or {"": sorted({f.get("run", "") for f in run_files})}
    lines = []
    for exp, members in groups.items():
        mine = [f for f in run_files if f.get("run", "") in members]
        r1 = ",".join(f["path"] for f in mine if f["role"] == "R1")
        r2 = ",".join(f["path"] for f in mine if f["role"] == "R2")
        out = f"<output-dir>/{exp}" if len(groups) > 1 else "<output-dir>"
        parts = [
            "viralscan run",
            f"-i {shlex.quote(index)}",
            f"-t {shlex.quote(t2g)}",
            f"-o {out}",
            f"--r1 {shlex.quote(r1)}",
            f"--r2 {shlex.quote(r2)}",
            f"-x {shlex.quote(str(rec.technology.value))}",
            f"--strand {shlex.quote(str(rec.strand.value))}",
        ]
        # run derives kb's on-list (or none, for Drop-seq) from -x; only a real list path is passed
        if rec.whitelist.value not in (None, "", "None"):
            parts.append(f"-w {shlex.quote(str(rec.whitelist.value))}")
        lines.append(" ".join(parts))
    return "\n".join(lines)


def _old_status(manifest: Path) -> Optional[str]:
    """Status recorded in an earlier ``fetch_manifest.json``; None if there is none."""
    if not manifest.exists():
        return None
    try:
        status: Optional[str] = json.loads(manifest.read_text(encoding="utf-8")).get("status")
    except (ValueError, AttributeError, OSError) as exc:
        raise SraError(
            f"{manifest} cannot be read ({type(exc).__name__}); delete it or use another --output"
        ) from exc
    return status


def _set_aside(outdir: Path, runs: list[RunRecord], stash: Path) -> list[str]:
    """Move each run's existing ``fastq`` dir into ``stash``; return the runs moved."""
    moved = []
    for r in runs:
        src = outdir / r.run / "fastq"
        if src.is_dir() and any(src.iterdir()):
            (stash / r.run).parent.mkdir(parents=True, exist_ok=True)
            src.rename(stash / r.run)
            moved.append(r.run)
    return moved


def _put_back(outdir: Path, stash: Path, moved: list[str]) -> None:
    """Undo :func:`_set_aside` after a failed fetch; the failed attempt's leftovers go."""
    for run in moved:
        now = outdir / run / "fastq"
        if now.exists():
            shutil.rmtree(now)
        (stash / run).rename(now)
    shutil.rmtree(stash, ignore_errors=True)


def fetch_sra(
    accession: str,
    outdir: Path,
    *,
    index: Optional[str] = None,
    t2g: Optional[str] = None,
    cores: int = 4,
    max_sra_gb: Optional[float] = None,
    tmp_dir: Optional[Path] = None,
    force: bool = False,
    subset_spots: int = strand.PILOT_READS,
    tchem_mode: str = "auto",
    tchem_bin: Optional[str] = None,
    tchem_whitelists: Optional[str] = None,
    resolver: Callable[[str], list[RunRecord]] = resolve,
    subsetter: Callable[..., dict[str, Path]] = fetch_subset,
    downloader: Callable[..., list[dict[str, Any]]] = download_run,
) -> dict[str, Any]:
    """Resolve, advise, download and record. Returns the manifest (also written to disk).

    Raises :class:`SraError` on a refusal or failure. A refusal still writes the manifest
    with ``status`` ``refused`` and the advice, so the reason is on disk.
    """
    from viralscan import __version__
    from viralscan._internal.run_safety import RunSafetyError, refuse_primary_tree
    from viralscan._internal.validation import missing_tools, require_schema_valid

    outdir = Path(outdir).resolve()
    try:
        refuse_primary_tree(outdir)
    except RunSafetyError as exc:
        raise SraError(str(exc)) from exc
    tmp_root = Path(tmp_dir or os.environ.get("TMPDIR") or tempfile.gettempdir())
    runs = resolver(accession)
    expected = check_size_cap(runs, max_sra_gb)
    needs_sra = [r.run for r in runs if not r.has_ena_fastq]
    if needs_sra and (missing := missing_tools(SRA_TOOLS)):
        raise SraError(
            f"{', '.join(needs_sra)} need the SRA Toolkit; missing on PATH: {', '.join(missing)}"
        )
    outdir.mkdir(parents=True, exist_ok=True)
    old = outdir / MANIFEST
    old_status = _old_status(old)
    if old_status == "complete" and not force:
        raise SraError(f"{old} records a finished fetch; pass --force to fetch again")
    check_free_space(outdir, expected, label="output directory", force=force)
    if needs_sra:
        tmp_root.mkdir(parents=True, exist_ok=True)
        check_free_space(
            tmp_root, expected, label="temp directory", force=force, factor=SPACE_FACTOR
        )

    manifest: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "viralscan_version": __version__,
        "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "accession": accession,
        "status": "refused",
        "refusal": [],
        "runs": [asdict(r) for r in runs],
        "experiments": {},
        "subset": {"spots": subset_spots, "samples": {}},
        "advice": {},
        "files": [],
        "tool_versions": {},
        "run_command": None,
        "settings": {
            "max_sra_gb": max_sra_gb,
            "tmp_dir": str(tmp_root),
            "index": index,
            "t2g": t2g,
        },
    }
    for r in runs:
        manifest["experiments"].setdefault(r.experiment or r.run, []).append(r.run)

    # A refusal must not overwrite the manifest of an earlier finished fetch (--force).
    kept_old = old_status == "complete"

    def write(name: str = MANIFEST) -> None:
        require_schema_valid(manifest, "fetch_manifest.schema.json", outdir / name)
        part = outdir / (name + ".part")
        part.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        part.replace(outdir / name)

    # Advice: one subset per experiment; every experiment must give the same parameters.
    chosen: Optional[kbparams.KbRecommendation] = None
    roles_by_exp: dict[str, Roles] = {}
    tmp_root.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="viralscan_fetch_sra_", dir=tmp_root) as scratch:
        for exp, members in manifest["experiments"].items():
            rec0 = next(r for r in runs if r.run == members[0])
            files = subsetter(rec0, Path(scratch) / exp, subset_spots)
            roles = assign_roles({k: mean_read_length(p) for k, p in files.items()})
            roles_by_exp[exp] = roles
            log.info(
                "%s: R1 is file _%s, R2 is file _%s (%s)", exp, roles.r1, roles.r2, roles.basis
            )
            rec, pilot_ran = advise(
                files[roles.r1], files[roles.r2], index=index, t2g=t2g, cores=cores,
                tchem_mode=tchem_mode, tchem_bin=tchem_bin, tchem_whitelists=tchem_whitelists,
            )  # fmt: skip
            manifest["subset"]["samples"][exp] = {"run": rec0.run, "roles": roles.as_block()}
            manifest["advice"][exp] = rec.as_block()
            reasons = refusal_reasons(rec, pilot_ran)
            if not reasons and chosen is not None and rec.kb_args() != chosen.kb_args():
                reasons = [
                    f"{exp} gets {rec.kb_args()} but an earlier experiment got {chosen.kb_args()}"
                ]
            if reasons:
                manifest["refusal"] = [f"{exp}: {x}" for x in reasons]
                write("fetch_manifest.refused.json" if kept_old else MANIFEST)
                raise SraError("refusing to download: " + " | ".join(manifest["refusal"]))
            chosen = rec

    assert chosen is not None
    # Full download. FASTQs of an earlier fetch are set aside and put back on failure.
    stash = outdir / ".fetch_previous"
    if stash.exists():
        raise SraError(
            f"{stash} is left from an interrupted fetch; move its contents back or delete it"
        )
    if not force:
        held = [r.run for r in runs if any((outdir / r.run / "fastq").glob("*"))]
        if held:
            raise SraError(
                f"{outdir}/{held[0]}/fastq already holds files; "
                "use a new --output or pass --force to replace them"
            )
    moved = _set_aside(outdir, runs, stash)
    done: list[Path] = []
    try:
        for r in runs:
            got = downloader(r, roles_by_exp[r.experiment or r.run], outdir / r.run, tmp_root)
            done.extend(Path(f["path"]) for f in got)
            manifest["files"].extend({"run": r.run, **f} for f in got)
        manifest["status"] = "complete"
        manifest["refusal"] = []
        manifest["tool_versions"] = _versions(
            ("kb", "kallisto", "prefetch", "fasterq-dump", "tchem")
        )
        manifest["tool_versions"]["requests"] = importlib.metadata.version("requests")
        manifest["run_command"] = run_command(
            manifest["files"], chosen, index or "", t2g or "", manifest["experiments"]
        )
        manifest["kb_args"] = chosen.kb_args()
        write()
    except BaseException:
        for p in done:
            p.unlink(missing_ok=True)
        _put_back(outdir, stash, moved)
        raise
    shutil.rmtree(stash, ignore_errors=True)
    return manifest
