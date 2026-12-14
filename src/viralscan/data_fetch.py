"""Download and locate ViralScan's external viral annotation panel."""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import tarfile
import tempfile
import zipfile
from pathlib import Path
from typing import Any
from urllib.parse import quote

import requests

from viralscan.errors import ViralScanError

VIRAL_DATA_DOI = "10.5281/zenodo.20112332"
VIRAL_DATA_RECORD_ID = "20112332"
VIRAL_DATA_RECORD_URL = f"https://zenodo.org/api/records/{VIRAL_DATA_RECORD_ID}"
VIRAL_DATA_ARCHIVE_URL = f"https://zenodo.org/records/{VIRAL_DATA_RECORD_ID}/files"
MANIFEST_NAME = "manifest.json"

ARCHIVE_SUFFIXES = (".zip", ".tar", ".tar.gz", ".tgz")

_FASTA_SUFFIXES = (".fa", ".fasta")
_AUX_TSV_NAME = "anellovirus_accessions.tsv"


class ViralScanDataError(ViralScanError, RuntimeError):
    """Raised when ViralScan's external annotation data cannot be used."""


def cache_root(cache_dir: str | Path | None = None) -> Path:
    """Return the root cache directory for ViralScan data."""
    if cache_dir is not None:
        return Path(cache_dir).expanduser()
    env_cache = os.environ.get("VIRALSCAN_CACHE")
    if env_cache:
        return Path(env_cache).expanduser()
    return Path("~/.cache/viralscan").expanduser()


def viral_data_dir(cache_dir: str | Path | None = None) -> Path:
    """Return the directory containing fetched viral GTF annotations.

    ``cache_dir`` is the cache root. The data directory itself, as :func:`fetch_viral_data`
    returns it, is accepted too (PLAN ``E2E-DATAFETCH-01``).
    """
    root = cache_root(cache_dir)
    if (
        root.name == "data"
        and (root / MANIFEST_NAME).is_file()
        and not (root / "data" / MANIFEST_NAME).exists()
    ):
        return root
    return root / "data"


def ensure_viral_data(cache_dir: str | Path | None = None) -> Path:
    """Return the viral data directory or raise with the user-facing fetch command."""
    data_dir = viral_data_dir(cache_dir)
    if cache_valid(cache_dir):
        return data_dir
    raise ViralScanDataError(
        "Viral reference annotations were not found at "
        f"{data_dir}. Run `viralscan data fetch` before using the bundled "
        "viral reference panel, or pass custom annotations with --gtf."
    )


def _checksum(path: Path, algorithm: str) -> str:
    h = hashlib.new(algorithm)
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _verify_checksum(path: Path, expected: str) -> None:
    if ":" in expected:
        algorithm, digest = expected.split(":", 1)
    else:
        algorithm, digest = "sha256", expected
    actual = _checksum(path, algorithm.lower())
    if actual.lower() != digest.lower():
        raise ViralScanDataError(
            f"Checksum mismatch for {path.name}: expected {algorithm}:{digest}, "
            f"got {algorithm}:{actual}."
        )


def _download(url: str, destination: Path) -> None:
    headers = {"User-Agent": "ViralScan data fetch"}
    try:
        with requests.get(url, headers=headers, stream=True, timeout=60) as response:
            response.raise_for_status()
            with destination.open("wb") as fh:
                for chunk in response.iter_content(chunk_size=1024 * 1024):
                    if chunk:
                        fh.write(chunk)
    except requests.RequestException as exc:
        raise ViralScanDataError(
            f"Failed to download viral data archive from {url}: {exc}"
        ) from exc


def _select_zenodo_file(record: dict[str, Any]) -> tuple[str, str | None, str]:
    files = record.get("files")
    if not isinstance(files, list) or not files:
        raise ViralScanDataError(f"Zenodo record {VIRAL_DATA_DOI} does not list any files.")

    candidates: list[dict[str, Any]] = []
    for item in files:
        key = str(item.get("key", ""))
        if key.endswith(ARCHIVE_SUFFIXES):
            candidates.append(item)
    if not candidates:
        candidates = [files[0]]

    chosen = candidates[0]
    key = str(chosen.get("key", "viralscan-data.zip"))
    raw_links = chosen.get("links")
    links: dict[str, Any] = raw_links if isinstance(raw_links, dict) else {}
    url = str(links.get("download") or links.get("content") or "")
    if not url:
        url = f"{VIRAL_DATA_ARCHIVE_URL}/{quote(key)}/content"
    checksum = chosen.get("checksum")
    return url, str(checksum) if checksum else None, key


def _zenodo_archive() -> tuple[str, str | None, str]:
    headers = {"User-Agent": "ViralScan data fetch"}
    try:
        response = requests.get(VIRAL_DATA_RECORD_URL, headers=headers, timeout=30)
        response.raise_for_status()
    except requests.RequestException as exc:
        raise ViralScanDataError(
            f"Failed to read Zenodo metadata for {VIRAL_DATA_DOI}: {exc}"
        ) from exc
    return _select_zenodo_file(response.json())


def cache_valid(cache_dir: str | Path | None = None) -> bool:
    """Return True when the cache manifest matches the cached files present."""
    data_dir = viral_data_dir(cache_dir)
    manifest_path = data_dir / MANIFEST_NAME
    if not manifest_path.exists():
        return False
    try:
        manifest = json.loads(manifest_path.read_text())
    except (OSError, json.JSONDecodeError):
        return False
    if manifest.get("doi") != VIRAL_DATA_DOI:
        return False

    gtfs = sorted(data_dir.glob("*.gtf"))
    if not gtfs:
        return False
    if manifest.get("gtf_count") != len(gtfs):
        return False

    files = manifest.get("files")
    if files is None:
        # Backward compatibility for caches created before per-file hashes
        # were added to the manifest.  New caches still get full checksum
        # validation below.
        return True
    if not isinstance(files, dict):
        return False
    if set(files) != {gtf.name for gtf in gtfs}:
        return False
    if not all(files.get(gtf.name) == _checksum(gtf, "sha256") for gtf in gtfs):
        return False

    # Validate FASTA checksum when the manifest records one (extended archives).
    fasta_name = manifest.get("fasta")
    fasta_checksum = manifest.get("fasta_checksum")
    if fasta_name and fasta_checksum:
        fasta_path = data_dir / fasta_name
        if not fasta_path.exists() or _checksum(fasta_path, "sha256") != fasta_checksum:
            return False

    # Validate TSV checksum when the manifest records one.
    tsv_name = manifest.get("tsv")
    tsv_checksum = manifest.get("tsv_checksum")
    if tsv_name and tsv_checksum:
        tsv_path = data_dir / tsv_name
        if not tsv_path.exists() or _checksum(tsv_path, "sha256") != tsv_checksum:
            return False

    return True


def _extract_members(archive: Path, destination: Path) -> dict[str, int]:
    """Extract GTFs, FASTA files, and the anellovirus TSV from *archive*.

    Returns a dict with counts: ``{"gtf": N, "fasta": N, "tsv": N}``.
    """
    destination.mkdir(parents=True, exist_ok=True)
    counts: dict[str, int] = {"gtf": 0, "fasta": 0, "tsv": 0}

    def _categorise(filename: str) -> tuple[str, str] | None:
        name = Path(filename).name
        if name.endswith(".gtf"):
            return "gtf", name
        if name.endswith(_FASTA_SUFFIXES):
            return "fasta", name
        if name == _AUX_TSV_NAME:
            return "tsv", name
        return None

    if zipfile.is_zipfile(archive):
        with zipfile.ZipFile(archive) as zf:
            for info in zf.infolist():
                if info.is_dir():
                    continue
                result = _categorise(info.filename)
                if result is None:
                    continue
                category, target_name = result
                target = destination / target_name
                with zf.open(info) as src, target.open("wb") as dst:
                    shutil.copyfileobj(src, dst)
                counts[category] += 1
        return counts

    if tarfile.is_tarfile(archive):
        with tarfile.open(archive) as tf:
            for member in tf.getmembers():
                if not member.isfile():
                    continue
                result = _categorise(member.name)
                if result is None:
                    continue
                category, target_name = result
                tar_src = tf.extractfile(member)
                if tar_src is None:
                    continue
                target = destination / target_name
                with tar_src, target.open("wb") as dst:
                    shutil.copyfileobj(tar_src, dst)
                counts[category] += 1
        return counts

    raise ViralScanDataError(f"Unsupported viral data archive format: {archive.name}")


def fetch_viral_data(
    cache_dir: str | Path | None = None,
    *,
    archive_url: str | None = None,
    expected_sha256: str | None = None,
    force: bool = False,
) -> Path:
    """Download, verify, and unpack the Zenodo viral GTF archive.

    Filesystem failures (unwritable or missing cache directory, full disk) are
    reported as :class:`ViralScanDataError`, not a raw ``OSError`` traceback.
    """
    try:
        return _fetch_viral_data(cache_dir, archive_url, expected_sha256, force)
    except OSError as exc:
        raise ViralScanDataError(
            f"Cannot use the viral data cache {cache_root(cache_dir)}: {exc}"
        ) from exc


def _fetch_viral_data(
    cache_dir: str | Path | None,
    archive_url: str | None,
    expected_sha256: str | None,
    force: bool,
) -> Path:
    data_dir = viral_data_dir(cache_dir)
    if not force and cache_valid(cache_dir):
        return data_dir

    root = cache_root(cache_dir)
    root.mkdir(parents=True, exist_ok=True)

    zenodo_checksum: str | None = None
    archive_name = "viralscan-data.zip"
    if archive_url is None:
        archive_url, zenodo_checksum, archive_name = _zenodo_archive()
    archive_path = root / archive_name
    _download(archive_url, archive_path)

    if zenodo_checksum:
        _verify_checksum(archive_path, zenodo_checksum)
    if expected_sha256:
        _verify_checksum(archive_path, f"sha256:{expected_sha256}")

    with tempfile.TemporaryDirectory(prefix="viralscan-data-", dir=str(root)) as tmp:
        extracted_dir = Path(tmp) / "data"
        counts = _extract_members(archive_path, extracted_dir)
        if counts["gtf"] == 0:
            raise ViralScanDataError(f"No .gtf files found in {archive_path.name}.")

        data_dir.mkdir(parents=True, exist_ok=True)
        # Remove every file the new archive can replace, not just *.gtf: a
        # stale FASTA or aux TSV from a previous fetch would otherwise survive
        # alongside the new panel and could enter the new manifest.
        for pattern in ("*.gtf", "*.fa", "*.fasta"):
            for old in data_dir.glob(pattern):
                old.unlink()
        old_tsv = data_dir / _AUX_TSV_NAME
        if old_tsv.exists():
            old_tsv.unlink()
        for gtf in extracted_dir.glob("*.gtf"):
            shutil.move(str(gtf), data_dir / gtf.name)
        for fa in list(extracted_dir.glob("*.fa")) + list(extracted_dir.glob("*.fasta")):
            shutil.move(str(fa), data_dir / fa.name)
        tsv_src = extracted_dir / _AUX_TSV_NAME
        if tsv_src.exists():
            shutil.move(str(tsv_src), data_dir / _AUX_TSV_NAME)

    gtfs = sorted(data_dir.glob("*.gtf"))
    fastas = sorted(list(data_dir.glob("*.fa")) + list(data_dir.glob("*.fasta")))
    tsv_path = data_dir / _AUX_TSV_NAME

    manifest: dict[str, Any] = {
        "doi": VIRAL_DATA_DOI,
        "record_id": VIRAL_DATA_RECORD_ID,
        "archive_url": archive_url,
        "archive_checksum": zenodo_checksum,
        "sha256": _checksum(archive_path, "sha256"),
        "gtf_count": len(gtfs),
        "files": {gtf.name: _checksum(gtf, "sha256") for gtf in gtfs},
    }
    if fastas:
        manifest["fasta"] = fastas[0].name
        manifest["fasta_checksum"] = _checksum(fastas[0], "sha256")
    if tsv_path.exists():
        manifest["tsv"] = _AUX_TSV_NAME
        manifest["tsv_checksum"] = _checksum(tsv_path, "sha256")

    (data_dir / MANIFEST_NAME).write_text(json.dumps(manifest, indent=2) + "\n")
    return data_dir


def bundled_anellovirus_fasta(cache_dir: str | Path | None = None) -> Path:
    """Return the path to the bundled anellovirus FASTA from the Zenodo cache.

    Raises
    ------
    ViralScanDataError
        If no cache manifest is present, the archive does not include a FASTA
        (pre-bundle Zenodo releases only contain GTFs), or the file listed in
        the manifest is missing on disk.
    """
    data_dir = viral_data_dir(cache_dir)
    manifest_path = data_dir / MANIFEST_NAME
    if not manifest_path.exists():
        raise ViralScanDataError("No viral data cache found. Run `viralscan data fetch` first.")
    try:
        manifest = json.loads(manifest_path.read_text())
    except (OSError, json.JSONDecodeError) as exc:
        raise ViralScanDataError(f"Could not read cache manifest: {exc}") from exc

    fasta_name = manifest.get("fasta")
    if not fasta_name:
        raise ViralScanDataError(
            "The cached Zenodo archive does not include an anellovirus FASTA. "
            "Use `viralscan build ref --anellovirus` to build it from NCBI accessions, "
            "or re-run `viralscan data fetch` once a release with the bundled FASTA is available."
        )
    fasta_path = data_dir / str(fasta_name)
    if not fasta_path.exists():
        raise ViralScanDataError(
            f"Anellovirus FASTA listed in manifest ({fasta_name!r}) not found at "
            f"{fasta_path}. Re-run `viralscan data fetch --force` to refresh the cache."
        )
    return fasta_path
