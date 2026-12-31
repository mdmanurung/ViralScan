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

import requests

from viralscan.errors import ViralScanDataError as ViralScanDataError

VIRAL_DATA_REPO = "mdmanurung/ViralScan"
VIRAL_DATA_RELEASE_TAG = "viral-panel-v3.0"
VIRAL_DATA_SOURCE = f"github:{VIRAL_DATA_REPO}@{VIRAL_DATA_RELEASE_TAG}"
VIRAL_DATA_RELEASE_API_URL = (
    f"https://api.github.com/repos/{VIRAL_DATA_REPO}/releases/tags/{VIRAL_DATA_RELEASE_TAG}"
)
VIRAL_DATA_RELEASE_PAGE_URL = (
    f"https://github.com/{VIRAL_DATA_REPO}/releases/tag/{VIRAL_DATA_RELEASE_TAG}"
)
MANIFEST_NAME = "manifest.json"

ARCHIVE_SUFFIXES = (".zip", ".tar", ".tar.gz", ".tgz")

_FASTA_SUFFIXES = (".fa", ".fasta")
_AUX_TSV_NAME = "anellovirus_accessions.tsv"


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
        path.unlink(missing_ok=True)  # a rejected archive must not stay in the cache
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


def _select_github_release_asset(release: dict[str, Any]) -> tuple[str, str | None, str]:
    assets = release.get("assets")
    if not isinstance(assets, list) or not assets:
        raise ViralScanDataError(
            f"GitHub Release {VIRAL_DATA_RELEASE_TAG!r} does not list any assets."
        )

    candidates: list[dict[str, Any]] = [
        item for item in assets if str(item.get("name", "")).endswith(ARCHIVE_SUFFIXES)
    ]
    chosen = candidates[0] if candidates else assets[0]
    name = str(chosen.get("name", "viralscan-data.zip"))
    url = str(chosen.get("browser_download_url") or "")
    if not url:
        raise ViralScanDataError(f"GitHub Release asset {name!r} has no browser_download_url.")
    digest = chosen.get("digest")
    return url, str(digest) if digest else None, name


def _github_release_archive() -> tuple[str, str | None, str]:
    headers = {
        "Accept": "application/vnd.github+json",
        "User-Agent": "ViralScan data fetch",
    }
    try:
        response = requests.get(VIRAL_DATA_RELEASE_API_URL, headers=headers, timeout=30)
        if response.status_code == 404:
            raise ViralScanDataError(
                f"GitHub Release {VIRAL_DATA_RELEASE_TAG!r} is not published yet at "
                f"{VIRAL_DATA_RELEASE_PAGE_URL}. Build an index directly with "
                "`viralscan build ref --host human --virus-accessions ...`, supply `--gtf`, "
                "or pass `--url` with `--sha256`."
            )
        response.raise_for_status()
    except requests.RequestException as exc:
        raise ViralScanDataError(
            f"Failed to read GitHub Release metadata for {VIRAL_DATA_RELEASE_TAG!r}: {exc}"
        ) from exc
    return _select_github_release_asset(response.json())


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
    source = manifest.get("source")
    if source not in {VIRAL_DATA_SOURCE, "custom_url"} and not (
        source is None and isinstance(manifest.get("doi"), str)
    ):
        return False

    gtfs = sorted(data_dir.glob("*.gtf"))
    if not gtfs:
        return False
    if manifest.get("gtf_count") != len(gtfs):
        return False

    files = manifest.get("files")
    if files is not None:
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
    url: str | None = None,
    sha256: str | None = None,
    force: bool = False,
) -> Path:
    """Download, verify, and unpack the GitHub Release viral GTF archive.

    Filesystem failures (unwritable or missing cache directory, full disk) are
    reported as :class:`ViralScanDataError`, not a raw ``OSError`` traceback.
    """
    try:
        return _fetch_viral_data(cache_dir, url, sha256, force)
    except OSError as exc:
        raise ViralScanDataError(
            f"Cannot use the viral data cache {cache_root(cache_dir)}: {exc}"
        ) from exc


def _fetch_viral_data(
    cache_dir: str | Path | None,
    url: str | None,
    sha256: str | None,
    force: bool,
) -> Path:
    data_dir = viral_data_dir(cache_dir)
    if not force and cache_valid(cache_dir):
        return data_dir

    root = cache_root(cache_dir)
    root.mkdir(parents=True, exist_ok=True)

    custom_url = url is not None
    release_checksum: str | None = None
    archive_name = "viralscan-data.zip"
    if url is None:
        url, release_checksum, archive_name = _github_release_archive()
    if custom_url and not sha256:
        raise ViralScanDataError(
            "--url installs an archive you chose, so --sha256 is required to verify it."
        )
    if not custom_url and not release_checksum and not sha256:
        raise ViralScanDataError(
            "GitHub Release asset has no SHA-256 digest; pass --sha256 explicitly."
        )
    archive_path = root / Path(archive_name).name  # the API supplies the name
    _download(url, archive_path)

    if release_checksum:
        _verify_checksum(archive_path, release_checksum)
    if sha256:
        clean_sha = sha256[7:] if sha256.lower().startswith("sha256:") else sha256
        _verify_checksum(archive_path, f"sha256:{clean_sha}")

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
        "source": "custom_url" if custom_url else VIRAL_DATA_SOURCE,
        "release_tag": None if custom_url else VIRAL_DATA_RELEASE_TAG,
        "archive_url": url,
        "archive_checksum": release_checksum,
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
    """Return the path to the bundled anellovirus FASTA from the viral data cache.

    Raises
    ------
    ViralScanDataError
        If no cache manifest is present, the archive does not include a FASTA
        (GTF-only archives), or the file listed in the manifest is missing on disk.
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
            "The cached viral panel archive does not include an anellovirus FASTA. "
            "Use `viralscan build ref --anellovirus` to build it from NCBI accessions, "
            "or re-run `viralscan data fetch` once a release with the bundled FASTA is available."
        )
    resolved_dir = data_dir.resolve()
    fasta_path = (data_dir / str(fasta_name)).resolve()
    if not fasta_path.is_relative_to(resolved_dir):
        raise ViralScanDataError(
            f"Anellovirus FASTA path {fasta_name!r} escapes the cache directory {resolved_dir}."
        )
    if not fasta_path.exists():
        raise ViralScanDataError(
            f"Anellovirus FASTA listed in manifest ({fasta_name!r}) not found at "
            f"{fasta_path}. Re-run `viralscan data fetch --force` to refresh the cache."
        )
    return fasta_path
