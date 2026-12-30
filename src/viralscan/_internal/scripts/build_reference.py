"""build_reference.py — build a combined host + virus kallisto reference.

Public API
----------
build_combined_reference(
    host_species, virus_accessions, out_dir,
    email=None, api_key=None, cache_dir=None, run_kb_ref=True,
) -> dict

    Downloads host cDNA FASTA + GTF from Ensembl and viral FASTA from NCBI
    (via ncbi_fetch.fetch_reference), concatenates both, and optionally runs
    ``kb ref`` to produce a kallisto index + t2g mapping.

fetch_host_cdna(species, out_dir, cache_dir=None, ensembl_release=None) -> (fasta_path, gtf_path)

    Download Ensembl host cDNA FASTA + GTF for a supported host species.
    Results are cached under ~/.cache/viralscan/ensembl/<species>/.

reconcile_reference_panel(panel_fasta, *, catalogue=None, exclusions=None, report=None)
    -> Reconciliation

    Compare the accessions a panel FASTA actually contains against every
    accession the packaged catalogue claims, write ``catalogued_not_indexed.tsv``,
    and separate deliberate omissions (recorded in ``index_exclusions.tsv``) from
    unexplained ones. PLAN ``CAT-31``, finding F-015.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import logging
import math
import os
import re
import resource
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.request
from collections import Counter
from collections.abc import Iterable
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, NamedTuple, Optional, cast

import numpy as np

from viralscan._internal.constants import ENSEMBL_SPECIES
from viralscan._internal.fasta_reader import iter_fasta
from viralscan._internal.gtf_reader import genome_as_transcript_gtf as _genome_as_transcript_gtf
from viralscan._internal.kmer_sharing import near_duplicate_pairs
from viralscan._internal.reference_gates import record_index_inspect
from viralscan._internal.resources import (
    CDHIT_MEMORY_MB,
    HOMOLOGY_WORKERS,
    KB_WORKERS,
    bounded_workers,
    cdhit_threads,
)
from viralscan._internal.run_safety import run_in_group, sha256_file, software_identity
from viralscan._internal.sensitivity import DEFAULT_K
from viralscan._internal.source_licences import draft_source_licence
from viralscan._internal.utils import open_maybe_gzip
from viralscan._internal.validation import require_schema_valid, tool_provenance
from viralscan.errors import ViralScanError

log = logging.getLogger("viralscan")

# ---------------------------------------------------------------------------
# Ensembl HTTPS-FTP mirror helpers
# ---------------------------------------------------------------------------

_ENSEMBL_VERSION_URL = "https://ftp.ensembl.org/pub/VERSION"
# current_fasta / current_gtf symlinks are unreliable; use release-pinned paths.
_ENSEMBL_FTP = "https://ftp.ensembl.org/pub/release-{release}/fasta/{species}/cdna/"
_ENSEMBL_GTF = "https://ftp.ensembl.org/pub/release-{release}/gtf/{species}/"


class ReferenceBuildError(ViralScanError, RuntimeError):
    """Raised when a reference download or index build step fails."""


def _ensembl_release() -> int:
    """Return the current Ensembl release number.

    There is deliberately no hard-coded fallback: a silent default would build a
    host reference from a release the user never chose (audit C-06).  Pin one with
    ``--ensembl-release`` when ``pub/VERSION`` is unreachable.
    """
    try:
        with urllib.request.urlopen(_ENSEMBL_VERSION_URL, timeout=15) as resp:  # noqa: S310
            return int(resp.read().strip())
    except Exception as exc:
        raise ReferenceBuildError(
            f"Could not determine the current Ensembl release from {_ENSEMBL_VERSION_URL} "
            f"({exc}). Pin one explicitly with --ensembl-release N."
        ) from exc


class UnknownHostSpeciesError(ViralScanError, ValueError):
    """Raised when an unrecognised host species is passed to ``fetch_host_cdna`` / ``build ref``."""


def _ensembl_species_key(species: str) -> str:
    """Normalise user-supplied species name to ENSEMBL_SPECIES key."""
    key = species.strip().lower().replace(" ", "_")
    if key in ENSEMBL_SPECIES:
        return key
    # Try looking up by Ensembl name (e.g. 'homo_sapiens')
    for short, (ens, _) in ENSEMBL_SPECIES.items():
        if key == ens:
            return short
    supported = ", ".join(sorted(ENSEMBL_SPECIES))
    raise UnknownHostSpeciesError(
        f"Unknown host species {species!r}. Supported values: {supported}"
    )


def _download(url: str, dest: Path, timeout: int = 120, retries: int = 3) -> Path:
    """Download *url* to *dest* with simple retry logic."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(retries):
        try:
            log.info("Downloading %s", url)
            part = dest.with_name(dest.name + ".part")
            with urllib.request.urlopen(url, timeout=timeout) as resp, open(part, "wb") as fh:  # noqa: S310
                shutil.copyfileobj(resp, fh)
            part.replace(dest)  # a cut download never sits at the cache path
            dest.with_suffix(dest.suffix + ".retrieval.json").write_text(
                json.dumps(
                    {
                        "source_url": url,
                        "retrieved_at": datetime.now(timezone.utc).isoformat(),
                        "sha256": sha256_file(dest),
                    },
                    indent=2,
                )
                + "\n"
            )
            return dest
        except Exception as exc:
            if attempt < retries - 1:
                wait = 2**attempt
                log.warning("Download error (%s); retrying in %ds …", exc, wait)
                time.sleep(wait)
            else:
                raise RuntimeError(f"Failed to download {url}: {exc}") from exc
    return dest  # unreachable


def _verify_cached_download(path: Path) -> None:
    """Fail unless *path* matches the sha256 recorded when it was fetched.

    Never re-downloads: a mismatch means a truncated, edited or swapped file, and
    the user decides (delete the file and its receipt to refetch).
    """
    receipt = path.with_suffix(path.suffix + ".retrieval.json")
    recorded = json.loads(receipt.read_text()).get("sha256") if receipt.is_file() else None
    if not recorded:
        raise RuntimeError(
            f"Cached download {path} has no recorded sha256 ({receipt.name} missing or "
            "empty), so it cannot be verified. Delete the file and its receipt to refetch."
        )
    actual = sha256_file(path)
    if actual != recorded:
        raise RuntimeError(
            f"Cached download {path} does not match its recorded sha256 "
            f"(recorded {recorded}, found {actual}). It may be truncated or changed. "
            "Delete the file and its receipt to refetch; it was not replaced."
        )


def _fasta_records(path: Path, *, upper: bool = True) -> list[tuple[str, str]]:
    return list(iter_fasta(path, upper=upper))


#: dustmasker windows (union of both) and level behind the shipped panel (PLAN MASK-01).
DUST_WINDOWS = (64, 30)
DUST_LEVEL = 30

#: Maximum homopolymer run tolerated inside a reference k-mer.  kallisto's own
#: build-time guard clips poly-A tails longer than 10, so 11 is deliberately one
#: step looser than the tool and one step tighter than a typical poly-A tail.
LOW_COMPLEXITY_MAX_RUN = 11

#: Minimum number of distinct bases in a reference k-mer.
LOW_COMPLEXITY_MIN_BASES = 3

#: Largest tandem-repeat unit period treated as low-complexity.
LOW_COMPLEXITY_MAX_TANDEM = 5

#: Fraction of positions that must agree with a shift of ``p`` for a k-mer to
#: count as periodic.  0.8 over 26+ positions is not reachable by chance, and it
#: is what catches a *sub-tiling* repeat: 31 is prime, so a CAG trinucleotide
#: repeat can never tile a 31-mer exactly, and an exact-tiling test misses it.
LOW_COMPLEXITY_PERIODIC_FRACTION = 0.8


def _max_tandem_period(window: str, max_tandem: int) -> int:
    """Largest period ``p <= max_tandem`` that *window* is periodic under.

    Counts positional agreement rather than requiring an exact tiling, because
    ``k=31`` is prime and an exact-tiling test cannot see any repeat whose unit
    does not divide 31 — which is most of them, including the CAG trinucleotide
    repeat in ``AB303556.1`` that produced 1,485 false reads in the SFL tonsil
    screen.
    """
    k = len(window)
    best = 0
    for period in range(1, max_tandem + 1):
        compared = k - period
        if compared <= 0:
            break
        agreement = sum(1 for i in range(period, k) if window[i] == window[i - period])
        if agreement / compared >= LOW_COMPLEXITY_PERIODIC_FRACTION:
            best = max(best, period)
    return best


def _window_sums(mask: np.ndarray, k: int) -> np.ndarray:
    """Sliding sum of a 1-D boolean/int mask over every window of width *k*."""
    cs = np.empty(len(mask) + 1, dtype=np.int32)
    cs[0] = 0
    np.cumsum(mask, dtype=np.int32, out=cs[1:])
    return cs[k:] - cs[:-k]


def low_complexity_kmer_counts(
    sequence: str,
    k: int = DEFAULT_K,
    max_run: int = LOW_COMPLEXITY_MAX_RUN,
    min_bases: int = LOW_COMPLEXITY_MIN_BASES,
    max_tandem: int = LOW_COMPLEXITY_MAX_TANDEM,
) -> dict[str, int]:
    """Break the k-mers of *sequence* down by why they are low-complexity.

    ``pure_homopolymer`` is the class that actually causes harm, so it is counted
    separately.  Measured on the deployed panel: 170 pure 31-mers across 9
    records, and the k-mers that a 10x poly-A tail matched were literally
    ``A``*31 and its near neighbours.  A panel can carry only a handful of them
    and still manufacture >1 % of R2 reads, because poly-A reads are not rare —
    which is why the gate is an absolute count and not a fraction.
    """
    counts = {"pure_homopolymer": 0, "long_run": 0, "few_bases": 0, "tandem": 0, "total": 0}
    if k <= 0:
        return counts
    seq = sequence.upper()
    n = len(seq)
    if n < k:
        return counts

    b = np.frombuffer(seq.encode("ascii", errors="replace"), dtype=np.uint8)
    is_a = b == 65
    is_c = b == 67
    is_g = b == 71
    is_t = b == 84
    valid = _window_sums(~(is_a | is_c | is_g | is_t), k) == 0
    total = int(valid.sum())
    if total == 0:
        return counts
    counts["total"] = total

    distinct = (
        (_window_sums(is_a, k) > 0).astype(np.int8)
        + (_window_sums(is_c, k) > 0).astype(np.int8)
        + (_window_sums(is_g, k) > 0).astype(np.int8)
        + (_window_sums(is_t, k) > 0).astype(np.int8)
    )
    pure = valid & (distinct == 1)
    counts["pure_homopolymer"] = int(pure.sum())
    rem = valid & ~pure

    r = max_run + 1
    if r <= k and rem.any():
        if r <= 1:
            long_run = rem.copy()
        else:
            m = r - 1
            run_start = _window_sums(b[1:] == b[:-1], m) == m
            long_run = rem & (_window_sums(run_start, k - r + 1) > 0)
        counts["long_run"] = int(long_run.sum())
        rem &= ~long_run

    if rem.any():
        few = rem & (distinct < min_bases)
        counts["few_bases"] = int(few.sum())
        rem &= ~few

    if rem.any() and max_tandem >= 1:
        tandem = np.zeros(n - k + 1, dtype=bool)
        for period in range(1, max_tandem + 1):
            compared = k - period
            if compared <= 0:
                break
            agree = _window_sums(b[period:] == b[:-period], compared)
            thresh = int(math.ceil(LOW_COMPLEXITY_PERIODIC_FRACTION * compared))
            while thresh > 0 and (thresh - 1) / compared >= LOW_COMPLEXITY_PERIODIC_FRACTION:
                thresh -= 1
            while thresh / compared < LOW_COMPLEXITY_PERIODIC_FRACTION:
                thresh += 1
            tandem |= agree >= thresh
        counts["tandem"] = int((tandem & rem).sum())

    return counts


def low_complexity_kmer_fraction(
    sequence: str,
    k: int = DEFAULT_K,
    max_run: int = LOW_COMPLEXITY_MAX_RUN,
    min_bases: int = LOW_COMPLEXITY_MIN_BASES,
    max_tandem: int = LOW_COMPLEXITY_MAX_TANDEM,
) -> tuple[int, int]:
    """Return ``(n_low_complexity, n_total)`` k-mers in *sequence*.

    A k-mer is low-complexity when it has a homopolymer run longer than *max_run*,
    fewer than *min_bases* distinct bases, or is a perfect tandem repeat of a unit
    of at most *max_tandem* bases.  Windows containing a non-ACGT character are
    skipped, because kallisto replaces them and they cannot reach the index as
    written.

    This is deliberately a *k-mer space* property, not an N-masking property.  A
    panel can be almost entirely unmasked and still contribute homopolymer
    k-mers, and those k-mers are what match the long poly-A/poly-T tails that
    dominate 10x R2 reads.
    """
    counts = low_complexity_kmer_counts(sequence, k, max_run, min_bases, max_tandem)
    return (
        counts["pure_homopolymer"] + counts["long_run"] + counts["few_bases"] + counts["tandem"],
        counts["total"],
    )


def low_complexity_report(
    fasta: Path,
    k: int = DEFAULT_K,
    max_run: int = LOW_COMPLEXITY_MAX_RUN,
) -> dict[str, tuple[int, int]]:
    """Map each record identifier to its ``(low_complexity_kmers, total_kmers)``."""
    return {
        identifier: low_complexity_kmer_fraction(sequence, k=k, max_run=max_run)
        for identifier, sequence in _fasta_records(fasta)
    }


class NearDuplicateError(ViralScanError, ValueError):
    """A non-sibling near-duplicate record pair under ``--strict-reference`` (PLAN AUD3-05)."""


def catalogue_sibling_groups() -> dict[str, str]:
    """Catalogue ``accession`` / ``accession_version`` -> ``sibling_group`` for rows that declare one."""
    from viralscan._internal.virus_catalog import load_catalogue

    groups: dict[str, str] = {}
    for row in load_catalogue():
        group = (row.get("sibling_group") or "").strip()
        if group:
            for key in ("accession", "accession_version"):
                if (row.get(key) or "").strip():
                    groups[row[key].strip()] = group
    return groups


def _screen_near_duplicates(
    records: list[tuple[str, str]],
    mode: str,
    viral_identifiers: Optional[set[str]],
    sibling_groups: Optional[dict[str, str]],
) -> None:
    """Warn (or raise, for ``mode="error"``) on records that are strand-aware k-mer twins of another record.

    Reuses the curation-time twin cut (``KMER_TWIN_BELOW`` over canonical 31-mers), so a diverged homologue
    sharing under ~95 % of its k-mers is not seen here; calibrating that is PLAN REF-08. Declared catalogue
    siblings (``sibling_group``) are not reported.
    """
    pairs = near_duplicate_pairs(
        records,
        viral_ids=viral_identifiers,
        group_of=catalogue_sibling_groups() if sibling_groups is None else sibling_groups,
    )
    if not pairs:
        return
    shown = "; ".join(
        f"{a} ~ {b} ({100 * f:.1f}% of {a}'s k-mers shared)" for a, b, f in pairs[:10]
    )
    message = (
        f"{len(pairs)} near-duplicate reference record pair(s) on either strand, not declared "
        f"siblings: {shown}{' ...' if len(pairs) > 10 else ''}. A host-derived contig indexed as viral "
        "would be counted as viral; check the pair, or pass --genome-dlist to measure host homology."
    )
    if mode == "error":
        raise NearDuplicateError(message + " (--strict-reference)")
    log.warning(message)


def screen_near_duplicates(
    fasta: Path, *, viral_fasta: Optional[Path] = None, strict: bool = False
) -> None:
    """Near-duplicate screen on a FASTA for builders that do not write a manifest (host homology is not run).

    With *viral_fasta* only pairs involving one of its records are tested, as in the build-ref manifest path.
    """
    viral_ids = {i for i, _ in _fasta_records(viral_fasta)} if viral_fasta else None
    _screen_near_duplicates(_fasta_records(fasta), "error" if strict else "warn", viral_ids, None)


def validate_reference_records(
    fasta: Path,
    *,
    near_duplicates: str = "warn",
    viral_identifiers: Optional[set[str]] = None,
    sibling_groups: Optional[dict[str, str]] = None,
    max_low_complexity_fraction: float | None = None,
    max_pure_homopolymer_kmers: int | None = None,
    k: int = DEFAULT_K,
    max_run: int = LOW_COMPLEXITY_MAX_RUN,
) -> list[tuple[str, str]]:
    """Fail before indexing on empty, duplicate-ID, or duplicate-sequence records.

    Two optional low-complexity gates, both off by default so existing callers are
    unaffected:

    *max_low_complexity_fraction*
        Per-record ceiling on the fraction of k-mers that are low-complexity.

    *max_pure_homopolymer_kmers*
        Per-record ceiling on k-mers that are a single base repeated. This is the
        class a 10x poly-A or poly-T tail matches exactly, so it is gated as an
        absolute count rather than a fraction: 170 such k-mers across 9 records
        are enough to manufacture >1 % of R2 reads, because the reads are not
        rare even though the k-mers are.

    Pass ``0`` to require a fully masked panel.

    *near_duplicates* (``"warn"`` default, ``"error"``, ``"off"``) screens for records that are a near-copy of
    another record on either strand (1-mismatch copies, reverse complements); see
    :func:`_screen_near_duplicates`. *viral_identifiers* limits it to pairs with a viral record;
    *sibling_groups* overrides the catalogue's declared siblings.
    """
    records = _fasta_records(fasta)
    _check_reference_structure(records, fasta, viral_identifiers)
    if near_duplicates != "off":
        _screen_near_duplicates(records, near_duplicates, viral_identifiers, sibling_groups)
    if max_pure_homopolymer_kmers is not None or max_low_complexity_fraction is not None:
        _raise_on_low_complexity(
            records,
            [low_complexity_kmer_counts(sequence, k=k, max_run=max_run) for _, sequence in records],
            max_low_complexity_fraction=max_low_complexity_fraction,
            max_pure_homopolymer_kmers=max_pure_homopolymer_kmers,
            k=k,
        )
    return records


def _check_reference_structure(
    records: list[tuple[str, str]], fasta: Path, viral_identifiers: Optional[set[str]] = None
) -> None:
    """Raise ``ValueError`` on no records, an empty sequence, or duplicate ID/sequence.

    Without *viral_identifiers* every exact duplicate sequence fails. With them, identical
    host records are allowed and counted (Ensembl cDNA has distinct transcripts with the same
    sequence; kallisto indexes them as one equivalence class). A duplicate that involves a
    viral record still fails, because it splits or inflates that virus's counts.
    """
    if not records:
        raise ValueError(f"Reference FASTA has no sequences: {fasta}")
    seen_ids: set[str] = set()
    seen_sequences: dict[str, str] = {}
    seen_viral: dict[str, str] = {}
    n_host_duplicates = 0
    for identifier, sequence in records:
        if not sequence:
            raise ValueError(f"Reference sequence {identifier!r} is empty.")
        if identifier in seen_ids:
            raise ValueError(f"Duplicate FASTA identifier before index construction: {identifier}")
        seen_ids.add(identifier)
        digest = hashlib.sha256(sequence.encode()).hexdigest()
        is_viral = viral_identifiers is None or identifier in viral_identifiers
        earlier = seen_sequences.get(digest)
        if earlier is not None and (is_viral or digest in seen_viral):
            raise ValueError(
                f"Exact duplicate sequences before index construction: "
                f"{seen_viral.get(digest, earlier)} and {identifier}"
            )
        if earlier is not None:
            n_host_duplicates += 1
        seen_sequences.setdefault(digest, identifier)
        if is_viral:
            seen_viral.setdefault(digest, identifier)
    if n_host_duplicates:
        log.info(
            "%d host record(s) repeat an earlier host sequence exactly; kept (kallisto merges "
            "identical targets into one equivalence class).",
            n_host_duplicates,
        )


def _raise_on_low_complexity(
    records: list[tuple[str, str]],
    all_counts: list[dict[str, int]],
    *,
    max_low_complexity_fraction: float | None,
    max_pure_homopolymer_kmers: int | None,
    k: int,
) -> None:
    """Raise the low-complexity ``ValueError`` from precomputed per-record counters."""
    homopolymer_offenders: list[tuple[str, int]] = []
    fraction_offenders: list[tuple[str, int, int]] = []
    for (identifier, _), counts in zip(records, all_counts, strict=True):
        if (
            max_pure_homopolymer_kmers is not None
            and counts["pure_homopolymer"] > max_pure_homopolymer_kmers
        ):
            homopolymer_offenders.append((identifier, counts["pure_homopolymer"]))
        if max_low_complexity_fraction is not None and counts["total"]:
            low = (
                counts["pure_homopolymer"]
                + counts["long_run"]
                + counts["few_bases"]
                + counts["tandem"]
            )
            if low / counts["total"] > max_low_complexity_fraction:
                fraction_offenders.append((identifier, low, counts["total"]))
    problems = []
    if homopolymer_offenders:
        homopolymer_offenders.sort(key=lambda row: -row[1])
        shown = ", ".join(f"{i} ({n})" for i, n in homopolymer_offenders[:10])
        more = (
            ""
            if len(homopolymer_offenders) <= 10
            else f" (+{len(homopolymer_offenders) - 10} more)"
        )
        problems.append(
            f"{len(homopolymer_offenders)} record(s) contain pure-homopolymer "
            f"{k}-mers above the limit of {max_pure_homopolymer_kmers}: {shown}{more}"
        )
    if fraction_offenders:
        fraction_offenders.sort(key=lambda row: -(row[1] / row[2]))
        shown = ", ".join(f"{i} ({a}/{b})" for i, a, b in fraction_offenders[:10])
        more = "" if len(fraction_offenders) <= 10 else f" (+{len(fraction_offenders) - 10} more)"
        problems.append(
            f"{len(fraction_offenders)} record(s) exceed the low-complexity fraction "
            f"limit of {max_low_complexity_fraction}: {shown}{more}"
        )
    if problems:
        raise ValueError(
            "Reference k-mers are low-complexity and will match the poly-A and poly-T "
            "tails that dominate 10x reads. " + "; ".join(problems) + ". Mask the panel "
            "with `dustmasker` (windows 64 and 30, merged, masked to N) before indexing, "
            "or raise the limits deliberately. A kallisto D-list cannot fix this: it "
            "filters host-homologous k-mers, not self-similarity inside a viral contig."
        )


def write_reference_manifest(
    fasta: Path,
    output: Path,
    *,
    profile: str,
    host_species: str,
    viral_identifiers: set[str],
    annotations: Optional[dict[str, dict[str, object]]] = None,
    genome_dlist: Optional[Path] = None,
    provenance: Optional[dict[str, dict[str, object]]] = None,
    input_fasta: Optional[Path] = None,
    decisions: Optional[list[dict[str, object]]] = None,
    masking: Optional[dict[str, object]] = None,
    host_provenance: Optional[dict[str, object]] = None,
    source_adapters: Optional[list[str]] = None,
    strict_reference: bool = False,
) -> Path:
    """Write machine-readable per-sequence provenance for a frozen reference.

    Also the one place the build screens for near-duplicate records (a warning, or a
    :class:`NearDuplicateError` with *strict_reference*) and reports that host homology was not measured.
    """
    created_at = datetime.now(timezone.utc).isoformat()
    source_fasta = input_fasta or fasta
    source_hash = sha256_file(source_fasta)
    if provenance is None:
        sidecar = source_fasta.with_suffix(source_fasta.suffix + ".provenance.json")
        provenance = (
            json.loads(sidecar.read_text()).get("sequences", {}) if sidecar.is_file() else {}
        )
    sequences = []
    n_host_records = 0
    total_host_bases = 0
    host_hash = hashlib.sha256()
    n_unmeasured = 0
    for identifier, sequence in validate_reference_records(
        fasta,
        near_duplicates="error" if strict_reference else "warn",
        viral_identifiers=viral_identifiers,
    ):
        is_viral = identifier in viral_identifiers
        if not is_viral:
            n_host_records += 1
            total_host_bases += len(sequence)
            host_hash.update(f"{identifier}\0{sequence}\n".encode())
            continue
        counts = [sequence.count(base) for base in "ACGT"]
        acgt_total = sum(counts)
        fractions = [count / acgt_total for count in counts if count] if acgt_total else []
        if not fractions:
            fractions = [1.0]
        entropy = -sum(fraction * math.log2(fraction) for fraction in fractions)
        low_kmers, total_kmers = low_complexity_kmer_fraction(sequence)
        record: dict[str, object] = {
            "accession_version": identifier,
            "taxonomy": {"organism": None, "taxid": None},
            "source": "local_input",
            "source_snapshot": {"input_fasta_sha256": source_hash},
            "retrieved_at": None,
            "retrieval_status": "unknown_local_input",
            "sha256": hashlib.sha256(sequence.encode()).hexdigest(),
            "length": len(sequence),
            "source_licence": draft_source_licence("local_input"),
            "cluster": None,
            "representative_status": "input",
            "inclusion_rationale": "requested viral accession",
            "low_complexity_max_base_fraction": max(fractions),
            "low_complexity_entropy": entropy,
            "low_complexity_flag": max(fractions) >= 0.80 or entropy < 1.20,
            "low_complexity_kmers": low_kmers,
            "low_complexity_kmer_fraction": (
                round(low_kmers / total_kmers, 6) if total_kmers else 0.0
            ),
        }
        if identifier in provenance:
            record.update(provenance[identifier])
        if annotations and identifier in annotations:
            record.update(annotations[identifier])
        else:
            record["host_homology_status"] = "not_assessed_no_host_genome"
            n_unmeasured += 1
        sequences.append(record)
    host_summary: dict[str, object] | None = None
    if n_host_records > 0:
        host_summary = {
            "record_count": n_host_records,
            "total_bases": total_host_bases,
            "sequences_sha256": host_hash.hexdigest(),
            "taxonomy": {"organism": host_species, "taxid": None},
            "source": "local_input",
            "source_snapshot": {"input_fasta_sha256": source_hash},
            "retrieved_at": None,
            "retrieval_status": "unknown_local_input",
            "source_licence": draft_source_licence("local_input"),
            "inclusion_rationale": "competitive host transcriptome",
        }
        if host_provenance:
            host_summary.update(host_provenance)
    if n_unmeasured:
        log.warning(
            "Host homology was NOT measured for %d viral record(s): no host genome (--genome-dlist) was "
            "supplied. Recorded as host_homology_status=not_assessed_no_host_genome in the manifest; "
            "that is not zero host homology.",
            n_unmeasured,
        )
    manifest: dict[str, Any] = {
        "schema_version": "3.0.1",
        "profile": profile,
        "created_at": created_at,
        "host_species": host_species,
        "fasta_sha256": sha256_file(fasta),
        "input_fasta_sha256": source_hash,
        "decisions": decisions or [],
        "masking": masking,
        "source_adapters": source_adapters or ["local_fasta_gtf"],
        "build_receipt": {
            "built_at": created_at,
            "software_identity": software_identity(),
            "genome_dlist_applied": False,
        },
        "genome_dlist": (
            {
                "path": str(genome_dlist.resolve()),
                "sha256": sha256_file(genome_dlist),
                "purpose": "mask host-genomic k-mers shared with viral sequences",
            }
            if genome_dlist
            else None
        ),
        "host_transcriptome": host_summary,
        "sequences": sequences,
    }
    manifest["content_sha256"] = _reference_content_sha256(manifest)
    require_schema_valid(manifest, "reference_manifest.schema.json", output)
    output.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    return output


def _input_provenance(fasta: Path) -> dict[str, dict[str, object]]:
    sidecar = fasta.with_suffix(fasta.suffix + ".provenance.json")
    return json.loads(sidecar.read_text()).get("sequences", {}) if sidecar.is_file() else {}


def _host_input_provenance(fasta: Path, host_species: str) -> dict[str, object]:
    receipt = fasta.with_suffix(fasta.suffix + ".retrieval.json")
    data = json.loads(receipt.read_text()) if receipt.is_file() else {}
    if data.get("sha256") != sha256_file(fasta):
        data = {}
    release = re.search(r"/release-(\d+)/", str(data.get("source_url", "")))
    return {
        "source": "Ensembl cDNA",
        "source_url": data.get("source_url"),
        "source_snapshot": {
            "sha256": sha256_file(fasta),
            "release": int(release.group(1)) if release else None,
        },
        "retrieved_at": data.get("retrieved_at"),
        "retrieval_status": "recorded" if data.get("retrieved_at") else "unknown_legacy_cache",
        "taxonomy": {
            "organism": ENSEMBL_SPECIES[_ensembl_species_key(host_species)][0],
            "taxid": None,
        },
        "source_licence": draft_source_licence("Ensembl cDNA"),
    }


def _cluster_provenance(path: Path) -> dict[str, dict[str, object]]:
    """Retain CD-HIT member/representative decisions when its report exists."""
    if not path.is_file():
        return {}
    clusters: dict[str, list[tuple[str, bool]]] = {}
    cluster = ""
    for line in path.read_text().splitlines():
        if line.startswith(">Cluster "):
            cluster = line.removeprefix(">Cluster ")
            clusters[cluster] = []
        else:
            member = re.search(r">(.+?)\.\.\.", line)
            if member and cluster:
                clusters[cluster].append((member.group(1), line.rstrip().endswith("*")))
    result: dict[str, dict[str, object]] = {}
    for cluster, members in clusters.items():
        representatives = [name for name, representative in members if representative]
        if len(representatives) != 1:
            raise ValueError(f"CD-HIT cluster {cluster} does not have exactly one representative")
        for name, representative in members:
            result[name] = {
                "cluster": cluster,
                "representative_accession": representatives[0],
                "representative_status": "representative"
                if representative
                else "excluded_cluster_member",
            }
    return result


def _reference_content_sha256(manifest: dict[str, Any]) -> str:
    # Retrieval dates and software/resource receipts do not define reference content.
    content = {
        key: value
        for key, value in manifest.items()
        if key not in {"created_at", "build_receipt", "content_sha256"}
    }
    content["sequences"] = [
        {
            key: value
            for key, value in row.items()
            if key not in {"retrieved_at", "retrieval_status"}
        }
        for row in manifest["sequences"]
    ]
    if isinstance(content.get("host_transcriptome"), dict):
        content["host_transcriptome"] = {
            key: value
            for key, value in content["host_transcriptome"].items()
            if key not in {"retrieved_at", "retrieval_status"}
        }
    if content.get("genome_dlist"):
        content["genome_dlist"] = {
            key: value for key, value in content["genome_dlist"].items() if key != "path"
        }
    return hashlib.sha256(
        json.dumps(content, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


# REF-07: version probes for tools whose version ``kb info`` does not report.
_VERSION_PROBES = {
    "kb": (["--version"], r"kb_python (\S+)"),
    "dustmasker": (["-version"], r"dustmasker: (\S+)"),
    "cd-hit-est": (["-h"], r"CD-HIT version (\S+)"),
}


def reference_tool_versions() -> dict[str, Any]:
    """Path, version and SHA-256 of every external tool a reference build can run.

    ``None`` for a tool that is not installed (cd-hit-est only runs for anellovirus
    clustering).
    """
    tools = tool_provenance(("kb", "kallisto", "bustools", "dustmasker", "cd-hit-est"))
    for name, (args, pattern) in _VERSION_PROBES.items():
        entry = tools[name]
        if entry is None:
            continue
        try:
            proc = subprocess.run(
                [entry["path"], *args], capture_output=True, text=True, timeout=30, check=False
            )
            match = re.search(pattern, proc.stdout + proc.stderr)
        except (OSError, subprocess.SubprocessError):
            match = None
        entry["version"] = match.group(1) if match else None
    return tools


def record_reference_build(
    manifest_path: Path,
    *,
    fasta: Path,
    gtf: Path,
    normalised_gtf: Optional[Path] = None,
    t2g: Optional[Path] = None,
    command: Optional[list[str]] = None,
    resources: Optional[dict[str, object]] = None,
    index: Optional[Path] = None,
) -> None:
    """Separate deterministic file checksums from variable build receipts."""
    manifest = json.loads(manifest_path.read_text())
    files = {"fasta": sha256_file(fasta), "gtf": sha256_file(gtf)}
    if normalised_gtf is not None:  # the GTF kb actually indexed; "gtf" stays the user's file
        files["normalised_gtf"] = sha256_file(normalised_gtf)
    if t2g is not None:
        files["t2g"] = sha256_file(t2g)
    manifest["content_files"] = files
    if command is not None:
        manifest["build_receipt"]["command"] = command
        manifest["build_receipt"]["tools"] = reference_tool_versions()
        manifest["build_receipt"]["genome_dlist_applied"] = "--d-list" in command
    if resources is not None:
        manifest["build_receipt"]["resources"] = resources
    if index is not None:
        manifest["build_receipt"]["index"] = {"path": str(index), "sha256": sha256_file(index)}
    manifest["content_sha256"] = _reference_content_sha256(manifest)
    require_schema_valid(manifest, "reference_manifest.schema.json", manifest_path)
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    (manifest_path.parent / "reference_reproducibility.json").write_text(
        json.dumps(
            {
                "content_files": files,
                "content_sha256": manifest["content_sha256"],
            },
            indent=2,
            sort_keys=True,
        )
        + "\n"
    )


#: seqnames that look like a host genome (chr1, 7, X, MT, GL000..., KI270...), not a viral accession.
_CHROMOSOMAL_SEQNAME = re.compile(r"^(chr)?([0-9]{1,2}|X|Y|M|MT)$|^chr|^(GL|KI|JH|KN)[0-9]+", re.I)
#: a viral panel with more genes than this is almost certainly a host annotation.
_HOST_LIKE_GENE_COUNT = 5000


def _warn_if_host_like(gtf: Path, viral_ids: set[str], n_genes: int) -> None:
    chromosomal = sorted(name for name in viral_ids if _CHROMOSOMAL_SEQNAME.search(name))
    if not chromosomal and n_genes <= _HOST_LIKE_GENE_COUNT:
        return
    log.warning(
        "%s looks like a host genome annotation (%d genes; chromosome-like seqnames: %s). "
        "--reference treats EVERY GTF gene as viral: its sequences are dust-masked and its "
        "genes are labelled viral in the manifest and outputs. Use `viralscan build ref` for "
        "a host + virus reference, or supply a viral-only FASTA/GTF.",
        gtf,
        n_genes,
        ", ".join(chromosomal[:5]) or "none",
    )


def _warn_whole_genome_only(whole: set[str], annotated: set[str]) -> None:
    """DEF-04: say which viruses are counted as one whole-genome unit (kept, never dropped)."""
    only = sorted(whole - annotated)
    if not only:
        return
    log.warning(
        "%d viral accession(s) have only a whole-genome unit (gene_biotype whole_genome): %s. "
        "Their counts are whole-genome, not per-gene.",
        len(only),
        ", ".join(only[:10]) + (" ..." if len(only) > 10 else ""),
    )


def prepare_reference_inputs(
    fasta: Path,
    gtf: Path,
    output_dir: Path,
    *,
    viral_gene_ids: set[str],
    mask: bool = True,
    strict_reference: bool = False,
    host_species: str = "unspecified",
) -> tuple[Path, Path]:
    """Apply the shared viral masking/manifest contract before production kb ref.

    *host_species* is recorded in the manifest only (REF-03): a user-supplied FASTA/GTF carries no
    species, so the caller says which one it is. It never changes the prepared FASTA or index.
    """
    records = validate_reference_records(fasta, near_duplicates="off")  # screened with the manifest
    viral_ids: set[str] = set()
    host_ids: set[str] = set()
    viral_genes_seen: set[str] = set()
    whole_genome_ids: set[str] = set()
    annotated_ids: set[str] = set()
    with gtf.open() as gtf_handle:  # streamed: the host GTF is large
        for line in gtf_handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) != 9:
                raise ValueError(f"Malformed GTF row in {gtf}: expected nine columns")
            gene = re.search(r'gene_id "([^"]+)"', fields[8])
            tx = re.search(r'transcript_id "([^"]+)"', fields[8])
            if not gene:
                continue
            if tx and fields[0] == tx.group(1) and fields[0] != gene.group(1):
                host_ids.add(fields[0])
            elif gene.group(1) in viral_gene_ids:
                viral_ids.add(fields[0])
                viral_genes_seen.add(gene.group(1))
                whole = 'gene_biotype "whole_genome"' in fields[8]
                (whole_genome_ids if whole else annotated_ids).add(fields[0])
    _warn_if_host_like(gtf, viral_ids, len(viral_genes_seen))
    _warn_whole_genome_only(whole_genome_ids, annotated_ids)
    if host_ids & viral_ids:
        raise ValueError("Reference seqnames mix host cDNA and viral gene identities")
    if mask and not viral_ids:
        raise ValueError(
            f"No viral sequence in {gtf} matches the viral gene IDs; masking would silently "
            "skip every record"
        )
    output_dir.mkdir(parents=True, exist_ok=True)
    viral_records = [(name, seq) for name, seq in records if name in viral_ids]
    prepared = output_dir / "reference.prepared.fa"
    replacement = {}
    if viral_records:
        with tempfile.TemporaryDirectory(prefix="reference-mask-", dir=output_dir) as work:
            viral_input = Path(work) / "viral.fa"
            _write_fasta(viral_input, viral_records)
            masked = Path(work) / "viral.masked.fa"
            chosen = _prepare_viral_fasta(
                viral_input,
                masked,
                mask=mask,
                label="Viral",
                mask_error="Reference masking was requested but dustmasker was unavailable or failed",
            )
            replacement = dict(validate_reference_records(chosen, near_duplicates="off"))
            if set(replacement) != {name for name, _ in viral_records} or any(
                len(replacement[name]) != len(seq) for name, seq in viral_records
            ):
                raise ValueError("Masking changed viral identifiers or sequence lengths")
    with open_maybe_gzip(fasta) as fasta_handle:  # --fasta may be .fa.gz
        headers = {
            line[1:].split()[0]: line[1:]
            for line in (raw.rstrip("\r\n") for raw in fasta_handle)
            if line.startswith(">")
        }
    _write_fasta(prepared, [(headers[name], replacement.get(name, seq)) for name, seq in records])
    validate_reference_records(prepared, near_duplicates="off")
    manifest = write_reference_manifest(
        prepared,
        output_dir / "reference_manifest.json",
        profile="curated",
        host_species=host_species,
        viral_identifiers=viral_ids,
        input_fasta=fasta,
        masking={"enabled": mask, "windows": list(DUST_WINDOWS), "level": DUST_LEVEL},
        strict_reference=strict_reference,
    )
    record_reference_build(manifest, fasta=prepared, gtf=gtf)
    return prepared, manifest


def _prepare_viral_fasta(
    viral_input: Path, masked: Path, *, mask: bool, label: str, mask_error: str
) -> Path:
    """Mask the viral FASTA when requested, then apply the low-complexity gate once."""
    if mask:
        masked.parent.mkdir(parents=True, exist_ok=True)
        if not mask_low_complexity(viral_input, masked):
            raise RuntimeError(mask_error)
    chosen = masked if mask else viral_input
    _enforce_low_complexity_gate(chosen, mask=mask, label=label)
    return chosen


def _parse_host_homology_paf(
    paf_text: str, viral_lengths: dict[str, int]
) -> dict[str, dict[str, object]]:
    """Retain host loci and the best alignment per **viral** genome.

    The viral panel is the minimap2 reference and the host genome the query (see
    ``measure_host_homology``), so a PAF line's target (columns 6-9) is the viral
    record and its query (columns 1-4) is the host contig. Identity, coverage and
    aligned bases are reported per viral genome; ``host_homology_max_query_coverage``
    keeps its name and is the fraction of the viral genome the alignment covers.
    """
    annotations = {
        identifier: {
            "host_homology_status": "measured",
            "host_homology_max_identity": 0.0,
            "host_homology_max_query_coverage": 0.0,
            "host_homology_max_aligned_bases": 0,
            "host_homology_best_target": "",
            "host_homology_loci": [],
        }
        for identifier in viral_lengths
    }
    for line in paf_text.splitlines():
        fields = line.split("\t")
        if len(fields) < 12 or fields[5] not in annotations:
            continue
        viral, viral_length, viral_start, viral_end = (
            fields[5],
            int(fields[6]),
            int(fields[7]),
            int(fields[8]),
        )
        matches, block_length = int(fields[9]), int(fields[10])
        host_length, host_start, host_end = int(fields[1]), int(fields[2]), int(fields[3])
        mapq = int(fields[11])
        if not (
            viral_length == viral_lengths[viral]
            and 0 <= viral_start < viral_end <= viral_length
            and 0 <= host_start < host_end <= host_length
            and fields[4] in {"+", "-"}
            and 0 <= matches <= block_length
            and block_length > 0
            and 0 <= mapq <= 255
        ):
            raise ValueError(f"Invalid host-homology PAF alignment for {viral}")
        identity = matches / block_length if block_length else 0.0
        coverage = (viral_end - viral_start) / viral_length if viral_length else 0.0
        current = annotations[viral]
        cast(list[dict[str, object]], current["host_homology_loci"]).append(
            {
                "viral_start": viral_start,
                "viral_end": viral_end,
                "host_contig": fields[0],
                "host_start": host_start,
                "host_end": host_end,
                "strand": fields[4],
                "identity": identity,
                "aligned_bases": block_length,
                "mapq": mapq,
            }
        )
        if identity > float(cast(float, current["host_homology_max_identity"])):
            current["host_homology_max_identity"] = identity
        if coverage > float(cast(float, current["host_homology_max_query_coverage"])):
            current["host_homology_max_query_coverage"] = coverage
        if block_length > int(cast(int, current["host_homology_max_aligned_bases"])):
            current.update(
                host_homology_max_aligned_bases=block_length,
                host_homology_best_target=fields[0],
            )
    return annotations


def measure_host_homology(
    viral_fasta: Path, host_genome: Path, output_tsv: Path, cores: int | None = None
) -> dict[str, dict[str, object]]:
    """Measure viral-sequence homology to the full host genome and retain raw metrics.

    The viral panel is indexed and the host genome streamed as the query. The
    reverse (genome as reference, ``-x asm10``) returned zero alignments for all
    2,343 genomes and costs ~13 GB to index (REF-07): asm presets want long
    colinear blocks, while viral/host homology is short diverged patches. Flags
    are those of ``scripts/ref07_host_homology_table.py``.
    """
    minimap2 = shutil.which("minimap2")
    if minimap2 is None:
        raise RuntimeError(
            "--genome-dlist requires minimap2 to annotate host-genome homology. "
            "Install the full ViralScan environment."
        )
    viral_lengths = {
        identifier: len(sequence) for identifier, sequence in _fasta_records(viral_fasta)
    }
    proc = subprocess.run(  # noqa: S603
        [
            minimap2,
            "-t",
            str(bounded_workers(HOMOLOGY_WORKERS, cores)),
            *("-c", "-k", "15", "-w", "10", "-N", "200", "-p", "0.01", "-s", "40", "-m", "20"),
            str(viral_fasta),
            str(host_genome),
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    annotations = _parse_host_homology_paf(proc.stdout, viral_lengths)
    output_tsv.parent.mkdir(parents=True, exist_ok=True)
    fields = ["accession_version", *next(iter(annotations.values()), {}).keys()]
    with output_tsv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for identifier, values in sorted(annotations.items()):
            writer.writerow(
                {
                    "accession_version": identifier,
                    **values,
                    "host_homology_loci": json.dumps(values["host_homology_loci"], sort_keys=True),
                }
            )
    return annotations


# ---------------------------------------------------------------------------
# Catalogue↔index reconciliation  (PLAN `CAT-31`, finding F-015)
# ---------------------------------------------------------------------------

#: Miss report written beside every built panel.
RECONCILIATION_REPORT_NAME = "catalogued_not_indexed.tsv"

#: Its columns, in order.
RECONCILIATION_REPORT_COLUMNS = ("accession", "family", "species", "status", "reason")

#: Repo-committed allowlist that makes a miss *deliberate* rather than *unnoticed*.
INDEX_EXCLUSIONS_NAME = "index_exclusions.tsv"

_ACCESSION_VERSION_RE = re.compile(r"\.\d+$")

STATUS_INTENTIONAL = "intentional"
STATUS_UNEXPLAINED = "unexplained"


def _packaged_data_path(filename: str) -> Path:
    """Return the path to a packaged ``viralscan/data`` file."""
    import importlib.resources

    return Path(str(importlib.resources.files("viralscan.data").joinpath(filename)))


def normalise_accession(accession: str) -> str:
    """Return the version-stripped, underscore-normalised base accession.

    Three spellings of one accession occur across this project's inputs, and
    comparing them verbatim is how a wrong count got reported in F-015:

    * ``NC_007605.1`` — how NCBI, the catalogue and the bundled GTF seqnames
      spell it;
    * ``NC 000883.2`` — space-separated, how VIRTUS2's ``200830_viruses.txt``
      lists accessions while its FASTA uses underscores;
    * ``M74117`` — bare, no version and no underscore at all.

    So: trim, upper-case, fold internal whitespace to ``_`` (spaces and tabs both
    occur), then drop a trailing ``.N``.  An unversioned accession is returned
    otherwise unchanged, which is the correct comparison key.
    """
    folded = re.sub(r"\s+", "_", accession.strip().upper())
    return _ACCESSION_VERSION_RE.sub("", folded)


class Reconciliation(NamedTuple):
    """Outcome of one catalogue↔panel comparison.

    ``rows`` is exactly the report content — one row per catalogued-but-not-
    indexed accession — while the three lists exist so callers do not have to
    re-filter it.
    """

    rows: list[dict[str, str]]
    intentional: list[str]
    unexplained: list[str]
    stale_exclusions: list[str]
    uncatalogued: list[str]


def _reject_conflicting_catalogue_row(
    tsv_path: Path, line_number: int, key: str, previous: dict[str, str], row: dict[str, str]
) -> None:
    """Fail on two catalogue rows for one accession that disagree about it.

    Identical duplicates collapse; conflicting ones are an error, because the
    reconciliation has to resolve an accession to one family and species to
    report it and cannot pick a winner without inventing a fact.
    """
    for column in ("accession_version", "species", "family"):
        first = (previous.get(column) or "").strip()
        second = (row.get(column) or "").strip()
        if first != second:
            raise ValueError(
                f"{tsv_path}:{line_number} catalogues {key} a second time with a conflicting "
                f"{column} ({second!r} vs {first!r}). The catalogue must hold one row per "
                "reference accession."
            )


def catalogue_detection_targets(
    path: os.PathLike[str] | str | None = None,
    *,
    panel: str | None = "shipped",
) -> dict[str, dict[str, str]]:
    """Map every catalogued accession to its catalogue row, keyed by base accession.

    Every row of ``virus_catalog.tsv`` in scope is a detection target: the
    catalogue records the reference ViralScan *claims* to quantify against, so a
    row that never reaches the index is a virus that is silently undetectable.

    Scope is the catalogue's ``panel`` column (MECH-A, 2026-09-29). The catalogue
    also names accessions that only the max panel indexes (``panel=max``) so the
    Virus Identity table can resolve them; they are not claims of the shipped
    panel. With the default ``panel="shipped"``, rows whose ``panel`` is set to
    anything else are skipped; a row with no ``panel`` value, or a catalogue
    without the column, stays in scope. ``panel=None`` reconciles every row.
    Within scope, the only sanctioned narrowing is :func:`load_index_exclusions`.

    Unlike :func:`viralscan._internal.virus_catalog.load_catalogue`, an absent or malformed
    catalogue raises :class:`ValueError` here instead of degrading to ``[]``.
    "Nothing to reconcile against" must not read as "nothing is missing", which
    is precisely the silence this guard exists to end.
    """
    from viralscan._internal.virus_catalog import catalogue_path

    tsv_path = Path(path) if path is not None else catalogue_path()
    if not tsv_path.is_file():
        raise ValueError(
            f"Reconciliation needs the virus catalogue but {tsv_path} does not exist. "
            "Pass an explicit path, or restore src/viralscan/data/virus_catalog.tsv."
        )

    targets: dict[str, dict[str, str]] = {}
    with open(tsv_path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = reader.fieldnames or []
        if "accession" not in fieldnames:
            raise ValueError(
                f"{tsv_path} has no 'accession' column (found: {fieldnames or 'none'}). The "
                "catalogue is the list of accessions the reference claims to detect, so its "
                "first column cannot be missing."
            )
        for line_number, row in enumerate(reader, start=2):
            accession = (row.get("accession") or "").strip()
            if not accession:
                raise ValueError(
                    f"{tsv_path}:{line_number} has an empty 'accession'. Every catalogue row "
                    "declares a reference genome, so a blank one is a malformed catalogue, not "
                    "an exclusion — record a deliberate omission in "
                    f"{INDEX_EXCLUSIONS_NAME} instead."
                )
            row_panel = (row.get("panel") or "").strip()
            if panel is not None and row_panel and row_panel != panel:
                continue
            key = normalise_accession(accession)
            previous = targets.get(key)
            if previous is not None:
                _reject_conflicting_catalogue_row(tsv_path, line_number, key, previous, row)
                continue
            targets[key] = {
                name: (value or "").strip() for name, value in row.items() if name is not None
            }
    if not targets:
        raise ValueError(f"{tsv_path} holds a header but no catalogue rows.")
    return targets


def load_index_exclusions(
    path: os.PathLike[str] | str | None = None,
) -> dict[str, dict[str, str]]:
    """Load the reviewed allowlist of deliberate catalogue omissions.

    ``index_exclusions.tsv`` carries columns ``accession``, ``reason`` and
    ``decided_by``.  ``#`` comment lines and blank lines are ignored, including
    above the header, so the file can state the contract that governs it.  Both
    ``reason`` and ``decided_by`` must be non-empty: a miss declared intentional
    with nobody's name against it is not a decision, it is the bug wearing a
    label.
    """
    tsv_path = Path(path) if path is not None else _packaged_data_path(INDEX_EXCLUSIONS_NAME)
    if not tsv_path.is_file():
        raise ValueError(
            f"Index-exclusion allowlist not found: {tsv_path}. It ships as "
            f"src/viralscan/data/{INDEX_EXCLUSIONS_NAME}; without it every catalogued miss "
            "counts as unexplained."
        )

    exclusions: dict[str, dict[str, str]] = {}
    with open(tsv_path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(
            (line for line in handle if not line.lstrip().startswith("#")),
            delimiter="\t",
        )
        fieldnames = reader.fieldnames or []
        required = ("accession", "reason", "decided_by")
        missing = [column for column in required if column not in fieldnames]
        if missing:
            raise ValueError(
                f"{tsv_path} is missing the column(s) {missing} (found: {fieldnames or 'none'}). "
                f"It must have {list(required)}."
            )
        for row in reader:
            accession = (row.get("accession") or "").strip()
            if not accession:
                continue
            for column in ("reason", "decided_by"):
                if not (row.get(column) or "").strip():
                    raise ValueError(
                        f"{tsv_path} excludes {accession} without a {column}. A catalogued "
                        "miss may only be declared intentional with a reason and a decider."
                    )
            exclusions[normalise_accession(accession)] = {
                "reason": (row.get("reason") or "").strip(),
                "decided_by": (row.get("decided_by") or "").strip(),
            }
    return exclusions


def reconcile_catalogue_against_panel(
    emitted_accessions: Iterable[str],
    targets: dict[str, dict[str, str]],
    exclusions: dict[str, dict[str, str]],
) -> Reconciliation:
    """Compare the accessions a build emits against the catalogue's claim.

    *emitted_accessions* are the identifiers of the panel FASTA being indexed;
    *targets* and *exclusions* come from :func:`catalogue_detection_targets` and
    :func:`load_index_exclusions`.  Comparison is on the normalised base
    accession, so a version bump between the catalogue and NCBI does not read as
    a miss.
    """
    emitted = {normalise_accession(accession) for accession in emitted_accessions}
    rows: list[dict[str, str]] = []
    intentional: list[str] = []
    unexplained: list[str] = []
    for key, target in sorted(targets.items()):
        if key in emitted:
            continue
        allowance = exclusions.get(key)
        if allowance is None:
            reason = (
                f"no record for {key} in the assembled panel FASTA and no decision recorded in "
                f"{INDEX_EXCLUSIONS_NAME}"
            )
            status = STATUS_UNEXPLAINED
            unexplained.append(key)
        else:
            reason = allowance["reason"]
            status = STATUS_INTENTIONAL
            intentional.append(key)
        rows.append(
            {
                "accession": key,
                "family": target.get("family", ""),
                "species": target.get("species", ""),
                "status": status,
                "reason": reason,
            }
        )
    rows.sort(key=lambda row: (row["family"], row["accession"]))
    # An exclusion earns its place only while its accession is catalogued *and*
    # still absent from the panel. Once the panel indexes it anyway — or the
    # catalogue drops it — the allowlist is asserting something untrue, so it is
    # reported for review rather than left to rot into a permanent blind spot.
    still_excluded = set(targets) - emitted
    return Reconciliation(
        rows=rows,
        intentional=sorted(intentional),
        unexplained=sorted(unexplained),
        stale_exclusions=sorted(set(exclusions) - still_excluded),
        uncatalogued=sorted(emitted - set(targets)),
    )


def write_reconciliation_report(result: Reconciliation, output: Path) -> Path:
    """Write ``catalogued_not_indexed.tsv``; a clean reconciliation writes the header alone."""
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(RECONCILIATION_REPORT_COLUMNS), delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(result.rows)
    return output


def reconcile_reference_panel(
    panel_fasta: os.PathLike[str] | str,
    *,
    catalogue: os.PathLike[str] | str | None = None,
    exclusions: os.PathLike[str] | str | None = None,
    report: os.PathLike[str] | str | None = None,
) -> Reconciliation:
    """Reconcile *panel_fasta* against the catalogue, optionally writing the report.

    The FASTA is the comparison point rather than ``panel.t2g`` because a FASTA
    record identifier *is* an accession, while a t2g gene ID is an accession plus
    a gene suffix (``NC_001526.4_HpV16gp3``) — recovering the accession from it
    needs prefix matching, which is the fragile step that produced the wrong
    count in F-015.
    """
    fasta_path = Path(panel_fasta)
    if not fasta_path.is_file():
        raise ValueError(f"Panel FASTA to reconcile does not exist: {fasta_path}")
    result = reconcile_catalogue_against_panel(
        (identifier for identifier, _sequence in _fasta_records(fasta_path)),
        catalogue_detection_targets(catalogue),
        load_index_exclusions(exclusions),
    )
    if report is not None:
        write_reconciliation_report(result, Path(report))
    return result


def _listing(items: list[str], limit: int = 12) -> str:
    """Join *items* for display, truncating so a banner stays readable."""
    shown = ", ".join(items[:limit])
    return shown if len(items) <= limit else f"{shown} (+{len(items) - limit} more)"


def format_reconciliation_summary(result: Reconciliation, report: Path) -> str:
    """Return the operator-facing reconciliation block, loud whenever a miss exists.

    A string rather than a print, so the build script, the tests and any later
    caller all read the same wording.
    """
    if not result.rows and not result.stale_exclusions:
        return (
            "  catalogue<->index reconciliation: every catalogued accession is in the panel "
            f"({RECONCILIATION_REPORT_NAME} written with no rows at {report})"
        )

    by_family: dict[str, list[dict[str, str]]] = {}
    for row in result.rows:
        by_family.setdefault(row["family"], []).append(row)

    width = 78
    lines = [
        "",
        "=" * width,
        f"  CATALOGUE <-> INDEX RECONCILIATION: {len(result.rows)} catalogued accession(s) "
        "are NOT in this panel",
        "=" * width,
        f"  report      : {report}",
        f"  intentional : {len(result.intentional)} (a decision is recorded in "
        f"{INDEX_EXCLUSIONS_NAME})",
        f"  UNEXPLAINED : {len(result.unexplained)}",
        "",
    ]
    for family in sorted(by_family):
        lines.append(f"  {family} — {len(by_family[family])} not indexed")
        for row in by_family[family]:
            marker = "intentional" if row["status"] == STATUS_INTENTIONAL else "UNEXPLAINED"
            lines.append(f"    {row['accession']:<14s} {marker:<12s} {row['species']}")
        lines.append("")
    lines += [
        "  A catalogued virus that is not indexed is UNDETECTABLE: no read threshold can",
        "  recover a read with no k-mer in the index. For each miss, either index it, or",
        f"  record the decision in src/viralscan/data/{INDEX_EXCLUSIONS_NAME} as",
        "  accession / reason / decided_by. A miss with no recorded decision stays UNEXPLAINED",
        "  and fails any build run with --strict-reconciliation.",
    ]
    if result.stale_exclusions:
        lines += [
            "",
            f"  STALE {INDEX_EXCLUSIONS_NAME} ENTRIES ({len(result.stale_exclusions)}) — the panel "
            "indexes them, or the catalogue no longer lists them: "
            + _listing(result.stale_exclusions),
        ]
    if result.uncatalogued:
        lines += [
            "",
            f"  Also indexed but absent from the catalogue ({len(result.uncatalogued)}): "
            + _listing(result.uncatalogued),
        ]
    lines.append("=" * width)
    return "\n".join(lines)


def reconciliation_failure(result: Reconciliation, *, strict: bool, report: Path) -> Optional[str]:
    """Return the message a strict build should exit with, or ``None`` to continue.

    Non-strict by default so an in-progress catalogue still yields a usable index
    plus the report: a build that refuses to run is not a build that reports.
    ``strict=True`` is the CI contract, where a newly-dropped accession is a
    silent sensitivity regression rather than a known one.
    """
    if not strict or not result.unexplained:
        return None
    return (
        f"ERROR: {len(result.unexplained)} catalogued accession(s) are not in the panel and "
        f"have no decision recorded in {INDEX_EXCLUSIONS_NAME}: "
        + ", ".join(result.unexplained)
        + f". See {report} (PLAN CAT-31, finding F-015). Index them, record an explicit "
        "exclusion, or re-run without --strict-reconciliation to accept the reduced panel."
    )


def _list_ensembl_files(species_name: str, url_base: str, retries: int = 3) -> list[str]:
    """Scrape the Ensembl HTTP index page and return file-name links."""
    import html.parser

    class _Parser(html.parser.HTMLParser):
        def __init__(self) -> None:
            super().__init__()
            self.links: list[str] = []

        def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
            if tag == "a":
                for k, v in attrs:
                    if k == "href" and v and not v.startswith("?") and not v.startswith("/"):
                        self.links.append(v)

    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url_base, timeout=30) as resp:  # noqa: S310
                html_bytes = resp.read()
            break
        except Exception as exc:
            if attempt < retries - 1:
                wait = 2**attempt
                log.warning(
                    "Could not list Ensembl directory %s (%s); retrying in %ds …",
                    url_base,
                    exc,
                    wait,
                )
                time.sleep(wait)
            else:
                raise RuntimeError(f"Could not list Ensembl directory {url_base}: {exc}") from exc

    parser = _Parser()
    parser.feed(html_bytes.decode("utf-8", errors="replace"))
    return parser.links


def fetch_host_cdna(
    species: str,
    out_dir: os.PathLike[str] | str = "viralscan_host_ref",
    *,
    output: os.PathLike[str] | str | None = None,
    cache_dir: Optional[os.PathLike[str] | str] = None,
    ensembl_release: Optional[int] = None,
) -> tuple[Path, Path]:
    """Download Ensembl cDNA FASTA (gzipped) and GTF for *species*.

    Parameters
    ----------
    species:
        Short species name, e.g. ``"human"``, ``"mouse"``.  Run
        ``viralscan build ref --list-species`` to see all supported names.
    out_dir:
        Directory where downloaded files will be *copied* (symlinked from cache).
    cache_dir:
        Root of the download cache.  Defaults to ``~/.cache/viralscan/ensembl``.
        Files are cached under ``<species>/release-<N>/`` because the Ensembl cDNA
        filename carries no release number.
    ensembl_release:
        Pin an Ensembl release.  ``None`` resolves the current release from
        ``pub/VERSION`` and raises ``RuntimeError`` if that cannot be read.

    Returns
    -------
    (fasta_path, gtf_path): paths to the local gzipped FASTA and GTF.
    """
    key = _ensembl_species_key(species)
    ens_name, assembly = ENSEMBL_SPECIES[key]

    if cache_dir is None:
        cache_dir = Path.home() / ".cache" / "viralscan" / "ensembl" / key
    else:
        cache_dir = Path(cache_dir) / key

    release = int(ensembl_release) if ensembl_release is not None else _ensembl_release()
    log.info("Using Ensembl release %d", release)
    cache_dir = cache_dir / f"release-{release}"
    cache_dir.mkdir(parents=True, exist_ok=True)

    out_dir = Path(output if output is not None else out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # ── cDNA FASTA ──────────────────────────────────────────────────────────
    cdna_base = _ENSEMBL_FTP.format(release=release, species=ens_name)
    cdna_links = _list_ensembl_files(ens_name, cdna_base)
    cdna_files = [f for f in cdna_links if re.search(r"\.cdna\.all\.fa\.gz$", f)]
    if not cdna_files:
        raise RuntimeError(
            f"Could not find a cdna.all.fa.gz file at {cdna_base}. "
            "Ensembl may have reorganised their FTP layout."
        )
    cdna_filename = cdna_files[0]
    cdna_cache = cache_dir / cdna_filename
    if not cdna_cache.exists():
        _download(cdna_base + cdna_filename, cdna_cache)
    else:
        _verify_cached_download(cdna_cache)
        log.info("Using cached cDNA FASTA: %s", cdna_cache)

    cdna_out = out_dir / cdna_filename
    # Always refresh: the filename is release-agnostic, so a stale copy from another
    # release in a reused out_dir must not win.
    shutil.copy2(cdna_cache, cdna_out)
    source_receipt = cdna_cache.with_suffix(cdna_cache.suffix + ".retrieval.json")
    if source_receipt.is_file():
        shutil.copy2(source_receipt, cdna_out.with_suffix(cdna_out.suffix + ".retrieval.json"))

    # ── GTF ─────────────────────────────────────────────────────────────────
    gtf_base = _ENSEMBL_GTF.format(release=release, species=ens_name)
    gtf_links = _list_ensembl_files(ens_name, gtf_base)
    # We want the toplevel (not abinitio, not chr patch_hapl_scaff, not README)
    gtf_files = [
        f
        for f in gtf_links
        if re.search(r"\.\d+\.gtf\.gz$", f) and "abinitio" not in f and "chr_patch" not in f
    ]
    if not gtf_files:
        raise RuntimeError(f"Could not find a release-numbered .gtf.gz at {gtf_base}.")
    gtf_filename = gtf_files[0]
    gtf_cache = cache_dir / gtf_filename
    if not gtf_cache.exists():
        _download(gtf_base + gtf_filename, gtf_cache)
    else:
        _verify_cached_download(gtf_cache)
        log.info("Using cached GTF: %s", gtf_cache)

    gtf_out = out_dir / gtf_filename
    shutil.copy2(gtf_cache, gtf_out)

    return cdna_out, gtf_out


# ---------------------------------------------------------------------------
# Viral GTF helper (port of extras/Viral_GTF_maker.py)
# ---------------------------------------------------------------------------


def host_cdna_as_gtf(
    host_fasta_gz: os.PathLike[str] | str, out_path: os.PathLike[str] | str
) -> int:
    """Write a cDNA-level GTF from an Ensembl cDNA FASTA (seqname = transcript ID).

    ``kb ref`` extracts cDNA by matching each GTF seqname against a FASTA sequence
    header.  Ensembl ships a *cDNA* FASTA (headers are ENST transcript IDs) but its
    companion GTF is *chromosomal* (seqnames ``1``, ``2``, ``X`` …).  Handing that
    pair to ``kb ref`` makes it hang forever at "Splitting genome" because no
    chromosomal seqname matches a cDNA header.  Emitting one gene/transcript/exon
    per cDNA record — seqname = transcript ID, ``gene_id`` = the ``gene:ENSG…``
    field, coordinates ``1..length`` — makes the GTF consistent with the FASTA.

    Ensembl cDNA header example::

        >ENST00000632684.1 cdna chromosome:GRCh38:… gene:ENSG00000273663.1 gene_biotype:…

    Parameters
    ----------
    host_fasta_gz:
        Path to the gzip-compressed Ensembl cDNA FASTA.
    out_path:
        Destination path for the generated (plain-text) GTF.

    Returns
    -------
    Number of transcript records written.
    """
    n = 0
    current_id: Optional[str] = None
    current_gene = ""
    current_len = 0

    with gzip.open(host_fasta_gz, "rt") as fasta, open(out_path, "w") as out:

        def _flush() -> None:
            nonlocal n
            if current_id is None:
                return
            attrs = f'gene_id "{current_gene}"; transcript_id "{current_id}";'
            for feature in ("gene", "transcript", "exon"):
                out.write(
                    f"{current_id}\tEnsembl_cDNA\t{feature}\t1\t{current_len}\t.\t+\t.\t{attrs}\n"
                )
            n += 1

        for raw in fasta:
            raw = raw.rstrip()
            if raw.startswith(">"):
                _flush()
                parts = raw[1:].split()
                current_id = parts[0]
                current_gene = next(
                    (p[len("gene:") :] for p in parts if p.startswith("gene:")), parts[0]
                )
                current_len = 0
            else:
                current_len += len(raw)

        _flush()

    return n


# ---------------------------------------------------------------------------
# Main public function
# ---------------------------------------------------------------------------


def _write_index_manifest(
    index_path: Path,
    *,
    host_gtf: Optional[Path],
    viral_gtf: Path,
    builder: str,
    extra: dict[str, object],
    fasta: Path,
    gtf: Path,
) -> Path:
    """Write the index build manifest (PLAN ``DEF-03``) after a successful ``kb ref``."""
    from viralscan._internal.virus_identity import gtf_gene_ids, write_build_manifest

    def _file(path: Path) -> dict[str, str]:
        return {"path": str(path.resolve()), "sha256": sha256_file(path)}

    path = write_build_manifest(
        index_path,
        gtf_gene_ids(host_gtf) if host_gtf else (),
        gtf_gene_ids(viral_gtf),
        provenance={
            "builder": builder,
            **extra,
            "fasta": _file(fasta),
            "gtf": _file(gtf),
            "viral_gtf": _file(viral_gtf),
        },
    )
    log.info("Index build manifest: %s", path)
    return path


def _run_kb_ref(cmd: list[str], out_dir: Path) -> dict[str, object]:
    """Isolate kb's scratch directory from the checkout and concurrent builds."""
    started = time.perf_counter()
    before = os.times()
    with tempfile.TemporaryDirectory(prefix="kb-ref-", dir=out_dir) as work:
        # kb skips index/t2g generation when they already exist unless told to
        # overwrite, which would pair fresh combined.fa/gtf with a stale index (C-05).
        extra = ["--tmp", str(Path(work) / "tmp")]
        if "--overwrite" not in cmd:
            extra.append("--overwrite")
        command = cmd[:2] + extra + cmd[2:]
        log.info("Running: %s", " ".join(command))
        run_in_group(command)
    after = os.times()
    return {
        "elapsed_seconds": time.perf_counter() - started,
        "child_user_cpu_seconds": after.children_user - before.children_user,
        "child_system_cpu_seconds": after.children_system - before.children_system,
        # RUSAGE_CHILDREN ru_maxrss is the high-water mark over every child this
        # process has reaped (dustmasker, minimap2, ... as well as kb), not kb alone.
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
        "peak_rss_scope": "max_over_all_child_processes",
    }


def _is_gzip_file(path: Path) -> bool:
    with open(path, "rb") as fh:
        return fh.read(2) == b"\x1f\x8b"


def _prepare_genome_dlist(fasta: Path, genome_dlist: Path, out_dir: Path) -> Path:
    """Combine *fasta* and *genome_dlist* into one FASTA for ``kb ref --d-list`` (Q77).

    ``kb ref`` defaults to using the input FASTA itself as its D-list; supplying
    ``--d-list <genome.fa>`` alone replaces that default and drops k-mers from
    unannotated viral/host regions in *fasta*. Concatenating both into one FASTA
    preserves the default D-list while adding genomic decoy k-mers.
    """
    out = out_dir / "dlist_combined_genome.fa"
    with open(out, "wb") as dst:
        for src_path in (fasta, genome_dlist):
            if _is_gzip_file(src_path):
                with gzip.open(src_path, "rb") as src:
                    shutil.copyfileobj(src, dst)
            else:
                with open(src_path, "rb") as src:
                    shutil.copyfileobj(src, dst)
            dst.write(b"\n")
    return out


def _finish_reference_build(
    out_dir: Path,
    fasta: Path,
    gtf: Path,
    manifest: Path,
    *,
    run_kb_ref: bool,
    genome_dlist: Optional[Path],
    host_gtf: Optional[Path],
    viral_gtf: Path,
    builder: str,
    extra: dict[str, object],
    cores: int | None = None,
) -> tuple[Optional[Path], Optional[Path]]:
    """One index invocation and receipt boundary for both native source adapters."""
    index = t2g = None
    command = resources = None
    if run_kb_ref:
        kb_bin = shutil.which("kb")
        if kb_bin is None:
            raise RuntimeError(
                "'kb' not found on PATH but index construction was requested. "
                "Install the full ViralScan environment or pass --no-kb-ref explicitly."
            )
        index, t2g = out_dir / "index.idx", out_dir / "t2g.txt"
        command = [
            kb_bin,
            "ref",
            "-t",
            str(bounded_workers(KB_WORKERS, cores)),
            "-i",
            str(index),
            "-g",
            str(t2g),
            "-f1",
            str(out_dir / "cdna.fa"),
        ]
        temp_dlist: Optional[Path] = None
        if genome_dlist:
            if fasta.is_file() and genome_dlist.is_file():
                temp_dlist = _prepare_genome_dlist(fasta, genome_dlist, out_dir)
                dlist_arg = temp_dlist
            else:
                dlist_arg = genome_dlist
            command.extend(["--d-list", str(dlist_arg)])
        command.extend([str(fasta), str(gtf)])
        try:
            resources = _run_kb_ref(command, out_dir)
            log.info("kb ref complete. Index: %s", index)
            _write_index_manifest(
                index,
                host_gtf=host_gtf,
                viral_gtf=viral_gtf,
                builder=builder,
                extra=extra,
                fasta=fasta,
                gtf=gtf,
            )
            record_index_inspect(index)  # PLAN CAT-40: max EC size / ECs discarded, non-fatal
        except subprocess.CalledProcessError as exc:
            log.error("kb ref failed (exit %d); FASTA and GTF are still available.", exc.returncode)
            raise
        finally:
            if temp_dlist is not None:
                temp_dlist.unlink(missing_ok=True)
    record_reference_build(
        manifest,
        fasta=fasta,
        gtf=gtf,
        t2g=t2g,
        command=command,
        resources=resources,
        index=index,
    )
    return index, t2g


def build_combined_reference(
    host_species: str,
    virus_accessions: Iterable[str],
    out_dir: os.PathLike[str] | str = "viralscan_ref",
    *,
    output: os.PathLike[str] | str | None = None,
    email: Optional[str] = None,
    api_key: Optional[str] = None,
    cache_dir: Optional[os.PathLike[str] | str] = None,
    run_kb_ref: bool = True,
    include_anellovirus: bool = False,
    allow_partial_panel: bool = False,
    profile: str = "curated",
    genome_dlist: Optional[os.PathLike[str] | str] = None,
    mask: bool = True,
    ensembl_release: Optional[int] = None,
    strict_reference: bool = False,
    cores: int | None = None,
) -> dict[str, Optional[Path]]:
    """Build a combined host + virus kallisto reference.

    Steps
    -----
    1. Download Ensembl cDNA FASTA + GTF for *host_species*.
    2. Download NCBI FASTA for each accession in *virus_accessions*
       (via :func:`viralscan.references.fetch_reference`).
    3. If *include_anellovirus*, fetch the 2,041 packaged anellovirus accessions
       (skip-and-log on individual failures; abort only if >50% fail).
    4. Emit catalogue/NCBI gene structure, or a whole-genome placeholder when absent.
    5. Concatenate decompressed host cDNA + viral FASTAs → plain-text ``combined.fa``.
    6. Concatenate host GTF + viral GTFs → ``combined.gtf``.
    7. If *run_kb_ref* is ``True`` and ``kb`` is on ``$PATH``:
       ``kb ref -i index.idx -g t2g.txt -f1 cdna.fa combined.fa combined.gtf``

    Parameters
    ----------
    host_species:
        Short species name, e.g. ``"human"``.
    virus_accessions:
        List of NCBI accession numbers (e.g. ``["NC_045512.2"]``).
    out_dir:
        Destination directory for all output files.
    email:
        E-mail address for NCBI E-utilities (recommended, avoids throttling).
    api_key:
        NCBI API key for higher request rate.
    cache_dir:
        Cache root; defaults to ``~/.cache/viralscan``.
    run_kb_ref:
        Whether to run ``kb ref`` after concatenating files.
    include_anellovirus:
        When ``True``, union the full packaged anellovirus accession
        table into the reference.  Accessions already in *virus_accessions* are
        de-duplicated so they are not fetched twice.  Use ``--no-anellovirus``
        (via :func:`build_ref_main`) to skip. The v3 default is ``False``.

    Returns
    -------
    dict with keys: ``fasta``, ``gtf``, ``index`` (None if *run_kb_ref* is
    False), ``t2g`` (None if *run_kb_ref* is False).
    """
    # Late import to avoid circular dependency at module load time.
    from viralscan._internal.scripts.ncbi_fetch import fetch_reference as _ncbi_fetch

    # API-2: accept a bare accession string without splitting it into single characters.
    virus_accessions = (
        [virus_accessions] if isinstance(virus_accessions, str) else list(virus_accessions)
    )
    if not virus_accessions and not include_anellovirus:
        raise ValueError("virus_accessions must be non-empty unless include_anellovirus=True")
    out_dir = Path(output if output is not None else out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    genome_dlist_path = Path(genome_dlist) if genome_dlist else None
    if genome_dlist_path and not genome_dlist_path.is_file():
        raise ValueError(f"Genome D-list FASTA does not exist: {genome_dlist_path}")

    ncbi_cache = Path(cache_dir) / "ncbi" if cache_dir else None

    log.info("Step 1/5  Fetching host cDNA for '%s' …", host_species)
    # NB: the chromosomal GTF returned here is intentionally NOT used for the combined
    # GTF (see Step 5) — it is kept only for provenance. The combined GTF is generated
    # from the cDNA FASTA headers so seqnames match.
    host_fasta_gz, _host_gtf_gz = fetch_host_cdna(
        host_species, out_dir / "host", cache_dir=cache_dir, ensembl_release=ensembl_release
    )

    if virus_accessions:
        log.info("Step 2/5  Fetching %d viral accessions from NCBI …", len(virus_accessions))
        viral_fasta_path, viral_gtf_path = _ncbi_fetch(
            virus_accessions,
            out_dir=out_dir / "viral",
            email=email,
            api_key=api_key,
            cache_dir=ncbi_cache,
        )
    else:
        log.info("Step 2/5  No extra --virus-accessions; building host + anellovirus panel …")
        (out_dir / "viral").mkdir(parents=True, exist_ok=True)
        viral_fasta_path = out_dir / "viral" / "viral.fa"
        viral_gtf_path = out_dir / "viral" / "viral.gtf"
        viral_fasta_path.write_text("", encoding="utf-8")
        viral_gtf_path.write_text("", encoding="utf-8")

    if include_anellovirus:
        from viralscan._internal.anellovirus import load_accession_table as _load_anello_table
        from viralscan._internal.scripts.ncbi_fetch import (
            DEFAULT_CACHE_DIR as _NCBI_DEFAULT_CACHE,
        )
        from viralscan._internal.scripts.ncbi_fetch import (
            NCBIFetchError as _NCBIFetchError,
        )
        from viralscan._internal.scripts.ncbi_fetch import (
            _fetch_one,
        )

        anello_rows = _load_anello_table()
        all_anello_accs = {row["accession"].strip() for row in anello_rows}
        # REF-3: deduplicate by base accession (ignoring .N version mismatch).
        seen_base = {normalise_accession(a) for a in virus_accessions}
        new_anello = sorted(a for a in all_anello_accs if normalise_accession(a) not in seen_base)
        anello_cache = ncbi_cache if ncbi_cache is not None else _NCBI_DEFAULT_CACHE

        log.info(
            "Step 2b/5  Including %d anellovirus accessions (use --no-anellovirus to skip).",
            len(new_anello),
        )

        anello_failures: list[str] = []
        with (
            open(viral_fasta_path, "a", encoding="utf-8") as _anello_fh,
            open(viral_gtf_path, "a", encoding="utf-8") as _anello_gtf_fh,
        ):
            for i, acc in enumerate(new_anello, 1):
                if i % 250 == 0:
                    log.info("  Anellovirus fetch progress: %d / %d", i, len(new_anello))
                try:
                    fasta_p, gtf_p = _fetch_one(acc, anello_cache, email, api_key)
                    text = fasta_p.read_text()
                    if text and not text.endswith("\n"):
                        text += "\n"
                    _anello_fh.write(text)
                    # REF-3: preserve fetched NCBI GTFs so uncatalogued anelloviruses
                    # retain real CDS structure instead of falling back to placeholders.
                    if gtf_p is not None and gtf_p.is_file():
                        gtf_text = gtf_p.read_text()
                        if gtf_text.strip():
                            if not gtf_text.endswith("\n"):
                                gtf_text += "\n"
                            _anello_gtf_fh.write(gtf_text)
                except _NCBIFetchError as exc:
                    anello_failures.append(f"{acc}: {exc}")

        if anello_failures:
            missing_report = out_dir / "missing_accessions.tsv"
            missing_report.write_text(
                "accession\terror\n"
                + "\n".join(
                    failure.split(": ", 1)[0] + "\t" + failure.split(": ", 1)[-1]
                    for failure in anello_failures
                )
                + "\n",
                encoding="utf-8",
            )
            fail_frac = len(anello_failures) / len(new_anello) if new_anello else 0.0
            log.warning(
                "Anellovirus fetch: %d / %d accessions failed (%.0f%%).",
                len(anello_failures),
                len(new_anello),
                fail_frac * 100,
            )
            if not allow_partial_panel:
                raise RuntimeError(
                    f"Anellovirus fetch failed for {len(anello_failures)}/{len(new_anello)} "
                    f"accessions. See {missing_report}. Re-run after fixing retrieval, or "
                    "explicitly use --allow-partial-panel."
                )
            log.warning(
                "Continuing with %d successfully-fetched anellovirus accessions.",
                len(new_anello) - len(anello_failures),
            )

    # PLAN REF-03: the viral panel gets the same masking and k-mer gate as the dedicated
    # anellovirus builder. Only the viral FASTA: host cDNA is full of poly-A. N keeps lengths,
    # so the GTF coordinates below are unaffected.
    original_viral_fasta = viral_fasta_path
    validate_reference_records(
        original_viral_fasta, near_duplicates="off"
    )  # screened with the manifest
    viral_provenance = _input_provenance(original_viral_fasta)
    if include_anellovirus:
        from viralscan._internal.scripts.ncbi_fetch import cached_accession_provenance

        for acc, _seq in _fasta_records(original_viral_fasta):
            if acc not in viral_provenance:
                viral_provenance[acc] = cached_accession_provenance(acc, anello_cache)
    viral_fasta_path = _prepare_viral_fasta(
        viral_fasta_path,
        out_dir / "viral" / "viral.masked.fa",
        mask=mask,
        label="Viral",
        mask_error="Masking was requested but dustmasker was unavailable or failed. "
        "Install BLAST+ or pass --no-mask explicitly.",
    )

    log.info("Step 3/5  Building viral GTF …")
    # Build per-accession GTF blocks using accession-specific FASTA
    # (ncbi_fetch returns a concatenated FASTA; we split on accession headers)
    anello_accessions: set[str] = set()
    if include_anellovirus:
        from viralscan._internal.anellovirus import load_accession_table

        anello_accessions = {row["accession"].strip() for row in load_accession_table()}

    # CAT-01: reuse the real CDS structure NCBI already returned. Before this,
    # the fetched GTF was discarded and every non-anellovirus accession became a
    # single whole-genome gene, which silently disabled gene programmes.
    real_gtf_blocks: dict[str, list[str]] = {}
    try:
        with open(viral_gtf_path) as gtf_fh:
            real_gtf_blocks = index_gtf_by_seqname(gtf_fh.read())
    except OSError as exc:
        log.warning("Could not read the fetched viral GTF (%s); using placeholders.", exc)

    our_viral_gtf = out_dir / "viral" / "viral_whole_genome.gtf"
    our_viral_gtf.parent.mkdir(parents=True, exist_ok=True)
    annotation_sources, placeholder_accessions = _emit_viral_gtf(
        viral_fasta_path,
        our_viral_gtf,
        anello_accessions=anello_accessions,
        real_gtf_blocks=real_gtf_blocks,
        ncbi_cache=ncbi_cache,
    )

    total_blocks = sum(annotation_sources.values())
    log.info(
        "Viral annotation: %d real CDS from the anellovirus catalogue, %d real CDS from NCBI, "
        "%d whole-genome placeholders (of %d accessions).",
        annotation_sources["catalogue"],
        annotation_sources["ncbi"],
        annotation_sources["placeholder"],
        total_blocks,
    )
    if placeholder_accessions:
        # A placeholder is a competition bucket, not a measurement: gene
        # programmes cannot resolve a marker against a whole-genome feature.
        log.warning(
            "%d accession(s) have no CDS annotation and fall back to a whole-genome "
            "feature; gene programmes will not resolve for them: %s%s",
            len(placeholder_accessions),
            ", ".join(placeholder_accessions[:10]),
            " …" if len(placeholder_accessions) > 10 else "",
        )

    log.info("Step 4/5  Concatenating FASTA …")
    combined_fasta = out_dir / "combined.fa"
    with open(combined_fasta, "wb") as out_fh:
        # Decompress host cDNA gzip into combined
        with gzip.open(host_fasta_gz, "rb") as gz_fh:
            shutil.copyfileobj(gz_fh, out_fh)
        # Append viral FASTA (plain text from NCBI fetch)
        with open(viral_fasta_path, "rb") as vf:
            shutil.copyfileobj(vf, out_fh)

    log.info("Step 5/5  Concatenating GTF …")
    # The Ensembl companion GTF (host_gtf_gz) is *chromosomal* (seqnames 1/2/X) and
    # does NOT match the cDNA FASTA headers (ENST…), which would make kb ref hang at
    # "Splitting genome". Generate a cDNA-level host GTF from the FASTA instead.
    host_cdna_gtf = out_dir / "host" / "host_cdna.gtf"
    host_cdna_gtf.parent.mkdir(parents=True, exist_ok=True)
    n_host_tx = host_cdna_as_gtf(host_fasta_gz, host_cdna_gtf)
    log.info("  Host cDNA GTF: %s (%d transcripts)", host_cdna_gtf, n_host_tx)

    combined_gtf = out_dir / "combined.gtf"
    with open(combined_gtf, "wb") as out_fh:
        with open(host_cdna_gtf, "rb") as host_fh:
            shutil.copyfileobj(host_fh, out_fh)
        # Append viral GTF
        with open(our_viral_gtf, "rb") as vf:
            shutil.copyfileobj(vf, out_fh)

    log.info("Combined FASTA: %s", combined_fasta)
    log.info("Combined GTF:   %s", combined_gtf)

    viral_identifiers = {identifier for identifier, _ in _fasta_records(viral_fasta_path)}
    manifest_profile = "anellovirus-expanded" if include_anellovirus else profile
    homology_annotations = (
        measure_host_homology(
            viral_fasta_path,
            genome_dlist_path,
            out_dir / "host_homology_annotations.tsv",
            cores=cores,
        )
        if genome_dlist_path
        else None
    )
    manifest_path = write_reference_manifest(
        combined_fasta,
        out_dir / "reference_manifest.json",
        profile=manifest_profile,
        host_species=host_species,
        viral_identifiers=viral_identifiers,
        annotations=homology_annotations,
        genome_dlist=genome_dlist_path,
        provenance=viral_provenance,
        host_provenance=_host_input_provenance(host_fasta_gz, host_species),
        source_adapters=["ensembl_cdna", "ncbi_genbank"],
        strict_reference=strict_reference,
        masking={
            "enabled": mask,
            "windows": list(DUST_WINDOWS),
            "level": DUST_LEVEL,
            "input_viral_fasta_sha256": sha256_file(original_viral_fasta),
        },
        decisions=[
            {
                "accession_version": failure.split(": ", 1)[0],
                "status": "missing",
                "reason": failure.split(": ", 1)[-1],
            }
            for failure in (anello_failures if include_anellovirus else [])
        ],
    )

    index_path, t2g_path = _finish_reference_build(
        out_dir,
        combined_fasta,
        combined_gtf,
        manifest_path,
        run_kb_ref=run_kb_ref,
        genome_dlist=genome_dlist_path,
        host_gtf=host_cdna_gtf,
        viral_gtf=our_viral_gtf,
        builder="viralscan build-ref",
        extra={
            "profile": manifest_profile,
            "host_species": host_species,
            "viral_accessions": sorted(viral_identifiers),
        },
        cores=cores,
    )
    return {
        "fasta": combined_fasta,
        "gtf": combined_gtf,
        "index": index_path,
        "t2g": t2g_path,
        "manifest": manifest_path,
    }


# ---------------------------------------------------------------------------
# Anellovirus-specific reference builder  (B.1 – B.4)
# ---------------------------------------------------------------------------


def _run_dustmasker(fasta_in: Path, fasta_out: Path, window: int = DUST_WINDOWS[0]) -> bool:
    """Run dustmasker with *window* and level 30; low-complexity bases come out lowercase.

    This is a **soft** mask: every reader here upper-cases, so the output is invisible to
    the k-mer gate and to kallisto until :func:`mask_low_complexity` turns it into ``N``.
    Returns True if dustmasker ran, False if it is not on PATH or failed.
    """
    binary = shutil.which("dustmasker")
    if binary is None:
        log.warning(
            "dustmasker not found on PATH — skipping hard-masking. "
            "Install NCBI BLAST+ (https://blast.ncbi.nlm.nih.gov/Blast.cgi?PAGE_TYPE=BlastDocs"
            "&DOC_TYPE=Download) to enable this step."
        )
        return False
    cmd = [
        binary,
        "-in",
        str(fasta_in),
        "-out",
        str(fasta_out),
        "-outfmt",
        "fasta",
        "-window",
        str(window),
        "-level",
        str(DUST_LEVEL),
    ]
    log.info("Running: %s", " ".join(cmd))
    try:
        subprocess.run(cmd, check=True)  # noqa: S603
    except subprocess.CalledProcessError as exc:
        log.error(
            "dustmasker failed (exit %d); continuing without hard-masking.",
            exc.returncode,
        )
        return False
    log.info("dustmasker (window %d) complete: %s", window, fasta_out)
    return True


def _write_fasta(path: Path, records: list[tuple[str, str]], width: int = 60) -> None:
    with open(path, "w") as handle:
        for identifier, sequence in records:
            handle.write(f">{identifier}\n")
            for start in range(0, len(sequence), width):
                handle.write(sequence[start : start + width] + "\n")


def mask_low_complexity(fasta_in: Path, fasta_out: Path) -> bool:
    """Hard-mask low-complexity bases to ``N`` (PLAN ``MASK-01``): the recipe behind the shipped panel.

    1. ``dustmasker`` at windows 64 and 30 (level 30) on the upper-cased input; the union of
       the lowercase positions becomes ``N``.
    2. Targeted pass: every N-free ``DEFAULT_K``-mer the k-mer gate's own classifier flags is
       masked in full, so the output passes the gate with limit 0 by construction.

    Lengths are unchanged, so annotation coordinates stay valid. Returns False when
    dustmasker is unavailable or fails (the caller decides whether that is fatal).
    """
    raw = _fasta_records(fasta_in)
    with tempfile.TemporaryDirectory(prefix="viralscan_mask_") as tmp:
        raw_fa = Path(tmp) / "raw.fa"
        _write_fasta(raw_fa, raw)
        soft: list[dict[str, str]] = []
        for window in DUST_WINDOWS:
            out = Path(tmp) / f"dust_w{window}.fa"
            if not _run_dustmasker(raw_fa, out, window):
                return False
            soft.append(dict(_fasta_records(out, upper=False)))
    masked: list[tuple[str, str]] = []
    dust_bp = targeted_bp = 0
    n_before = sum(sequence.count("N") for _, sequence in raw)
    for identifier, sequence in raw:
        layers = [layer[identifier] for layer in soft]
        if any(len(layer) != len(sequence) for layer in layers):
            raise ValueError(f"dustmasker changed the length of {identifier}")
        chars = [
            "N" if any(layer[i].islower() for layer in layers) else base
            for i, base in enumerate(sequence)
        ]
        dust_bp += sum(1 for new, old in zip(chars, sequence) if new != old)
        # ponytail: per-window Python scan, only for records the k-mer gate still flags;
        # fine for curated panels, slow on thousands of genomes.
        if _low_complexity_total("".join(chars)):
            flagged = bytearray(len(chars))
            for start in range(len(chars) - DEFAULT_K + 1):
                kmer_window = "".join(chars[start : start + DEFAULT_K])
                if "N" not in kmer_window and _low_complexity_total(kmer_window):
                    flagged[start : start + DEFAULT_K] = b"\x01" * DEFAULT_K
            targeted_bp += sum(1 for flag, char in zip(flagged, chars) if flag and char != "N")
            chars = ["N" if flagged[i] else char for i, char in enumerate(chars)]
        masked.append((identifier, "".join(chars)))
    _write_fasta(fasta_out, masked)
    log.info(
        "Hard-masked %d records to N: %d bp by dustmasker, %d bp by the k-mer classifier.",
        len(masked),
        dust_bp,
        targeted_bp,
    )
    n_masked = sum(sequence.count("N") for _, sequence in masked) - n_before
    log.info("Masking stage: %d bases masked (N after minus N before).", n_masked)
    if n_masked == 0:
        # A small reference may have nothing to mask, so this is not an error here.
        log.warning(
            "Masking stage masked 0 bases of %d records. Expected for a small reference; "
            "on a full panel it means the dustmasker pass did not run.",
            len(masked),
        )
    return True


def _enforce_low_complexity_gate(fasta: Path, *, mask: bool, label: str) -> None:
    """Fail unless *fasta* is safe to index: no (masked) or few (``--no-mask``) low-complexity k-mers.

    Shared by every builder (PLAN ``REF-03``). Checks the property that matters, whether any
    *k-mer* is low-complexity, rather than trusting that a mask ran.
    """
    max_low_complexity_fraction = 0.0 if mask else 0.05
    max_pure_homopolymer_kmers = 0 if mask else 2
    # One FASTA read and one classifier pass per record feed the scan log, the structural
    # check and the verdict. The report dict keeps low_complexity_report's semantics
    # (first key, last value for duplicate identifiers); ``pure`` still counts every record.
    records = _fasta_records(fasta)
    all_counts = [low_complexity_kmer_counts(sequence) for _, sequence in records]
    report = {
        identifier: (
            counts["pure_homopolymer"]
            + counts["long_run"]
            + counts["few_bases"]
            + counts["tandem"],
            counts["total"],
        )
        for (identifier, _), counts in zip(records, all_counts, strict=True)
    }
    overall_low = sum(low for low, _ in report.values())
    overall_total = sum(total for _, total in report.values())
    if report:
        worst_id, (worst_low, worst_total) = max(
            report.items(), key=lambda row: (row[1][0] / row[1][1]) if row[1][1] else 0.0
        )
        pure = sum(counts["pure_homopolymer"] for counts in all_counts)
        log.info(
            "Low-complexity k-mer scan: %s/%s (%.4f%%) low-complexity, %d pure-homopolymer, "
            "across %d records; worst record %s at %d/%s",
            f"{overall_low:,}",
            f"{overall_total:,}",
            100 * overall_low / overall_total if overall_total else 0.0,
            pure,
            len(report),
            worst_id,
            worst_low,
            worst_total,
        )
    # Structural problems (empty, duplicate ID, duplicate sequence) keep their own
    # ValueError; only the low-complexity verdict is reported as a gate failure.
    _check_reference_structure(records, fasta)
    try:
        _raise_on_low_complexity(
            records,
            all_counts,
            max_low_complexity_fraction=max_low_complexity_fraction,
            max_pure_homopolymer_kmers=max_pure_homopolymer_kmers,
            k=DEFAULT_K,
        )
    except ValueError as exc:
        raise RuntimeError(
            f"{label} panel failed the low-complexity k-mer gate "
            f"(pure-homopolymer limit {max_pure_homopolymer_kmers}, fraction limit "
            f"{max_low_complexity_fraction:.2f} per record): {exc}"
        ) from exc
    log.info(
        "Low-complexity k-mer gate passed (pure-homopolymer <= %d, fraction <= %.2f)",
        max_pure_homopolymer_kmers,
        max_low_complexity_fraction,
    )


def _low_complexity_total(sequence: str) -> int:
    counts = low_complexity_kmer_counts(sequence)
    return counts["pure_homopolymer"] + counts["long_run"] + counts["few_bases"] + counts["tandem"]


def _run_cdhit_est(
    fasta_in: Path, fasta_out: Path, identity: float = 0.95, cores: int | None = None
) -> bool:
    """Run cd-hit-est to cluster near-identical sequences.

    Returns True if clustering ran, False if cd-hit-est is not on PATH.
    """
    binary = shutil.which("cd-hit-est")
    if binary is None:
        log.warning(
            "cd-hit-est not found on PATH — skipping clustering. "
            "Install CD-HIT (https://github.com/weizhongli/cdhit) to enable."
        )
        return False
    word_size = 8 if identity >= 0.9 else (7 if identity >= 0.88 else 6)
    cmd = [
        binary,
        "-i",
        str(fasta_in),
        "-o",
        str(fasta_out),
        "-c",
        str(identity),
        "-n",
        str(word_size),
        "-M",
        str(CDHIT_MEMORY_MB),
        "-T",
        str(cdhit_threads(cores)),
        "-d",
        "0",  # keep full sequence name
    ]
    log.info("Running: %s", " ".join(cmd))
    try:
        subprocess.run(cmd, check=True)  # noqa: S603
    except subprocess.CalledProcessError as exc:
        log.error(
            "cd-hit-est failed (exit %d); continuing without clustering.",
            exc.returncode,
        )
        return False
    log.info("Clustering complete: %s", fasta_out)
    return True


def index_gtf_by_seqname(gtf_text: str) -> dict[str, list[str]]:
    """Group GTF lines by their seqname (column 1).

    ``ncbi_fetch.fetch_reference`` returns a *merged* GTF carrying the real CDS
    structure for every accession it fetched, with genome-scoped gene IDs like
    ``NC_001526.4_HpV16gp3``. Splitting it per accession lets the combined-
    reference builder reuse that annotation instead of discarding it (PLAN
    `CAT-01`). Comment and blank lines are dropped.
    """
    blocks: dict[str, list[str]] = {}
    for raw in gtf_text.splitlines():
        line = raw.rstrip("\n")
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        seqname = line.split("\t", 1)[0].strip()
        if not seqname:
            continue
        blocks.setdefault(seqname, []).append(line)
    return blocks


def viral_gtf_block(
    fasta_text: str,
    accession: str,
    *,
    anello_accessions: Optional[set[str]] = None,
    real_gtf_blocks: Optional[dict[str, list[str]]] = None,
) -> tuple[str, str]:
    """Return ``(gtf_text, source)`` for one viral accession, best annotation first.

    Order, most informative first (PLAN `CAT-01`):

    1. ``catalogue`` — the packaged anellovirus CDS catalogue.
    2. ``ncbi`` — the real GTF NCBI already returned for this accession.
    3. ``placeholder`` — one whole-genome gene, used **only** when neither of the
       above covers the record.

    Before `CAT-01` every non-anellovirus accession took branch 3, so a natively
    built index carried one ``{accession}_gene1`` bucket per genome and gene
    programmes had nothing to resolve against.
    """
    if anello_accessions and accession in anello_accessions:
        from viralscan._internal.anellovirus import annotated_accessions

        if accession in annotated_accessions():
            block = _catalogued_anello_gtf(fasta_text, accession)
            if block.strip():
                return block, "catalogue"
    if real_gtf_blocks:
        lines = real_gtf_blocks.get(accession)
        if lines is None:
            # Match across a version mismatch in either direction: the FASTA
            # header and the GTF seqname do not always agree on the suffix.
            bare = accession.split(".")[0]
            for key, value in real_gtf_blocks.items():
                if key.split(".")[0] == bare:
                    lines = value
                    break
        if lines:
            return "\n".join(lines), "ncbi"
    return _genome_as_transcript_gtf(fasta_text, accession), "placeholder"


def _catalogued_anello_gtf(fasta_text: str, accession: str) -> str:
    """Real CDS structure for one anellovirus accession, else the placeholder.

    A thin wrapper over :func:`viralscan._internal.anellovirus.gtf_text_for` so the
    combined-reference path can annotate one accession at a time while streaming
    a merged FASTA.
    """
    from viralscan._internal.anellovirus import gtf_text_for

    return gtf_text_for([accession], fasta_texts={accession: fasta_text})


def _emit_viral_gtf(
    fasta_path: Path,
    gtf_path: Path,
    *,
    catalogue_only: bool = False,
    anello_accessions: Optional[set[str]] = None,
    real_gtf_blocks: Optional[dict[str, list[str]]] = None,
    ncbi_cache: Optional[str | Path] = None,
) -> tuple[Counter[str], list[str]]:
    """Emit viral annotations through one boundary, retaining each adapter's format.

    The dedicated catalogue adapter groups real genes before placeholders; the combined
    adapter retains FASTA order and the existing separators between annotation blocks.
    """
    records = _fasta_records(fasta_path, upper=False)
    sources: Counter[str] = Counter()
    placeholders: list[str] = []
    if catalogue_only:
        from viralscan._internal.anellovirus import gtf_text_for, load_gene_table

        catalogue = {str(row["accession"]).strip() for row in load_gene_table()}
        texts = {accession: f">{accession}\n{sequence}" for accession, sequence in records}
        text = gtf_text_for((accession for accession, _ in records), fasta_texts=texts)
        for accession, _ in records:
            source = "catalogue" if accession in catalogue else "placeholder"
            sources[source] += 1
            if source == "placeholder":
                placeholders.append(accession)
    else:
        blocks: list[str] = []
        for accession, sequence in records:
            block, source = viral_gtf_block(
                f">{accession}\n{sequence}",
                accession,
                anello_accessions=anello_accessions,
                real_gtf_blocks=real_gtf_blocks,
            )
            sources[source] += 1
            if source == "placeholder":
                placeholders.append(accession)
            if block:
                blocks.append(block)
        text = "\n".join(blocks) + ("\n" if blocks else "")
    gtf_path.write_text(text)
    # REF-13: kb ignores CDS rows, so give CDS-only genes exon/transcript rows (build-time).
    from viralscan._internal.gtf_normalise import normalise_gtf_file

    lines = normalise_gtf_file(gtf_path, ncbi_cache)
    gtf_path.write_text("\n".join(lines) + "\n" if lines else "")
    return sources, placeholders


def _gtf_from_merged_fasta(fasta_path: Path, gtf_path: Path) -> None:
    """Emit whole-genome placeholders when no annotation adapter is available."""
    _emit_viral_gtf(fasta_path, gtf_path)


def _anellovirus_gtf(fasta_path: Path, gtf_path: Path) -> tuple[int, int]:
    """Emit catalogue genes, then placeholders; return the two accession counts."""
    sources, placeholders = _emit_viral_gtf(fasta_path, gtf_path, catalogue_only=True)
    return sources["catalogue"], len(placeholders)


def build_anellovirus_reference(
    out_dir: os.PathLike[str] | str,
    accessions: Optional[list[str]] = None,
    mask: bool = True,
    cluster: bool = False,
    email: Optional[str] = None,
    api_key: Optional[str] = None,
    cache_dir: Optional[os.PathLike[str] | str] = None,
    run_kb_ref: bool = True,
    fasta_path: Optional[Path] = None,
    genome_dlist: Optional[os.PathLike[str] | str] = None,
    strict_reference: bool = False,
    cores: int | None = None,
) -> dict[str, Optional[Path]]:
    """Build a kallisto-ready Anelloviridae reference.

    When *fasta_path* is ``None`` (the default), sequences are downloaded from
    NCBI for all accessions in the packaged ``anellovirus_accessions.tsv`` (or
    the explicit *accessions* subset).  When *fasta_path* is supplied (e.g.
    the bundled FASTA from ``viralscan data fetch``), the NCBI download step is
    skipped entirely and the provided FASTA is used as the starting point.

    After obtaining the FASTA the pipeline optionally hard-masks low-complexity
    regions with ``dustmasker``, optionally clusters with ``cd-hit-est``,
    regenerates per-genome GTFs, and optionally runs ``kb ref`` to produce a
    kallisto index.

    Parameters
    ----------
    out_dir:
        Destination directory for output files.
    accessions:
        Explicit list of NCBI accession numbers (only used when *fasta_path*
        is ``None``).  Defaults to all 2,041 accessions in the packaged TSV.
    mask:
        Hard-mask low-complexity regions with ``dustmasker -window 64
        -level 30``.  A requested mask step fails if ``dustmasker`` is absent.
    cluster:
        Cluster near-identical sequences with ``cd-hit-est -c 0.95``.
        Off by default because the packaged table already uses CD-HIT
        representatives.  A requested clustering step fails if ``cd-hit-est``
        is absent.
    email:
        E-mail address for NCBI E-utilities (only used when *fasta_path* is
        ``None``; required per NCBI policy).
    api_key:
        NCBI API key for higher request rates (only used when *fasta_path* is
        ``None``).
    cache_dir:
        Cache root; defaults to ``~/.cache/viralscan``.
    run_kb_ref:
        Build a kallisto index + t2g via ``kb ref``.  A requested index step
        fails if ``kb`` is absent from PATH.
    fasta_path:
        Pre-built merged FASTA to use instead of downloading from NCBI.  When
        provided the NCBI fetch step (Step 1) is skipped.

    Returns
    -------
    dict with keys ``fasta``, ``gtf``, ``index`` (None if not built), ``t2g``
    (None if not built).
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    genome_dlist_path = Path(genome_dlist) if genome_dlist else None
    if genome_dlist_path and not genome_dlist_path.is_file():
        raise ValueError(f"Genome D-list FASTA does not exist: {genome_dlist_path}")

    if fasta_path is not None:
        log.info("Step 1/4  Using provided FASTA, skipping NCBI download: %s", fasta_path)
        working_fasta = Path(fasta_path)
    else:
        from viralscan._internal.anellovirus import load_accession_table
        from viralscan._internal.scripts.ncbi_fetch import fetch_reference as _ncbi_fetch

        ncbi_out = out_dir / "ncbi"
        ncbi_cache = Path(cache_dir) / "ncbi" if cache_dir else None

        if accessions is None:
            rows = load_accession_table()
            accessions = [r["accession"] for r in rows]
            log.info(
                "Loaded %d accessions from packaged anellovirus_accessions.tsv", len(accessions)
            )

        log.info("Step 1/4  Fetching %d Anelloviridae accessions from NCBI …", len(accessions))
        merged_fasta, _ncbi_gtf = _ncbi_fetch(
            accessions,
            out_dir=ncbi_out,
            email=email,
            api_key=api_key,
            cache_dir=ncbi_cache,
        )
        working_fasta = merged_fasta

    # Start with the raw/provided FASTA; optionally mask then cluster.
    original_fasta = working_fasta
    original_records = validate_reference_records(original_fasta, near_duplicates="off")
    source_provenance = _input_provenance(original_fasta)
    cluster_annotations = {}

    log.info("Step 2/4  %s dustmasker.", "Hard-masking with" if mask else "Skipping")
    working_fasta = _prepare_viral_fasta(
        working_fasta,
        out_dir / "anellovirus.masked.fa",
        mask=mask,
        label="Anellovirus",
        mask_error="Anellovirus masking was requested but dustmasker was unavailable or failed. "
        "Install BLAST+ or pass --no-mask explicitly.",
    )

    if cluster:
        log.info("Step 3/4  Clustering with cd-hit-est …")
        clustered_fasta = out_dir / "anellovirus.clustered.fa"
        ran = _run_cdhit_est(working_fasta, clustered_fasta, cores=cores)
        if ran:
            working_fasta = clustered_fasta
            cluster_annotations = _cluster_provenance(
                clustered_fasta.with_suffix(clustered_fasta.suffix + ".clstr")
            )
        else:
            raise RuntimeError(
                "Anellovirus clustering was requested but cd-hit-est was unavailable or failed. "
                "Install CD-HIT or omit --cluster explicitly."
            )
    else:
        log.info("Step 3/4  Clustering disabled — skipping cd-hit-est.")

    # Write the final FASTA to the canonical output name.
    final_fasta = out_dir / "anellovirus.fa"
    if working_fasta != final_fasta:
        shutil.copy2(working_fasta, final_fasta)
    records = validate_reference_records(
        final_fasta, near_duplicates="off"
    )  # screened with the manifest

    log.info("Step 4/4  Building viral GTF …")
    final_gtf = out_dir / "anellovirus.gtf"
    n_annotated, n_placeholder = _anellovirus_gtf(final_fasta, final_gtf)
    log.info(
        "  %d/%d genomes carry real NCBI CDS structure; %d fall back to a "
        "whole-genome placeholder (record has no CDS feature).",
        n_annotated,
        n_annotated + n_placeholder,
        n_placeholder,
    )

    log.info("Anellovirus FASTA: %s", final_fasta)
    log.info("Anellovirus GTF:   %s", final_gtf)

    homology_annotations = (
        measure_host_homology(
            final_fasta,
            genome_dlist_path,
            out_dir / "host_homology_annotations.tsv",
            cores=cores,
        )
        if genome_dlist_path
        else None
    )
    if cluster_annotations:
        homology_annotations = homology_annotations or {}
        for identifier, annotation in cluster_annotations.items():
            homology_annotations.setdefault(identifier, {}).update(annotation)
    retained = {identifier for identifier, _sequence in records}
    decisions = [
        {
            "accession_version": identifier,
            "status": "excluded",
            "reason": "not selected by cd-hit-est",
            **cluster_annotations.get(identifier, {}),
        }
        for identifier, _seq in original_records
        if identifier not in retained
    ]
    manifest_path = write_reference_manifest(
        final_fasta,
        out_dir / "reference_manifest.json",
        profile="anellovirus-representative" if cluster else "anellovirus-expanded",
        host_species="none",
        viral_identifiers={identifier for identifier, _sequence in records},
        annotations=homology_annotations,
        genome_dlist=genome_dlist_path,
        provenance=source_provenance,
        input_fasta=original_fasta,
        decisions=decisions,
        source_adapters=["local_fasta" if fasta_path is not None else "ncbi_genbank"],
        strict_reference=strict_reference,
        masking={"enabled": mask, "windows": list(DUST_WINDOWS), "level": DUST_LEVEL},
    )

    index_path, t2g_path = _finish_reference_build(
        out_dir,
        final_fasta,
        final_gtf,
        manifest_path,
        run_kb_ref=run_kb_ref,
        genome_dlist=genome_dlist_path,
        host_gtf=None,
        viral_gtf=final_gtf,
        builder="viralscan build-ref (anellovirus)",
        extra={"profile": "anellovirus-representative" if cluster else "anellovirus-expanded"},
        cores=cores,
    )
    return {
        "fasta": final_fasta,
        "gtf": final_gtf,
        "index": index_path,
        "t2g": t2g_path,
        "manifest": manifest_path,
    }


# ---------------------------------------------------------------------------
# CLI entry point (called from menu.py build-ref subcommand)
# ---------------------------------------------------------------------------


def build_ref_main(args: argparse.Namespace) -> None:
    """Orchestrator called by ``viralscan build ref``."""
    from viralscan._internal.utils import configure_logging

    configure_logging(
        verbose=bool(getattr(args, "verbose", False)),
        quiet=bool(getattr(args, "quiet", False)),
    )

    if getattr(args, "list_species", False):
        print("Supported host species:")
        for key, (ens, asm) in sorted(ENSEMBL_SPECIES.items()):
            print(f"  {key:<16} ({ens}, {asm})")
        sys.exit(0)

    # Usage errors (exit 2) come before the tool preflight, which is an environment error.
    if getattr(args, "reference_panel", None) != "anellovirus":
        if not args.host:
            log.error(
                "--host is required (e.g. --host human). "
                "Use --reference-panel anellovirus for an anellovirus-only reference."
            )
            sys.exit(2)
        if not args.virus_accessions:
            log.error("--virus-accessions is required")
            sys.exit(2)

    # Fail before any download if the requested index cannot be constructed.
    if not getattr(args, "no_kb_ref", False) and shutil.which("kb") is None:
        log.error(
            "'kb' is not on PATH but index construction was requested. Install the full "
            "ViralScan environment or pass --no-kb-ref explicitly."
        )
        sys.exit(2)
    genome_dlist = getattr(args, "genome_dlist", None)
    if genome_dlist and not Path(genome_dlist).is_file():
        log.error("--genome-dlist does not exist or is not a file: %s", genome_dlist)
        sys.exit(2)
    if genome_dlist and shutil.which("minimap2") is None:
        log.error("--genome-dlist requires minimap2 for host-homology annotation.")
        sys.exit(2)

    if not getattr(args, "no_mask", False) and shutil.which("dustmasker") is None:
        log.error(
            "dustmasker (NCBI BLAST+) is not on PATH but low-complexity masking was requested. "
            "Install the full ViralScan environment or pass --no-mask explicitly."
        )
        sys.exit(2)

    reference_panel = getattr(args, "reference_panel", None)
    if reference_panel == "anellovirus":
        explicit_accessions = getattr(args, "virus_accessions", None)
        bundled_fasta: Optional[Path] = None
        if not explicit_accessions:
            from viralscan._internal.data_fetch import (
                ViralScanDataError as _DataError,
            )
            from viralscan._internal.data_fetch import (
                bundled_anellovirus_fasta,
            )

            try:
                bundled_fasta = bundled_anellovirus_fasta(getattr(args, "cache_dir", None))
                log.info("Using bundled anellovirus FASTA from the panel cache: %s", bundled_fasta)
            except _DataError as exc:
                log.info("Bundled FASTA not available (%s); falling back to NCBI download.", exc)
        else:
            log.info(
                "Explicit --virus-accessions supplied (%d); fetching requested accessions instead "
                "of the full bundled anellovirus FASTA.",
                len(explicit_accessions),
            )
        try:
            result = build_anellovirus_reference(
                out_dir=args.output,
                accessions=explicit_accessions,
                mask=not getattr(args, "no_mask", False),
                cluster=getattr(args, "cluster", False),
                email=getattr(args, "ncbi_email", None),
                api_key=getattr(args, "ncbi_api_key", None),
                cache_dir=getattr(args, "cache_dir", None),
                run_kb_ref=not getattr(args, "no_kb_ref", False),
                fasta_path=bundled_fasta,
                genome_dlist=genome_dlist,
                strict_reference=getattr(args, "strict_reference", False),
                cores=getattr(args, "cores", None),
            )
        except (subprocess.CalledProcessError, RuntimeError, ValueError) as exc:
            # Error already logged by the builder.
            log.error("Anellovirus reference build failed: %s", exc)
            sys.exit(1)
        print("\nAnellovirus reference build complete.")
        print(f"  FASTA          : {result['fasta']}")
        print(f"  GTF            : {result['gtf']}")
        if result["index"]:
            print(f"  kallisto index : {result['index']}")
            print(f"  t2g mapping    : {result['t2g']}")
        else:
            print("  kallisto index : not built (run 'kb ref' manually if needed)")
        return

    include_anello = getattr(args, "anellovirus", False)
    if include_anello:
        log.info(
            "Anellovirus accessions will be included in the combined reference (explicit opt-in)."
        )

    try:
        result = build_combined_reference(
            host_species=args.host,
            virus_accessions=args.virus_accessions,
            out_dir=args.output,
            email=getattr(args, "ncbi_email", None),
            api_key=getattr(args, "ncbi_api_key", None),
            cache_dir=getattr(args, "cache_dir", None),
            run_kb_ref=not getattr(args, "no_kb_ref", False),
            include_anellovirus=include_anello,
            allow_partial_panel=getattr(args, "allow_partial_panel", False),
            profile=getattr(args, "profile", "curated"),
            genome_dlist=getattr(args, "genome_dlist", None),
            mask=not getattr(args, "no_mask", False),
            ensembl_release=getattr(args, "ensembl_release", None),
            strict_reference=getattr(args, "strict_reference", False),
            cores=getattr(args, "cores", None),
        )
    except (subprocess.CalledProcessError, RuntimeError, ValueError) as exc:
        # Error already logged by the builder.
        log.error("Reference build failed: %s", exc)
        sys.exit(1)

    print("\nReference build complete.")
    print(f"  Combined FASTA : {result['fasta']}")
    print(f"  Combined GTF   : {result['gtf']}")
    if result["index"]:
        print(f"  kallisto index : {result['index']}")
        print(f"  t2g mapping    : {result['t2g']}")
    else:
        print("  kallisto index : not built (run 'kb ref' manually if needed)")
