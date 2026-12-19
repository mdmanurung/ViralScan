"""
Download a FASTA + GTF reference from NCBI given one or more nucleotide
accession numbers (e.g. RefSeq IDs like ``NC_002021.3``) and return paths
suitable as input to ``kb ref``.

The implementation deliberately avoids heavy third-party deps (no Biopython):
it uses NCBI E-utilities ``efetch`` over plain HTTP via ``requests`` and
includes a minimal GenBank-flatfile parser that extracts CDS and ``misc_RNA``
features and emits a GTF annotation. This is sufficient for ``kb ref`` /
``gffread``, which only needs ``gene_id`` / ``transcript_id`` attributes on exon
records.

Downloads are cached under ``~/.cache/viralscan/ncbi/<accession>/`` so that
re-running the workflow does not re-hit NCBI.  Each accession directory holds
``<accession>.fasta``, ``<accession>.gb`` (the raw GenBank flatfile) and
``<accession>.gtf``, each with a ``.sha256`` sidecar.  Retaining the flatfile is
what makes the annotation re-derivable offline: the gene catalogue shipped in
``src/viralscan/data/anellovirus_genes.tsv`` is generated from it, so a re-run
of :func:`fetch_genbank` after an NCBI re-annotation never re-hits the network.

Gene identifiers are **genome-scoped**
--------------------------------------
``gene_id`` is ``<accession>_<ncbi token>``, where the token is the CDS's
``/locus_tag``, then ``/gene``, then ``/protein_id``, then ``cds<N>``.  The
NCBI symbols themselves are *not* unique — across the packaged
Anelloviridae panel ``ORF1`` is the ``/product`` of 150 different genomes and
``/gene="orf1"`` of 63 more — so emitting them bare collapses thousands of
distinct genomes onto a handful of counting-matrix columns.  The bare symbol
is preserved verbatim in the ``gene_name`` attribute.

A non-coding (``misc_RNA``) feature follows the same scheme with ``/protein_id``
replaced by ``/product`` and an ``rna<N>`` ordinal, so the scheme is never
special-cased per virus.  This is what makes EBV's EBER1/EBER2 countable at
all: they are ``misc_RNA``, they are the highest-abundance latent EBV
transcripts, and no protein identifier exists for them.

Circular topology
-----------------
Anelloviridae are circular single-stranded DNA, but NCBI records annotate
features in a *linear* representation: an origin-spanning feature is written
as an explicit ``join(<high>..<end>,<low>..<low>)`` whose interval order is the
5'→3' transcript order.  The parser therefore never re-sorts intervals; it only
reverses them for minus-strand features, and tags an origin-spanning join with
``origin_spanning="true"`` so the wrap is auditable in the shipped catalogue.
"""

from __future__ import annotations

import json
import logging
import os
import re
import time
import warnings
from collections.abc import Callable, Iterable, Iterator
from datetime import datetime, timezone
from pathlib import Path

import requests

from viralscan.errors import ViralScanError
from viralscan._internal.run_safety import sha256_file
from viralscan._internal.source_licences import draft_source_licence

log = logging.getLogger("viralscan")

EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
ACCESSION_RE = re.compile(r"^[A-Za-z]{1,3}_?\d+(\.\d+)?$")
DEFAULT_CACHE_DIR = (
    Path(os.environ.get("VIRALSCAN_CACHE", Path.home() / ".cache" / "viralscan")) / "ncbi"
)

LOCUS_LENGTH_RE = re.compile(r"(\d+)\s+(?:bp|aa)\b")
UNSAFE_ID_CHARS = re.compile(r"[^A-Za-z0-9_.-]")

GENE_NAME_QUALIFIERS = ("locus_tag", "gene", "protein_id")
NONCODING_GENE_NAME_QUALIFIERS = ("locus_tag", "gene", "product")
NONCODING_FEATURE_KEY = "misc_RNA"


class NCBIFetchError(ViralScanError, RuntimeError):
    """Raised when an NCBI download or parse fails."""


def _validate_accession(accession: str) -> str:
    acc = accession.strip()
    if not ACCESSION_RE.match(acc):
        raise NCBIFetchError(
            f"Invalid NCBI accession {acc!r}. Expected e.g. 'NC_002021.3' or 'KX020937.1'."
        )
    return acc


#: Minimum seconds between efetch requests. NCBI's published limit is 3
#: requests/second without an API key and 10/second with one (NBK25497);
#: proactive spacing keeps multi-accession bursts under the limit instead of
#: relying on the post-failure 429 backoff alone.
_RATE_INTERVAL_S = 1.0 / 3.0
_RATE_INTERVAL_WITH_KEY_S = 1.0 / 10.0
_last_request_at = 0.0


def redact_key(text: str, api_key: str | None) -> str:
    """*text* without the API key: NCBI echoes a rejected key in its error body.

    Redact before truncating, or a cut can leave part of the key. The stripped form
    goes too: a padded key (a CR from a CRLF env file) is not echoed with its padding.
    """
    stripped = (api_key or "").strip()
    if not stripped:
        return text
    return text.replace(str(api_key), "<redacted>").replace(stripped, "<redacted>")


class _RedactApiKey(logging.Filter):
    """urllib3 logs the request URL, ``api_key`` included, at DEBUG."""

    def filter(self, record: logging.LogRecord) -> bool:
        message = record.getMessage()
        if "api_key=" in message:
            record.msg = re.sub(r"api_key=[^&\s\"]+", "api_key=<redacted>", message)
            record.args = ()
        return True


logging.getLogger("urllib3.connectionpool").addFilter(_RedactApiKey())


def _throttle(api_key: str | None) -> None:
    global _last_request_at
    interval = _RATE_INTERVAL_WITH_KEY_S if api_key else _RATE_INTERVAL_S
    wait = interval - (time.monotonic() - _last_request_at)
    if wait > 0:
        time.sleep(wait)
    _last_request_at = time.monotonic()


def _efetch(
    accession: str, rettype: str, email: str | None, api_key: str | None, db: str = "nuccore"
) -> str:
    """Call NCBI efetch and return the response body as text.

    Retries with exponential backoff on transient errors (429, 5xx, network).
    ``db="taxonomy"`` takes ``rettype="xml"`` (efetch's taxonomy XML; it has no rettype).
    """
    params: dict[str, str] = {"db": db, "id": accession}
    params.update(
        {"retmode": "xml"} if rettype == "xml" else {"rettype": rettype, "retmode": "text"}
    )
    if email:
        params["email"] = email
        params["tool"] = "ViralScan"
    if api_key:
        params["api_key"] = api_key

    last_err: Exception | None = None
    for attempt in range(4):
        _throttle(api_key)
        try:
            resp = requests.get(EUTILS_BASE, params=params, timeout=60)
        except requests.RequestException as exc:
            # str(exc) embeds the request URL, which carries email and api_key.
            last_err = NCBIFetchError(f"network error ({type(exc).__name__})")
        else:
            if resp.status_code == 200 and resp.text.strip():
                return str(resp.text)
            if resp.status_code in (429, 500, 502, 503, 504):
                last_err = NCBIFetchError(
                    f"NCBI efetch returned {resp.status_code} for {accession} ({rettype})"
                )
            else:
                raise NCBIFetchError(
                    f"NCBI efetch failed for {accession} ({rettype}): "
                    f"HTTP {resp.status_code} — {redact_key(resp.text, api_key)[:200]}"
                )
        time.sleep(2**attempt)
    raise NCBIFetchError(f"NCBI efetch gave up on {accession} ({rettype}): {last_err}")


#: Ranks recorded per taxid by :func:`fetch_taxonomy` (NCBI Taxonomy ``LineageEx``).
TAXONOMY_RANKS = ("species", "genus", "subfamily", "family")


def parse_taxonomy_xml(xml_text: str) -> dict[str, dict[str, str]]:
    """taxid -> {name, rank, species_taxid, species, genus, subfamily, family} from efetch taxonomy XML.

    A taxid that is itself a species fills ``species`` from its own name. A rank the lineage lacks
    stays ``""``. An ``AkaTaxIds`` alias (a merged taxid) is keyed too, so the caller finds it.
    """
    import xml.etree.ElementTree as ET

    out: dict[str, dict[str, str]] = {}
    for taxon in ET.fromstring(xml_text).findall("Taxon"):
        row = {"name": taxon.findtext("ScientificName", ""), "rank": taxon.findtext("Rank", "")}
        row.update({f"{r}_taxid": "" for r in TAXONOMY_RANKS} | {r: "" for r in TAXONOMY_RANKS})
        lineage = [
            (n.findtext("Rank", ""), n.findtext("TaxId", ""), n.findtext("ScientificName", ""))
            for n in taxon.findall("LineageEx/Taxon")
        ]
        lineage.append((row["rank"], taxon.findtext("TaxId", ""), row["name"]))
        for rank, taxid, name in lineage:
            if rank in TAXONOMY_RANKS:
                row[rank], row[f"{rank}_taxid"] = name, taxid
        for key in [taxon.findtext("TaxId", "")] + [
            a.text or "" for a in taxon.findall("AkaTaxIds/TaxId")
        ]:
            if key:
                out[key] = row
    return out


def fetch_taxonomy(
    taxids: Iterable[str], email: str | None = None, api_key: str | None = None, batch: int = 200
) -> dict[str, dict[str, str]]:
    """NCBI Taxonomy lineage for each taxid (:func:`parse_taxonomy_xml`), ``batch`` ids per request."""
    ids = sorted({t.strip() for t in taxids if t and t.strip().isdigit()}, key=int)
    out: dict[str, dict[str, str]] = {}
    for i in range(0, len(ids), batch):
        out.update(
            parse_taxonomy_xml(
                _efetch(",".join(ids[i : i + batch]), "xml", email, api_key, db="taxonomy")
            )
        )
    return out


def _parse_location(loc: str) -> list[tuple[int, int, str]]:
    """Parse a GenBank feature location string into (start, end, strand) tuples.

    Handles simple, complement, and join forms. 1-based inclusive coordinates
    are preserved for GTF output.
    """
    s = loc.strip()
    strand = "+"
    if s.startswith("complement("):
        strand = "-"
        s = s[len("complement(") : -1]
    if s.startswith("join("):
        s = s[len("join(") : -1]
    parts: list[tuple[int, int, str]] = []
    for piece in s.split(","):
        piece = piece.strip().lstrip("<").lstrip(">")
        m = re.match(r"^[<>]?(\d+)\.\.[<>]?(\d+)$", piece)
        if not m:
            m2 = re.match(r"^[<>]?(\d+)$", piece)
            if not m2:
                # Nested join(complement(...)), order(...), remote segments and
                # ^ between-base locations land here: the feature is emitted
                # with those exons missing, so say so loudly.
                warnings.warn(
                    f"_parse_location: dropping unparseable interval {piece!r} "
                    f"from location {loc!r}; the GTF feature will lack it",
                    stacklevel=2,
                )
                continue
            start = end = int(m2.group(1))
        else:
            start, end = int(m.group(1)), int(m.group(2))
        parts.append((start, end, strand))
    return parts


def _locus_fields(genbank_text: str) -> dict[str, str | int]:
    """Return ``{"version", "genome_length", "topology", "molecule"}`` for a record.

    The LOCUS line is authoritative for length and for whether the submitter
    declared the sequence circular.  Most Anelloviridae records declare
    ``linear`` even though the genome is circular in vivo, so ``topology`` is
    recorded as a submitter declaration and is *not* used to decide how
    coordinates are interpreted.
    """
    fields: dict[str, str | int] = {
        "version": "",
        "genome_length": 0,
        "topology": "",
        "molecule": "",
    }
    for line in genbank_text.splitlines():
        if line.startswith("VERSION"):
            tokens = line.split()
            if len(tokens) >= 2:
                fields["version"] = tokens[1]
        elif line.startswith("LOCUS"):
            tokens = line.split()
            if len(tokens) > 1 and not fields["version"]:
                fields["version"] = tokens[1]
            match = LOCUS_LENGTH_RE.search(line)
            if match:
                fields["genome_length"] = int(match.group(1))
            fields["topology"] = "circular" if "circular" in line else "linear"
            for token in tokens:
                if token.endswith("DNA") or token.endswith("RNA"):
                    fields["molecule"] = token
    return fields


def iter_features(genbank_text: str) -> Iterator[tuple[str, str, dict[str, str]]]:
    """Yield ``(key, location, qualifiers)`` for every feature in a flatfile.

    Only single-line qualifier values are returned; multi-line values such as
    ``/translation`` keep their first physical line.  That is sufficient for the
    qualifiers this module consumes (``/gene``, ``/locus_tag``, ``/product``,
    ``/protein_id``, ``/isolate``, ``/strain``), all of which are short.
    """
    lines = genbank_text.splitlines()
    in_features = False
    index = 0
    while index < len(lines):
        line = lines[index]
        if line.startswith("FEATURES"):
            in_features = True
            index += 1
            continue
        if line.startswith("ORIGIN") or line.startswith("//"):
            in_features = False
        if not in_features or not line.startswith("     ") or not line[5:6].strip():
            index += 1
            continue
        key = line[5:21].strip()
        if not key:
            index += 1
            continue
        location = line[21:].strip()
        cursor = index + 1
        while (
            cursor < len(lines)
            and lines[cursor].startswith(" " * 21)
            and lines[cursor][21:22] != "/"
        ):
            location += lines[cursor][21:].strip()
            cursor += 1
        qualifiers: dict[str, str] = {}
        while cursor < len(lines) and lines[cursor].startswith(" " * 21):
            text = lines[cursor][21:].strip()
            if text.startswith("/"):
                name, _, value = text[1:].partition("=")
                qualifiers.setdefault(name, value.strip().strip('"'))
            cursor += 1
        yield key, location, qualifiers
        index = cursor


def _source_qualifiers(genbank_text: str) -> dict[str, str]:
    """Return the ``source`` feature's qualifiers (isolate, strain, host, …)."""
    for key, _location, qualifiers in iter_features(genbank_text):
        if key == "source":
            return qualifiers
    return {}


def _transcript_order(parts: list[tuple[int, int, str]]) -> list[tuple[int, int, str]]:
    """Return *parts* in 5'→3' transcript order.

    GenBank writes a feature's intervals in transcript order already, so a
    plus-strand feature is left untouched — including an origin-spanning
    ``join(<high>..<end>,<low>..<low>)``, whose first interval is the
    high-coordinate one.  A minus-strand feature reads the reverse, so its
    interval list is reversed.  Sorting is never applied: a coordinate sort
    would silently reorder an origin-spanning join into a scrambled transcript.
    """
    if parts and parts[0][2] == "-":
        return list(reversed(parts))
    return list(parts)


def _origin_spans(parts: list[tuple[int, int, str]], genome_length: int) -> bool:
    """True when a multi-interval feature crosses the origin of a circular genome.

    The test is structural rather than arithmetic on the genome length: in
    transcript order the first interval must start *after* the last interval
    ends, which is only possible if the transcript ran off the end of the
    linear representation and back to its start.  An ordinary internal join is
    monotonically increasing and cannot satisfy this.

    ``genome_length`` is unused by the test but is part of the signature so that
    callers pass the record's declared length alongside the exons; it is what
    :mod:`extras.build_anellovirus_genes` records for its out-of-range audit.
    """
    del genome_length
    if len(parts) < 2:
        return False
    return parts[0][0] > parts[-1][1]


def _gene_token(qualifiers: dict[str, str], index: int) -> str:
    """Shortest NCBI identifier available for a CDS, sanitised for a gene ID.

    ``/locus_tag`` is preferred because it is the submitter's stable name for the
    locus, then ``/gene`` (the GenBank symbol, e.g. ``orf2/5``), then
    ``/protein_id``, which is globally unique across the whole of NCBI and was
    observed to be reused by zero of the 206 sampled Anelloviridae accessions.
    A CDS with none of the three falls back to its 1-based ordinal.
    """
    for name in GENE_NAME_QUALIFIERS:
        value = qualifiers.get(name, "").strip()
        if value:
            return UNSAFE_ID_CHARS.sub("_", value)
    return f"cds{index}"


def _noncoding_token(qualifiers: dict[str, str], index: int) -> str:
    """Gene-ID token for a non-coding feature, sanitised exactly as a CDS token is.

    Same precedence as :func:`_gene_token` minus ``/protein_id`` — a
    ``misc_RNA`` has no protein — plus ``/product``, which is what carries the
    transcript's name: EBV's EBER features have no ``/locus_tag`` and no
    ``/gene``, only ``/product="EBER-1 (pol III transcript)"`` (RefSeq
    ``NC_007605.1``) or ``/locus_tag="HHV4tp2_gs01"`` + ``/product="EBER-1"``
    (``NC_009334.1``).  Without ``/product`` in the precedence both EBERs would
    fall through to an opaque ordinal.

    The ordinal fallback is ``rna<N>`` rather than ``cds<N>`` so that a
    non-coding feature with no identifier at all is still distinguishable from
    a CDS with none.
    """
    for name in NONCODING_GENE_NAME_QUALIFIERS:
        value = qualifiers.get(name, "").strip()
        if value:
            return UNSAFE_ID_CHARS.sub("_", value)
    return f"rna{index}"


def _panel_gene_ids(
    cds_features: list[tuple[str, dict[str, str]]],
    accession: str,
    token_for: Callable[[dict[str, str], int], str] = _gene_token,
    seen: dict[str, int] | None = None,
) -> list[tuple[str, str, str, str, dict[str, str]]]:
    """Return ``(gene_id, transcript_id, label, location, qualifiers)`` per CDS.

    ``gene_id`` is ``<accession>_<token>``; ``token`` is the bare identifier the
    gene ID is built from, so ``gene_id`` is always decomposable; ``transcript_id``
    is the CDS's ``/protein_id`` where one exists (as before) and
    ``<gene_id>_t<N>`` otherwise.

    Duplicate tokens within one genome — RefSeq annotates the EBNA-1 locus twice,
    and some Anelloviridae records repeat a ``/gene`` across features — are
    disambiguated with a ``_dup<N>`` suffix starting at 2.  ``_dup`` rather than a
    bare ordinal because a bare ordinal is indistinguishable from a real token
    (``orf12``), whereas no NCBI symbol contains ``_dup``.

    ``token_for`` chooses which identifier the token is built from:
    :func:`_gene_token` for CDS, :func:`_noncoding_token` for non-coding features.
    ``<N>`` is the 1-based ordinal *within the group passed in*, so passing CDS
    and non-coding features as two separate groups leaves every CDS ordinal — and
    with it every ``cds<N>`` fallback and ``_t<N>`` transcript ID — unchanged.

    ``seen`` is the cross-group token counter.  Sharing it across both groups is
    what keeps a non-coding feature from minting a gene ID a CDS already owns:
    HHV-8 annotates the gp79 glycoprotein CDS and the T0.7 transcript — one
    ``misc_RNA`` — with the same ``/locus_tag="HHV8GK18_gp79"``, and HTLV-2
    annotates a CDS and a genome-scale ``misc_RNA`` both as ``HTLV2gs1``, so
    de-duplicating each group in isolation would emit two rows under one
    ``gene_id`` and merge a protein and a transcript into a single
    counting-matrix column.  Omitting it leaves a CDS-only caller exactly as
    before.
    """
    out: list[tuple[str, str, str, str, dict[str, str]]] = []
    seen = {} if seen is None else seen
    for index, (location, qualifiers) in enumerate(cds_features, 1):
        token = token_for(qualifiers, index)
        seen[token] = seen.get(token, 0) + 1
        gene_id = token if seen[token] == 1 else f"{token}_dup{seen[token]}"
        transcript_id = qualifiers.get("protein_id", "").strip() or f"{gene_id}_t{index}"
        out.append((f"{accession}_{gene_id}", transcript_id, token, location, qualifiers))
    return out


def _display_label(token: str, qualifiers: dict[str, str]) -> str:
    """Human-readable gene name: ``/gene``, then ``/locus_tag``, then ``/product``.

    The previous writer used the same precedence, so a CDS annotated with only a
    product string reports ``ORF1`` rather than a synthetic ordinal.
    """
    return (
        qualifiers.get("gene", "").strip()
        or qualifiers.get("locus_tag", "").strip()
        or qualifiers.get("product", "").strip()
        or token
    )


def _gtf_attributes(
    gene_id: str,
    transcript_id: str,
    token: str,
    qualifiers: dict[str, str],
    exons: list[tuple[int, int, str]],
    genome_length: int,
    biotype: str = "protein_coding",
) -> str:
    parts = [
        f'gene_id "{gene_id}"',
        f'transcript_id "{transcript_id}"',
        f'gene_name "{_display_label(token, qualifiers)}"',
        f'gene_biotype "{biotype}"',
    ]
    for qualifier in ("product", "locus_tag", "gene", "protein_id", "note"):
        value = qualifiers.get(qualifier, "").strip().replace('"', "'")
        if value:
            parts.append(f'{qualifier} "{value}"')
    parts.append(f'n_exons "{len(exons)}"')
    if _origin_spans(exons, genome_length):
        parts.append('origin_spanning "true"')
    # GTF spec: every attribute is terminated by a semicolon. Matches the
    # repo's other writers (build_reference.py, _whole_genome_gtf_from_fasta).
    return "; ".join(parts) + ";"


def _genbank_to_gtf(genbank_text: str, accession: str) -> str:
    """Minimal GenBank → GTF converter.

    Extracts CDS features and, because the most abundant viral transcripts are
    routinely non-coding, ``misc_RNA`` features, and emits one ``exon`` line per
    location interval with ``gene_id`` and ``transcript_id`` attributes. This is
    the minimum that ``kb ref``/``gffread`` need to extract transcript sequences.

    ``misc_RNA`` is the key EBV annotates EBER1/EBER2 under — RefSeq
    ``NC_007605.1`` 6629..6795 and 6956..7128, ``NC_009334.1`` 6634..6800 and
    6961..7133 — and those are the highest-abundance latent EBV transcripts, so
    a CDS-only reference cannot see latent infection at all.  ``ncRNA``/miRNA
    features are deliberately *not* emitted: EBV's are 18–24 nt, shorter than
    kallisto's ``k=31``, so they contain no 31-mer and would be dead targets.

    CDS rows are emitted first in flatfile order and the non-coding rows after
    them, so every CDS gene ID, transcript ID, row order and byte position is
    identical to a CDS-only build.  That is what keeps the 1,994-accession
    Anelloviridae catalogue and every already-cached ``<accession>.gtf``
    untouched; it also matches how the vendor EBV reference is assembled, with
    the two EBER records appended after the 94 CDS records.

    A single-exon non-coding feature is emitted as the one exon NCBI annotates;
    no second exon is fabricated.  Single-exon targets are not at risk from
    ``kb ref``: the vendor EBV reference already carries both EBERs as
    single-exon ``exon`` records, 2,444 of the 2,511 packaged Anelloviridae
    genes are single-exon, and the single-exon whole-genome placeholder
    ``MW455439.1_gene1`` took 1,167,103 UMI in a COVID run.

    Two consequences of admitting the whole ``misc_RNA`` class are worth
    knowing, both measured across the 2,249 cached flatfiles (6 records carry
    any ``misc_RNA`` at all; the 1,994-accession Anelloviridae panel carries
    none, so its GTFs and the packaged catalogue are unaffected):

    * ``k`` is the length floor, not the exon count.  HHV-8 ``NC_009333.1``
      annotates 10 miRNAs as ``misc_RNA`` at 20–23 nt, which contain no 31-mer,
      so ``kallisto index`` skips them; they stay in the GTF so the annotation
      records that NCBI calls them, rather than hiding a filter in the writer.
    * Two records annotate a genome-scale ``misc_RNA``: hepatitis A
      ``NC_001489.1`` 1..7478 is the whole 7,478-nt genome, and HTLV-2
      ``NC_001488.1`` 316..8751 is 94 % of its 8,952 nt.  Emitted into a
      ``viral_gene`` index these are exactly the whole-genome pseudo-transcripts
      that collapsed 99.8 % of anellovirus UMI into one bucket, so resolving
      them belongs to the two-index-tier split in
      ``docs/plans/2026-09-27-viral-reference-panel-expansion.md`` §5.1, not to
      a span threshold invented here.

    Gene IDs are genome-scoped — see the module docstring.  Raises
    :class:`NCBIFetchError` when the record carries neither a CDS nor a
    ``misc_RNA`` feature, which is the caller's signal to fall back to
    :func:`_whole_genome_gtf_from_fasta`.
    """
    locus = _locus_fields(genbank_text)
    seqid_field = str(locus["version"]) or accession
    genome_length = int(locus["genome_length"])
    cds_features = []
    noncoding_features = []
    for key, location, qualifiers in iter_features(genbank_text):
        if key == "CDS":
            cds_features.append((location, qualifiers))
        elif key == NONCODING_FEATURE_KEY:
            noncoding_features.append((location, qualifiers))
    if not cds_features and not noncoding_features:
        raise NCBIFetchError(
            f"No CDS or {NONCODING_FEATURE_KEY} features found in GenBank record for "
            f"{accession}; cannot build a GTF for kb ref."
        )

    out: list[str] = []
    seen_tokens: dict[str, int] = {}
    for group, token_for, biotype in (
        (cds_features, _gene_token, "protein_coding"),
        (noncoding_features, _noncoding_token, NONCODING_FEATURE_KEY),
    ):
        for gene_id, transcript_id, token, location, qualifiers in _panel_gene_ids(
            group, accession, token_for=token_for, seen=seen_tokens
        ):
            exons = _transcript_order(_parse_location(location))
            if not exons:
                continue
            attrs = _gtf_attributes(
                gene_id, transcript_id, token, qualifiers, exons, genome_length, biotype
            )
            for start, end, strand in exons:
                out.append(f"{seqid_field}\tNCBI\texon\t{start}\t{end}\t.\t{strand}\t0\t{attrs}")

    if not out:
        raise NCBIFetchError(
            f"CDS and {NONCODING_FEATURE_KEY} features in GenBank record for {accession} "
            "carry no parseable location; cannot build a GTF for kb ref."
        )
    return "\n".join(out) + "\n"


def _whole_genome_gtf_from_fasta(fasta_text: str, accession: str) -> str:
    """Fallback GTF for sequences with no CDS annotations.

    Treats each FASTA record as a single gene/transcript/exon spanning the full
    sequence length.  Mirrors the ``_genome_as_transcript_gtf`` convention used
    by ``build_reference.py`` for anellovirus whole-genome references.
    """
    lines: list[str] = []
    seq_idx = 0
    current_header = ""
    current_length = 0

    def _flush() -> None:
        nonlocal seq_idx
        if not current_header:
            return
        seq_idx += 1
        gene_id = f"{accession}_gene{seq_idx}"
        tx_id = f"{accession}_tx{seq_idx}"
        attrs = (
            f'gene_id "{gene_id}"; transcript_id "{tx_id}"; '
            f'gene_name "{accession}"; gene_biotype "whole_genome";'
        )
        seqname = current_header.split()[0]
        end = current_length if current_length > 0 else 1
        for feat in ("gene", "transcript", "exon"):
            lines.append(f"{seqname}\tViralScan\t{feat}\t1\t{end}\t.\t+\t.\t{attrs}")

    for raw in fasta_text.splitlines():
        row = raw.strip()
        if not row:
            continue
        if row.startswith(">"):
            _flush()
            current_header = row[1:]
            current_length = 0
        else:
            current_length += len(row)
    _flush()
    # Trailing newline matters: mode-3 multi-accession runs concatenate
    # per-accession GTF chunks with ``"".join(...)``, so a chunk without a
    # final newline glues its last line onto the next chunk's first line.
    return "\n".join(lines) + "\n"


# CAT-37: bump whenever ``_genbank_to_gtf`` / ``_whole_genome_gtf_from_fasta`` change what
# they emit, so cached GTFs from an older generator are rebuilt instead of reused.
GTF_FORMAT_VERSION = 3


def _gtf_stamp(path: Path) -> Path:
    return path.with_suffix(path.suffix + ".fmt")


def _gtf_cache_valid(path: Path) -> bool:
    """``_cache_valid`` plus a match on the generator format-version stamp."""
    stamp = _gtf_stamp(path)
    return (
        _cache_valid(path)
        and stamp.exists()
        and stamp.read_text().strip() == str(GTF_FORMAT_VERSION)
    )


def _cache_valid(path: Path) -> bool:
    """Return True iff *path* exists, is non-empty, and its .sha256 sidecar matches.

    A missing or mismatched sidecar causes this function to return False, which
    triggers a fresh download in ``_fetch_one()``.  This guards against silent
    reuse of truncated files left by interrupted downloads.

    Audit §3.2: https://github.com/mdmanurung/ViralScan-reproducibility/blob/main/audits/2026-05-08-full-pipeline.md
    """
    if not path.exists() or path.stat().st_size == 0:
        return False
    sidecar = path.with_suffix(path.suffix + ".sha256")
    if not sidecar.exists():
        return False
    return sidecar.read_text().strip() == sha256_file(path)


def _write_cached(path: Path, content: str) -> None:
    """Write *content* to *path* and create/update the companion .sha256 sidecar."""
    path.write_text(content)
    sidecar = path.with_suffix(path.suffix + ".sha256")
    sidecar.write_text(sha256_file(path))
    if path.suffix in {".fasta", ".gb"}:
        path.with_suffix(path.suffix + ".retrieval.json").write_text(
            json.dumps(
                {
                    "retrieved_at": datetime.now(timezone.utc).isoformat(),
                    "sha256": sha256_file(path),
                    "source": "NCBI nuccore",
                    "endpoint": EUTILS_BASE,
                },
                indent=2,
            )
            + "\n"
        )


def cached_accession_provenance(accession: str, cache_dir: Path) -> dict[str, object]:
    """Read factual provenance from cached payloads; never infer a retrieval date."""
    fasta = cache_dir / accession / f"{accession}.fasta"
    gb = genbank_cache_path(accession, cache_dir)
    retrieved_at = None
    receipt = fasta.with_suffix(".fasta.retrieval.json")
    if receipt.is_file() and fasta.is_file():
        data = json.loads(receipt.read_text())
        if data.get("sha256") == sha256_file(fasta):
            retrieved_at = data.get("retrieved_at")
    taxonomy: dict[str, object] = {"organism": None, "taxid": None}
    version = accession
    if _cache_valid(gb):
        text = gb.read_text()
        qualifiers = _source_qualifiers(text)
        taxonomy["organism"] = qualifiers.get("organism")
        taxid = re.search(r'/db_xref="taxon:(\d+)"', text)
        taxonomy["taxid"] = int(taxid.group(1)) if taxid else None
        version = str(_locus_fields(text)["version"]) or accession
    return {
        "source": "NCBI nuccore",
        "source_accession_version": version,
        "source_snapshot": {
            "fasta_sha256": sha256_file(fasta) if fasta.is_file() else None,
            "genbank_sha256": sha256_file(gb) if _cache_valid(gb) else None,
        },
        "retrieved_at": retrieved_at,
        "retrieval_status": "recorded" if retrieved_at else "unknown_legacy_cache",
        "taxonomy": taxonomy,
        "source_licence": draft_source_licence("NCBI nuccore"),
    }


def genbank_cache_path(accession: str, cache_dir: str | os.PathLike[str] | None = None) -> Path:
    """Return the cache path of an accession's raw GenBank flatfile."""
    acc = _validate_accession(accession)
    root = Path(cache_dir) if cache_dir else DEFAULT_CACHE_DIR
    return root / acc / f"{acc}.gb"


def fetch_genbank(
    accession: str,
    email: str | None = None,
    api_key: str | None = None,
    cache_dir: str | os.PathLike[str] | None = None,
) -> tuple[Path, str]:
    """Return ``(cached_flatfile_path, genbank_text)`` for one accession.

    Cache-first: an existing flatfile with a matching ``.sha256`` sidecar is
    reused verbatim, so a re-run of the gene-catalogue generator costs no NCBI
    requests.  A missing or mismatched sidecar triggers a fresh ``efetch`` via
    the same retry/rate-limit plumbing as :func:`_efetch`.

    Keeping the flatfile rather than only its derived GTF is what makes the
    annotation re-derivable: ``extras/build_anellovirus_genes.py`` reads these
    files directly, and gene IDs, exon blocks and product strings can all be
    recomputed after a code change without touching NCBI.

    Raises :class:`NCBIFetchError` when the payload is not a GenBank record.
    """
    acc = _validate_accession(accession)
    path = genbank_cache_path(acc, cache_dir)
    if _cache_valid(path):
        return path, path.read_text()

    resolved_email = email or os.environ.get("NCBI_EMAIL")
    if not resolved_email:
        raise NCBIFetchError("NCBI requires an email address. Pass --ncbi-email or set NCBI_EMAIL.")
    resolved_key = (api_key or os.environ.get("NCBI_API_KEY") or "").strip() or None

    genbank_text = _efetch(acc, "gb", resolved_email, resolved_key)
    if "FEATURES" not in genbank_text:
        head = redact_key(genbank_text, resolved_key)[:120]
        raise NCBIFetchError(f"Unexpected GenBank payload for {acc}: {head!r}")
    path.parent.mkdir(parents=True, exist_ok=True)
    _write_cached(path, genbank_text)
    return path, genbank_text


def catalogue_rows(accession: str, genbank_text: str) -> list[dict[str, object]]:
    """Return one row per CDS feature of *accession*, for the shipped gene TSV.

    Columns mirror ``src/viralscan/data/anellovirus_genes.tsv``:
    ``accession``, ``gene_id``, ``transcript_id``, ``gene`` (the token the gene ID
    is built from), ``gene_symbol`` (the verbatim ``/gene``), ``product``,
    ``n_exons``, ``exons`` (``start:end,start:end`` in transcript order),
    ``strand``, ``genome_length``, ``topology``, ``origin_spanning``,
    ``source_genotype``, ``source_isolate``, ``source_strain``.

    ``source_genotype`` is NCBI's own ``/genotype`` qualifier on the ``source``
    feature, copied verbatim.  It is **not** a derived or inferred genogroup.
    Measured over all 2,042 panel accessions: no record carries a ``/genogroup``
    qualifier, and exactly two carry ``/genotype`` — ``NC_014081.1`` (``"6"``,
    whose ``/organism`` is ``Torque teno virus 3``) and ``NC_014094.1``
    (``"28"``, organism ``Torque teno virus 6``).  Those two disagree with their
    own organism number, which is the concrete reason genogroup must not be
    inferred from ``/organism``: the species and genogroup namespaces are
    separate and neither is derivable from the other.  The other 2,040 ship
    empty rather than being back-filled from free text.

    Returns ``[]`` for a record with no CDS feature; the caller is expected to
    record the accession as unannotated rather than to invent a gene.

    Non-coding features are deliberately excluded here even though
    :func:`_genbank_to_gtf` emits them: this table is the packaged *gene*
    catalogue whose rows are consumed as protein-coding loci
    (``viralscan._internal.anellovirus`` → ``gtf_text_for``), and no accession in the
    Anelloviridae panel carries a ``misc_RNA`` feature, so including them would
    change no shipped row while widening that contract.
    """
    locus = _locus_fields(genbank_text)
    genome_length = int(locus["genome_length"])
    topology = str(locus["topology"])
    source = _source_qualifiers(genbank_text)
    cds_features = [
        (location, qualifiers)
        for key, location, qualifiers in iter_features(genbank_text)
        if key == "CDS"
    ]
    rows: list[dict[str, object]] = []
    for gene_id, transcript_id, token, location, qualifiers in _panel_gene_ids(
        cds_features, accession
    ):
        exons = _transcript_order(_parse_location(location))
        if not exons:
            continue
        rows.append(
            {
                "accession": accession,
                "gene_id": gene_id,
                "transcript_id": transcript_id,
                "gene": token,
                "gene_symbol": qualifiers.get("gene", "").strip(),
                "product": qualifiers.get("product", "").strip(),
                "n_exons": len(exons),
                "exons": ",".join(f"{start}:{end}" for start, end, _ in exons),
                "strand": exons[0][2],
                "genome_length": genome_length,
                "topology": topology,
                "origin_spanning": str(_origin_spans(exons, genome_length)).lower(),
                "source_genotype": source.get("genotype", "").strip(),
                "source_isolate": source.get("isolate", "").strip(),
                "source_strain": source.get("strain", "").strip(),
            }
        )
    return rows


def _require_email(email: str | None) -> str:
    """Resolve the NCBI contact email; only needed when a request must be made."""
    resolved = email or os.environ.get("NCBI_EMAIL")
    if not resolved:
        raise NCBIFetchError("NCBI requires an email address. Pass --ncbi-email or set NCBI_EMAIL.")
    return resolved


def _check_fasta_matches_genbank(accession: str, fasta_text: str, genbank_text: str) -> None:
    """Raise :class:`NCBIFetchError` if the FASTA and GenBank record disagree (C-14).

    Compares the FASTA accession.version with the record's VERSION and the total
    sequence length with the LOCUS length.  An unknown value (empty version,
    ``genome_length`` 0) is not checked.  A bare accession matches any version.
    """
    locus = _locus_fields(genbank_text)
    headers = [
        ln[1:].split()[0] for ln in fasta_text.splitlines() if ln.startswith(">") and ln[1:].split()
    ]
    expected = str(locus["version"])
    if expected and headers:
        for header in headers:
            same = header == expected or ("." not in header and header == expected.split(".")[0])
            if not same:
                raise NCBIFetchError(
                    f"FASTA/GenBank mismatch for {accession}: FASTA record {header!r} vs "
                    f"GenBank VERSION {expected!r}; refusing to cache."
                )
    declared = int(locus["genome_length"])
    if declared:
        actual = sum(len(ln.strip()) for ln in fasta_text.splitlines() if not ln.startswith(">"))
        if actual != declared:
            raise NCBIFetchError(
                f"FASTA/GenBank mismatch for {accession}: FASTA has {actual} bases but the "
                f"GenBank LOCUS declares {declared} (truncated download?); refusing to cache."
            )


def _dedupe_accessions(accessions: list[str]) -> list[str]:
    """Drop repeats, version-aware: ``NC_1`` and ``NC_1.2`` collapse to ``NC_1.2`` (C-15)."""
    ordered: list[str] = []
    for acc in (a.strip() for a in accessions):
        if acc in ordered:
            log.warning("Accession %s listed more than once; fetching it once.", acc)
            continue
        ordered.append(acc)
    for acc in list(ordered):
        if "." in acc:
            continue
        versioned = [o for o in ordered if o.startswith(acc + ".")]
        if versioned:
            log.warning(
                "Accession %s is also listed as %s; keeping the versioned one only.",
                acc,
                versioned[0],
            )
            ordered.remove(acc)
    return ordered


def _fetch_one(
    accession: str,
    cache_dir: Path,
    email: str | None,
    api_key: str | None,
) -> tuple[Path, Path]:
    """Return (fasta_path, gtf_path) for a single accession, using the cache.

    Cache hits are validated with a SHA-256 sidecar file.  If the sidecar is
    missing or the hash does not match (e.g. interrupted previous download),
    the file is re-fetched from NCBI.

    The raw GenBank flatfile is cached alongside the two derived artefacts as
    ``<accession>.gb``, so the annotation stays re-derivable offline: deleting
    only ``<accession>.gtf`` rebuilds it from the retained flatfile with no
    network access.

    Audit §3.2: https://github.com/mdmanurung/ViralScan-reproducibility/blob/main/audits/2026-05-08-full-pipeline.md
    """
    acc = _validate_accession(accession)
    acc_dir = cache_dir / acc
    try:
        acc_dir.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        raise NCBIFetchError(f"Cannot create NCBI cache directory {acc_dir}: {exc}") from exc
    fasta_path = acc_dir / f"{acc}.fasta"
    gtf_path = acc_dir / f"{acc}.gtf"

    fasta_text: str | None = None
    if not _cache_valid(fasta_path):
        email = _require_email(email)
        fasta_text = _efetch(acc, "fasta", email, api_key)
        if not fasta_text.startswith(">"):
            head = redact_key(fasta_text, api_key)[:120]
            raise NCBIFetchError(f"Unexpected FASTA payload for {acc}: {head!r}")

    gtf_stale = not _gtf_cache_valid(gtf_path)
    genbank_text = ""
    if fasta_text is not None or gtf_stale:
        # fetch_genbank reuses the retained .gb when present, else refetches.
        _gb_path, genbank_text = fetch_genbank(acc, email, api_key, cache_dir)
        # The FASTA and the GenBank record come from separate requests; refuse a
        # pair that disagrees before anything derived from it is cached (C-14).
        _check_fasta_matches_genbank(
            acc, fasta_text if fasta_text is not None else fasta_path.read_text(), genbank_text
        )
    if fasta_text is not None:
        _write_cached(fasta_path, fasta_text)

    if gtf_stale:
        try:
            gtf_content = _genbank_to_gtf(genbank_text, acc)
        except NCBIFetchError:
            # No CDS annotations — fall back to a whole-genome single-exon GTF
            gtf_content = _whole_genome_gtf_from_fasta(fasta_path.read_text(), acc)
        _write_cached(gtf_path, gtf_content)
        _gtf_stamp(gtf_path).write_text(str(GTF_FORMAT_VERSION))

    return fasta_path, gtf_path


def fetch_reference(
    accessions: str | Iterable[str],
    out_dir: str | os.PathLike[str] = "viralscan_ncbi_ref",
    *,
    output: str | os.PathLike[str] | None = None,
    email: str | None = None,
    api_key: str | None = None,
    cache_dir: str | os.PathLike[str] | None = None,
) -> tuple[Path, Path]:
    """Download FASTA + GTF for one or more NCBI nucleotide accessions.

    Multiple accessions are concatenated into a single merged FASTA and a
    single merged GTF, mirroring ViralScan's existing comma-separated
    ``--fasta``/``--gtf`` semantics.

    Parameters
    ----------
    accessions:
        A single nucleotide accession string or an iterable of accession
        strings (RefSeq or GenBank).
    out_dir:
        Directory where merged ``reference.fasta`` and ``reference.gtf``
        will be written.
    email:
        Contact email; required by NCBI's E-utilities terms of service.
        Falls back to the ``NCBI_EMAIL`` environment variable.
    api_key:
        Optional NCBI API key for higher rate limits. Falls back to
        ``NCBI_API_KEY`` environment variable.
    cache_dir:
        Override the per-accession cache directory.

    Returns
    -------
    (fasta_path, gtf_path) as :class:`pathlib.Path` objects, ready for
    ``kb ref``.
    """
    if isinstance(accessions, str):
        accessions = [accessions]
    accessions = _dedupe_accessions([a for a in accessions if a])
    if not accessions:
        raise NCBIFetchError("At least one NCBI accession must be provided.")
    out_dir = output if output is not None else out_dir

    # The email is only required when a request has to be made (cache miss), so a
    # fully cached panel still builds on an offline compute node.
    email = email or os.environ.get("NCBI_EMAIL")
    api_key = (api_key or os.environ.get("NCBI_API_KEY") or "").strip() or None

    cache = Path(cache_dir) if cache_dir else DEFAULT_CACHE_DIR
    out = Path(out_dir)
    merged_fasta = out / "reference.fasta"
    merged_gtf = out / "reference.gtf"

    fasta_chunks: list[str] = []
    gtf_chunks: list[str] = []
    sources = {}
    try:
        out.mkdir(parents=True, exist_ok=True)
        for acc in accessions:
            fasta_path, gtf_path = _fetch_one(acc, cache, email, api_key)
            fasta_text = fasta_path.read_text()
            # A cached chunk without a trailing newline would glue its last line to
            # the next record's header.
            fasta_chunks.append(fasta_text if fasta_text.endswith("\n") else fasta_text + "\n")
            gtf_text = gtf_path.read_text()
            gtf_chunks.append(gtf_text if gtf_text.endswith("\n") else gtf_text + "\n")
            provenance = cached_accession_provenance(acc, cache)
            for line in fasta_text.splitlines():
                if line.startswith(">"):
                    sources[line[1:].split()[0]] = provenance

        merged_fasta.write_text("".join(fasta_chunks))
        merged_gtf.write_text("".join(gtf_chunks))
        merged_fasta.with_suffix(merged_fasta.suffix + ".provenance.json").write_text(
            json.dumps({"sequences": sources}, indent=2, sort_keys=True) + "\n"
        )
    except OSError as exc:
        raise NCBIFetchError(f"Cannot read/write the NCBI cache or output files: {exc}") from exc

    if merged_fasta.stat().st_size == 0 or merged_gtf.stat().st_size == 0:
        raise NCBIFetchError("Merged reference files are empty after download.")

    return merged_fasta, merged_gtf
