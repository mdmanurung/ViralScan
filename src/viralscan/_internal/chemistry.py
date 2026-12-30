"""Chemistry module (PLAN MECH-D, DEF-02): one geometry table, read-based detection.

Every barcode geometry ViralScan uses -- kb's ``-x``, the STARsolo arguments and
the whitelist preflight -- comes from :data:`CHEMISTRIES`. :func:`detect` reads
the chemistry off the first R1 reads (WP1E Q6): which on-list the barcodes match,
and where the template-switch oligo (5') or poly-T (3') starts, which gives the
UMI length. :func:`resolve` then fails on ambiguity or on a mismatch with ``-x``
unless the user forces it.

Measured on the four local libraries (2026-10-03, 100k R1 reads each):

==========================  ======  ==================  ==============================
library                     R1 len  read structure      on-list match
==========================  ======  ==================  ==============================
EBV SRR12682296, 10xv2 3'   26      trimmed             v2 0.973, v3 0.093
HHV-6B SRR20710641, 5'      150     TSO at 26 (0.84)    v2 0.882, v3 0.097
covid x213, GEM-X 5'        28      trimmed             user list 0.672, v4 0.044
HSV-1 SRR8315713, Drop-seq  20      trimmed             none above 0.005
==========================  ======  ==================  ==============================

No bundled list covers GEM-X 5', so such a library is only detected with ``-w``.
No local 10xv3 3' library exists, but the lists bound the risk of a double
match: v3 and v4 share 68,254 barcodes (1.0 % of v3), v2 and v3 77,142 (10.5 %
of v2, close to the 9.3 % seen on v2 reads).
"""

from __future__ import annotations

from collections import Counter
from dataclasses import asdict, dataclass, field
from typing import IO, Any, Optional

from viralscan._internal.utils import open_maybe_gzip, strip_gem_group
from viralscan.errors import ViralScanError


@dataclass(frozen=True)
class Chemistry:
    name: str  # kb ``-x``
    cb_len: int
    umi_len: int
    #: ngs_tools' bundled on-list file, or None when the technology has no
    #: official on-list. kb then builds an allowlist from the data, which
    #: ViralScan bypasses (SW-21): cell calling stays ViralScan's own.
    onlist: Optional[str]


CHEMISTRIES: dict[str, Chemistry] = {
    c.name: c
    for c in (
        Chemistry("10xv1", 14, 10, "10x_version1_whitelist.txt.gz"),
        Chemistry("10xv2", 16, 10, "10x_version2_whitelist.txt.gz"),
        Chemistry("10xv3", 16, 12, "10x_version3_whitelist.txt.gz"),
        Chemistry("10xv4", 16, 12, "10x_version4_whitelist.txt.gz"),
        Chemistry("dropseq", 12, 8, None),
    )
}

#: Chemistries :func:`detect` can call from an on-list match. 10xv1 keeps its
#: UMI on a separate read, so it is never inferred from R1.
DETECTABLE = ("10xv2", "10xv3", "10xv4")

SAMPLE_READS = 100_000
MIN_MATCH_RATE = 0.5
#: Fraction of reads that must carry the adapter at one position.
MIN_ADAPTER_RATE = 0.5
TSO = "TTTCTTATATGGG"
POLY_T = "TTTTTTTTTT"
#: Adapter start = 16 bp barcode + 10 or 12 bp UMI.
ADAPTER_STARTS = (26, 28)
#: R1 trimmed to exactly barcode + UMI, by length.
UMI_BY_TRIMMED_LENGTH = {26: 10, 28: 12}
#: The user decision of 2026-10-03: no 10x list matches and R1 is 20 bp means
#: Drop-seq (12 bp barcode + 8 bp UMI).
DROPSEQ_R1_LENGTH = 20


class ChemistryError(ViralScanError, ValueError):
    """The library's chemistry is ambiguous or contradicts ``-x``."""


def get(name: str) -> Chemistry:
    try:
        return CHEMISTRIES[name.strip().lower()]
    except KeyError:
        raise ValueError(f"Unknown technology {name!r}") from None


def _geometry_lengths(technology: str) -> tuple[int, int]:
    """``(cb_len, umi_len)`` of a named chemistry or an explicit string, layout not checked."""
    if technology.strip().lower() in CHEMISTRIES:
        c = get(technology)
        return c.cb_len, c.umi_len
    return _explicit_geometry(technology)[:2]


def _explicit_geometry(technology: str) -> tuple[int, int, int, int, int, int]:
    """``(cb_len, umi_len, cb_file, cb_start, umi_file, umi_start)`` of a ``bc:umi:seq`` string."""
    if ":" in technology:
        try:
            bc, umi, _seq = technology.split(":")[:3]
            cb_file, bcs, bce = (int(x) for x in bc.split(","))
            umi_file, umis, umie = (int(x) for x in umi.split(","))
        except (ValueError, IndexError) as exc:
            raise ValueError(
                f"Cannot parse barcode geometry from -x {technology!r}: {exc}"
            ) from exc
        if bce <= bcs or umie <= umis or min(bcs, umis) < 0:
            raise ChemistryError(
                f"-x {technology!r}: each start must be >= 0 and each end greater than its "
                "start (an open-ended end of 0 is not supported by the read-level paths)"
            )
        return bce - bcs, umie - umis, cb_file, bcs, umi_file, umis
    raise ValueError(
        f"Unknown technology {technology!r}; add it to CHEMISTRIES or pass an "
        "explicit 'bc:umi:seq' geometry string."
    )


def cb_umi_geometry(technology: str) -> tuple[int, int]:
    """``(cb_len, umi_len)`` for a named chemistry or a kb ``bc:umi:seq`` string.

    The read-level paths that call this (host filter, read filter, evidence,
    whitelist preflight) read the barcode at R1 base 0 and the UMI right after
    it, so an explicit string that puts either on another file, at an offset,
    or apart from each other raises :class:`ChemistryError` instead of being
    silently read from the wrong bases (P4-06). Plain ``kb count`` takes ``-x``
    verbatim and is not affected.

    Raises ``ValueError`` for anything it cannot resolve -- extracting reads
    with the wrong geometry silently yields nothing, so this fails loudly.
    """
    tech_key = technology.strip().lower()
    if tech_key == "10xv1":
        raise ChemistryError(
            "-x '10xv1': 10x v1 places the UMI on a separate read rather than directly after "
            "the barcode on R1; read-level CB+UMI slicing is not supported for 10xv1."
        )
    if tech_key in CHEMISTRIES:
        return _geometry_lengths(technology)
    cb_len, umi_len, cb_file, cb_start, umi_file, umi_start = _explicit_geometry(technology)
    if (cb_file, cb_start, umi_file, umi_start) != (0, 0, 0, cb_len):
        raise ChemistryError(
            f"-x {technology!r}: the host/read-filter, evidence and whitelist paths assume the "
            "barcode at R1 offset 0 (file index 0) and the UMI directly after it on the same "
            f"read; this geometry has barcode file {cb_file} start {cb_start} and UMI file "
            f"{umi_file} start {umi_start}, which they would silently ignore. Use a named "
            "technology, a geometry of the form '0,0,<cb>:0,<cb>,<cb+umi>:1,0,0', or run "
            "without --host-filter/--read-filter/--auto-evidence."
        )
    return cb_len, umi_len


def onlist_path(name: str) -> Optional[str]:
    """Path of the bundled on-list for *name*, or None if kb ships none.

    The lists come with kb-python (via ngs_tools), which is a runtime tool and
    not a pip dependency, so a missing install raises rather than skipping.
    """
    chem = get(name)
    if chem.onlist is None:
        return None
    try:
        from ngs_tools.chemistry import get_chemistry
    except ImportError as exc:
        raise ChemistryError(
            "kb-python's on-lists (ngs_tools) are not importable, so the chemistry "
            "cannot be checked. Install kb-python into this environment, or pass "
            "-x with --force-technology."
        ) from exc
    path: Optional[str] = get_chemistry(name).whitelist_path
    return path


def onlist_path_or_none(name: str) -> Optional[str]:
    """:func:`onlist_path`, with ``None`` for a chemistry that has no list.

    ``None`` means Drop-seq or an explicit ``bc:umi:seq`` geometry: kb had no on-list either. A
    missing ``ngs_tools`` (:class:`ChemistryError`) is not "no list": it propagates, so a caller
    never runs without barcode correction because an install is broken. This is the one place
    that decides it (PLAN ONLIST-01).
    """
    try:
        return onlist_path(name)
    except ChemistryError:
        raise
    except ValueError:
        return None


def kb_whitelist_arg(technology: str, whitelist: Optional[str]) -> str:
    """The ``kb count -w`` value: the user's list, ``""`` (kb's on-list) or ``"None"``.

    ``"None"`` makes kb skip barcode correction. That is the SW-21 decision
    (user, 2026-10-03) for a chemistry with no official on-list: kb would
    otherwise build an allowlist from a knee on the data and drop every other
    barcode (Drop-seq HSV-1: 1.8M barcodes to 5,468, -28 % HSV-1 molecules),
    a second, hidden cell caller ahead of ViralScan's own.
    """
    if whitelist:
        return whitelist
    chem = CHEMISTRIES.get(str(technology).strip().lower())
    return "None" if chem is not None and chem.onlist is None else ""


def _open(path: str) -> IO[str]:
    return open_maybe_gzip(path)


def sample_r1(path: str, n: int = SAMPLE_READS) -> list[str]:
    seqs: list[str] = []
    with _open(path) as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                seqs.append(line.strip())
                if len(seqs) >= n:
                    break
    return seqs


def _barcode(line: str) -> str:
    """An on-list line as a bare barcode: one trailing GEM-group ``-N`` dropped (B-27).

    Same rule as the preflight ``load_whitelist`` (``utils.strip_gem_group``, PLAN WHITELIST-RULE-01).
    """
    return strip_gem_group(line.strip())


def match_rates(samples: list[list[str]], lists: dict[str, str]) -> list[dict[str, float]]:
    """Per sample, the fraction of R1 barcodes found in each on-list.

    Streams each list once past every sample's barcode counts, so a 6.8M-entry
    list is never held in memory. A Cell Ranger ``-1`` suffix on a list entry is
    ignored: R1 carries the bare barcode.
    """
    rates: list[dict[str, float]] = [{} for _ in samples]
    for label, path in lists.items():
        cb_len = 0
        with _open(path) as fh:
            for line in fh:
                bc = _barcode(line)
                if bc:
                    cb_len = len(bc)
                    break
        if cb_len == 0:
            for i in range(len(samples)):
                rates[i][label] = 0.0
            continue
        counts = [Counter(s[:cb_len] for s in seqs if len(s) >= cb_len) for seqs in samples]
        hits = [0] * len(samples)
        seen: set[str] = set()
        with _open(path) as fh:
            for line in fh:
                bc = _barcode(line)
                if not bc or bc in seen:
                    continue
                seen.add(bc)
                for i, c in enumerate(counts):
                    hits[i] += c.get(bc, 0)
        for i, seqs in enumerate(samples):
            rates[i][label] = round(hits[i] / len(seqs), 4) if seqs else 0.0
    return rates


def read_structure(seqs: list[str]) -> tuple[int, Optional[str], Optional[int]]:
    """``(modal R1 length, end, umi_len)`` from the R1 sequences.

    *end* is ``"5p"`` (TSO after the UMI), ``"3p"`` (poly-T) or None when R1
    carries no adapter. The UMI length comes from where the adapter starts, else
    from a trimmed length of 26 or 28. That length is only a guess: :func:`classify`
    ignores it for a chemistry the on-list has already named (CHEM-R1LEN-01).
    """
    r1_len = Counter(len(s) for s in seqs).most_common(1)[0][0] if seqs else 0
    for start in ADAPTER_STARTS:
        for end, motif in (("5p", TSO), ("3p", POLY_T)):
            hits = sum(s[start : start + len(motif)] == motif for s in seqs)
            if seqs and hits / len(seqs) >= MIN_ADAPTER_RATE:
                return r1_len, end, start - 16
    return r1_len, None, UMI_BY_TRIMMED_LENGTH.get(r1_len)


@dataclass
class Detection:
    chemistry: Optional[str]
    basis: str  # "bundled on-list", "user on-list", "R1 length", or "ambiguous"
    reason: str
    r1_length: int
    end: Optional[str]
    umi_len: Optional[int]
    n_sampled: int
    match_rates: dict[str, float] = field(default_factory=dict)
    #: R1 bases after cell barcode + UMI of the called chemistry that kb does not read
    #: (a 28-cycle R1 on 10xv2 leaves 2). None when no chemistry was called (CHEM-R1LEN-01).
    trailing_bases: Optional[int] = None

    def as_block(self) -> dict[str, Any]:
        return asdict(self)


def classify(
    seqs: list[str], rates: dict[str, float], user_list: Optional[str] = None
) -> Detection:
    """Call a chemistry from one sample's R1 reads and on-list match rates.

    *rates* is keyed by chemistry name, plus ``"user"`` for the ``-w`` list.
    """
    r1_len, end, umi = read_structure(seqs)

    def out(chem: Optional[str], basis: str, reason: str) -> Detection:
        return Detection(chem, basis, reason, r1_len, end, umi, len(seqs), dict(rates))

    if user_list is not None:
        rate = rates.get("user", 0.0)
        if rate < MIN_MATCH_RATE:
            return out(
                None,
                "ambiguous",
                f"only {rate:.1%} of R1 barcodes are in the -w list {user_list}; "
                "it does not belong to this library (F-005)",
            )
        if r1_len == DROPSEQ_R1_LENGTH:
            return out("dropseq", "user on-list", f"-w list matches {rate:.1%}; R1 is 20 bp")
        by_umi = {10: "10xv2", 12: "10xv3"}.get(umi or -1)
        if by_umi is None:
            return out(
                None,
                "ambiguous",
                f"the -w list matches ({rate:.1%}) but the UMI length cannot be read "
                f"from R1 (length {r1_len}, no TSO or poly-T at {ADAPTER_STARTS})",
            )
        return out(by_umi, "user on-list", f"-w list matches {rate:.1%}; UMI {umi} bp")

    hits = [c for c in DETECTABLE if rates.get(c, 0.0) >= MIN_MATCH_RATE]
    if len(hits) > 1:
        return out(None, "ambiguous", f"R1 barcodes match several on-lists: {hits}")
    if hits:
        chem = get(hits[0])
        need = chem.cb_len + chem.umi_len
        # Only an adapter (TSO or poly-T) at a fixed offset is evidence of another UMI length.
        # A bare R1 length is not: a 28-cycle R1 on 10xv2 is 26 bp of read plus 2 unread
        # bases, and kb's 10xv2 geometry ignores them (CHEM-R1LEN-01).
        if end is not None and umi is not None and umi != chem.umi_len:
            return out(
                None,
                "ambiguous",
                f"barcodes match the {chem.name} on-list but the {end} adapter starts at base "
                f"{umi + chem.cb_len}, which implies a {umi} bp UMI, not {chem.umi_len}",
            )
        if r1_len < need:
            return out(
                None,
                "ambiguous",
                f"barcodes match the {chem.name} on-list but R1 is {r1_len} bp, shorter than "
                f"the {need} bp (barcode {chem.cb_len} + UMI {chem.umi_len}) it needs",
            )
        trailing = r1_len - need
        reason = f"{rates[chem.name]:.1%} on the {chem.name} list"
        if trailing:
            reason += f"; R1 is {r1_len} bp, kb ignores the {trailing} bp after the UMI"
        det = out(chem.name, "bundled on-list", reason)
        det.trailing_bases = trailing
        det.umi_len = chem.umi_len  # a bare R1 length says nothing about the UMI
        return det
    if r1_len == DROPSEQ_R1_LENGTH:
        return out("dropseq", "R1 length", "no 10x on-list matches and R1 is 20 bp")
    best = max(rates.items(), key=lambda kv: kv[1], default=("none", 0.0))
    return out(
        None,
        "ambiguous",
        f"no on-list matches (best {best[0]} {best[1]:.1%}) and R1 is {r1_len} bp. "
        "Pass the library's on-list with -w (GEM-X 5' needs Cell Ranger's).",
    )


def detect(r1_paths: list[str], user_list: Optional[str] = None) -> list[Detection]:
    """Detect each sample's chemistry from its first :data:`SAMPLE_READS` R1 reads."""
    lists = {c: p for c in DETECTABLE if (p := onlist_path(c))}
    if user_list:
        lists["user"] = user_list
    samples = [sample_r1(p) for p in r1_paths]
    return [
        classify(seqs, rates, user_list)
        for seqs, rates in zip(samples, match_rates(samples, lists))
    ]


def _same(requested: str, detected: str, basis: str) -> bool:
    """A user on-list fixes only the geometry, so compare geometry there."""
    if basis == "user on-list" or requested.strip().lower() not in CHEMISTRIES:
        return _geometry_lengths(requested) == _geometry_lengths(detected)
    return requested.strip().lower() == detected


def resolve(requested: Optional[str], detections: list[Detection], force: bool = False) -> str:
    """The technology to run, per WP1E Q6.

    ``requested`` None means auto. A detection that is ambiguous, that
    disagrees between samples, or that contradicts ``-x`` raises
    :class:`ChemistryError`; ``force`` keeps an explicit ``-x`` regardless.
    """
    if force:
        if not requested:
            raise ChemistryError("--force-technology needs an explicit -x.")
        return requested
    called = {d.chemistry for d in detections}
    problem = None
    if None in called:
        problem = "; ".join(d.reason for d in detections if d.chemistry is None)
    elif len(called) > 1:
        problem = f"samples disagree on the chemistry: {sorted(c for c in called if c is not None)}"
    elif requested:
        d = detections[0]
        assert d.chemistry is not None  # `None in called` was handled above
        if not _same(requested, d.chemistry, d.basis):
            problem = f"-x {requested} but the reads look like {d.chemistry} ({d.reason})"
    if problem:
        raise ChemistryError(
            f"Chemistry check failed: {problem}. Fix -x/-w, or pass -x with "
            "--force-technology to run anyway."
        )
    if requested:
        return requested
    chemistry = detections[0].chemistry
    assert chemistry is not None  # no problem raised, so no sample was ambiguous
    return chemistry


# -- barcode whitelist preflight (behind `viralscan check whitelist`) -------------------
# Chemistry/whitelist mismatch is a silent failure: with the wrong whitelist (or the
# wrong --technology) `bustools correct` drops nearly every read and kb writes an
# all-empty matrix with no error (finding F-005: a GEM-X 5' library labelled 10xv3 lost
# 96.5% of its reads). The preflight samples the first R1 reads, cuts the cell barcode
# with the technology's CB geometry and reports the fraction found in the whitelist, so
# a mismatch shows in seconds. Folded in from `whitelist_preflight` (PLAN WHITELIST-FOLD-01).

DEFAULT_SAMPLE = SAMPLE_READS
DEFAULT_MIN_MATCH_RATE = 0.5
#: Cell Ranger's terminal GEM-well suffix (``AAAC...-1``); R1 carries the bare barcode.
#: Separate from :func:`_barcode`, which splits at the first ``-`` (PLAN WHITELIST-FOLD-01).


def load_whitelist(path: str) -> set[str]:
    """Read a barcode whitelist (one barcode per line; optionally gzipped).

    One trailing GEM-group ``-N`` is dropped (``utils.strip_gem_group``), the same rule as the
    main-run chemistry check (``chemistry._barcode``), so a suffixed list is not diagnosed as the
    wrong chemistry (P4-04, PLAN WHITELIST-RULE-01).
    """
    wl: set[str] = set()
    with _open(path) as fh:
        for line in fh:
            bc = strip_gem_group(line.strip())
            if bc:
                wl.add(bc)
    return wl


def whitelist_match_rate(
    r1_fastq: str, whitelist: str | set[str], cb_len: int, n_sample: int = DEFAULT_SAMPLE
) -> tuple[float, int]:
    """Fraction of sampled R1 barcodes (bases ``0:cb_len``) present in the whitelist.

    ``whitelist`` may be a path (str) or a preloaded ``set``. Reads at most
    ``n_sample`` records. Returns ``(match_rate, n_sampled)``; the rate is 0.0
    when no full-length barcode could be sampled.
    """
    wl = whitelist if isinstance(whitelist, set) else load_whitelist(whitelist)
    if not wl:
        raise ValueError("whitelist is empty")
    n = 0
    matched = 0
    with _open(r1_fastq) as fh:
        for i, line in enumerate(fh):
            # In a 4-line FASTQ record the sequence is the 2nd line (index % 4 == 1).
            if i % 4 != 1:
                continue
            bc = line.strip()[:cb_len]
            if len(bc) < cb_len:
                continue
            n += 1
            if bc in wl:
                matched += 1
            if n >= n_sample:
                break
    return (matched / n if n else 0.0), n


@dataclass
class WhitelistCheck:
    match_rate: float
    n_sampled: int
    cb_len: int
    ok: bool
    message: str


def check_whitelist(
    r1_fastq: str,
    whitelist: str | set[str],
    technology: str,
    min_match_rate: float = DEFAULT_MIN_MATCH_RATE,
    n_sample: int = DEFAULT_SAMPLE,
) -> WhitelistCheck:
    """Run the barcode match-rate check for one R1 file against ``whitelist``.

    ``cb_len`` is resolved from ``technology`` via :func:`cb_umi_geometry`, so a
    wrong ``--technology`` (which changes the barcode length/offset) also shows up
    as a low match rate.
    """
    cb_len, _ = cb_umi_geometry(technology)
    rate, n = whitelist_match_rate(r1_fastq, whitelist, cb_len, n_sample=n_sample)
    ok = rate >= min_match_rate
    if ok:
        msg = (
            f"{rate:.1%} of {n} sampled R1 barcodes match the whitelist "
            f"(technology={technology}, CB={cb_len}bp) — OK."
        )
    else:
        msg = (
            f"Only {rate:.1%} of {n} sampled R1 barcodes match the whitelist "
            f"(technology={technology}, CB={cb_len}bp). This usually means "
            f"--technology / --whitelist do not match the library chemistry; "
            f"bustools will discard most reads and produce an all-empty matrix "
            f"(finding F-005). Verify the chemistry (3' vs 5', v2 vs v3, GEM-X)."
        )
    return WhitelistCheck(match_rate=rate, n_sampled=n, cb_len=cb_len, ok=ok, message=msg)
