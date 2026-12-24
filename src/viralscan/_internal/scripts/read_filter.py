"""
Opt-in read-artefact filter before ``kb count`` (PLAN DEF-01, R2.0).

Runs only with ``--read-filter artefact``. It reads the pair that ``kb count``
would otherwise see (the host-filtered pair when ``--host-filter`` is on) and
drops a fragment for the first of these reasons that applies:

``r1_tso``
    The 10x TSO sits where R1's barcode and UMI should be: a chimera by
    construction (``anello_align.has_r1_tso`` on the CB+UMI span only).
``r2_reagent``
    R2 carries reagent in a shape no genuine molecule has: ``TSO|poly-T`` or a
    forward TruSeq R1 chimera (``anello_align.has_reagent``).
``r2_no_complex_body``
    R2 has no templated body of >= 20 nt and >= 2.0 bits before its first
    homopolymer run, read in either orientation (``anello_align.is_complex_body``
    on R2 and its reverse complement). A genuine sense ``[viral body][poly-A]``
    read (3') and its antisense mirror ``[poly-T][body]`` (5', R2 is antisense,
    F-020) both keep their body and are retained.

``--read-filter tso-trim`` (F-028) removes nothing but reads shorter than ``MIN_TRIMMED_LEN`` once
the 10x TSO is cut from the start of R2. STAR's 0.9 match filter lets TSO-led host reads through the host
subtraction, and the TSO junction ``ACATGGGGCAGCAG…`` pseudoaligns to a viral CAG tract (HPV77) even with a
D-list. The TSO is reagent, so only the start of R2 is trimmed; a TSO inside the read is left alone.

The classifiers are the F-019 measures that ``anello_align`` reports as labels.
The filter is off by default because a low-complexity viral body is removed
too (``.living/decisions.md``, 2026-10-04 and 2026-10-05). The reagent checks
use 10x oligos; on other chemistries they rarely fire, and the audit shows
their counts.

Output
    {output}read_filtered/R1.fastq.gz, R2.fastq.gz   retained pairs, input order
    {output}read_filtered/read_filter_audit.tsv      counts per reason + pinned constants
    {output}read_filtered/fragment_lineage.tsv.gz    one row per input fragment

Speed (PLAN READFILTER-SPEED-01)
    The pair is read in chunks of ``CHUNK_PAIRS``. With ``workers`` > 1 forked processes classify and
    compress the chunks and the parent writes them in input order, so each ``.gz`` is a series of gzip
    members. The decompressed content does not depend on ``workers``.
"""

import csv
import gzip
import io
import locale
import multiprocessing
import multiprocessing.connection
import os
import threading
from collections import deque
from collections.abc import Iterator
from concurrent.futures import Future, ProcessPoolExecutor
from functools import lru_cache
from itertools import islice
from pathlib import Path
from typing import TYPE_CHECKING, Any

from viralscan._internal import anello_align as aa
from viralscan._internal.chemistry import cb_umi_geometry
from viralscan._internal.run_context import RunContext
from viralscan._internal.scripts.host_filter import canonical_read_id
from viralscan._internal.utils import open_maybe_gzip, setup_script_logging

log = setup_script_logging()

#: Fixed reason order: a pair that fails several checks gets the first one.
REASONS: tuple[str, ...] = ("r1_tso", "r2_reagent", "r2_no_complex_body")

#: The 10x TSO with its template-switch rGrGrG: the 30 nt that precede cDNA in R2 (F-028).
TSO_FULL = aa.TSO + "ATGGG"

#: Shorter than kallisto's k, a trimmed R2 cannot pseudoalign; dropping it also keeps FASTQ records non-empty.
MIN_TRIMMED_LEN = 31

MODES: tuple[str, ...] = ("artefact", "tso-trim")

#: Constants that decide the split, written to the audit.
PINNED: tuple[tuple[str, object], ...] = (
    ("homopolymer_run", aa.HOMOPOLYMER_RUN),
    ("min_body_len", aa.MIN_BODY_LEN),
    ("min_body_entropy", aa.MIN_BODY_ENTROPY),
    ("tso", aa.TSO),
    ("tso_max_mismatch", aa.TSO_MAX_MISMATCH),
    ("truseq_r1", aa.TRUSEQ_R1),
    ("tso_full", TSO_FULL),
    ("min_trimmed_len", MIN_TRIMMED_LEN),
)

#: Speed over size: kb count reads the files once.
GZIP_LEVEL = 1

#: Pairs per chunk: one unit of work for a worker process, and one gzip member per output.
CHUNK_PAIRS = 20_000

#: One filtered chunk: (R1, R2, lineage) gzip members, counts, error message.
Chunk = tuple[tuple[bytes, bytes, bytes], dict[str, int], str]


def classify(r1: str, r2: str, cb_umi_len: int) -> str:
    """Return the removal reason for a pair, or ``""`` to keep it."""
    if aa.has_r1_tso(r1[:cb_umi_len]):
        return "r1_tso"
    if aa.has_reagent(r2):
        return "r2_reagent"
    if not (aa.is_complex_body(r2) or aa.is_complex_body(aa._revcomp(r2))):
        return "r2_no_complex_body"
    return ""


def trim_tso(rec2: list[str]) -> tuple[str, list[str]]:
    """Cut a leading TSO (or its 3' end, when the read starts inside it) from an R2 record.

    Returns ``(reason, record)``: ``reason`` is ``"r2_short_after_trim"`` when too little is left,
    ``""`` otherwise; ``record`` is the (possibly trimmed) record.
    """
    seq = rec2[1].rstrip()
    n = aa._edge_len(seq.upper(), TSO_FULL)
    if not n:
        return "", rec2
    if len(seq) - n < MIN_TRIMMED_LEN:
        return "r2_short_after_trim", rec2
    return "", [rec2[0], seq[n:] + "\n", rec2[2], rec2[3].rstrip()[n:] + "\n"]


def _gzip_member(text: str) -> bytes:
    return gzip.compress(
        text.encode(locale.getpreferredencoding(False)), compresslevel=GZIP_LEVEL, mtime=0
    )


def _filter_chunk(
    text1: str, text2: str, cb_umi_len: int, mode: str, r1_in: str, r2_in: str
) -> Chunk:
    """Filter one chunk of the pair.

    Returns the gzip members for R1, R2 and the lineage, the counts, and an error message
    (``""`` when the chunk is sound). A bad record ends the chunk; the records before it are kept.
    """
    cached_classify = lru_cache(maxsize=256)(classify)
    fq1, fq2 = io.StringIO(text1), io.StringIO(text2)
    out1, out2, lineage = io.StringIO(), io.StringIO(), io.StringIO(newline="")
    writer = csv.writer(lineage, delimiter="\t", lineterminator="\n")
    counts: dict[str, int] = {}
    error = ""
    while True:
        rec1 = [fq1.readline() for _ in range(4)]
        rec2 = [fq2.readline() for _ in range(4)]
        if not rec1[0] and not rec2[0]:
            break
        if not all(rec1) or not all(rec2):
            error = f"Truncated or unpaired FASTQ record in {r1_in!r} / {r2_in!r}"
            break
        read_id = canonical_read_id(rec1[0])
        if read_id != canonical_read_id(rec2[0]):
            error = f"FASTQ mate mismatch: {rec1[0].strip()!r} vs {rec2[0].strip()!r}"
            break
        counts["input"] = counts.get("input", 0) + 1
        out_rec2, kept = rec2, "complex_body"
        if mode == "tso-trim":
            reason, out_rec2 = trim_tso(rec2)
            kept = "tso_trimmed" if out_rec2 is not rec2 else "untouched"
        else:
            r1, r2 = rec1[1].rstrip(), rec2[1].rstrip()
            prefix = r1[:cb_umi_len]
            # Bound both entry count and retained sequence length on diverse/long reads.
            classifier = cached_classify if len(prefix) + len(r2) <= 512 else classify
            reason = classifier(prefix, r2, cb_umi_len)
        if reason:
            counts[reason] = counts.get(reason, 0) + 1
            writer.writerow([read_id, "removed", reason])
        else:
            counts["retained"] = counts.get("retained", 0) + 1
            if kept == "tso_trimmed":
                counts["tso_trimmed"] = counts.get("tso_trimmed", 0) + 1
            out1.writelines(rec1)
            out2.writelines(out_rec2)
            writer.writerow([read_id, "retained", kept])
    blobs = (
        _gzip_member(out1.getvalue()),
        _gzip_member(out2.getvalue()),
        _gzip_member(lineage.getvalue()),
    )
    return blobs, counts, error


def _chunks(r1_in: str, r2_in: str) -> Iterator[tuple[str, str]]:
    """The next ``CHUNK_PAIRS`` records of each mate, as text, until both files end."""
    with open_maybe_gzip(r1_in) as fq1, open_maybe_gzip(r2_in) as fq2:
        while True:
            text1 = "".join(islice(fq1, 4 * CHUNK_PAIRS))
            text2 = "".join(islice(fq2, 4 * CHUNK_PAIRS))
            if not text1 and not text2:
                return
            yield text1, text2


def _exit_with_parent() -> None:
    """Pool initializer: end this worker when the parent dies, even by ``kill -9``.

    A worker left behind would wait for work forever and hold the parent's stdout open.
    """
    parent = multiprocessing.parent_process()
    if parent is None:
        return

    def watch(sentinel: int) -> None:
        multiprocessing.connection.wait([sentinel])
        os._exit(1)

    threading.Thread(target=watch, args=(parent.sentinel,), daemon=True).start()


def _filtered_chunks(
    r1_in: str, r2_in: str, cb_umi_len: int, mode: str, workers: int
) -> Iterator[Chunk]:
    """``_filter_chunk`` over the whole pair, results in input order."""
    # fork only: a spawned child would re-run the Snakemake script preamble, and this module
    # is __main__ under Snakemake. Without fork (Windows) the filter runs in one process.
    if workers <= 1 or "fork" not in multiprocessing.get_all_start_methods():
        for texts in _chunks(r1_in, r2_in):
            yield _filter_chunk(*texts, cb_umi_len, mode, r1_in, r2_in)
        return
    context = multiprocessing.get_context("fork")
    with ProcessPoolExecutor(workers, mp_context=context, initializer=_exit_with_parent) as pool:
        # Not pool.map: it reads the whole input ahead of the workers.
        pending: deque[Future[Chunk]] = deque()
        for texts in _chunks(r1_in, r2_in):
            pending.append(pool.submit(_filter_chunk, *texts, cb_umi_len, mode, r1_in, r2_in))
            if len(pending) >= 2 * workers:
                yield pending.popleft().result()
        while pending:
            yield pending.popleft().result()


def filter_pairs(
    r1_in: str,
    r2_in: str,
    out_dir: Path,
    technology: str,
    mode: str = "artefact",
    workers: int = 1,
) -> dict[str, int]:
    """Stream the pair, write retained records, the lineage and the audit."""
    if mode not in MODES:
        raise ValueError(f"unknown read-filter mode {mode!r}; expected one of {MODES}")
    cb_len, umi_len = cb_umi_geometry(technology)
    reasons = REASONS if mode == "artefact" else ("r2_short_after_trim",)
    counts = dict.fromkeys(("input", "retained", *reasons), 0)
    if mode == "tso-trim":
        counts["tso_trimmed"] = 0
    with (
        (out_dir / "R1.fastq.gz").open("wb") as out1,
        (out_dir / "R2.fastq.gz").open("wb") as out2,
        (out_dir / "fragment_lineage.tsv.gz").open("wb") as lineage,
    ):
        outputs = (out1, out2, lineage)
        # A leading member each: an empty input still gives a valid gzip file.
        header = "read_id\tfilter_decision\treason\n"
        for handle, text in zip(outputs, ("", "", header), strict=True):
            handle.write(_gzip_member(text))
        for blobs, chunk_counts, error in _filtered_chunks(
            r1_in, r2_in, cb_len + umi_len, mode, workers
        ):
            for handle, blob in zip(outputs, blobs, strict=True):
                handle.write(blob)
            for key, value in chunk_counts.items():
                counts[key] += value
            if error:
                raise ValueError(error)
    _write_audit(out_dir, counts, reasons)
    return counts


def _write_audit(out_dir: Path, counts: dict[str, int], reasons: tuple[str, ...]) -> None:
    with (out_dir / "read_filter_audit.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["category", "fragments", "interpretation"])
        writer.writerow(["input", counts["input"], "paired fragments presented to the filter"])
        writer.writerow(["retained", counts["retained"], "reached kb count"])
        for reason in reasons:
            writer.writerow([f"removed_{reason}", counts[reason], "first failing check"])
        if "tso_trimmed" in counts:
            writer.writerow(
                ["tso_trimmed", counts["tso_trimmed"], "R2 started with the TSO, which was cut"]
            )
        pct = 100.0 * counts["retained"] / counts["input"] if counts["input"] else 0.0
        writer.writerow(["pct_retained", f"{pct:.2f}", "fraction of input reaching kb count"])
        for name, value in PINNED:
            writer.writerow([f"param:{name}", value, "pinned filter constant"])


# ── Entry point ───────────────────────────────────────────────────────────────
def run(ctx: RunContext, r1_in: str, r2_in: str, done_path: str, workers: int = 1) -> None:
    """Entry point: read-artefact filter for one Run."""
    config = ctx.config
    out_dir = Path(config.output) / "intermediate" / "read_filtered"
    out_dir.mkdir(parents=True, exist_ok=True)
    log.info("Read-artefact filter (%s): %s, %s", config.read_filter, r1_in, r2_in)
    counts = filter_pairs(
        r1_in, r2_in, out_dir, config.technology, config.read_filter, workers=workers
    )
    log.info(
        "Read filter (%s) kept %d / %d pairs: %s",
        config.read_filter,
        counts["retained"],
        counts["input"],
        counts,
    )
    Path(done_path).touch()


# ── Snakemake wiring (only runs under snakemake) ─────────────────────────────
if TYPE_CHECKING:
    snakemake: Any  # injected by the Snakemake runner; declared for the type checker only

if "snakemake" in globals():
    run(
        RunContext.from_yaml(snakemake.params.configfile),  # noqa: F821
        str(snakemake.input.r1),  # noqa: F821
        str(snakemake.input.r2),  # noqa: F821
        str(snakemake.output.done),  # noqa: F821
        workers=snakemake.threads,  # noqa: F821
    )
