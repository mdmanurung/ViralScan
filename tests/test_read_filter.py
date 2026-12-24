"""DEF-01 read-artefact filter (``scripts/read_filter.py``)."""

from __future__ import annotations

import contextlib
import csv
import gzip
import multiprocessing
import os
import random
import runpy
import signal
import subprocess
import sys
import time
from collections.abc import Callable
from concurrent.futures import Future
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import pytest

from tests._fastq import write_fastq
from viralscan._internal import anello_align as aa
from viralscan._internal.run_context import RunContext
from viralscan._internal.runconfig import RunConfig
from viralscan._internal.scripts import read_filter as rf
from viralscan._internal.scripts.host_filter import lost_truth_counts

_RNG = random.Random(7)
BODY = "".join(_RNG.choice("ACGT") for _ in range(60))
CB_UMI = "ACGTACGTACGTACGTAAACCCGGGTTT"  # 28 nt, 10x v3


@pytest.mark.parametrize(
    "r2",
    [
        "G" * 90,  # two-colour no-signal
        "A" * 90,
        "CAG" * 30,
        aa.TSO + "A" * 65,  # TSO then poly-A, the VAL-01 planter's TSO+polyA class
    ],
    ids=["polyG", "polyA", "CAG", "TSO+polyA"],
)
def test_val01_artefact_classes_are_removed(r2: str) -> None:
    """Every artefact class the VAL-01 planter injects (tract >= 40 nt) is dropped."""
    assert rf.classify(CB_UMI, r2, 28)


@pytest.mark.parametrize(
    "r2",
    [
        BODY[:20] + "A" * 70,
        BODY + "A" * 30,
        BODY + "G" * 30,
        BODY + BODY[:30],
        "T" * 30 + BODY,  # 5' R2 is antisense: the mirror of [body][poly-A]
        aa._revcomp(BODY[:20] + "A" * 70),
    ],
    ids=[
        "20nt-body+polyA",
        "body+polyA",
        "body+trailing-polyG",
        "complex",
        "polyT+body",
        "antisense-20nt-body",
    ],
)
def test_genuine_reads_are_retained(r2: str) -> None:
    assert rf.classify(CB_UMI, r2, 28) == ""


def test_r1_tso_counts_only_in_the_barcode_umi_span() -> None:
    assert rf.classify(aa.TSO[:28], BODY, 28) == "r1_tso"
    # Past CB+UMI (a long 5' R1 reading into cDNA) it is not a barcode chimera.
    assert rf.classify(CB_UMI + aa.TSO + BODY, BODY, 28) == ""


def test_reason_order_is_fixed() -> None:
    """A pair failing every check gets the first reason, so audits are deterministic."""
    assert rf.classify(aa.TSO[:28], aa.TSO + "T" * 65, 28) == "r1_tso"
    assert rf.classify(CB_UMI, aa.TSO + "T" * 65, 28) == "r2_reagent"


def test_filter_pairs_writes_retained_pairs_lineage_and_audit(tmp_path: Path) -> None:
    pairs = [
        ("keep-a", CB_UMI, BODY + "A" * 30),
        ("gone-g", CB_UMI, "G" * 90),
        ("keep-b", CB_UMI, BODY),
        ("gone-tso", aa.TSO[:28], BODY),
    ]
    write_fastq(tmp_path / "in_R1.fastq.gz", [(f"{n}/1", r1) for n, r1, _ in pairs])
    write_fastq(tmp_path / "in_R2.fastq.gz", [(f"{n}/2", r2) for n, _, r2 in pairs])
    out = tmp_path / "out"
    out.mkdir()

    counts = rf.filter_pairs(
        str(tmp_path / "in_R1.fastq.gz"), str(tmp_path / "in_R2.fastq.gz"), out, "10xv3"
    )

    assert counts == {
        "input": 4,
        "retained": 2,
        "r1_tso": 1,
        "r2_reagent": 0,
        "r2_no_complex_body": 1,
    }
    with gzip.open(out / "R2.fastq.gz", "rt") as handle:
        assert [line.strip() for line in handle][1::4] == [BODY + "A" * 30, BODY]
    with gzip.open(out / "fragment_lineage.tsv.gz", "rt") as handle:
        lineage = [
            (r["read_id"], r["filter_decision"], r["reason"])
            for r in csv.DictReader(handle, delimiter="\t")
        ]
    assert lineage == [
        ("keep-a", "retained", "complex_body"),
        ("gone-g", "removed", "r2_no_complex_body"),
        ("keep-b", "retained", "complex_body"),
        ("gone-tso", "removed", "r1_tso"),
    ]
    with (out / "read_filter_audit.tsv").open() as handle:
        audit = {r["category"]: r["fragments"] for r in csv.DictReader(handle, delimiter="\t")}
    assert audit["removed_r2_no_complex_body"] == "1"
    assert audit["pct_retained"] == "50.00"
    assert audit["param:homopolymer_run"] == "15"
    assert audit["param:min_body_entropy"] == "2.0"

    # The lineage has the host filter's schema, so VAL-01 loss accounting reuses it.
    truth = tmp_path / "truth.tsv"
    truth.write_text("read_id\tlabel\nkeep-a\tviral\ngone-g\tviral\n")
    assert (
        lost_truth_counts(str(truth), str(out / "fragment_lineage.tsv.gz"))["d15_removed_fragments"]
        == 1
    )


def test_read_filter_tables_use_lf_line_endings(tmp_path: Path) -> None:
    """ARMS-13: shell tools must not see a trailing carriage return."""
    pairs = [("keep", CB_UMI, BODY), ("gone", CB_UMI, "G" * 90)]
    write_fastq(tmp_path / "in_R1.fastq.gz", [(f"{n}/1", r1) for n, r1, _ in pairs])
    write_fastq(tmp_path / "in_R2.fastq.gz", [(f"{n}/2", r2) for n, _, r2 in pairs])
    out = tmp_path / "out"
    out.mkdir()
    rf.filter_pairs(
        str(tmp_path / "in_R1.fastq.gz"), str(tmp_path / "in_R2.fastq.gz"), out, "10xv3"
    )
    assert b"\r" not in gzip.decompress((out / "fragment_lineage.tsv.gz").read_bytes())
    assert b"\r" not in (out / "read_filter_audit.tsv").read_bytes()


def test_mate_mismatch_fails(tmp_path: Path) -> None:
    # not r1/r2.fastq.gz: on a case-insensitive filesystem (macOS) those are the output names
    write_fastq(tmp_path / "in_R1.fastq.gz", [("a/1", CB_UMI)])
    write_fastq(tmp_path / "in_R2.fastq.gz", [("b/2", BODY)])
    with pytest.raises(ValueError, match="mate mismatch"):
        rf.filter_pairs(
            str(tmp_path / "in_R1.fastq.gz"), str(tmp_path / "in_R2.fastq.gz"), tmp_path, "10xv3"
        )


@pytest.mark.parametrize(
    ("read_filter", "host_index", "expected_dir"),
    [
        ("artefact", None, "read_filtered"),
        ("artefact", "/host", "read_filtered"),
        ("off", "/host", "host_filtered"),
        ("", None, None),
    ],
)
def test_kb_reads_the_last_filter_output(read_filter, host_index, expected_dir) -> None:
    cfg = {
        "output": "/out/",
        "index": "i",
        "transcripts": "t",
        "sample1": "s1.fastq.gz",
        "sample2": "s2.fastq.gz",
        "gtf": "",
        "fasta": "",
        "visual": "false",
        "f1": "",
        "reference": "false",
        "umap": "false",
        "technology": "10xv3",
        "whitelist": "",
        "multimapping": "true",
        "host_index": host_index or "",
        "read_filter": read_filter,
    }
    config = RunConfig.from_snakemake_config(cfg)
    assert config.read_filter == (read_filter or "off")
    if expected_dir is None:
        assert config.kb_r1 == "s1.fastq.gz"
    else:
        assert config.kb_r1 == f"/out/intermediate/{expected_dir}/R1.fastq.gz"


TSO30 = aa.TSO + "ATGGG"  # F-028: the 30 nt the HPV77 false positives carry


def _trim_pairs(tmp_path: Path, r2s: list[str]) -> tuple[dict[str, int], list[str], list[str]]:
    write_fastq(tmp_path / "r1.fastq.gz", [(f"p{i}/1", CB_UMI) for i in range(len(r2s))])
    write_fastq(tmp_path / "r2.fastq.gz", [(f"p{i}/2", r2) for i, r2 in enumerate(r2s)])
    out = tmp_path / "out"
    out.mkdir()
    counts = rf.filter_pairs(
        str(tmp_path / "r1.fastq.gz"), str(tmp_path / "r2.fastq.gz"), out, "10xv3", "tso-trim"
    )
    with gzip.open(out / "R2.fastq.gz", "rt") as handle:
        lines = [line.strip() for line in handle]
    with gzip.open(out / "fragment_lineage.tsv.gz", "rt") as handle:
        reasons = [r["reason"] for r in csv.DictReader(handle, delimiter="\t")]
    return counts, lines, reasons


def test_tso_trim_cuts_only_a_leading_tso(tmp_path: Path) -> None:
    inside = BODY[:20] + TSO30 + BODY[20:]  # a TSO inside the read is not touched
    counts, lines, reasons = _trim_pairs(tmp_path, [TSO30 + BODY, BODY, inside, TSO30 + BODY[:10]])
    assert counts == {
        "input": 4,
        "retained": 3,
        "r2_short_after_trim": 1,
        "tso_trimmed": 1,
    }
    assert lines[1::4] == [BODY, BODY, inside]
    assert lines[3::4] == [
        "I" * len(BODY),
        "I" * len(BODY),
        "I" * len(inside),
    ]  # quality trimmed too
    assert reasons == ["tso_trimmed", "untouched", "untouched", "r2_short_after_trim"]


def test_tso_trim_removes_the_f028_junction() -> None:
    """The HPV77 read: TSO + GGG + CAG tract. Trimmed, no ``ACATGGGGCAG`` junction k-mer is left."""
    read = TSO30 + "GCAGCAGCAGCAGCAGCAGCAGCAGAGACCTCTCCACTTTCCCTTAGCCCCTCTGCTG"
    _, rec = rf.trim_tso(["@a\n", read + "\n", "+\n", "I" * len(read) + "\n"])
    assert "ACATGGGG" not in rec[1] and rec[1].startswith("GCAGCAG")


def test_unknown_mode_is_rejected(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="unknown read-filter mode"):
        rf.filter_pairs("a", "b", tmp_path, "10xv3", "bogus")


CB1 = "ACGTACGTACGTACGTAAACCCGGGTTT"


def _content(path: Path) -> bytes:
    data = path.read_bytes()
    return gzip.decompress(data) if path.suffix == ".gz" else data


@pytest.mark.parametrize("mode", ["artefact", "tso-trim"])
def test_workers_keep_content_and_order(tmp_path: Path, monkeypatch, mode: str) -> None:
    monkeypatch.setattr(rf, "CHUNK_PAIRS", 3)
    r2s = [BODY, "G" * 90, aa.TSO + "T" * 65, TSO30 + BODY, "ACgtACGT" * 3] * 8
    r1, r2 = tmp_path / "r1.fastq", tmp_path / "r2.fastq"
    write_fastq(r1, [(f"r{i}", CB1) for i in range(len(r2s))])
    write_fastq(r2, [(f"r{i}", seq) for i, seq in enumerate(r2s)])
    results = []
    for workers in (1, 3):
        out = tmp_path / str(workers)
        out.mkdir()
        counts = rf.filter_pairs(str(r1), str(r2), out, "10xv3", mode, workers=workers)
        results.append((counts, {p.name: _content(p) for p in out.iterdir()}))
    assert results[0] == results[1]


@pytest.mark.parametrize("workers", [1, 2])
def test_mate_mismatch_in_a_later_chunk_fails(tmp_path: Path, monkeypatch, workers: int) -> None:
    monkeypatch.setattr(rf, "CHUNK_PAIRS", 2)
    r1, r2 = tmp_path / "r1.fastq", tmp_path / "r2.fastq"
    write_fastq(r1, [(f"r{i}", CB1) for i in range(5)])
    write_fastq(r2, [(f"r{i}", BODY) for i in range(4)] + [("other", BODY)])
    with pytest.raises(ValueError, match="FASTQ mate mismatch"):
        rf.filter_pairs(str(r1), str(r2), tmp_path, "10xv3", workers=workers)
    assert len(gzip.decompress((tmp_path / "R1.fastq.gz").read_bytes()).splitlines()) == 16


def test_empty_pair_gives_readable_empty_outputs(tmp_path: Path) -> None:
    r1, r2 = tmp_path / "r1.fastq", tmp_path / "r2.fastq"
    r1.write_text("")
    r2.write_text("")
    assert rf.filter_pairs(str(r1), str(r2), tmp_path, "10xv3", workers=4)["input"] == 0
    assert gzip.decompress((tmp_path / "R2.fastq.gz").read_bytes()) == b""


# Starts the real pool, then blocks reading the next chunk, as a parent in mid-run would.
_BLOCKED_PARENT = """
import sys, time
from viralscan._internal.scripts import read_filter as rf

def chunks(r1_in, r2_in):
    yield "@a\\nACGT\\n+\\nIIII\\n", "@a\\nACGT\\n+\\nIIII\\n"
    time.sleep(600)

rf._chunks = chunks
rf.filter_pairs("r1", "r2", __import__("pathlib").Path(sys.argv[1]), "10xv3", workers=2)
"""


def _children(pid: int) -> list[int]:
    found = []
    for stat in Path("/proc").glob("[0-9]*/stat"):
        try:
            fields = stat.read_text().rpartition(")")[2].split()
        except OSError:
            continue
        if int(fields[1]) == pid:
            found.append(int(stat.parent.name))
    return found


@pytest.mark.skipif(
    sys.platform != "linux" or "fork" not in multiprocessing.get_all_start_methods(),
    reason="needs /proc and fork",
)
@pytest.mark.parametrize("sig", [signal.SIGKILL, signal.SIGTERM], ids=["kill", "term"])
def test_workers_exit_when_the_parent_is_killed(tmp_path: Path, sig: signal.Signals) -> None:
    env = {**os.environ, "PYTHONPATH": str(Path(rf.__file__).parents[3])}
    parent = subprocess.Popen(
        [sys.executable, "-c", _BLOCKED_PARENT, str(tmp_path)],
        env=env,
        stdout=subprocess.PIPE,
    )
    workers: list[int] = []
    try:
        deadline = time.monotonic() + 60
        while len(workers) < 2 and time.monotonic() < deadline and parent.poll() is None:
            time.sleep(0.1)
            workers = _children(parent.pid)
        assert len(workers) == 2
        parent.send_signal(sig)
        # End of file needs every holder of stdout, so every worker, to be gone.
        parent.communicate(timeout=20)
        workers = []
    finally:
        parent.kill()
        for pid in workers:
            with contextlib.suppress(ProcessLookupError):
                os.kill(pid, signal.SIGKILL)


def test_snakemake_entry_gives_the_pool_the_rule_threads(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    sizes: list[int] = []

    class Pool:
        def __init__(self, max_workers: int, **kwargs: object) -> None:
            sizes.append(max_workers)

        def __enter__(self) -> Pool:
            return self

        def __exit__(self, *exc: object) -> None:
            pass

        def submit(self, func: Callable[..., Any], *args: object) -> Future[Any]:
            future: Future[Any] = Future()
            future.set_result(func(*args))
            return future

    config = SimpleNamespace(output=f"{tmp_path}/", technology="10xv3", read_filter="artefact")
    monkeypatch.setattr("concurrent.futures.ProcessPoolExecutor", Pool)
    monkeypatch.setattr(multiprocessing, "get_all_start_methods", lambda: ["fork"])
    monkeypatch.setattr(multiprocessing, "get_context", lambda method: None)
    monkeypatch.setattr(RunContext, "from_yaml", lambda path: SimpleNamespace(config=config))
    write_fastq(tmp_path / "in_R1.fastq.gz", [("a/1", CB_UMI)])
    write_fastq(tmp_path / "in_R2.fastq.gz", [("a/2", BODY)])
    snakemake = SimpleNamespace(
        params=SimpleNamespace(configfile="config.yaml"),
        input=SimpleNamespace(r1=tmp_path / "in_R1.fastq.gz", r2=tmp_path / "in_R2.fastq.gz"),
        output=SimpleNamespace(done=tmp_path / "read_filter.done"),
        threads=5,
    )
    runpy.run_path(rf.__file__, init_globals={"snakemake": snakemake})
    assert sizes == [5]
