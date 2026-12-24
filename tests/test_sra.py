"""fetch-sra: resolve, subset, roles, advice refusal, download failure, provenance (PLAN FETCH-SRA-01)."""

from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path
from typing import Any

import pytest

from viralscan._internal import kbparams, sra

DATA = Path(__file__).parent / "data"

ENA_TSV = (DATA / "ena_filereport_SRR12682296.tsv").read_text()


def _fastq(n: int, length: int, tag: str = "A") -> str:
    return "".join(f"@r{i}\n{tag * length}\n+\n{'I' * length}\n" for i in range(n))


def _rec(**kw: Any) -> sra.RunRecord:
    base: dict[str, Any] = {
        "run": "SRR1",
        "experiment": "SRX1",
        "urls": ["https://h/SRR1_1.fastq.gz", "https://h/SRR1_2.fastq.gz"],
        "md5": ["a", "b"],
        "bytes": [10, 20],
        "read_count": 4,
    }
    return sra.RunRecord(**{**base, **kw})


def test_parse_ena_filereport() -> None:
    (run,) = sra.parse_ena_filereport(ENA_TSV)
    assert run.run == "SRR12682296"
    assert run.experiment == "SRX9162428"
    assert run.urls[0].startswith("https://ftp.sra.ebi.ac.uk/")
    assert len(run.urls) == len(run.md5) == len(run.bytes) == 2
    assert run.read_count == 127045580
    assert run.expected_bytes == 2273612250 + 8672883135


def test_parse_ena_row_without_fastq_and_mismatched_lists() -> None:
    head = "run_accession\texperiment_accession\tfastq_ftp\tfastq_md5\tfastq_bytes\n"
    (run,) = sra.parse_ena_filereport(head + "SRR9\tSRX9\t\t\t\n")
    assert not run.has_ena_fastq
    with pytest.raises(sra.SraError, match="md5"):
        sra.parse_ena_filereport(head + "SRR9\tSRX9\ta/b_1.fastq.gz;a/b_2.fastq.gz\tx\t1;2\n")


def test_parse_runinfo() -> None:
    text = (DATA / "ncbi_runinfo_SRX9162428.csv").read_text()
    (run,) = sra.parse_runinfo(text)
    assert (run.run, run.experiment, run.read_count) == ("SRR12682296", "SRX9162428", 127045580)
    assert run.sra_size_bytes == 7443 * 1_000_000
    assert run.expected_bytes == run.sra_size_bytes


def test_resolve_srx_goes_to_ena_and_gsm_goes_through_ncbi() -> None:
    calls: list[tuple[str, dict[str, str]]] = []

    def get_text(url: str, params: dict[str, str], **_: Any) -> str:
        calls.append((url, params))
        if "esearch" in url:
            return json.dumps({"esearchresult": {"idlist": ["10205604"]}})
        if "efetch" in url:
            return (DATA / "ncbi_runinfo_SRX9162428.csv").read_text()
        return ENA_TSV

    assert [r.run for r in sra.resolve("SRX9162428", get_text)] == ["SRR12682296"]
    assert calls[0][1]["accession"] == "SRX9162428"
    calls.clear()
    assert [r.run for r in sra.resolve("GSM4796271", get_text)] == ["SRR12682296"]
    assert [u.rsplit("/", 1)[-1] for u, _ in calls] == ["esearch.fcgi", "efetch.fcgi", "filereport"]


def test_resolve_refuses_unknown_accession_and_empty_result() -> None:
    with pytest.raises(sra.SraError, match="not a supported accession"):
        sra.resolve("hello", lambda *a, **k: "")
    with pytest.raises(sra.SraError, match="no runs"):
        sra.resolve("SRR1000000", lambda *a, **k: "run_accession\n")


def test_assign_roles_index_read_fixture() -> None:
    roles = sra.assign_roles({"1": 8.0, "2": 26.0, "3": 90.0})
    assert (roles.r1, roles.r2, roles.technical) == ("2", "3", ["1"])
    assert roles.mean_lengths == {"1": 8.0, "2": 26.0, "3": 90.0}
    assert "shorter is R1" in roles.basis


def test_assign_roles_two_files_and_ties() -> None:
    assert sra.assign_roles({"1": 90.0, "2": 28.0}).r1 == "2"
    tie = sra.assign_roles({"1": 150.0, "2": 150.0})
    assert (tie.r1, tie.r2) == ("1", "2")
    assert "file order" in tie.basis


def test_assign_roles_refuses_single_end_and_three_biological_reads() -> None:
    with pytest.raises(sra.SraError, match="single-end"):
        sra.assign_roles({"0": 90.0})
    with pytest.raises(sra.SraError, match="cannot assign"):
        sra.assign_roles({"1": 30.0, "2": 40.0, "3": 90.0})


def test_stream_head_stops_early_and_writes_plain_fastq(tmp_path: Path) -> None:
    payload = gzip.compress(_fastq(50, 10).encode())

    class Resp:
        status_code = 200

        def __enter__(self) -> Resp:
            return self

        def __exit__(self, *a: object) -> None:
            return None

        def iter_content(self, size: int):  # noqa: ANN201
            for i in range(0, len(payload), 40):
                yield payload[i : i + 40]

    dest = tmp_path / "o.fastq"
    assert sra.stream_head("https://h/x.fastq.gz", dest, 7, get=lambda *a, **k: Resp()) == 7
    assert dest.read_text() == _fastq(50, 10)[: len(dest.read_text())]
    assert dest.read_text().count("\n") == 28


def test_sha256_is_of_decompressed_bytes(tmp_path: Path) -> None:
    text = _fastq(3, 12)
    path = tmp_path / "x.fastq.gz"
    path.write_bytes(gzip.compress(text.encode(), mtime=123))
    sha, lines = sra.sha256_decompressed(path)
    assert sha == hashlib.sha256(text.encode()).hexdigest()
    assert sha != hashlib.sha256(path.read_bytes()).hexdigest()
    assert lines == 12


def test_size_cap() -> None:
    runs = [_rec(bytes=[3_000_000_000, 4_000_000_000])]
    assert sra.check_size_cap(runs, None) == 7_000_000_000
    assert sra.check_size_cap(runs, 8) == 7_000_000_000
    with pytest.raises(sra.SraError, match="--max-sra-gb 5"):
        sra.check_size_cap(runs, 5)


def test_free_space_refusal_and_force(tmp_path: Path) -> None:
    huge = 10**18
    with pytest.raises(sra.SraError, match="free"):
        sra.check_free_space(tmp_path, huge, label="temp directory", force=False, factor=3)
    sra.check_free_space(tmp_path, huge, label="temp directory", force=True, factor=3)


# -- full download --------------------------------------------------------------------


def _fake_download_factory(text_by_url: dict[str, str]):
    def download(url: str, dest: Path, md5: str, **_: Any) -> None:
        dest.write_bytes(gzip.compress(text_by_url[url].encode(), mtime=0))

    return download


def test_download_run_records_decompressed_sha_and_roles(tmp_path: Path) -> None:
    rec = _rec()
    texts = {rec.urls[0]: _fastq(4, 26), rec.urls[1]: _fastq(4, 90, "C")}
    roles = sra.assign_roles({"1": 26.0, "2": 90.0})
    files = sra.download_run(
        rec, roles, tmp_path / "SRR1", tmp_path, download=_fake_download_factory(texts)
    )
    by_role = {f["role"]: f for f in files}
    assert set(by_role) == {"R1", "R2"}
    assert (
        by_role["R1"]["sha256_decompressed"]
        == hashlib.sha256(texts[rec.urls[0]].encode()).hexdigest()
    )
    assert by_role["R1"]["ena_md5"] == "a"
    assert (tmp_path / "SRR1" / "fastq" / "SRR1_R2.fastq.gz").exists()


def test_failed_download_removes_partial_fastqs_and_does_not_truncate(tmp_path: Path) -> None:
    rec = _rec()
    roles = sra.assign_roles({"1": 26.0, "2": 90.0})
    seen: list[str] = []

    def flaky(url: str, dest: Path, md5: str, **_: Any) -> None:
        if url.endswith("_1.fastq.gz"):
            dest.write_bytes(gzip.compress(_fastq(4, 26).encode()))
            seen.append(dest.name)
        else:
            raise sra.SraError("md5 differs")

    def sra_tools_fail(cmd: list[str]) -> None:
        raise sra.SraError(f"{cmd[0]} failed")

    with pytest.MonkeyPatch.context() as mp:
        mp.setattr("viralscan._internal.validation.missing_tools", lambda tools: [])
        with pytest.raises(sra.SraError, match="prefetch failed"):
            sra.download_run(
                rec, roles, tmp_path / "SRR1", tmp_path, download=flaky, tool=sra_tools_fail
            )
    assert seen == ["SRR1_R1.fastq.gz"]
    assert list((tmp_path / "SRR1" / "fastq").iterdir()) == []


def test_ena_failure_without_sra_tools_fails_loudly(tmp_path: Path, monkeypatch) -> None:
    rec = _rec()
    roles = sra.assign_roles({"1": 26.0, "2": 90.0})

    def bad(url: str, dest: Path, md5: str, **_: Any) -> None:
        dest.write_bytes(b"partial")
        raise sra.SraError("network")

    monkeypatch.setattr("viralscan._internal.validation.missing_tools", lambda tools: ["prefetch"])
    with pytest.raises(sra.SraError, match="needs prefetch"):
        sra.download_run(rec, roles, tmp_path / "SRR1", tmp_path, download=bad)
    assert list((tmp_path / "SRR1" / "fastq").iterdir()) == []


def test_truncated_ena_file_is_rejected(tmp_path: Path, monkeypatch) -> None:
    rec = _rec(read_count=10)
    roles = sra.assign_roles({"1": 26.0, "2": 90.0})
    texts = {rec.urls[0]: _fastq(4, 26), rec.urls[1]: _fastq(4, 90)}
    monkeypatch.setattr("viralscan._internal.validation.missing_tools", lambda tools: ["prefetch"])
    with pytest.raises(sra.SraError, match="archive lists 10"):
        sra.download_run(
            rec, roles, tmp_path / "SRR1", tmp_path, download=_fake_download_factory(texts)
        )
    assert list((tmp_path / "SRR1" / "fastq").iterdir()) == []


def test_download_file_retries_then_checks_md5(tmp_path: Path) -> None:
    body = b"hello"
    state = {"n": 0}

    class Resp:
        def __init__(self, status: int, data: bytes) -> None:
            self.status_code, self.data = status, data

        def __enter__(self) -> Resp:
            return self

        def __exit__(self, *a: object) -> None:
            return None

        def iter_content(self, size: int):  # noqa: ANN201
            yield self.data

    def get(url: str, **_: Any) -> Resp:
        state["n"] += 1
        return Resp(503, b"") if state["n"] == 1 else Resp(200, body)

    dest = tmp_path / "f.gz"
    sra._download_file(
        "https://h/f", dest, hashlib.md5(body).hexdigest(), get=get, sleep=lambda s: None
    )
    assert dest.read_bytes() == body and state["n"] == 2
    with pytest.raises(sra.SraError, match="md5"):
        sra._download_file(
            "https://h/f", tmp_path / "g.gz", "0" * 32, get=get, sleep=lambda s: None
        )
    assert not list(tmp_path.glob("*.part"))


# -- the command ----------------------------------------------------------------------


def _accepted() -> kbparams.KbRecommendation:
    ok = kbparams.ACCEPTED
    return kbparams.KbRecommendation(
        technology=kbparams.Param("10xv2", ok),
        whitelist=kbparams.Param("", ok),
        strand=kbparams.Param("forward", ok),
        evidence={},
    )


def _subsetter(tmp: Path):
    def subset(rec: sra.RunRecord, dest: Path, n: int) -> dict[str, Path]:
        dest.mkdir(parents=True, exist_ok=True)
        out = {}
        for key, length in (("1", 26), ("2", 90)):
            out[key] = dest / f"{rec.run}_{key}.fastq"
            out[key].write_text(_fastq(5, length))
        return out

    return subset


def _fetch(tmp_path: Path, monkeypatch, rec_advice, **kw: Any) -> dict[str, Any]:
    run = _rec(read_count=4)
    texts = {run.urls[0]: _fastq(4, 26), run.urls[1]: _fastq(4, 90, "C")}

    def downloader(r, roles, run_dir, tmp_root):
        return sra.download_run(r, roles, run_dir, tmp_root, download=_fake_download_factory(texts))

    monkeypatch.setattr(sra, "advise", rec_advice)
    return sra.fetch_sra(
        "SRR1",
        tmp_path / "out",
        index="i.idx",
        t2g="t2g.txt",
        tmp_dir=tmp_path / "tmp",
        resolver=lambda acc: [run],
        subsetter=_subsetter(tmp_path),
        downloader=downloader,
        **kw,
    )


def test_fetch_sra_writes_manifest_and_prints_run_command(tmp_path: Path, monkeypatch) -> None:
    manifest = _fetch(tmp_path, monkeypatch, lambda *a, **k: (_accepted(), True))
    assert manifest["status"] == "complete"
    on_disk = json.loads((tmp_path / "out" / sra.MANIFEST).read_text())
    assert on_disk["experiments"] == {"SRX1": ["SRR1"]}
    assert {f["role"] for f in on_disk["files"]} == {"R1", "R2"}
    assert all(len(f["sha256_decompressed"]) == 64 for f in on_disk["files"])
    cmd = on_disk["run_command"]
    assert "-x 10xv2" in cmd and "--strand forward" in cmd and "-i i.idx" in cmd
    assert "SRR1_R1.fastq.gz" in cmd and " -w" not in cmd


def test_run_command_omits_derived_whitelist() -> None:
    rec = _accepted()
    rec.whitelist = kbparams.Param("None", kbparams.ACCEPTED)
    files = [{"role": "R1", "path": "a_R1.fastq.gz"}, {"role": "R2", "path": "a_R2.fastq.gz"}]
    assert " -w" not in sra.run_command(files, rec, "i", "t")


@pytest.mark.parametrize(
    ("status", "needle"),
    [(kbparams.CONFLICT, "conflict"), (kbparams.REVIEW, "review")],
)
def test_fetch_sra_refuses_on_conflict_or_review(
    tmp_path: Path, monkeypatch, status, needle
) -> None:
    bad = _accepted()
    bad.technology = kbparams.Param(None, status, ["detector and tchem disagree"])
    with pytest.raises(sra.SraError, match=needle):
        _fetch(tmp_path, monkeypatch, lambda *a, **k: (bad, True))
    written = json.loads((tmp_path / "out" / sra.MANIFEST).read_text())
    assert written["status"] == "refused" and written["refusal"]
    assert not list((tmp_path / "out").glob("SRR1/fastq/*"))


def test_fetch_sra_without_index_stops_after_chemistry(tmp_path: Path, monkeypatch) -> None:
    with pytest.raises(sra.SraError, match="needs a kallisto index"):
        _fetch(tmp_path, monkeypatch, lambda *a, **k: (_accepted(), False))
    assert not (tmp_path / "out" / "SRR1").exists()


def test_fetch_sra_size_cap_refuses_before_any_work(tmp_path: Path, monkeypatch) -> None:
    called: list[int] = []
    monkeypatch.setattr(sra, "advise", lambda *a, **k: called.append(1))
    with pytest.raises(sra.SraError, match="--max-sra-gb"):
        sra.fetch_sra(
            "SRR1",
            tmp_path / "out",
            max_sra_gb=1e-9,
            resolver=lambda acc: [_rec()],
            tmp_dir=tmp_path / "tmp",
        )
    assert not called


def test_fetch_sra_failed_download_leaves_no_fastq(tmp_path: Path, monkeypatch) -> None:
    run1, run2 = _rec(run="SRR1", read_count=4), _rec(run="SRR2", read_count=4)
    texts = {u: _fastq(4, 26) for u in run1.urls}

    def downloader(r, roles, run_dir, tmp_root):
        if r.run == "SRR2":
            raise sra.SraError("boom")
        return sra.download_run(r, roles, run_dir, tmp_root, download=_fake_download_factory(texts))

    monkeypatch.setattr(sra, "advise", lambda *a, **k: (_accepted(), True))
    with pytest.raises(sra.SraError, match="boom"):
        sra.fetch_sra(
            "SRP1",
            tmp_path / "out",
            index="i",
            t2g="t",
            tmp_dir=tmp_path / "tmp",
            resolver=lambda acc: [run1, run2],
            subsetter=_subsetter(tmp_path),
            downloader=downloader,
        )
    assert not list((tmp_path / "out").rglob("*.fastq.gz"))
    assert not (tmp_path / "out" / sra.MANIFEST).exists()


def test_refusal_reasons_name_unsupported_chemistry() -> None:
    rec = _accepted()
    rec.technology = kbparams.Param(None, kbparams.NEEDS_FLAG, ["built-in detector: no match"])
    reasons = sra.refusal_reasons(rec, pilot_ran=True)
    assert any("kb-bundled on-list" in r for r in reasons)


@pytest.mark.network
def test_resolve_srr12682296_via_ena() -> None:
    (run,) = sra.resolve("SRR12682296")
    assert run.experiment == "SRX9162428"
    assert len(run.urls) == 2 and run.read_count == 127045580


# -- review fixes (PLAN FETCH-SRA-01) ---------------------------------------------------


def _fetch_many(tmp_path: Path, monkeypatch, runs, texts, advice=None, **kw: Any):
    def downloader(r, roles, run_dir, tmp_root):
        return sra.download_run(r, roles, run_dir, tmp_root, download=_fake_download_factory(texts))

    monkeypatch.setattr(sra, "advise", advice or (lambda *a, **k: (_accepted(), True)))
    return sra.fetch_sra(
        "SRP1",
        tmp_path / "out",
        index="i.idx",
        t2g="t2g.txt",
        tmp_dir=tmp_path / "tmp",
        resolver=lambda acc: runs,
        subsetter=_subsetter(tmp_path),
        downloader=downloader,
        **kw,
    )


def test_tool_failure_becomes_sra_error(monkeypatch) -> None:
    import subprocess

    def boom(cmd, **_):
        raise subprocess.CalledProcessError(2, cmd, stderr=b"line1\nbad accession\n")

    monkeypatch.setattr("viralscan._internal.run_safety.run_in_group", boom)
    with pytest.raises(sra.SraError, match="prefetch exited 2: bad accession"):
        sra._run_tool(["prefetch", "SRR1"])
    monkeypatch.setattr(
        "viralscan._internal.run_safety.run_in_group",
        lambda *a, **k: (_ for _ in ()).throw(OSError("nope")),
    )
    with pytest.raises(sra.SraError, match="could not run"):
        sra._run_tool(["prefetch", "SRR1"])


def test_ena_oserror_falls_back_to_sra_and_tool_failure_is_one_error(
    tmp_path: Path, monkeypatch
) -> None:
    import subprocess

    rec = _rec()
    roles = sra.assign_roles({"1": 26.0, "2": 90.0})
    calls: list[str] = []

    def disk_full(url: str, dest: Path, md5: str, **_: Any) -> None:
        raise OSError("disk full")

    def failing_run(cmd, **_):
        calls.append(cmd[0])
        raise subprocess.CalledProcessError(1, cmd, stderr=b"")

    monkeypatch.setattr("viralscan._internal.validation.missing_tools", lambda tools: [])
    monkeypatch.setattr("viralscan._internal.run_safety.run_in_group", failing_run)
    with pytest.raises(sra.SraError, match="prefetch exited 1"):
        sra.download_run(rec, roles, tmp_path / "SRR1", tmp_path, download=disk_full)
    assert calls == ["prefetch"]
    assert list((tmp_path / "SRR1" / "fastq").iterdir()) == []


def test_force_failure_keeps_earlier_good_fastqs(tmp_path: Path, monkeypatch) -> None:
    run = _rec(run="SRR1", read_count=4)
    texts = {run.urls[0]: _fastq(4, 26), run.urls[1]: _fastq(4, 90, "C")}
    first = _fetch_many(tmp_path, monkeypatch, [run], texts)
    r1 = Path(first["files"][0]["path"])
    before = r1.read_bytes()
    old_manifest = (tmp_path / "out" / sra.MANIFEST).read_text()

    def bad_downloader(r, roles, run_dir, tmp_root):
        # a half-written new file, then failure
        (run_dir / "fastq").mkdir(parents=True, exist_ok=True)
        (run_dir / "fastq" / "SRR1_R1.fastq.gz").write_bytes(b"partial")
        raise sra.SraError("boom")

    monkeypatch.setattr(sra, "advise", lambda *a, **k: (_accepted(), True))
    with pytest.raises(sra.SraError, match="boom"):
        sra.fetch_sra(
            "SRR1",
            tmp_path / "out",
            index="i",
            t2g="t",
            force=True,
            tmp_dir=tmp_path / "tmp",
            resolver=lambda acc: [run],
            subsetter=_subsetter(tmp_path),
            downloader=bad_downloader,
        )
    assert r1.read_bytes() == before
    assert (tmp_path / "out" / sra.MANIFEST).read_text() == old_manifest
    assert not (tmp_path / "out" / ".fetch_previous").exists()


def test_force_success_replaces_and_clears_stash(tmp_path: Path, monkeypatch) -> None:
    run = _rec(run="SRR1", read_count=4)
    texts = {run.urls[0]: _fastq(4, 26), run.urls[1]: _fastq(4, 90, "C")}
    _fetch_many(tmp_path, monkeypatch, [run], texts)
    again = _fetch_many(tmp_path, monkeypatch, [run], texts, force=True)
    assert again["status"] == "complete"
    assert not (tmp_path / "out" / ".fetch_previous").exists()
    assert len(list((tmp_path / "out" / "SRR1" / "fastq").iterdir())) == 2


def test_refusal_does_not_overwrite_finished_manifest(tmp_path: Path, monkeypatch) -> None:
    run = _rec(run="SRR1", read_count=4)
    texts = {run.urls[0]: _fastq(4, 26), run.urls[1]: _fastq(4, 90, "C")}
    _fetch_many(tmp_path, monkeypatch, [run], texts)
    bad = _accepted()
    bad.technology = kbparams.Param(None, kbparams.CONFLICT, ["disagree"])
    with pytest.raises(sra.SraError, match="conflict"):
        _fetch_many(
            tmp_path, monkeypatch, [run], texts, advice=lambda *a, **k: (bad, True), force=True
        )
    assert json.loads((tmp_path / "out" / sra.MANIFEST).read_text())["status"] == "complete"
    assert (tmp_path / "out" / "fetch_manifest.refused.json").exists()


def test_run_with_other_read_lengths_than_its_experiment_is_refused(
    tmp_path: Path, monkeypatch
) -> None:
    run1 = _rec(run="SRR1", read_count=4)
    run2 = _rec(
        run="SRR2", read_count=4, urls=["https://h/SRR2_1.fastq.gz", "https://h/SRR2_2.fastq.gz"]
    )
    # run 2 has the long read in file 1: its own roles are swapped
    texts = {
        run1.urls[0]: _fastq(4, 26),
        run1.urls[1]: _fastq(4, 90),
        run2.urls[0]: _fastq(4, 90),
        run2.urls[1]: _fastq(4, 26),
    }
    with pytest.raises(sra.SraError, match="mean read lengths"):
        _fetch_many(tmp_path, monkeypatch, [run1, run2], texts)
    assert not list((tmp_path / "out").rglob("*.fastq.gz"))


def test_run_with_other_file_keys_is_refused_not_keyerror(tmp_path: Path) -> None:
    rec = _rec(urls=["https://h/SRR1_1.fastq.gz", "https://h/SRR1_3.fastq.gz"])
    roles = sra.assign_roles({"1": 26.0, "2": 90.0})
    with pytest.raises(sra.SraError, match="read files"):
        sra.download_run(
            rec, roles, tmp_path / "SRR1", tmp_path, download=_fake_download_factory({})
        )


def test_swapped_equal_length_reads_are_refused_when_tchem_disagrees(
    tmp_path: Path, monkeypatch
) -> None:
    def equal_subset(rec: sra.RunRecord, dest: Path, n: int) -> dict[str, Path]:
        dest.mkdir(parents=True, exist_ok=True)
        out = {}
        for key in ("1", "2"):
            out[key] = dest / f"{rec.run}_{key}.fastq"
            out[key].write_text(_fastq(5, 50))
        return out

    seen: list[str] = []

    def advice(r1: Path, r2: Path, **_: Any):
        seen.append(r1.name)  # file order puts _1 first
        bad = _accepted()
        bad.technology = kbparams.Param(None, kbparams.CONFLICT, ["detector and tchem disagree"])
        return bad, True

    monkeypatch.setattr(sra, "advise", advice)
    with pytest.raises(sra.SraError, match="conflict"):
        sra.fetch_sra(
            "SRR1",
            tmp_path / "out",
            index="i",
            t2g="t",
            tmp_dir=tmp_path / "tmp",
            resolver=lambda acc: [_rec()],
            subsetter=equal_subset,
            downloader=lambda *a, **k: pytest.fail("must not download"),
        )
    assert seen == ["SRR1_1.fastq"]
    written = json.loads((tmp_path / "out" / sra.MANIFEST).read_text())
    assert "file order" in written["subset"]["samples"]["SRX1"]["roles"]["basis"]


def test_run_command_is_one_quoted_line_per_experiment() -> None:
    files = [
        {"run": "SRR1", "role": "R1", "path": "/d x/SRR1_R1.fastq.gz"},
        {"run": "SRR1", "role": "R2", "path": "/d x/SRR1_R2.fastq.gz"},
        {"run": "SRR2", "role": "R1", "path": "/d/SRR2_R1.fastq.gz"},
        {"run": "SRR2", "role": "R2", "path": "/d/SRR2_R2.fastq.gz"},
        {"run": "SRR3", "role": "R1", "path": "/d/SRR3_R1.fastq.gz"},
        {"run": "SRR3", "role": "R2", "path": "/d/SRR3_R2.fastq.gz"},
    ]
    cmd = sra.run_command(
        files, _accepted(), "my idx; rm", "t", {"SRX1": ["SRR1"], "SRX2": ["SRR2", "SRR3"]}
    )
    lines = cmd.splitlines()
    assert len(lines) == 2
    assert "-i 'my idx; rm'" in lines[0]
    assert "--r1 '/d x/SRR1_R1.fastq.gz'" in lines[0] and "SRR2" not in lines[0]
    assert "--r1 /d/SRR2_R1.fastq.gz,/d/SRR3_R1.fastq.gz" in lines[1]
    assert "-o <output-dir>/SRX2" in lines[1]


def test_truncated_esearch_is_refused() -> None:
    def get_text(url: str, params: dict[str, str], **_: Any) -> str:
        return json.dumps({"esearchresult": {"count": "600", "idlist": ["1", "2"]}})

    with pytest.raises(sra.SraError, match="truncated"):
        sra.resolve("GSE1", get_text)
    assert sra.parse_esearch_ids({"esearchresult": {"count": "2", "idlist": ["1", "2"]}}) == [
        "1",
        "2",
    ]


def test_bad_run_id_is_refused() -> None:
    head = (
        "Run,Experiment,Sample,SRAStudy,spots,bases,LibraryLayout,Platform,ScientificName,size_MB\n"
    )
    with pytest.raises(sra.SraError, match="unexpected run"):
        sra.parse_runinfo(head + "../../etc,SRX1,,,1,1,PAIRED,ILLUMINA,x,1\n")
    tsv = "run_accession\texperiment_accession\nSRR1; rm -rf x\tSRX1\n"
    with pytest.raises(sra.SraError, match="unexpected run"):
        sra.parse_ena_filereport(tsv)


# -- review fixes (REVIEW 2026-12-24: gap-sra-download) -------------------------------


def test_fetch_does_not_delete_unrelated_files_without_force(tmp_path: Path, monkeypatch) -> None:
    run = _rec(run="SRR1", read_count=4)
    texts = {run.urls[0]: _fastq(4, 26), run.urls[1]: _fastq(4, 90, "C")}
    mine = tmp_path / "out" / "SRR1" / "fastq" / "mine.fastq"
    mine.parent.mkdir(parents=True)
    mine.write_text("keep me")
    with pytest.raises(sra.SraError, match="--force"):
        _fetch_many(tmp_path, monkeypatch, [run], texts)
    assert mine.read_text() == "keep me"


def test_bad_old_manifest_is_one_sra_error(tmp_path: Path, monkeypatch) -> None:
    run = _rec(run="SRR1", read_count=4)
    texts = {run.urls[0]: _fastq(4, 26), run.urls[1]: _fastq(4, 90, "C")}
    (tmp_path / "out").mkdir()
    (tmp_path / "out" / sra.MANIFEST).write_text("")
    with pytest.raises(sra.SraError, match="fetch_manifest"):
        _fetch_many(tmp_path, monkeypatch, [run], texts)
    with pytest.raises(sra.SraError, match="fetch_manifest"):
        _fetch_many(tmp_path, monkeypatch, [run], texts, force=True)


def test_download_file_md5_case_and_http_error_message(tmp_path: Path) -> None:
    body = b"hello"

    class Resp:
        def __init__(self, status: int) -> None:
            self.status_code = status

        def __enter__(self) -> Resp:
            return self

        def __exit__(self, *a: object) -> None:
            return None

        def iter_content(self, size: int):  # noqa: ANN201
            yield body

    dest = tmp_path / "f.gz"
    upper = hashlib.md5(body).hexdigest().upper()
    sra._download_file(
        "https://h/f", dest, upper, get=lambda u, **_: Resp(200), sleep=lambda s: None
    )
    assert dest.read_bytes() == body
    with pytest.raises(sra.SraError) as err:
        sra._download_file(
            "https://h/f",
            tmp_path / "g.gz",
            upper,
            get=lambda u, **_: Resp(404),
            sleep=lambda s: None,
        )
    assert "HTTP 404" in str(err.value) and "retries" not in str(err.value)


def test_relative_outdir_gives_absolute_manifest_paths(tmp_path: Path, monkeypatch) -> None:
    run = _rec(run="SRR1", read_count=4)
    texts = {run.urls[0]: _fastq(4, 26), run.urls[1]: _fastq(4, 90, "C")}
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sra, "advise", lambda *a, **k: (_accepted(), True))

    def downloader(r, roles, run_dir, tmp_root):
        return sra.download_run(r, roles, run_dir, tmp_root, download=_fake_download_factory(texts))

    manifest = sra.fetch_sra(
        "SRR1", Path("rel_out"), index="i.idx", t2g="t2g.txt", tmp_dir=tmp_path / "tmp",
        resolver=lambda acc: [run], subsetter=_subsetter(tmp_path), downloader=downloader,
    )  # fmt: skip
    assert all(Path(f["path"]).is_absolute() for f in manifest["files"])
