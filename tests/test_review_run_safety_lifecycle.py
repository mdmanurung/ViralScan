"""REVIEW-2026-12-24 run-safety-lifecycle: --force guard, resume, rerun-multimap, STAR tmp."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pytest

from viralscan._internal.run_safety import (
    RunSafetyError,
    build_run_manifest,
    prepare_output_directory,
)


def _args(tmp_path: Path, **changes):
    values = {
        "sample1": str(tmp_path / "R1.fastq"),
        "sample2": str(tmp_path / "R2.fastq"),
        "output": str(tmp_path / "out"),
        "multimap_method": "host-conservative",
        "cell_calling": "emptydrops",
        "called_cells_file": None,
        "resume": False,
        "overwrite": False,
        "yes": False,
        "verbose": False,
        "quiet": False,
    }
    values.update(changes)
    Path(values["sample1"]).parent.mkdir(parents=True, exist_ok=True)
    Path(values["sample1"]).write_text("r1\n")
    Path(values["sample2"]).write_text("r2\n")
    return argparse.Namespace(**values)


# --- cli-1, workflow-5, gap-test-suite-depth-1: the --force wipe guard ---------------


def test_force_refuses_inputs_inside_output(tmp_path: Path) -> None:
    out = tmp_path / "data"
    args = _args(tmp_path, sample1=str(out / "R1.fastq"), sample2=str(out / "R2.fastq"))
    args.output = str(out)
    (out / "run_manifest.json").write_text("{}")
    with pytest.raises(RunSafetyError, match="inside"):
        prepare_output_directory(
            out, build_run_manifest(args), resume=False, overwrite=True, yes=True
        )
    assert (out / "R1.fastq").read_text() == "r1\n"


def test_force_refuses_directory_that_is_not_a_run(tmp_path: Path) -> None:
    args = _args(tmp_path)
    out = Path(args.output)
    out.mkdir()
    (out / "notes.txt").write_text("mine")
    with pytest.raises(RunSafetyError, match="run_manifest.json"):
        prepare_output_directory(
            out, build_run_manifest(args), resume=False, overwrite=True, yes=True
        )
    assert (out / "notes.txt").read_text() == "mine"


def test_force_still_replaces_a_previous_run(tmp_path: Path) -> None:
    args = _args(tmp_path)
    out = Path(args.output)
    manifest = build_run_manifest(args)
    prepare_output_directory(out, manifest, resume=False, overwrite=False, yes=False)
    (out / "old").write_text("old")
    assert (
        prepare_output_directory(out, manifest, resume=False, overwrite=True, yes=True)
        == "overwrite"
    )
    assert not (out / "old").exists()
    assert json.loads((out / "run_manifest.json").read_text())["run_fingerprint"]


# --- rerun-multimap: cli-4, cli-5, workflow-4 -----------------------------------------


def _rerun(root: Path, out: Path, **over):
    from tests.test_posthoc_safety import rerun_args

    return rerun_args(root, out, **over)


@pytest.fixture
def stubbed(monkeypatch):
    from viralscan._internal import menu

    monkeypatch.setattr(menu, "_check_required_tools", lambda: None)
    monkeypatch.setattr(menu, "_check_cell_caller_tools", lambda *a, **k: None)
    monkeypatch.setattr(menu, "_run_snakemake", lambda *a, **k: None)


def test_rerun_restamps_em_options_in_manifest(tmp_path: Path, stubbed) -> None:
    from tests.test_posthoc_safety import make_run
    from viralscan._internal import menu

    root = tmp_path / "run"
    make_run(root)
    manifest = json.loads((root / "run_manifest.json").read_text())
    manifest["options"].update(multimap_em_max_iter=100, multimap_em_tol=1e-6)
    (root / "run_manifest.json").write_text(json.dumps(manifest))
    out = tmp_path / "out"
    menu._run_rerun_multimap(_rerun(root, out, multimap_em_max_iter=500, multimap_em_tol=1e-9))
    options = json.loads((out / "run_manifest.json").read_text())["options"]
    assert options["multimap_em_max_iter"] == 500
    assert options["multimap_em_tol"] == 1e-9


def test_rerun_checks_cell_caller_before_copying(tmp_path: Path, stubbed, monkeypatch) -> None:
    from tests.test_posthoc_safety import make_run
    from viralscan._internal import menu

    root = tmp_path / "run"
    make_run(root)

    def no_rscript(*_a, **_k):
        raise SystemExit(1)

    monkeypatch.setattr(menu, "_check_cell_caller_tools", no_rscript)
    out = tmp_path / "out"
    with pytest.raises(SystemExit):
        menu._run_rerun_multimap(_rerun(root, out))
    assert not out.exists()


def test_rerun_refuses_source_with_an_unfinished_sample(tmp_path: Path, stubbed) -> None:
    import shutil

    from tests.test_posthoc_safety import make_run
    from viralscan._internal import menu

    root = tmp_path / "run"
    make_run(root)
    shutil.copytree(root / "S1", root / "S2")
    (root / "S2" / "log" / "multimap.done").unlink()
    out = tmp_path / "out"
    with pytest.raises(SystemExit) as exc:
        menu._run_rerun_multimap(_rerun(root, out))
    assert exc.value.code != 0 and not out.exists()


# --- cli-9, workflow-7: derived sample ids ---------------------------------------------


@pytest.mark.parametrize(
    "name", ["_R1.fastq.gz", "_lane1_R1.fastq.gz", "index_R1.fastq.gz", ".hidden_R1.fq"]
)
def test_sample_id_rejects_empty_and_run_level_names(name: str) -> None:
    from viralscan._internal import menu

    with pytest.raises(SystemExit):
        menu._check_sample_ids([f"/data/{name}"])


def test_sample_id_accepts_normal_names() -> None:
    from viralscan._internal import menu

    menu._check_sample_ids(["/data/SRR1_R1.fq.gz", "/data/SRR2_R1.fq.gz"])


# --- cli-3: fingerprint splits like validation -----------------------------------------


def test_fingerprint_hashes_every_comma_listed_fastq(tmp_path: Path) -> None:
    s1, s2 = tmp_path / "S1_R1.fq", tmp_path / "S2_R1.fq"
    s1.write_text("a")
    s2.write_text("b")
    args = _args(tmp_path, sample1=f"{s1}, {s2}")
    manifest = build_run_manifest(args)
    assert set(manifest["input_fingerprints"]) >= {"sample1:0", "sample1:1"}


# --- workflow-3, gap-snakefile-and-script-glue-2: STAR refuses an existing _STARtmp ----


def test_host_filter_clears_a_crashed_runs_star_tmp(tmp_path: Path, monkeypatch) -> None:
    from tests._fastq import write_fastq
    from viralscan._internal.scripts import host_filter

    pytest.importorskip("ngs_tools")
    write_fastq(tmp_path / "in_R1.fastq.gz", [("kept/1", "A" * 28)])
    write_fastq(tmp_path / "in_R2.fastq.gz", [("kept/2", "ACGT")])
    stale = tmp_path / "star_tmp" / "_STARtmp"
    stale.mkdir(parents=True)
    (stale / "BAMsort").write_text("left by the killed STAR")
    seen = []

    def fake_star(cmd, check):
        seen.append(stale.exists())
        star_tmp = tmp_path / "star_tmp"
        (star_tmp / "Unmapped.out.mate1").write_text("@kept/2\nACGT\n+\nIIII\n")
        (star_tmp / "Unmapped.out.mate2").write_text(
            "@kept/1\n" + "A" * 28 + "\n+\n" + "I" * 28 + "\n"
        )

    monkeypatch.setattr(host_filter.subprocess, "run", fake_star)
    host_filter._starsolo_filter(
        str(tmp_path / "in_R1.fastq.gz"),
        str(tmp_path / "in_R2.fastq.gz"),
        "/host",
        "10xv3",
        None,
        tmp_path,
        str(tmp_path / "R1.fastq.gz"),
        str(tmp_path / "R2.fastq.gz"),
        1,
    )
    assert seen == [False]


def test_run_star_clears_a_crashed_runs_star_tmp(tmp_path: Path, monkeypatch) -> None:
    from viralscan._internal import star_run

    stale = tmp_path / "_STARtmp"
    stale.mkdir()
    seen = []
    monkeypatch.setattr(star_run.subprocess, "run", lambda cmd, check: seen.append(stale.exists()))
    star_run.run_star(["STAR"], tmp_path)
    assert seen == [False]


# --- workflow-2: a killed job leaves an incomplete marker ------------------------------


def test_snakemake_command_reruns_incomplete_jobs() -> None:
    from viralscan._internal.menu import _snakemake_run_command

    cmd = _snakemake_run_command("/x/Snakefile", 2, "/o/config.yaml")
    assert "--rerun-incomplete" in cmd
    assert cmd.index("all") < cmd.index("--quiet")  # `--quiet` swallows a following `all`
    assert cmd[-2:] == ["--configfile", "/o/config.yaml"]


# --- cli-18: host-loss checks freshness before the heavy read --------------------------


def test_host_loss_checks_freshness_before_reading_the_lineage(tmp_path: Path, monkeypatch) -> None:
    from viralscan._internal import menu
    from viralscan._internal.outputs import intermediate_dir
    from viralscan._internal.scripts import host_filter

    run = tmp_path / "run"
    lineage = intermediate_dir(run, "host_filtered") / "fragment_lineage.tsv.gz"
    lineage.parent.mkdir(parents=True)
    lineage.write_text("x")
    truth = tmp_path / "truth.tsv"
    truth.write_text("x")
    out = tmp_path / "out"
    out.mkdir()
    (out / "old.json").write_text("{}")

    def heavy(*_a, **_k):
        raise AssertionError("read the lineage before the freshness check")

    monkeypatch.setattr(host_filter, "lost_truth_counts", heavy)
    args = argparse.Namespace(
        run_dir=str(run), truth=str(truth), viral_label="v", mixed_manifest=None,
        output=str(out), verbose=False, quiet=True, force=False,
    )  # fmt: skip
    with pytest.raises(SystemExit):
        menu._run_host_loss(args)


# --- cli-12: a failed kb ref is one error line, not a traceback ------------------------


def test_failed_kb_ref_is_a_clean_error(tmp_path: Path, monkeypatch) -> None:
    import subprocess

    from viralscan._internal import menu, virus_identity
    from viralscan._internal.scripts import build_reference

    fa, gtf = tmp_path / "a.fa", tmp_path / "a.gtf"
    fa.write_text(">a\nACGT\n")
    gtf.write_text("")
    monkeypatch.setattr(menu, "_prepare_kb_ref_inputs", lambda out, f, g: (str(f), str(g)))
    monkeypatch.setattr(menu, "_normalise_kb_ref_gtf", lambda g, dest: Path(g))
    monkeypatch.setattr(virus_identity, "gtf_gene_ids", lambda g: set())
    monkeypatch.setattr(build_reference, "prepare_reference_inputs", lambda *a, **k: (fa, {}))

    def kb_fails(command, cwd):
        raise subprocess.CalledProcessError(1, command)

    monkeypatch.setattr(build_reference, "_run_kb_ref", kb_fails)
    with pytest.raises(SystemExit) as exc:
        menu._build_kb_ref(tmp_path / "o", str(fa), str(gtf))
    assert exc.value.code == 1


# --- cli-2, workflow-1: --resume must not restamp config.yaml --------------------------


def test_resume_writes_config_without_touching_its_mtime(tmp_path: Path, monkeypatch) -> None:
    from viralscan._internal import menu, run_safety
    from viralscan._internal.cli.parsers import parse_args

    for name in ("a_R1.fastq", "b_R2.fastq", "i", "t"):
        (tmp_path / name).write_text("x\n")
    argv = [
        "run", "-i", str(tmp_path / "i"), "-t", str(tmp_path / "t"),
        "--r1", str(tmp_path / "a_R1.fastq"), "--r2", str(tmp_path / "b_R2.fastq"),
        "-o", str(tmp_path / "out"), "--resume",
    ]  # fmt: skip
    args = parse_args(argv)
    seen = {}

    class Stop(Exception):
        pass

    def spy(run_config, *, keep_mtime=False):
        seen["keep_mtime"] = keep_mtime
        raise Stop

    for name in ("_check_required_tools", "_warn_ignored_flags", "_preflight_bundled_annotations",
                 "_require_explicit_strand", "_check_sample_ids", "write_start_docs",
                 "record_resume_attempt", "acquire_run_lock"):  # fmt: skip
        monkeypatch.setattr(menu, name, lambda *a, **k: None)
    monkeypatch.setattr(menu, "validate_run_request", lambda a: None)
    monkeypatch.setattr(menu, "_check_cell_caller_tools", lambda *a, **k: None)
    monkeypatch.setattr(menu, "_resolve_chemistry", lambda a: {})
    monkeypatch.setattr(menu, "_count_lines", lambda p: 0)
    monkeypatch.setattr(menu, "_count_unique_genes", lambda p: 0)
    monkeypatch.setattr(menu, "_build_run_config", lambda *a, **k: object())
    monkeypatch.setattr(menu, "_write_run_config", spy)
    monkeypatch.setattr(run_safety, "prepare_output_directory", lambda *a, **k: "resume")
    monkeypatch.setattr(run_safety, "build_run_manifest", lambda a: {})
    with pytest.raises(Stop):
        menu._run_subcommand(args)
    assert seen["keep_mtime"] is True


# --- security-1: a custom --url needs a digest -----------------------------------------


def test_custom_url_without_sha256_is_refused_before_download(tmp_path: Path, monkeypatch) -> None:
    from viralscan._internal import data_fetch

    def no_download(url, destination):
        raise AssertionError("downloaded an archive nothing vouches for")

    monkeypatch.setattr(data_fetch, "_download", no_download)
    with pytest.raises(data_fetch.ViralScanDataError, match="--sha256"):
        data_fetch.fetch_viral_data(cache_dir=tmp_path / "cache", url="http://mirror/x.zip")


# --- security-3: archive name stays in the cache; a rejected archive is removed --------


def test_release_archive_name_cannot_leave_the_cache_and_bad_archive_is_removed(
    tmp_path: Path, monkeypatch
) -> None:
    from viralscan._internal import data_fetch

    written = []

    def fake_download(url, destination):
        destination.write_bytes(b"not the panel")
        written.append(destination)

    monkeypatch.setattr(data_fetch, "_download", fake_download)
    monkeypatch.setattr(
        data_fetch,
        "_github_release_archive",
        lambda: ("https://example.org/x.zip", "sha256:" + "0" * 64, "../../evil.zip"),
    )
    cache = tmp_path / "cache"
    with pytest.raises(data_fetch.ViralScanDataError, match="Checksum mismatch"):
        data_fetch.fetch_viral_data(cache_dir=cache)
    assert written and written[0].parent == data_fetch.cache_root(cache)
    assert not written[0].exists()


# --- security-5: no unfiltered tar extraction ------------------------------------------


def test_install_tchem_refuses_to_extract_without_data_filter(tmp_path: Path, monkeypatch) -> None:
    import hashlib
    import io
    import tarfile

    from viralscan._internal import tchem
    from viralscan.errors import ViralScanError

    payload = io.BytesIO()
    with tarfile.open(fileobj=payload, mode="w:gz") as tar:
        info = tarfile.TarInfo("top/bin/tchem")
        info.size = 1
        tar.addfile(info, io.BytesIO(b"x"))
    data = payload.getvalue()
    target = "x86_64-unknown-linux-musl"
    monkeypatch.setitem(tchem.SHA256, target, hashlib.sha256(data).hexdigest())
    monkeypatch.setattr(
        tchem.urllib.request, "urlretrieve", lambda url, dest: Path(dest).write_bytes(data)
    )
    monkeypatch.delattr(tarfile, "data_filter", raising=False)
    with pytest.raises(ViralScanError, match="data_filter"):
        tchem.install_tchem(prefix=tmp_path, target=target)
    assert not (tmp_path / "opt").exists()


# --- security-9: CI token is read-only --------------------------------------------------


def test_ci_workflow_declares_read_only_permissions() -> None:
    import yaml

    workflow = yaml.safe_load(
        (Path(__file__).resolve().parents[1] / ".github" / "workflows" / "ci.yml").read_text()
    )
    assert workflow["permissions"] == {"contents": "read"}


# --- cli-10: SIGHUP reaches the child's process group -----------------------------------


def test_run_in_group_handles_sighup(monkeypatch) -> None:
    import signal
    import subprocess

    from viralscan._internal import run_safety

    seen = {}

    class FakeProc:
        pid = 0
        returncode = 0

        def communicate(self):
            seen["hup"] = signal.getsignal(signal.SIGHUP)
            return None, None

    monkeypatch.setattr(subprocess, "Popen", lambda *a, **k: FakeProc())
    before = signal.signal(signal.SIGHUP, signal.SIG_DFL)
    try:
        run_safety.run_in_group(["true"])
        assert callable(seen["hup"]) and seen["hup"] is not signal.SIG_DFL
        assert signal.getsignal(signal.SIGHUP) == signal.SIG_DFL  # restored afterwards
        # nohup: an ignored SIGHUP stays ignored, so the run survives a dropped ssh session
        signal.signal(signal.SIGHUP, signal.SIG_IGN)
        run_safety.run_in_group(["true"])
        assert seen["hup"] is signal.SIG_IGN
        assert signal.getsignal(signal.SIGHUP) is signal.SIG_IGN
    finally:
        signal.signal(signal.SIGHUP, before)


# --- workflow-14: a null pid does not crash the record reader ---------------------------


@pytest.mark.parametrize("pid", [None, -1, 0, "7"])
def test_effective_state_survives_a_bad_pid(pid) -> None:
    import socket

    from viralscan._internal.posthoc_record import effective_state

    record = {"state": "started", "host": socket.gethostname(), "pid": pid}
    assert effective_state(record) == "unfinished"


# --- workflow-12: too few shared barcodes must not cost the previous results ------------


def test_hostresponse_too_few_barcodes_restores_old_outputs(tmp_path, monkeypatch) -> None:
    from tests.test_posthoc_safety import _hostresponse_args, make_run
    from viralscan._internal import menu
    from viralscan._internal.scripts import hostresponse as hr

    root = tmp_path / "run"
    make_run(root)
    out = tmp_path / "hr"
    out.mkdir()
    (out / "EBV_gene_weights.csv").write_text("precious\n")

    def clear_then_report(**kw):
        hr.clear_stale_virus_outputs(kw["out_dir"])
        return {"status": "too_few_shared_barcodes"}

    monkeypatch.setattr(hr, "run_hostresponse", clear_then_report)
    with pytest.raises(SystemExit):
        menu._run_hostresponse_subcommand(_hostresponse_args(root, out, force=True))
    assert (out / "EBV_gene_weights.csv").read_text() == "precious\n"


# --- cli-11: numeric options that reached R or scanpy unchecked ------------------------

_OK = dict(
    cores=1, se_threshold=0, umap_n_neighbors=15, min_counts=0, min_genes=0,
    hvg_min_mean=0.0125, hvg_max_mean=3.0,
)  # fmt: skip


@pytest.mark.parametrize(
    "bad",
    [
        {"emptydrops_lower": -5},
        {"hostresponse_stab_min_prob": 7.0},
        {"hostresponse_stab_min_prob": float("nan")},
    ],
)
def test_numeric_ranges_reject_unchecked_options(bad: dict) -> None:
    from viralscan._internal.runconfig import check_numeric_ranges

    with pytest.raises(ValueError):
        check_numeric_ranges(**_OK, **bad)
    check_numeric_ranges(**_OK, emptydrops_lower=100, hostresponse_stab_min_prob=0.6)
