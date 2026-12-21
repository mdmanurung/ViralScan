"""``discover translated`` accepts the run root through the CLI (PLAN E2E-TRRUNDIR-01).

``translated`` is a ``SAMPLE_VERB``, so ``menu`` replaces ``--run-dir`` by the sample directory before
``run_translated`` runs. ``_sample_config`` must accept that sample directory as well as a run root.
"""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest

from viralscan._internal import rundir, translated


def _fake_run(root: Path) -> Path:
    sample = root / "S1"
    sample.mkdir(parents=True)
    (sample / "config.yaml").write_text("output: x\n")
    (root / "run_manifest.json").write_text("{}")
    (root / "run_complete.json").write_text("{}")
    return sample


@pytest.fixture(autouse=True)
def _no_config_load(monkeypatch: pytest.MonkeyPatch) -> None:
    from viralscan._internal.runconfig import RunConfig

    monkeypatch.setattr(RunConfig, "load_here", classmethod(lambda cls, path: "cfg"))


def test_sample_config_accepts_a_sample_directory(tmp_path: Path) -> None:
    sample = _fake_run(tmp_path / "run")
    assert translated._sample_config(sample, None) == (sample, "cfg")


def test_sample_config_accepts_the_run_root(tmp_path: Path) -> None:
    root = tmp_path / "run"
    sample = _fake_run(root)
    assert translated._sample_config(root, None) == (sample, "cfg")


def test_the_cli_path_run_root_to_sample_dir_to_config(tmp_path: Path) -> None:
    root = tmp_path / "run"
    sample = _fake_run(root)
    args = SimpleNamespace(run_dir=str(root), sample=None)
    assert "translated" in rundir.SAMPLE_VERBS
    rundir.use_sample_dir(args)
    assert Path(args.run_dir) == sample
    assert translated._sample_config(Path(args.run_dir), None) == (sample, "cfg")
