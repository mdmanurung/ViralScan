"""E2E-PREFLIGHT-01: a mistyped path was refused only after a minute of streaming or piloting."""

import pytest

from viralscan._internal import chemistry_check, menu, sra
from viralscan._internal.cli.parsers import build_parser


def _never(*args, **kwargs):
    raise AssertionError("work started before the path check")


def test_fetch_sra_checks_index_and_t2g_first(tmp_path, monkeypatch):
    monkeypatch.setattr(sra, "fetch_sra", _never)
    args = build_parser().parse_args(
        ["data", "fetch-sra", "SRR1", "-o", str(tmp_path), "-i", "no.idx", "-t", "no.txt"]
    )
    with pytest.raises(SystemExit):
        menu._run_fetch_sra_subcommand(args)


@pytest.mark.parametrize("bad", ["-i", "-t", "--r2"])
def test_check_chemistry_checks_its_paths_first(tmp_path, monkeypatch, bad):
    monkeypatch.setattr(chemistry_check, "diagnose", _never)
    r1 = tmp_path / "R1.fastq"
    r1.write_text("@r\nA\n+\nI\n")
    argv = ["check", "chemistry", "--r1", str(r1), "--r2", str(r1), bad, str(tmp_path / "missing")]
    with pytest.raises(SystemExit):
        menu._run_check_chemistry_subcommand(build_parser().parse_args(argv))
