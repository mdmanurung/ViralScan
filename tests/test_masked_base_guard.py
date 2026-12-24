"""MASKED-GUARD-01 (reference-1): count the bases the masking stage masked.

Changes no merge behaviour and no output bytes. The full-panel build script raises when the
dustmasker stage masks 0 bases (the pass did not run); the library path logs a warning
instead, because a small test reference may legitimately have nothing to mask.
"""

import importlib.util
import logging
import stat
from pathlib import Path

import pytest

from viralscan._internal.scripts import build_reference as br

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "build_bundled_panel_ref.py"
_spec = importlib.util.spec_from_file_location("build_bundled_panel_ref", SCRIPT)
bp = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bp)

SEQ = "ACGTACGTTGCAAGCTAGCTAGGATCCGATTACA"


def _fake_dustmasker(tmp_path, mask_first: int, lower: bool = False) -> Path:
    """A dustmasker stand-in: copies -in to -out with the first *mask_first* bases masked.

    The real dustmasker writes the mask as lowercase (soft); ``lower=True`` does the same,
    otherwise the bases become ``N``.
    """
    path = tmp_path / "fake_dustmasker"
    fill = f"line[:{mask_first}].lower()" if lower else f"'N' * {mask_first}"
    path.write_text(
        "#!/usr/bin/env python3\n"
        "import sys\n"
        "a = sys.argv\n"
        "src, dst = a[a.index('-in') + 1], a[a.index('-out') + 1]\n"
        "out = []\n"
        "for line in open(src):\n"
        f"    out.append(line if line.startswith('>') else {fill} + line[{mask_first}:])\n"
        "open(dst, 'w').write(''.join(out))\n"
    )
    path.chmod(path.stat().st_mode | stat.S_IEXEC)
    return path


def _panel(tmp_path) -> Path:
    fa = tmp_path / "viral.fa"
    fa.write_text(f">V1\n{SEQ}\n>V2\n{SEQ}\n")
    return fa


def test_panel_script_reports_the_bases_the_dustmask_stage_masked(tmp_path, monkeypatch):
    monkeypatch.setattr(bp, "_dustmask_dir", lambda: str(_fake_dustmasker(tmp_path, 4)))
    assert bp._dustmask_fasta_file(_panel(tmp_path), 30, (64,)) == 8  # 2 records x 4 N


def test_dustmask_pass_is_reported_not_enforced_and_its_merge_is_unchanged(tmp_path, monkeypatch):
    # real dustmasker output is lowercase: the pass adds 0 N and must not raise (reference-1)
    monkeypatch.setattr(bp, "_dustmask_dir", lambda: str(_fake_dustmasker(tmp_path, 4, lower=True)))
    fa = _panel(tmp_path)
    assert bp._dustmask_fasta_file(fa, 30, (64, 30)) == 0
    assert fa.read_text() == f">V1\n{SEQ}\n>V2\n{SEQ}\n"  # bytes unchanged


def test_panel_script_counts_only_new_n(tmp_path, monkeypatch):
    # a record that already starts with 4 N: masking the same 4 bases adds nothing
    fa = tmp_path / "viral.fa"
    fa.write_text(f">V1\nNNNN{SEQ[4:]}\n")
    monkeypatch.setattr(bp, "_dustmask_dir", lambda: str(_fake_dustmasker(tmp_path, 4)))
    assert bp._dustmask_fasta_file(fa, 30, (64,)) == 0


def test_panel_build_raises_when_the_masking_stage_masked_nothing():
    with pytest.raises(RuntimeError, match="masked 0 bases"):
        bp._require_masked_bases(0)
    assert bp._require_masked_bases(3) == 3


def _library_mask(tmp_path, monkeypatch, mask_first, lower=True):
    monkeypatch.setattr(
        br.shutil, "which", lambda name: str(_fake_dustmasker(tmp_path, mask_first, lower))
    )
    src, dst = _panel(tmp_path), tmp_path / "masked.fa"
    assert br.mask_low_complexity(src, dst) is True
    return dst


def test_library_path_warns_instead_of_raising_when_nothing_is_masked(
    tmp_path, monkeypatch, caplog
):
    with caplog.at_level(logging.INFO, logger=br.log.name):
        dst = _library_mask(tmp_path, monkeypatch, 0)
    assert dst.read_text().count("N") == 0
    assert any(
        r.levelno == logging.WARNING and "masked 0 bases" in r.getMessage() for r in caplog.records
    )


def test_library_path_logs_the_masked_base_count(tmp_path, monkeypatch, caplog):
    with caplog.at_level(logging.INFO, logger=br.log.name):
        _library_mask(tmp_path, monkeypatch, 4, lower=True)
    assert any("8 bases masked" in r.getMessage() for r in caplog.records)
    assert not any(
        r.levelno == logging.WARNING and "masked 0" in r.getMessage() for r in caplog.records
    )
