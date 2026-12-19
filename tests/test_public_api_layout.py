"""Public API surface, module layout, Run convenience methods, and v4 path helpers."""

from __future__ import annotations

import hashlib
import io
import json
import re
import tarfile
from pathlib import Path
from unittest.mock import patch

import pandas as pd
import pytest

import viralscan
from viralscan import Run, RunOpenError, ViralScanDataError, ViralScanError, open_run, references
from viralscan._internal.cli.parsers import build_parser
from viralscan._internal.discovery import resolve_discovery_dir
from viralscan._internal.gene_programs import write_program_outputs

ROOT = Path(__file__).resolve().parents[1]
PKG_ROOT = ROOT / "src" / "viralscan"


def test_top_level_package_layout_is_clean_and_typed() -> None:
    top_py = {p.name for p in PKG_ROOT.glob("*.py")}
    assert top_py == {"__init__.py", "__main__.py", "errors.py", "references.py", "run.py"}
    assert (PKG_ROOT / "py.typed").is_file()
    assert dir(viralscan) == sorted(viralscan.__all__)


def test_error_hierarchy() -> None:
    assert issubclass(RunOpenError, ViralScanError)
    assert issubclass(RunOpenError, ValueError)
    assert issubclass(ViralScanDataError, ViralScanError)


def _finished_run(tmp_path: Path) -> Path:
    run_root = tmp_path / "run"
    sample = run_root / "S1"
    (sample / "results").mkdir(parents=True)
    (sample / "report.html").write_text("<html></html>", encoding="utf-8")
    (sample / "config.yaml").write_text("output: S1/\n", encoding="utf-8")
    (run_root / "run_manifest.json").write_text(
        json.dumps({"schema_version": "3.0.0", "layout_version": 4, "options": {}}),
        encoding="utf-8",
    )
    (run_root / "run_complete.json").write_text(
        json.dumps({"schema_version": "3.0.0", "status": "complete"}),
        encoding="utf-8",
    )
    pd.DataFrame(
        [
            {"virus": "EBV", "detected": True, "viral_molecules_total_est": 12.0},
            {"virus": "HSV-1", "detected": False, "viral_molecules_total_est": 0.0},
        ]
    ).to_csv(sample / "results" / "viral_summary.tsv", sep="\t", index=False)
    pd.DataFrame(
        [
            {"virus": "EBV", "detected": True, "viral_molecules_total_est": 12.0},
            {"virus": "HSV-1", "detected": False, "viral_molecules_total_est": 0.0},
        ]
    ).to_csv(sample / "results" / "viral_summary_core.tsv", sep="\t", index=False)
    return run_root


def test_run_convenience_properties_and_extract_reads_default(tmp_path: Path) -> None:
    run_root = _finished_run(tmp_path)
    run: Run = open_run(run_root)
    assert run.report_path == run.sample_dir / "report.html"
    assert list(run.detected()["virus"]) == ["EBV"]
    assert run.status() == []

    with patch("viralscan._internal.reads.extract_virus_reads") as mock_ev:
        mock_ev.return_value = {}
        run.extract_reads("EBV")
    assert mock_ev.call_args.args[2] == (run.sample_dir / "posthoc" / "evidence")


def test_open_run_raises_run_open_error(tmp_path: Path) -> None:
    with pytest.raises(RunOpenError):
        open_run(tmp_path / "missing")


def test_references_install_tchem_verifies_sha256_and_links(tmp_path: Path, monkeypatch) -> None:
    payload = io.BytesIO()
    with tarfile.open(fileobj=payload, mode="w:gz") as tar:
        data = b"#!/bin/sh\necho tchem 0.1.0\n"
        info = tarfile.TarInfo("tchem-v0.1.0-x86_64-unknown-linux-musl/bin/tchem")
        info.size = len(data)
        info.mode = 0o755
        tar.addfile(info, io.BytesIO(data))
    archive_bytes = payload.getvalue()
    digest = hashlib.sha256(archive_bytes).hexdigest()

    from viralscan._internal import tchem

    monkeypatch.setitem(tchem.SHA256, "x86_64-unknown-linux-musl", digest)

    def _fake_urlretrieve(url: str, dest: Path) -> None:
        Path(dest).write_bytes(archive_bytes)

    with patch.object(tchem.urllib.request, "urlretrieve", side_effect=_fake_urlretrieve):
        link = references.install_tchem(prefix=tmp_path, target="x86_64-unknown-linux-musl")

    assert link == tmp_path / "bin" / "tchem"
    assert link.is_symlink()
    assert link.resolve() == (tmp_path / "opt" / "tchem" / "bin" / "tchem").resolve()

    monkeypatch.setitem(tchem.SHA256, "x86_64-unknown-linux-musl", "0" * 64)
    with patch.object(tchem.urllib.request, "urlretrieve", side_effect=_fake_urlretrieve):
        with pytest.raises(ViralScanError, match="does not match pinned"):
            references.install_tchem(prefix=tmp_path, target="x86_64-unknown-linux-musl")


def test_resolve_discovery_dir_and_flat_programs_output(tmp_path: Path) -> None:
    run_root = _finished_run(tmp_path)
    sample = run_root / "S1"
    (sample / "posthoc" / "discovery").mkdir(parents=True)
    resolved = resolve_discovery_dir(None, str(run_root), None)
    assert resolved == (sample / "posthoc" / "discovery").resolve()

    out_dir = sample / "posthoc" / "programs"
    summary = pd.DataFrame([{"virus": "EBV", "state": "latent", "cells": 1}])
    cells = pd.DataFrame([{"barcode": "AA-1", "virus": "EBV", "state": "latent"}])
    write_program_outputs(cells, summary, str(out_dir), flat=True)
    assert (out_dir / "gene_program_summary.tsv").is_file()
    assert (out_dir / "gene_program_cells.tsv").is_file()
    assert not (out_dir / "results").exists()


def test_cli_help_has_no_internal_ticket_codes() -> None:
    import argparse

    parser = build_parser()
    texts = [parser.format_help()]

    def _walk(p: argparse.ArgumentParser) -> None:
        for action in p._actions:
            if isinstance(action, argparse._SubParsersAction):
                for sub in action.choices.values():
                    texts.append(sub.format_help())
                    _walk(sub)

    _walk(parser)
    combined = "\n".join(texts)
    assert not re.search(r"\b(?:PLAN\s+[A-Z0-9-]+|F-0\d+|CELLCALL-PCT-01|HOST-05)\b", combined)
