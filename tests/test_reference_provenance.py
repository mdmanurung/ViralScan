"""G1: reference-annotation provenance recorded alongside results."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from viralscan._internal import run_safety
from viralscan._internal.runconfig import RunConfig
from viralscan._internal.scripts.detection import reference_provenance, write_reference_provenance


def _cfg():
    return RunConfig(
        index="ref/index.idx",
        transcripts="ref/t2g.txt",
        gtf="ref/viral.gtf",
        technology="10xv2",
        multimap_method="em-global",
        multimap_primary_call="selected-method",
    )


def test_reference_provenance_records_reference_and_accessions():
    prov = reference_provenance(_cfg(), ["NC_007605.1", "NC_001664.4"], ["Epstein-Barr virus"])
    assert prov["index"] == "ref/index.idx"
    assert prov["multimap_primary_call"] == "selected-method"
    assert prov["n_viral_accessions_in_reference"] == 2
    assert prov["viral_accessions"] == ["NC_001664.4", "NC_007605.1"]  # sorted
    assert prov["viruses_detected"] == ["Epstein-Barr virus"]
    assert prov["viralscan_version"]  # non-empty


def test_reference_provenance_stamps_software_identity(monkeypatch):
    monkeypatch.setattr(run_safety, "software_identity", lambda: {"git_commit": "a" * 40})
    prov = reference_provenance(_cfg(), ["NC_007605.1"], [])
    assert prov["software_identity"] == {"git_commit": "a" * 40}


def test_write_reference_provenance_emits_valid_json(tmp_path: Path):
    path = write_reference_provenance(_cfg(), ["NC_007605.1"], ["EBV"], str(tmp_path))
    assert Path(path).name == "reference_provenance.json"
    data = json.loads(Path(path).read_text())
    assert data["n_viruses_detected"] == 1 and data["viral_accessions"] == ["NC_007605.1"]


def test_main_lists_only_called_cell_detections(tmp_path, monkeypatch):
    """detection-2: a candidate-only virus must not appear under viruses_detected."""
    import anndata as ad
    import scipy.sparse as sp

    from viralscan._internal.scripts import detection

    cells = tmp_path / "cells.txt"
    cells.write_text("AAA\n")
    config = RunConfig(
        output=str(tmp_path),
        visual=False,
        cell_calling="auto",
        called_cells_file=str(cells),
        infected_min_molecules=1.0,
        detection_threshold=1,
        detection_min_cells=1,
    )
    # Virus A sits in the called cell; virus B has 500 molecules in an empty droplet.
    a = ad.AnnData(X=sp.csr_matrix([[5, 0], [0, 500]]))
    a.obs_names = ["AAA", "BBB"]
    a.var_names = ["vA", "vB"]
    monkeypatch.setattr(
        detection,
        "preprocessing",
        lambda *args: (a, ["vA", "vB"], str(tmp_path), ["vA", "vB"], None, {}, None),
    )
    monkeypatch.setattr(detection, "clear_stale_virus_plots", lambda _: None)
    monkeypatch.setattr(
        detection,
        "histogram",
        lambda *args, **kwargs: ({"A": ["vA"], "B": ["vB"]}, ["vA", "vB"]),
    )
    seen = {}

    class Stop(Exception):
        pass

    def capture(cfg, accessions, detected, outputpath):
        seen["detected"] = list(detected)
        raise Stop

    monkeypatch.setattr(detection, "write_reference_provenance", capture)
    with pytest.raises(Stop):
        detection.main(config, None, "")
    assert seen["detected"] == ["A"]
