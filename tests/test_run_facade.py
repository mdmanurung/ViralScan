"""API-FACADE-01: ``viralscan.open_run`` reads a finished run and writes nothing."""

import hashlib
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

import viralscan
from viralscan.run import Run, open_run


def _make_run(root: Path, sample: str = "s1", matrix: str = "adata_multimap.h5ad") -> Path:
    sample_dir = root / sample
    (sample_dir / "results").mkdir(parents=True)
    (sample_dir / "config.yaml").write_text("output: x\n")
    (root / "run_manifest.json").write_text(json.dumps({"schema_version": "3.0.0"}))
    (root / "run_complete.json").write_text("{}")
    pd.DataFrame({"virus_name": ["EBV", "HHV-6B"], "detected": [True, False]}).to_csv(
        sample_dir / "results" / "viral_summary.tsv", sep="\t", index=False
    )
    pd.DataFrame(
        {
            "barcode": ["AAAC", "AAAG", "AAAT"],
            "virus_name": ["EBV"] * 3,
            "is_called_cell": [True, False, True],
        }
    ).to_csv(sample_dir / "results" / "per_cell_viral.tsv", sep="\t", index=False)
    counts = sample_dir / "kb-python" / "counts_unfiltered"
    counts.mkdir(parents=True)
    adata = ad.AnnData(sp.csr_matrix(np.eye(3)))
    adata.obs_names = ["AAAC", "AAAG", "AAAT"]
    adata.var_names = ["EBV_g", "h1", "h2"]
    adata.write_h5ad(counts / matrix)
    return sample_dir


def _digest(root: Path) -> dict[str, str]:
    return {
        str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(root.rglob("*"))
        if p.is_file()
    }


def test_exported_from_the_package() -> None:
    assert viralscan.open_run is open_run
    assert viralscan.Run is Run
    assert hasattr(viralscan, "ViralScanError")
    assert hasattr(viralscan, "references")


def test_run_enrichment_uses_run_adata_and_respects_write_flag(tmp_path: Path) -> None:
    sample_dir = _make_run(tmp_path)
    (tmp_path / "run_manifest.json").write_text(
        json.dumps({"schema_version": "3.0.0", "options": {"infected_min_molecules": 1.0}})
    )
    ct_csv = tmp_path / "cell_types.csv"
    pd.DataFrame({"barcode": ["AAAC", "AAAG", "AAAT"], "cell_type": ["B", "T", "T"]}).to_csv(
        ct_csv, index=False
    )
    run = open_run(tmp_path)
    df = run.enrichment(ct_csv, group_by_virus={"EBV": ["EBV_g"]})
    assert list(df["virus"]) == ["EBV", "EBV"]
    assert not (sample_dir / "results" / "cell_type_enrichment.tsv").exists()

    df_written = run.enrichment(ct_csv, group_by_virus={"EBV": ["EBV_g"]}, write=True)
    assert len(df_written) == 2
    # OUTPUT-CHANGING (E2E-ENRICHWRITE-01): results/ belongs to the run's inventory.
    assert (sample_dir / "posthoc" / "enrichment" / "cell_type_enrichment.tsv").is_file()
    assert not (sample_dir / "results" / "cell_type_enrichment.tsv").exists()


def test_run_enrichment_default_family_is_the_detected_viruses(tmp_path: Path) -> None:
    sample_dir = _make_run(tmp_path)
    (sample_dir / "results" / "viral_summary.tsv").write_text(
        "virus_name\tdetected\nEBV_g\tFalse\n"
    )
    ct_csv = tmp_path / "cell_types.csv"
    pd.DataFrame({"barcode": ["AAAC", "AAAG", "AAAT"], "cell_type": ["B", "T", "T"]}).to_csv(
        ct_csv, index=False
    )
    run = open_run(tmp_path)

    assert run.enrichment(ct_csv).empty
    # Naming a virus overrides the default family.
    assert not run.enrichment(ct_csv, viruses="EBV_g").empty


def test_run_extract_reads_delegates_to_extract_virus_reads(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    sample_dir = _make_run(tmp_path)
    captured: dict[str, object] = {}

    def fake_extract(run_dir, viruses, out_dir, **kwargs):
        captured["run_dir"] = run_dir
        captured["viruses"] = viruses
        captured["out_dir"] = out_dir
        captured["kwargs"] = kwargs
        return {"EBV": "ok"}

    monkeypatch.setattr("viralscan._internal.reads.extract_virus_reads", fake_extract)
    run = open_run(tmp_path)
    out = run.extract_reads("EBV", tmp_path / "reads", cores=2)
    assert out == {"EBV": "ok"}
    assert captured["run_dir"] == sample_dir
    assert captured["viruses"] == "EBV"
    assert captured["kwargs"] == {"cores": 2, "viral_fasta": None, "host_fasta": None}


def test_run_root_and_sample_dir_give_the_same_run(tmp_path: Path) -> None:
    sample_dir = _make_run(tmp_path)
    from_root = open_run(tmp_path)
    from_sample = open_run(sample_dir)
    assert from_root.sample == from_sample.sample == "s1"
    assert from_root.root == from_sample.root == tmp_path
    assert from_root.manifest()["schema_version"] == "3.0.0"


def test_summary_cells_and_adata(tmp_path: Path) -> None:
    _make_run(tmp_path)
    run = open_run(tmp_path)
    summary = run.summary()
    assert list(summary["virus_name"]) == ["EBV", "HHV-6B"]
    assert len(run.cells()) == 3
    called = run.cells(called_only=True)
    assert list(called["barcode"]) == ["AAAC", "AAAT"]
    adata = run.adata()
    assert adata.shape == (3, 3)
    assert list(adata.var_names) == ["EBV_g", "h1", "h2"]


def test_adata_falls_back_to_the_uncorrected_matrix(tmp_path: Path) -> None:
    _make_run(tmp_path, matrix="adata.h5ad")
    assert open_run(tmp_path).adata().n_obs == 3


def test_missing_table_and_matrix_raise(tmp_path: Path) -> None:
    sample_dir = _make_run(tmp_path)
    (sample_dir / "results" / "per_cell_viral.tsv").unlink()
    (sample_dir / "kb-python" / "counts_unfiltered" / "adata_multimap.h5ad").unlink()
    run = open_run(tmp_path)
    with pytest.raises(FileNotFoundError, match="per_cell_viral.tsv"):
        run.cells()
    with pytest.raises(FileNotFoundError, match="count matrix"):
        run.adata()


def test_several_samples_need_a_name(tmp_path: Path) -> None:
    _make_run(tmp_path, "a")
    _make_run(tmp_path, "b")
    with pytest.raises(ValueError, match="sample="):
        open_run(tmp_path)
    assert open_run(tmp_path, sample="b").sample == "b"
    with pytest.raises(ValueError, match="not in run"):
        open_run(tmp_path, sample="c")


def test_unfinished_or_missing_run_is_a_value_error(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="does not exist"):
        open_run(tmp_path / "nope")
    _make_run(tmp_path)
    (tmp_path / "run_complete.json").unlink()
    with pytest.raises(ValueError, match="not a completed"):
        open_run(tmp_path)


def test_reading_never_writes(tmp_path: Path) -> None:
    _make_run(tmp_path)
    before = _digest(tmp_path)
    run = open_run(tmp_path)
    run.manifest(), run.summary(), run.cells(), run.cells(called_only=True), run.adata()
    assert _digest(tmp_path) == before


def test_open_run_accepts_dot_and_a_repeated_sample_name(tmp_path, monkeypatch):
    """E2E-OPENRUN-01: open_run(".") and open_run(sample_dir, sample=...) were refused."""
    from viralscan import ViralScanError, open_run
    from viralscan._internal.run_safety import RUN_COMPLETE, RUN_MANIFEST

    root = tmp_path / "run"
    for name in ("S1", "S2"):
        (root / name).mkdir(parents=True)
        (root / name / "config.yaml").write_text("output: x\n")
    (root / RUN_MANIFEST).write_text("{}")
    (root / RUN_COMPLETE).write_text("{}")
    assert open_run(root / "S1", sample="S1").sample == "S1"
    monkeypatch.chdir(root / "S2")
    assert open_run(".").sample == "S2"
    with pytest.raises(ViralScanError, match="sample=") as caught:
        open_run(root)
    assert isinstance(caught.value, ValueError)
    assert "--sample" not in str(caught.value)


def test_enrichment_missing_cell_types_raises_file_not_found(tmp_path: Path) -> None:
    """E2E-HRDIFF-UX-01 (P7-04b-missing): Run.enrichment raises on a missing CSV."""
    _make_run(tmp_path)
    run = open_run(tmp_path)
    with pytest.raises(FileNotFoundError, match="Cell-types file not found"):
        run.enrichment(tmp_path / "does_not_exist.csv")
