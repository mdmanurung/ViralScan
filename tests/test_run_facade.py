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


def test_list_samples_and_open_runs(tmp_path: Path) -> None:
    from viralscan import RunOpenError, list_samples, open_runs

    _make_run(tmp_path, "s2")
    _make_run(tmp_path, "s1")
    assert list_samples(tmp_path) == ["s1", "s2"]
    assert list_samples(tmp_path / "s2") == ["s2"]
    runs = open_runs(tmp_path)
    assert list(runs.keys()) == ["s1", "s2"]
    assert runs["s1"].sample == "s1"

    with pytest.raises(RunOpenError, match="does not exist"):
        list_samples(tmp_path / "missing")
    (tmp_path / "run_complete.json").unlink()
    with pytest.raises(RunOpenError, match="not a completed"):
        list_samples(tmp_path)

    empty = tmp_path / "empty_run"
    empty.mkdir()
    (empty / "run_manifest.json").write_text("{}")
    (empty / "run_complete.json").write_text("{}")
    with pytest.raises(RunOpenError, match="No sample directories"):
        list_samples(empty)


def test_primary_and_posthoc_readers_are_read_only(tmp_path: Path) -> None:
    sample_dir = _make_run(tmp_path, "S1")
    res = sample_dir / "results"
    for name, col, val in (
        ("sensitivity.tsv", "lod95_molecules", 5.0),
        ("multimap_evidence.tsv", "molecules_unique", 12),
        ("count_audit.tsv", "input_molecules", 20),
        ("virus_identity.tsv", "virus_name", "EBV"),
        ("called_cells.tsv", "barcode", "AAAC"),
    ):
        pd.DataFrame({col: [val]}).to_csv(res / name, sep="\t", index=False)

    # Programs: flat posthoc/programs/ wins over legacy results/ and inline results/.
    prog_flat = sample_dir / "posthoc" / "programs"
    prog_legacy = prog_flat / "results"
    prog_legacy.mkdir(parents=True)
    pd.DataFrame({"state": ["inline"]}).to_csv(
        res / "gene_program_summary.tsv", sep="\t", index=False
    )
    pd.DataFrame({"state": ["legacy"]}).to_csv(
        prog_legacy / "gene_program_summary.tsv", sep="\t", index=False
    )
    pd.DataFrame({"state": ["flat"]}).to_csv(
        prog_flat / "gene_program_summary.tsv", sep="\t", index=False
    )
    pd.DataFrame({"barcode": ["AAAC"], "state": ["latent"]}).to_csv(
        prog_flat / "gene_program_cells.tsv", sep="\t", index=False
    )
    ext_prog = tmp_path / "ext_prog"
    (ext_prog / "results").mkdir(parents=True)
    pd.DataFrame({"state": ["external"]}).to_csv(
        ext_prog / "results" / "gene_program_summary.tsv", sep="\t", index=False
    )

    # Host response: posthoc/hostresponse/ with slugged virus names.
    hr_dir = sample_dir / "posthoc" / "hostresponse"
    hr_dir.mkdir(parents=True)
    pd.DataFrame({"virus": ["Epstein-Barr virus"], "status": ["ok"]}).to_csv(
        hr_dir / "hostresponse_status.tsv", sep="\t", index=False
    )
    (hr_dir / "hostresponse_manifest.json").write_text(json.dumps({"schema_version": 1}))
    pd.DataFrame({"auc": [0.85]}).to_csv(
        hr_dir / "Epstein-Barr_virus_cv_summary.tsv", sep="\t", index=False
    )
    pd.DataFrame({"gene": ["ISG15"], "coef": [1.2]}).to_csv(
        hr_dir / "Epstein-Barr_virus_differential.csv", index=False
    )

    # Discovery + translated + evidence.
    disc_dir = sample_dir / "posthoc" / "discovery"
    disc_dir.mkdir(parents=True)
    for fname, col, val in (
        ("candidates.tsv", "taxid", 10376),
        ("candidate_states.tsv", "state", "supported"),
        ("taxonomy.tsv", "name", "EBV"),
        ("evidence.tsv", "reads", 10),
    ):
        pd.DataFrame({col: [val]}).to_csv(disc_dir / fname, sep="\t", index=False)

    tr_dir = sample_dir / "posthoc" / "translated"
    tr_dir.mkdir(parents=True)
    (tr_dir / "summary.cells.json").write_text(json.dumps({"scope": "cells", "total": 4}))
    (tr_dir / "summary.all.json").write_text(json.dumps({"scope": "all", "total": 9}))

    ev_slug_dir = sample_dir / "posthoc" / "evidence" / "Epstein-Barr_virus"
    ev_slug_dir.mkdir(parents=True)
    pd.DataFrame({"flag": ["supported"]}).to_csv(
        ev_slug_dir / "interpretation_flags.tsv", sep="\t", index=False
    )
    ev_ext_dir = tmp_path / "ext_ev"
    ev_ext_dir.mkdir()
    pd.DataFrame({"flag": ["external"]}).to_csv(
        ev_ext_dir / "interpretation_flags.tsv", sep="\t", index=False
    )

    before = _digest(tmp_path)
    run = open_run(tmp_path)

    assert run.sensitivity()["lod95_molecules"].tolist() == [5.0]
    assert run.multimap_evidence()["molecules_unique"].tolist() == [12]
    assert run.count_audit()["input_molecules"].tolist() == [20]
    assert run.virus_identity()["virus_name"].tolist() == ["EBV"]
    assert run.called_cells()["barcode"].tolist() == ["AAAC"]

    assert run.programs()["state"].tolist() == ["flat"]
    assert run.programs(per_cell=True)["state"].tolist() == ["latent"]
    assert run.programs(output=ext_prog)["state"].tolist() == ["external"]

    assert run.host_response()["status"].tolist() == ["ok"]
    assert run.host_response(kind="manifest") == {"schema_version": 1}
    assert run.host_response(kind="cv_summary", virus="Epstein-Barr virus")["auc"].tolist() == [
        0.85
    ]
    assert run.host_response(kind="differential", virus="Epstein-Barr virus")["gene"].tolist() == [
        "ISG15"
    ]
    with pytest.raises(ValueError, match="Unknown host_response kind"):
        run.host_response(kind="bogus")
    with pytest.raises(ValueError, match="virus= is required"):
        run.host_response(kind="cv_summary")

    assert run.discovery()["taxid"].tolist() == [10376]
    assert run.discovery(kind="states")["state"].tolist() == ["supported"]
    assert run.discovery(kind="taxonomy")["name"].tolist() == ["EBV"]
    assert run.discovery(kind="evidence")["reads"].tolist() == [10]
    with pytest.raises(ValueError, match="Unknown discovery kind"):
        run.discovery(kind="bogus")

    assert run.translated(called_only=True)["scope"] == "cells"
    assert run.translated(called_only=False)["scope"] == "all"

    assert run.evidence("Epstein-Barr virus")["flag"].tolist() == ["supported"]
    assert run.evidence("Epstein-Barr_virus")["flag"].tolist() == ["supported"]
    assert run.evidence("EBV", output=ev_ext_dir)["flag"].tolist() == ["external"]

    assert _digest(tmp_path) == before


def test_programs_and_host_response_fallbacks(tmp_path: Path) -> None:
    sample_dir = _make_run(tmp_path, "S1")
    res = sample_dir / "results"
    pd.DataFrame({"state": ["inline"]}).to_csv(
        res / "gene_program_summary.tsv", sep="\t", index=False
    )
    hr_inline = res / "hostresponse"
    hr_inline.mkdir()
    pd.DataFrame({"status": ["inline"]}).to_csv(
        hr_inline / "hostresponse_status.tsv", sep="\t", index=False
    )

    run = open_run(tmp_path)
    assert run.programs()["state"].tolist() == ["inline"]
    assert run.host_response()["status"].tolist() == ["inline"]

    prog_legacy = sample_dir / "posthoc" / "programs" / "results"
    prog_legacy.mkdir(parents=True)
    pd.DataFrame({"state": ["legacy"]}).to_csv(
        prog_legacy / "gene_program_summary.tsv", sep="\t", index=False
    )
    assert run.programs()["state"].tolist() == ["legacy"]


def test_discover_defaults_centralized_and_match_parser() -> None:
    from viralscan._internal.cli.parsers import build_parser
    from viralscan._internal.defaults import DEFAULTS

    assert DEFAULTS["discover_confidence"] == 0.05
    assert DEFAULTS["discover_minimum_hit_groups"] == 4
    args = build_parser().parse_args(["discover", "run", "--run-dir", "r", "--kraken2-db", "db"])
    assert args.confidence == DEFAULTS["discover_confidence"]
    assert args.minimum_hit_groups == DEFAULTS["discover_minimum_hit_groups"]


def test_alignment_only_rows_blank_detected_cell(tmp_path: Path) -> None:
    # api-1: anello_align writes a blank `detected` for alignment-only rows.
    sample_dir = _make_run(tmp_path)
    (sample_dir / "results" / "viral_summary.tsv").write_text(
        "virus_name\tdetected\tdetection_source\nEBV_g\tTrue\tkallisto\n"
        "TTV_g\t\talignment_only\nHHV\tFalse\tkallisto\n"
    )
    (sample_dir / "results" / "viral_summary_core.tsv").write_text(
        "virus_name\tdetected\nEBV_g\tTrue\nTTV_g\t\nHHV\tFalse\n"
    )
    ct_csv = tmp_path / "cell_types.csv"
    pd.DataFrame({"barcode": ["AAAC", "AAAG", "AAAT"], "cell_type": ["B", "T", "T"]}).to_csv(
        ct_csv, index=False
    )
    run = open_run(tmp_path)
    assert list(run.detected()["virus_name"]) == ["EBV_g", "TTV_g"]
    assert list(run.detected(core=False)["virus_name"]) == ["EBV_g", "TTV_g"]
    run.enrichment(ct_csv)  # raised ValueError("Invalid detected value 'nan'")
