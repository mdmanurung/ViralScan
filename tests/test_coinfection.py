"""Tests for single-cell viral coinfection analysis (`Run.coinfection`)."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.stats import fisher_exact

from viralscan import open_run
from viralscan._internal.coinfection import (
    CELL_COLUMNS,
    PAIR_COLUMNS,
    coinfection_cells,
    coinfection_pairs,
)


def _make_coinfection_run(root: Path, sample: str = "pel") -> Path:
    """Build a BC-1 PEL-style completed run with dual KSHV+EBV, EBV-2 bleed, and SV40 contaminant."""
    sample_dir = root / sample
    res = sample_dir / "results"
    res.mkdir(parents=True)
    (sample_dir / "config.yaml").write_text("output: x\n", encoding="utf-8")
    (root / "run_manifest.json").write_text(
        json.dumps({"schema_version": "3.0.0", "modality": "scrna"}), encoding="utf-8"
    )
    (root / "run_complete.json").write_text("{}", encoding="utf-8")

    # 20 called cells: C01..C20
    called = [f"C{i:02d}" for i in range(1, 21)]
    (res / "called_cells.tsv").write_text("barcode\n" + "\n".join(called) + "\n", encoding="utf-8")

    pd.DataFrame(
        [
            {
                "virus_name": "Human herpesvirus 8",
                "role": "virus",
                "detected": True,
                "n_called_cells": 20,
                "n_barcodes": 25,
                "sibling_crossmap_note": "",
            },
            {
                "virus_name": "Epstein-Barr virus",
                "role": "virus",
                "detected": True,
                "n_called_cells": 20,
                "n_barcodes": 25,
                "sibling_crossmap_note": "",
            },
            {
                "virus_name": "Epstein-Barr virus 2",
                "role": "virus",
                "detected": True,
                "n_called_cells": 20,
                "n_barcodes": 25,
                "sibling_crossmap_note": "possible_em_bleed: 214:1 ratio vs Epstein-Barr virus",
            },
            {
                "virus_name": "Betapolyomavirus macacae",
                "role": "contaminant",
                "detected": True,
                "n_called_cells": 20,
                "n_barcodes": 25,
                "sibling_crossmap_note": "",
            },
            {
                "virus_name": "Human herpesvirus 6b",
                "role": "virus",
                "detected": False,
                "n_called_cells": 20,
                "n_barcodes": 25,
                "sibling_crossmap_note": "",
            },
        ]
    ).to_csv(res / "viral_summary.tsv", sep="\t", index=False)

    # KSHV in C01..C12 (12 cells), EBV in C01..C06 (6 cells, 100% coinfected with KSHV)
    # EBV-2 bleed in C01..C02, SV40 contaminant in C01..C10, undetected HHV-6B in C15,
    # plus 1 uncalled barcode U01 carrying both KSHV and EBV.
    per_cell_rows = []
    for bc in called[:12]:
        per_cell_rows.append(
            {
                "barcode": bc,
                "virus_name": "Human herpesvirus 8",
                "viral_molecules_total_est": 50.0,
                "molecules_total_est": 500.0,
                "viral_fraction": 0.1,
                "is_called_cell": True,
            }
        )
    for bc in called[:6]:
        per_cell_rows.append(
            {
                "barcode": bc,
                "virus_name": "Epstein-Barr virus",
                "viral_molecules_total_est": 10.0,
                "molecules_total_est": 500.0,
                "viral_fraction": 0.02,
                "is_called_cell": True,
            }
        )
    for bc in called[:2]:
        per_cell_rows.append(
            {
                "barcode": bc,
                "virus_name": "Epstein-Barr virus 2",
                "viral_molecules_total_est": 2.0,
                "molecules_total_est": 500.0,
                "viral_fraction": 0.004,
                "is_called_cell": True,
            }
        )
    for bc in called[:10]:
        per_cell_rows.append(
            {
                "barcode": bc,
                "virus_name": "Betapolyomavirus macacae",
                "viral_molecules_total_est": 5.0,
                "molecules_total_est": 500.0,
                "viral_fraction": 0.01,
                "is_called_cell": True,
            }
        )
    per_cell_rows.append(
        {
            "barcode": "C15",
            "virus_name": "Human herpesvirus 6b",
            "viral_molecules_total_est": 2.0,
            "molecules_total_est": 400.0,
            "viral_fraction": 0.005,
            "is_called_cell": True,
        }
    )
    for virus in ("Human herpesvirus 8", "Epstein-Barr virus"):
        per_cell_rows.append(
            {
                "barcode": "U01",
                "virus_name": virus,
                "viral_molecules_total_est": 3.0,
                "molecules_total_est": 10.0,
                "viral_fraction": 0.3,
                "is_called_cell": False,
            }
        )
    pd.DataFrame(per_cell_rows).to_csv(res / "per_cell_viral.tsv", sep="\t", index=False)
    return sample_dir


def _tree_digests(path: Path) -> dict[str, str]:
    return {
        str(p.relative_to(path)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(path.rglob("*"))
        if p.is_file()
    }


def test_run_coinfection_pairs_filters_bleed_and_contaminants_by_default(tmp_path: Path) -> None:
    _make_coinfection_run(tmp_path)
    run = open_run(tmp_path)
    pairs = run.coinfection()

    assert list(pairs.columns) == PAIR_COLUMNS
    assert len(pairs) == 1
    row = pairs.iloc[0]
    assert row["virus_a"] == "Epstein-Barr virus"
    assert row["virus_b"] == "Human herpesvirus 8"
    assert row["n_coinfected"] == 6
    assert row["n_a"] == 6
    assert row["n_b"] == 12
    assert row["n_total"] == 20
    assert row["pct_a_with_b"] == pytest.approx(100.0)
    assert row["pct_b_with_a"] == pytest.approx(50.0)
    assert row["jaccard"] == pytest.approx(6 / 12)
    assert row["expected_coinfected"] == pytest.approx((6 * 12) / 20)
    exp_or, exp_p = fisher_exact([[6, 0], [6, 8]], alternative="two-sided")
    assert row["OR"] == pytest.approx(exp_or)
    assert row["pvalue"] == pytest.approx(exp_p)
    assert row["padj"] == pytest.approx(exp_p)
    assert bool(row["sibling_bleed_warning"]) is False
    assert bool(row["same_genus"]) is False  # Lymphocryptovirus vs Rhadinovirus
    assert bool(row["same_family"]) is True  # both Orthoherpesviridae


def test_coinfection_same_genus_flags_simplexvirus_crossmatch_and_respects_identity(
    tmp_path: Path,
) -> None:
    """HSV-1 + Macacine alphaherpesvirus 1 are both Simplexvirus and must set same_genus=True."""
    rows = [
        {"barcode": "C1", "virus_name": "Human herpesvirus 1"},
        {"barcode": "C1", "virus_name": "Macacine alphaherpesvirus 1"},
        {"barcode": "C2", "virus_name": "Human herpesvirus 1"},
        {"barcode": "C2", "virus_name": "Ebolavirus"},
    ]
    pairs = coinfection_pairs(pd.DataFrame(rows), n_total_cells=10)
    hsv_mac = pairs[
        (pairs["virus_a"] == "Human herpesvirus 1")
        & (pairs["virus_b"] == "Macacine alphaherpesvirus 1")
    ].iloc[0]
    assert bool(hsv_mac["same_genus"]) is True
    assert bool(hsv_mac["same_family"]) is True

    ebola_hsv = pairs[
        (pairs["virus_a"] == "Ebolavirus") & (pairs["virus_b"] == "Human herpesvirus 1")
    ].iloc[0]
    assert bool(ebola_hsv["same_genus"]) is False
    assert bool(ebola_hsv["same_family"]) is False

    # Run-level results/virus_identity.tsv overlays packaged taxonomy cleanly.
    sample_dir = _make_coinfection_run(tmp_path)
    pd.DataFrame(
        [
            {
                "gene_id": "G1",
                "virus_name": "Epstein-Barr virus",
                "genus": "CustomGenus",
                "family": "CustomFamily",
            },
            {
                "gene_id": "G2",
                "virus_name": "Human herpesvirus 8",
                "genus": "CustomGenus",
                "family": "CustomFamily",
            },
        ]
    ).to_csv(sample_dir / "results" / "virus_identity.tsv", sep="\t", index=False)
    custom_pairs = open_run(tmp_path).coinfection()
    assert bool(custom_pairs.iloc[0]["same_genus"]) is True
    assert bool(custom_pairs.iloc[0]["same_family"]) is True


def test_run_coinfection_opt_in_bleed_and_contaminant_flags(tmp_path: Path) -> None:
    _make_coinfection_run(tmp_path)
    run = open_run(tmp_path)

    with_bleed = run.coinfection(exclude_bleed=False)
    assert len(with_bleed) == 3  # EBV, EBV-2, KSHV -> 3 pairs
    ebv2_rows = with_bleed[
        (with_bleed["virus_a"] == "Epstein-Barr virus 2")
        | (with_bleed["virus_b"] == "Epstein-Barr virus 2")
    ]
    assert len(ebv2_rows) == 2
    assert ebv2_rows["sibling_bleed_warning"].all()

    with_contam = run.coinfection(exclude_contaminants=False)
    assert "Betapolyomavirus macacae" in set(with_contam["virus_a"]) | set(with_contam["virus_b"])


def test_run_coinfection_cells_view_and_called_only_toggle(tmp_path: Path) -> None:
    _make_coinfection_run(tmp_path)
    run = open_run(tmp_path)

    cells_called = run.coinfection(kind="cells")
    assert list(cells_called.columns) == CELL_COLUMNS
    assert len(cells_called) == 6
    assert list(cells_called["barcode"]) == ["C01", "C02", "C03", "C04", "C05", "C06"]
    assert set(cells_called["viruses"]) == {"Epstein-Barr virus;Human herpesvirus 8"}
    assert set(cells_called["total_viral_molecules"]) == {60.0}
    assert cells_called["is_called_cell"].all()

    cells_all = run.coinfection(kind="cells", called_only=False)
    assert len(cells_all) == 7
    assert "U01" in set(cells_all["barcode"])

    triple = run.coinfection(kind="cells", exclude_bleed=False, min_viruses=3)
    assert list(triple["barcode"]) == ["C01", "C02"]
    assert set(triple["n_viruses"]) == {3}


def test_run_coinfection_write_preserves_results_directory(tmp_path: Path) -> None:
    sample_dir = _make_coinfection_run(tmp_path)
    before = _tree_digests(sample_dir / "results")
    run = open_run(tmp_path)

    pairs = run.coinfection(write=True)
    cells = run.coinfection(kind="cells", write=True)

    assert _tree_digests(sample_dir / "results") == before
    pairs_out = sample_dir / "posthoc" / "coinfection" / "coinfection_pairs.tsv"
    cells_out = sample_dir / "posthoc" / "coinfection" / "coinfection_cells.tsv"
    assert pairs_out.is_file()
    assert cells_out.is_file()
    assert len(pd.read_csv(pairs_out, sep="\t")) == len(pairs)
    assert len(pd.read_csv(cells_out, sep="\t")) == len(cells)


def test_run_coinfection_falls_back_to_summary_n_called_cells(tmp_path: Path) -> None:
    sample_dir = _make_coinfection_run(tmp_path)
    (sample_dir / "results" / "called_cells.tsv").unlink()
    run = open_run(tmp_path)
    pairs = run.coinfection()
    assert pairs.iloc[0]["n_total"] == 20


def test_coinfection_pairs_detects_mutual_exclusion_and_sibling_pairs() -> None:
    # 40 total cells: Virus A in cells 0..19, Virus B in cells 20..39 -> 0 overlap (OR = 0).
    rows = [{"barcode": f"B{i}", "virus_name": "Human herpesvirus 6A"} for i in range(20)] + [
        {"barcode": f"B{i}", "virus_name": "Human herpesvirus 6b"} for i in range(20, 40)
    ]
    df = coinfection_pairs(pd.DataFrame(rows), n_total_cells=40)
    assert len(df) == 1
    row = df.iloc[0]
    assert row["n_coinfected"] == 0
    assert row["OR"] == 0.0
    assert row["pvalue"] < 1e-10
    assert bool(row["sibling_bleed_warning"]) is True  # SIBLING_VIRUS_PAIRS match


def test_coinfection_edge_cases_and_validation(tmp_path: Path) -> None:
    # Empty / single-virus returns empty DataFrames with canonical columns.
    empty_pairs = coinfection_pairs(
        pd.DataFrame({"barcode": ["C1"], "virus_name": ["EBV"]}), n_total_cells=10
    )
    assert empty_pairs.empty and list(empty_pairs.columns) == PAIR_COLUMNS

    empty_cells = coinfection_cells(pd.DataFrame(columns=["barcode", "virus_name"]))
    assert empty_cells.empty and list(empty_cells.columns) == CELL_COLUMNS

    # Denominator missing -> overlap works, stats are NaN.
    no_denom = coinfection_pairs(
        pd.DataFrame({"barcode": ["C1", "C1", "C2"], "virus_name": ["A", "B", "A"]}),
        n_total_cells=None,
    )
    assert no_denom.iloc[0]["n_coinfected"] == 1
    assert np.isnan(no_denom.iloc[0]["pvalue"])
    assert np.isnan(no_denom.iloc[0]["padj"])

    # Denominator smaller than union fails loudly.
    with pytest.raises(ValueError, match="smaller than union"):
        coinfection_pairs(
            pd.DataFrame({"barcode": ["C1", "C2", "C3"], "virus_name": ["A", "A", "B"]}),
            n_total_cells=2,
        )

    # Invalid kind / min_viruses raise ValueError.
    _make_coinfection_run(tmp_path)
    run = open_run(tmp_path)
    with pytest.raises(ValueError, match="Unknown coinfection kind"):
        run.coinfection(kind="bogus")
    with pytest.raises(ValueError, match="min_viruses"):
        coinfection_cells(pd.DataFrame({"barcode": ["C1"], "virus_name": ["A"]}), min_viruses=0)


def test_coinfection_pairs_flags_hbv_and_hcv_genotype_splits_as_sibling_bleed() -> None:
    """Audit Findings #2 & #7: split HBV/HCV genotype calls set sibling_bleed_warning=True."""
    rows = (
        [{"barcode": f"B{i}", "virus_name": "Hepatitis B virus"} for i in range(10)]
        + [{"barcode": f"B{i}", "virus_name": "Hepatitis B virus genotype B"} for i in range(10)]
        + [{"barcode": f"B{i}", "virus_name": "HBV genotype A1"} for i in range(5)]
        + [{"barcode": f"B{i}", "virus_name": "Hepatitis C virus"} for i in range(10, 20)]
        + [
            {"barcode": f"B{i}", "virus_name": "Hepatitis C virus genotype 2"}
            for i in range(10, 20)
        ]
        + [
            {"barcode": f"B{i}", "virus_name": "Hepatitis C virus genotype 3"}
            for i in range(10, 16)
        ]
    )
    df = coinfection_pairs(pd.DataFrame(rows), n_total_cells=40)
    by_pair = {frozenset((r["virus_a"], r["virus_b"])): r for _, r in df.iterrows()}

    assert (
        bool(
            by_pair[frozenset(("Hepatitis B virus", "Hepatitis B virus genotype B"))][
                "sibling_bleed_warning"
            ]
        )
        is True
    )
    assert (
        bool(by_pair[frozenset(("Hepatitis B virus", "HBV genotype A1"))]["sibling_bleed_warning"])
        is True
    )
    assert (
        bool(
            by_pair[frozenset(("Hepatitis C virus", "Hepatitis C virus genotype 2"))][
                "sibling_bleed_warning"
            ]
        )
        is True
    )
    assert (
        bool(
            by_pair[frozenset(("Hepatitis C virus genotype 2", "Hepatitis C virus genotype 3"))][
                "sibling_bleed_warning"
            ]
        )
        is True
    )
    # Distinct species pair (HBV vs HCV) must NOT be flagged as sibling bleed.
    assert (
        bool(
            by_pair[frozenset(("Hepatitis B virus", "Hepatitis C virus genotype 2"))][
                "sibling_bleed_warning"
            ]
        )
        is False
    )
