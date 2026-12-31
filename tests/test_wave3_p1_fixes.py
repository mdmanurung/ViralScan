"""Regression tests for Wave 3 Core & Science P1 fixes."""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from viralscan._internal import (
    chemistry,
    coinfection,
    enrichment,
    gene_programs,
    multimapping,
    sensitivity,
)
from viralscan._internal.runconfig import RunConfig
from viralscan._internal.scripts import cellcalling, detection, hostresponse, umap


def test_core3_neighbor_enrichment_unbiased_null_and_excludes_self_on_ties() -> None:
    """CORE-3: null mean approaches (m-1)/(N-1) and identical-coord self is never a neighbor."""
    # All coordinates identical (worst-case tie): every cell's k-1 neighbors must exclude self.
    n = 40
    m = 4
    coords = np.zeros((n, 2), dtype=float)
    labels = np.zeros(n, dtype=int)
    labels[:m] = 1
    obs, exp, _p = umap.viral_neighbor_enrichment(
        coords, labels, k=10, n_permutations=400, random_state=0
    )
    # Exact expectation when self is excluded: (m - 1) / (N - 1) = 3 / 39 ~= 0.07692
    # Buggy fixed-neighbor or self-including versions gave m / N = 0.10 or higher.
    expected_unbiased = (m - 1) / (n - 1)
    assert exp == pytest.approx(expected_unbiased, abs=0.015)
    assert obs < 0.35


def test_core4_em_cell_abundances_converges_despite_large_host_depth() -> None:
    """CORE-4: high unique host depth must not halt cell-local viral EM prematurely."""
    unique = np.array([10_000.0, 2.0, 1.0])
    global_theta = np.array([10_000.0, 100.0, 10.0])
    ec_counts = {(1, 2): 50.0}
    tight = multimapping.em_cell_abundances(
        ec_counts, unique, global_theta, prior_strength=0.0, max_iter=500, tol=1e-9
    )
    default = multimapping.em_cell_abundances(
        ec_counts, unique, global_theta, prior_strength=0.0, max_iter=500, tol=1e-4
    )
    # Active-gene convergence matches tight tolerance to < 1e-2 molecules (was >20 mol error!)
    assert np.allclose(default[1:], tight[1:], atol=1e-2)


def test_core8_cellcalling_strips_gem_suffix_and_allows_twostep_zero_overlap(
    tmp_path: Path,
) -> None:
    """CORE-8: host_cells_from_tsv/read_emptydrops_mask strip -1; empty called_cells ok on 2-step."""
    tsv = tmp_path / "ed.tsv"
    tsv.write_text(
        "barcode\ttotal\tFDR\tis_cell\nAAAC-1\t500\t0.001\tTRUE\nAAAG-1\t50\t0.9\tFALSE\n"
    )
    sets = cellcalling.host_cells_from_tsv(tsv, min_comparable_umi=200)
    assert sets["called"] == {"AAAC"} and sets["comparable"] == {"AAAC"}
    mask = cellcalling.read_emptydrops_mask(pd.Index(["AAAC", "AAAG"]), tsv)
    assert mask.tolist() == [True, False]

    res = tmp_path / "run" / "results"
    res.mkdir(parents=True)
    (res / "called_cells.tsv").write_text("barcode\n", encoding="utf-8")
    (res / "host_called_cells.tsv").write_text("barcode\nHOST1\nHOST2\n", encoding="utf-8")
    adata = ad.AnnData(
        X=sp.csr_matrix(np.array([[1.0]], dtype=np.float32)),
        obs=pd.DataFrame(index=["VIR1"]),
        var=pd.DataFrame(index=["V1"]),
    )
    loaded = cellcalling.load_called_mask(adata, RunConfig(), tmp_path / "run")
    assert loaded.tolist() == [False]


def test_core12_runconfig_overrides_recompute_kb_paths_and_reject_nan() -> None:
    """CORE-12: with_overrides refreshes derived kb_r1/kb_r2 and rejects NaN numerics."""
    base = RunConfig.from_snakemake_config(
        {
            "output": "/tmp/out",
            "index": "i",
            "transcripts": "t",
            "sample1": "r1.fq",
            "sample2": "r2.fq",
            "gtf": None,
            "fasta": None,
            "visual": False,
            "umap": False,
            "technology": "10xv3",
            "whitelist": None,
            "multimapping": True,
        }
    )
    assert base.output.endswith("/")
    assert base.kb_r1 == "r1.fq"
    twostep = base.with_overrides(host_index="/star_host")
    assert "host_filtered/R1.fastq.gz" in twostep.kb_r1
    back = twostep.with_overrides(host_index=None)
    assert back.kb_r1 == "r1.fq"

    with pytest.raises(ValueError, match="finite"):
        base.with_overrides(
            positive_control_gene="G1", positive_control_expected_molecules=float("nan")
        )
    with pytest.raises(ValueError, match="finite"):
        base.with_overrides(programme_min_umi=float("nan"))
    with pytest.raises(ValueError, match="finite"):
        base.with_overrides(hvg_min_disp=float("nan"))


def test_core13_chemistry_match_rates_dedups_multigem_and_rejects_10xv1(tmp_path: Path) -> None:
    """CORE-13: match_rates handles blank line 1 + multi-GEM duplicates; 10xv1 fails closed."""
    wl = tmp_path / "wl.txt"
    wl.write_text("\nAAACCCAAGAAACACT-1\nAAACCCAAGAAACACT-2\n", encoding="utf-8")
    rates = chemistry.match_rates([["AAACCCAAGAAACACT" + "T" * 12] * 5], {"test": str(wl)})
    assert rates[0]["test"] == 1.0  # never 2.0!

    with pytest.raises(chemistry.ChemistryError, match="10xv1"):
        chemistry.cb_umi_geometry("10xv1")


def test_sci6_betabinomial_float_rounding_and_duplicate_symbol_dedup() -> None:
    """SCI-6: near-.5 float32/64 drift does not crash; duplicate EBNA-1 symbol resolves once."""

    class _Ident:
        def virus_names(self) -> dict[str, str]:
            return {"taxid:10376": "Epstein-Barr virus"}

        def groups(self) -> dict[str, list[str]]:
            return {"taxid:10376": ["EBV_SYM_EBNA1"]}

    # k=2.5000001 vs n=2.4999999 would round to k_int=3 > n_int=2 without clamp
    assert isinstance(gene_programs.betabinomial_veto(2.5000001, 2.4999999, 0.01, 0.01, 0.05), bool)

    rows = [r for r in gene_programs.load_catalogue() if r["virus"] == "Epstein-Barr virus"]
    resolved, _ = gene_programs.resolve_markers(
        "Epstein-Barr virus",
        var_names=["EBV_SYM_EBNA1"],
        panel_form="bundled",
        catalogue=rows,
        identity=_Ident(),
        gene_symbols={"EBV_SYM_EBNA1": "EBNA-1"},
    )
    assert len([m for m in resolved if m.var_name == "EBV_SYM_EBNA1"]) == 1


def test_sci7b_sci8_coinfection_zero_margin_nan_and_sibling_group() -> None:
    """SCI-7b/SCI-8: zero-margin pairs get NaN pvalue; HHV-4 sibling_group triggers warning."""
    cells_df = pd.DataFrame(
        [
            {"barcode": "C1", "virus_name": "Epstein-Barr virus"},
            {"barcode": "C2", "virus_name": "Epstein-Barr virus"},
            {"barcode": "C1", "virus_name": "Epstein-Barr virus 2"},
        ]
    )
    # Include a third virus with 0 kallisto cells (e.g. alignment_only) -> zero margin
    pairs = coinfection.coinfection_pairs(
        cells_df,
        n_total_cells=10,
        selected_viruses=["Epstein-Barr virus", "Epstein-Barr virus 2", "Alphatorquevirus"],
        sibling_groups={"Epstein-Barr virus": "HHV-4", "Epstein-Barr virus 2": "HHV-4"},
    )
    ebv_pair = pairs[
        (pairs["virus_a"] == "Epstein-Barr virus") & (pairs["virus_b"] == "Epstein-Barr virus 2")
    ].iloc[0]
    assert bool(ebv_pair["sibling_bleed_warning"]) is True
    assert np.isfinite(ebv_pair["pvalue"]) and np.isfinite(ebv_pair["padj"])
    # Because zero-margin Alphatorquevirus pairs have NaN pvalue, EBV pair padj == pvalue (m=1)!
    assert ebv_pair["padj"] == pytest.approx(ebv_pair["pvalue"])
    zero_rows = pairs[
        (pairs["virus_a"] == "Alphatorquevirus") | (pairs["virus_b"] == "Alphatorquevirus")
    ]
    assert zero_rows["pvalue"].isna().all() and zero_rows["padj"].isna().all()


def test_sci9_sci16b_hostresponse_zero_var_evalue_and_nan_differential() -> None:
    """SCI-9 & SCI-16b: zero-var gene is not_estimable; NaN columns survive _genome_wide_differential."""
    rng = np.random.default_rng(1)
    n = 120
    depth = rng.uniform(500, 5000, size=n)
    y = rng.integers(0, 2, size=n)
    X = np.column_stack([np.ones(n), y * 2.5 + rng.normal(0, 0.5, size=n)])
    df = hostresponse._per_gene_evalues(X, ["const_gene", "real_gene"], y, depth)
    assert np.isnan(df.loc[0, "adj_OR"]) and df.loc[0, "evalue_flag"] == "not_estimable"
    assert df.loc[1, "evalue_flag"] == "robust"

    X_bad = X.copy()
    X_bad[0, 0] = np.nan
    diff = hostresponse._genome_wide_differential(X_bad, ["nan_gene", "real_gene"], y, depth)
    nan_row = diff[diff["gene"] == "nan_gene"].iloc[0]
    real_row = diff[diff["gene"] == "real_gene"].iloc[0]
    assert np.isnan(nan_row["p_value"]) and nan_row["direction"] == "none"
    assert np.isfinite(real_row["p_value"]) and real_row["p_value"] < 1e-5


def test_sci10_sci11_sci12a_detection_sparse_breadth_ambig_and_clamped_f_upper() -> None:
    """SCI-10/11/12a: sparse accession_breadth, full-index ambig fraction, f_upper <= 1.0."""
    # SCI-12a: tiny ambient pool (total_ambient=1) clamps f_upper <= 1.0
    screen = detection.soup_screen(1.0, 1.0, np.array([100.0]), 1, 2.0, 100.0)
    assert screen["ambient_viral_fraction_ub95"] <= 1.0

    # SCI-10: v2 was zeroed by host-conservative in X, but carries mixed mass in counts_host_viral_ambiguous
    adata = ad.AnnData(
        X=sp.csr_matrix(np.array([[100.0, 5.0, 0.0]], dtype=np.float32)),
        obs=pd.DataFrame(index=["C1"]),
        var=pd.DataFrame({"is_viral": [False, True, True]}, index=["H1", "V1", "V2"]),
    )
    adata.layers["counts_unique"] = sp.csr_matrix(np.array([[100.0, 5.0, 0.0]], dtype=np.float32))
    adata.layers["counts_host_viral_ambiguous"] = sp.csr_matrix(
        np.array([[0.0, 0.0, 5.0]], dtype=np.float32)
    )
    stats, _ = detection.compute_stats(
        adata,
        {"V1": 5.0},
        {"VirusX": ["V1"]},
        ["V1"],
        called_mask=np.array([True]),
        index_genes_by_virus={"VirusX": ["V1", "V2"]},
    )
    # mixed=5 (from V2), unique=5 (from V1) -> 5 / (5 + 5) = 0.5 (was 0.0 before!)
    assert stats["VirusX"]["host_viral_ambig_fraction"] == pytest.approx(0.5)


def test_sci13_enrichment_twostep_host_universe_and_zero_margin_nan(tmp_path: Path) -> None:
    """SCI-13: two-step enrichment retains uninfected host-called cells; zero-margin p is NaN."""
    # Viral matrix holds only the 2 infected B cells; 8 uninfected T/B cells are in host_called_barcodes
    adata = ad.AnnData(
        X=sp.csr_matrix(np.array([[5.0], [4.0]], dtype=np.float32)),
        obs=pd.DataFrame(index=["B1", "B2"]),
        var=pd.DataFrame(index=["V1"]),
    )
    ct_csv = tmp_path / "ct.csv"
    pd.DataFrame(
        {
            "barcode": ["B1", "B2", "B3", "B4", "T1", "T2", "T3", "T4", "T5", "T6"],
            "cell_type": ["B", "B", "B", "B", "T", "T", "T", "T", "T", "T"],
        }
    ).to_csv(ct_csv, index=False)
    cfg = RunConfig(cell_types=str(ct_csv), infected_min_molecules=2.0)
    res = enrichment.cell_type_enrichment(
        adata,
        {"VirusA": ["V1"]},
        cfg,
        host_called_barcodes=["B1", "B2", "B3", "B4", "T1", "T2", "T3", "T4", "T5", "T6"],
    )
    b_row = res[res["cell_type"] == "B"].iloc[0]
    t_row = res[res["cell_type"] == "T"].iloc[0]
    assert int(b_row["n_total"]) == 4 and int(b_row["n_infected"]) == 2
    assert int(t_row["n_total"]) == 6 and int(t_row["n_infected"]) == 0
    assert np.isfinite(b_row["padj"])

    # Zero infected cells -> NaN pvalue / padj (never 1.0 polluting BH!)
    cfg_hi = RunConfig(cell_types=str(ct_csv), infected_min_molecules=100.0)
    res_zero = enrichment.cell_type_enrichment(adata, {"VirusA": ["V1"]}, cfg_hi)
    assert res_zero["pvalue"].isna().all() and res_zero["padj"].isna().all()


def test_sci14_sensitivity_rejects_nan_capture_and_fixes_p_zero_for_threshold_gt1() -> None:
    """SCI-14: NaN capture never becomes 1.0; p_zero_at_lod95 reflects expected_observed."""
    assert sensitivity.lod95(100_000.0, capture=float("nan")) == float("inf")
    assert sensitivity.expected_viral_molecules(100_000.0, 1e-4, capture=float("nan")) == 0.0
    with pytest.raises(ValueError, match="capture must be > 0"):
        sensitivity.sensitivity_record("V", 0.0, 100_000.0, capture=float("nan"))
    assert "not estimable" in sensitivity.sensitivity_statement([], float("nan")).lower()

    rec1 = sensitivity.sensitivity_record("V", 0.0, 100_000.0, detection_threshold=1)
    rec2 = sensitivity.sensitivity_record("V", 0.0, 100_000.0, detection_threshold=2)
    assert rec1.p_zero_at_lod95 == pytest.approx(0.05, rel=1e-6)
    assert rec2.p_zero_at_lod95 == pytest.approx(0.05**2, rel=1e-5)
