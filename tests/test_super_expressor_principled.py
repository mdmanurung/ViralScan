"""Tests for principled statistical super-expressor calling and detection.py integration."""

from __future__ import annotations

import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from viralscan._internal.runconfig import RunConfig
from viralscan._internal.scripts import detection as d
from viralscan._internal.super_expressor import (
    call_super_expressors,
    gini_coefficient,
    top_fraction_viral_share,
)


def test_recovers_shallow_real_super_expressor_below_10_umi() -> None:
    """Under-sequenced 8-UMI super-expressor (Lareau in-vivo case) passes principled calling."""
    n = 1000
    host = np.full(n, 2000.0)
    viral = np.zeros(n)
    host[0] = 400.0
    viral[0] = 8.0  # < 10 UMI hardcoded cutoff, but 1.96% viral fraction vs 1e-5 ambient
    res = call_super_expressors(viral, host, ambient_viral_fraction_ub95=1e-5)
    assert res.se_method == "statistical"
    assert res.null_basis == "empty_droplet_ambient_ub95"
    assert bool(res.is_super_expressor[0]) is True
    assert res.n_super_expressors == 1
    assert res.viral_gini is not None and res.viral_gini > 0.99
    assert res.top_1pct_viral_share == 1.0


def test_rejects_high_ambient_soup_cell_above_10_umi() -> None:
    """Deep cell with 15 ambient viral UMIs in a 1% soup library is rejected despite >= 10."""
    n = 500
    host = np.full(n, 5000.0)
    viral = np.full(n, 15.0)
    # Empty-droplet ambient rate f_U = 0.01 -> expected soup ~ 50.5 UMIs per 5k-UMI cell
    res = call_super_expressors(viral, host, ambient_viral_fraction_ub95=0.01)
    assert res.se_method == "statistical"
    assert res.n_super_expressors == 0


def test_bimodal_latent_plus_lytic_separates_upper_mode() -> None:
    """Bimodal positive population separates latent low-level cells from lytic burst cells."""
    rng = np.random.default_rng(42)
    n_neg = 400
    n_latent = 120
    n_lytic = 25
    host = np.concatenate(
        [
            rng.uniform(2000, 4000, size=n_neg),
            rng.uniform(2000, 4000, size=n_latent),
            rng.uniform(1500, 3500, size=n_lytic),
        ]
    )
    # Latent: ~0.2% viral (~5-9 UMIs); Lytic: ~15% viral (~300-600 UMIs)
    viral = np.concatenate(
        [
            np.zeros(n_neg),
            rng.integers(5, 10, size=n_latent).astype(float),
            rng.integers(300, 700, size=n_lytic).astype(float),
        ]
    )
    res = call_super_expressors(viral, host, ambient_viral_fraction_ub95=1e-5)
    assert res.regime == "bimodal"
    assert res.delta_bic is not None and res.delta_bic > 10.0
    # Every lytic cell is called; latent cells are separated out by Gate 2
    assert int(res.is_super_expressor[-n_lytic:].sum()) == n_lytic
    assert int(res.is_super_expressor[n_neg : n_neg + n_latent].sum()) == 0


def test_unimodal_high_prevalence_culture_keeps_all_real_cells() -> None:
    """Uniformly lytic culture (50% infected, unimodal positive) does not force a fake split."""
    rng = np.random.default_rng(7)
    host = np.full(200, 2000.0)
    viral = np.concatenate(
        [np.zeros(100), rng.normal(loc=250.0, scale=25.0, size=100).clip(min=100.0)]
    )
    res = call_super_expressors(viral, host, ambient_viral_fraction_ub95=5e-4)
    assert res.regime == "unimodal"
    assert res.n_super_expressors == 100


def test_multigene_unique_breadth_rejects_single_gene_bleed() -> None:
    """For multi-gene viruses, single-gene unique spikes are rejected by Gate 3."""
    host = np.full(100, 2000.0)
    viral = np.zeros(100)
    n_genes = np.zeros(100)
    viral[0], n_genes[0] = 50.0, 1.0  # single-gene spike (e.g. homology bleed)
    viral[1], n_genes[1] = 50.0, 4.0  # true multi-gene expression
    res = call_super_expressors(
        viral,
        host,
        ambient_viral_fraction_ub95=1e-5,
        n_unique_genes=n_genes,
        n_indexed_genes=10,
    )
    assert bool(res.is_super_expressor[0]) is False
    assert bool(res.is_super_expressor[1]) is True
    assert res.n_super_expressors == 1


def test_missing_host_depth_uses_transparent_threshold_fallback() -> None:
    viral = np.array([15.0, 8.0, 0.0])
    res = call_super_expressors(viral, None, se_threshold=10.0)
    assert res.se_method == "threshold_fallback"
    assert res.null_basis == "threshold_fallback"
    assert res.n_super_expressors == 1
    assert res.is_super_expressor.tolist() == [True, False, False]


def test_gini_and_top_share_edge_cases() -> None:
    assert gini_coefficient(np.zeros(10)) is None
    assert gini_coefficient(np.ones(100)) == 0.0
    spike = np.zeros(100)
    spike[0] = 500.0
    g = gini_coefficient(spike)
    assert g is not None and abs(g - 0.99) < 1e-6
    assert top_fraction_viral_share(spike, 0.01) == 1.0


def test_detection_super_expressor_writes_principled_columns_and_uncalled_audit(
    tmp_path: Path,
) -> None:
    """Integration with detection.super_expressor: TSV/JSON schema + uncalled dying-cell audit."""
    # 50 called cells (1 real 8-UMI multi-gene super-expressor) + 1 uncalled dying 50-UMI barcode
    n_called = 50
    x = np.zeros((n_called + 1, 3), dtype=float)
    x[:n_called, 0] = 2000.0  # host
    x[0, 0] = 400.0
    x[0, 1] = 4.0  # virus gene 1
    x[0, 2] = 4.0  # virus gene 2 (total 8 < 10)
    x[n_called, 0] = 20.0  # low-host dying/uncalled cell
    x[n_called, 1] = 30.0
    x[n_called, 2] = 20.0  # 50 viral UMIs in uncalled barcode

    adata = ad.AnnData(sparse.csr_matrix(x))
    adata.var_names = ["HOST1", "VIR_G1", "VIR_G2"]
    adata.obs_names = [f"BC{i}" for i in range(n_called + 1)]
    adata.layers["counts_unique"] = adata.X.copy()
    called = np.array([True] * n_called + [False])
    host_mask = np.array([True, False, False])

    d.super_expressor(
        adata,
        "HHV6B",
        ["VIR_G1", "VIR_G2"],
        tmp_path,
        RunConfig(),
        host_gene_mask=host_mask,
        called_mask=called,
        ambient_viral_fraction_ub95=1e-5,
    )
    stem = tmp_path / "results" / "superexpressor" / "SuperExpressor_HHV6B"
    tsv = pd.read_csv(str(stem) + ".tsv", sep="\t")
    meta = json.loads((Path(str(stem) + ".json")).read_text())

    assert meta["se_method"] == "statistical"
    assert meta["se_null_basis"] == "empty_droplet_ambient_ub95"
    assert meta["n_high_burden"] == 0  # legacy >= 10 cutoff missed the 8-UMI cell
    assert meta["n_super_expressors"] == 1  # principled statistical test recovered it
    assert meta["n_uncalled_high_burden"] == 1  # flags the dying 50-UMI barcode in ~called_mask
    assert meta["max_uncalled_viral_molecules"] == 50.0
    assert bool(tsv.loc[tsv["barcode"] == "BC0", "is_super_expressor"].iloc[0]) is True
    assert int(tsv.loc[tsv["barcode"] == "BC0", "n_unique_viral_genes"].iloc[0]) == 2
    assert (tmp_path / "plots" / "SuperExpressor_HHV6B.png").is_file()
