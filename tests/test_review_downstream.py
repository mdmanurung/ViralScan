"""Review 2026-12-24, downstream unit: crash guards and log lines (no value changes)."""

import logging
import sys
import types

import anndata as ad
import numpy as np
import pytest
import scipy.sparse as sp

from viralscan._internal.gene_programs import EVIDENCE_LAYER, Marker, load_catalogue
from viralscan._internal.scripts import hostresponse as hr
from viralscan._internal.scripts.gene_programs import _marker_matrix, run_one
from viralscan._internal.scripts.umap import host_only_pca

from .test_hostresponse import _make_host_adata, _make_virus_adata


def _msgs(caplog):
    return [r.getMessage() for r in caplog.records if r.levelno >= logging.WARNING]


# downstream-3 ----------------------------------------------------------------
def test_log1p_only_host_warns_about_depth(caplog):
    caplog.set_level(logging.WARNING, logger="viralscan")
    host = _make_host_adata(raw=False)
    host.uns["log1p"] = {}
    hr._detect_and_normalize(host)
    assert any("X_log1p_not_raw" in m and "library size" in m for m in _msgs(caplog))


# downstream-15 ---------------------------------------------------------------
def test_hvg_fallback_is_logged(caplog, monkeypatch):
    caplog.set_level(logging.WARNING, logger="viralscan")

    def boom(*a, **k):
        raise ValueError("bin edges")

    monkeypatch.setattr(hr.sc.pp, "highly_variable_genes", boom)
    mask = hr._hvg_mask(np.ones((10, 5), dtype=np.float32))
    assert mask.all()
    assert any("all genes" in m and "HVG" in m for m in _msgs(caplog))


# downstream-7 ----------------------------------------------------------------
def test_forced_gmm_accept_is_logged(caplog, monkeypatch):
    from sklearn.mixture import GaussianMixture

    from viralscan._internal import scautoqc

    fake = types.ModuleType("sctk")
    fake._pipeline = types.SimpleNamespace(GaussianMixture=GaussianMixture)
    monkeypatch.setitem(sys.modules, "sctk", fake)
    monkeypatch.setitem(sys.modules, "sctk._pipeline", fake._pipeline)
    scautoqc._patch_sctk_gmm()
    caplog.set_level(logging.WARNING, logger="viralscan")
    x = np.random.default_rng(0).normal(size=(40, 2))
    gmm = fake._pipeline.GaussianMixture(n_components=2, max_iter=1, random_state=0)
    gmm.fit(x, warm_start=True)
    assert gmm.converged_
    assert any("accepted" in m and "GMM" in m for m in _msgs(caplog))


# downstream-12 ---------------------------------------------------------------
def test_host_only_pca_caps_components_at_cell_count():
    rng = np.random.default_rng(0)
    n_cells, n_genes = 30, 200
    x = sp.csr_matrix(rng.poisson(3, size=(n_cells, n_genes)).astype(np.float32))
    adata = ad.AnnData(x)
    adata.var_names = [f"g{i}" for i in range(n_genes)]
    coords, hvgs = host_only_pca(adata, [], 0.0125, 10, -10)
    assert coords is None or coords.shape[1] < n_cells


# downstream-16 ---------------------------------------------------------------
def test_marker_matrix_accepts_dense_layers():
    dense = np.array([[3.0, 1.0], [0.0, 2.0]], dtype=np.float32)
    data = ad.AnnData(dense.copy())
    data.var_names = ["a", "b"]
    data.layers[EVIDENCE_LAYER] = dense.copy()
    unique, selected = _marker_matrix(data, [Marker("b", "productive", "g", True, True)])
    assert unique.toarray().tolist() == [[1.0], [2.0]]
    assert selected.toarray().tolist() == [[1.0], [2.0]]


# downstream-10 --------------------------------------------------------------
def test_veto_marker_outside_virus_gene_group_gets_clear_error(monkeypatch):
    from viralscan._internal.gene_programs import VetoSetting
    from viralscan._internal.scripts import gene_programs as gp

    virus = "Human herpesvirus 8"
    catalogue = load_catalogue()
    ids = [r["gene_id_bundled"] for r in catalogue if r["virus"] == virus]
    dense = np.full((1, len(ids)), 3.0, dtype=np.float32)
    x = sp.csr_matrix(dense)
    adata = ad.AnnData(x)
    adata.var_names = ids
    adata.obs_names = ["c1"]
    adata.layers[EVIDENCE_LAYER] = x.copy()
    # The identity grouping leaves out one marker gene: its molecules count in k, not in N.
    monkeypatch.setattr(gp, "group_genes_by_virus", lambda names: ({virus: ids[:1]}, {}))
    settings = {virus: VetoSetting("betabinomial", 0.05, 0.1, "test")}
    with pytest.raises(ValueError, match="not in the virus gene group"):
        run_one(
            adata, [virus], catalogue, 2, "bundled",
            veto_settings=settings, mixed_veto_override="betabinomial",
        )  # fmt: skip


# downstream-4 ----------------------------------------------------------------
def test_differential_enrichment_warns_cell_level(tmp_path, caplog, monkeypatch):
    caplog.set_level(logging.WARNING, logger="viralscan")
    monkeypatch.setattr(hr, "_run_enrichment", lambda *a, **k: None)
    host = _make_host_adata(n_obs=80, n_vars=50, raw=True)
    virus = _make_virus_adata(n_obs=80)
    host.write_h5ad(tmp_path / "host.h5ad")
    virus.write_h5ad(tmp_path / "virus.h5ad")
    (tmp_path / "analysis.txt").write_text("VIRUS_A\n")
    hr.run_hostresponse(
        str(tmp_path / "virus.h5ad"), str(tmp_path / "host.h5ad"),
        str(tmp_path / "analysis.txt"), str(tmp_path / "out"),
        use_hvg=False, seeds=[0], n_stab_iter=3, detection_threshold=1,
        cv_mode="cell", differential=True, do_enrichment=True,
    )  # fmt: skip
    assert any("donor" in m and "differential" in m.lower() for m in _msgs(caplog))
