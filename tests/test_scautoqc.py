"""Optional SCTK QC annotations stay in place and never filter cells."""

import numpy as np
import pandas as pd
import pytest


def test_scautoqc_adds_flags_and_qc_umap_without_changing_matrix():
    ad = pytest.importorskip("anndata")
    pytest.importorskip("sctk")
    pytest.importorskip("leidenalg")  # QC-cluster step; not in the base test env
    from scipy import sparse

    from viralscan._internal.scautoqc import add_scautoqc

    rng = np.random.default_rng(19)
    X = sparse.csr_matrix(rng.poisson(3, size=(80, 665)).astype(np.float32))
    adata = ad.AnnData(X=X.copy())
    symbols = (
        ["MT-ND1", "RPLP0", "RPS3"]
        + [f"GENE{i}" for i in range(659)]
        + ["HBA1", "HBEGF", "EBV_gp1"]
    )
    adata.var_names = symbols
    adata.var["gene_name"] = symbols
    adata.var["gene_role"] = ["host"] * 664 + ["viral"]
    before = adata.X.copy()
    n_obs = adata.n_obs

    add_scautoqc(adata, random_state=7)

    assert adata.n_obs == n_obs
    np.testing.assert_array_equal(adata.X.indptr, before.indptr)
    np.testing.assert_array_equal(adata.X.indices, before.indices)
    np.testing.assert_array_equal(adata.X.data, before.data)
    assert adata.var.loc["HBA1", "scautoqc_hb"]
    assert not adata.var.loc["HBEGF", "scautoqc_hb"]
    assert not adata.var.loc["EBV_gp1", "scautoqc_hb"]
    assert "scautoqc_cell_passed_qc" in adata.obs
    assert "scautoqc_cluster_passed_qc" in adata.obs
    assert "scautoqc_qc_cluster" in adata.obs
    assert adata.obsm["scautoqc_X_umap_qc"].shape == (n_obs, 2)
    assert adata.uns["scautoqc"]["cell_removal_performed"] is False


def test_scautoqc_cli_is_opt_in_and_recorded_in_run_config():
    from viralscan._internal.menu import _build_run_config, build_parser

    base = ["run", "--r1", "R1.fq", "--r2", "R2.fq", "-o", "out", "-x", "10xv3"]
    default_args = build_parser().parse_args(base)
    assert default_args.scautoqc is False
    enabled_args = build_parser().parse_args([*base, "--scautoqc"])
    cfg = _build_run_config(enabled_args, "out/", "index.idx", "t2g.txt", "R1.fq", "R2.fq")
    assert cfg.scautoqc is True
    assert cfg.to_dict()["scautoqc"] is True


def _toy(ad, n_obs=40):
    from scipy import sparse

    rng = np.random.default_rng(3)
    # scanpy's top-n expression metrics need at least 500 features
    genes = ["MT-ND1", "RPLP0", "HBA1"] + [f"G{i}" for i in range(597)] + ["V1"]
    adata = ad.AnnData(X=sparse.csr_matrix(rng.poisson(3, size=(n_obs, 601)).astype(np.float32)))
    adata.var_names = genes
    adata.var["gene_name"] = list(adata.var_names)
    adata.var["gene_role"] = ["host"] * 600 + ["viral"]
    return adata


def test_flag_off_adds_no_config_key_and_no_rule(tmp_path):
    from pathlib import Path

    from viralscan._internal.menu import _build_run_config, build_parser
    from viralscan._internal.runconfig import RunConfig

    base = ["run", "--r1", "R1.fq", "--r2", "R2.fq", "-o", "out", "-x", "10xv3"]
    cfg = _build_run_config(build_parser().parse_args(base), "out/", "i", "t", "a", "b")
    assert "scautoqc" not in cfg.to_dict()
    cfg.to_yaml(tmp_path / "config.yaml")
    assert RunConfig.from_yaml(tmp_path / "config.yaml").scautoqc is False
    snakefile = Path(__file__).parent.parent / "src" / "viralscan" / "Snakefile"
    # the rule and the umap input are both guarded by the typed config value
    assert snakefile.read_text().count('config.get("scautoqc", False)') == 2


def test_missing_sctk_gives_clear_error(monkeypatch):
    ad = pytest.importorskip("anndata")
    import sys

    from viralscan._internal.scautoqc import add_scautoqc

    monkeypatch.setitem(sys.modules, "sctk", None)  # makes `import sctk` raise ImportError
    with pytest.raises(RuntimeError, match=r"viralscan\[scautoqc\]"):
        add_scautoqc(_toy(ad))


def test_missing_sctk_stops_the_run_at_startup(monkeypatch):
    import importlib.util

    from viralscan._internal import menu

    monkeypatch.setattr(importlib.util, "find_spec", lambda name: None)
    with pytest.raises(SystemExit):
        menu._check_scautoqc_deps()


def test_all_cells_fail_does_not_remove_or_crash(monkeypatch):
    """SCTK 0.2.0 raises TypeError in its all-fail fallback; the guard must absorb exactly that."""
    ad = pytest.importorskip("anndata")
    sctk = pytest.importorskip("sctk")

    from viralscan._internal.scautoqc import add_scautoqc

    def all_fail(host_adata, cell_qc_key, **_):
        host_adata.obs[cell_qc_key] = False
        raise TypeError("list indices must be integers or slices, not str")

    monkeypatch.setattr(sctk, "cellwise_qc", all_fail)
    adata = _toy(ad, 5)  # <6 cells: clustering (leidenalg) is skipped
    add_scautoqc(adata)
    assert adata.n_obs == 5
    assert not adata.obs["scautoqc_cell_passed_qc"].any()


def test_unrelated_type_error_is_not_swallowed(monkeypatch):
    ad = pytest.importorskip("anndata")
    sctk = pytest.importorskip("sctk")

    from viralscan._internal.scautoqc import add_scautoqc

    def boom(host_adata, cell_qc_key, **_):
        host_adata.obs[cell_qc_key] = False  # all-fail state, but the message is unrelated
        raise TypeError("something else")

    monkeypatch.setattr(sctk, "cellwise_qc", boom)
    with pytest.raises(TypeError, match="something else"):
        add_scautoqc(_toy(ad))


def test_flags_only_n_obs_and_cell_set_recorded():
    ad = pytest.importorskip("anndata")
    pytest.importorskip("sctk")

    from viralscan._internal.scautoqc import add_scautoqc

    adata = _toy(ad, 5)  # <6 cells: clustering (leidenalg) is skipped
    names = adata.obs_names.copy()
    add_scautoqc(adata, random_state=1)
    assert adata.n_obs == 5 and adata.obs_names.equals(names)
    assert adata.uns["scautoqc"]["n_cells_scored"] == 5
    assert "all barcodes" in adata.uns["scautoqc"]["cell_set"]


def test_only_called_barcodes_are_scored(monkeypatch):
    """Non-called barcodes (empty droplets) must not enter SCTK: NA flags, NaN coords."""
    ad = pytest.importorskip("anndata")
    sctk = pytest.importorskip("sctk")
    pytest.importorskip("leidenalg")

    from scipy import sparse

    from viralscan._internal.scautoqc import add_scautoqc

    adata = _toy(ad, 40)
    # multimap H5ADs carry sparse non-QC obsm (viral_groups_*); they must pass through untouched
    adata.obsm["viral_groups_unique"] = sparse.random(
        40, 3, density=0.3, format="csr", random_state=0
    )
    called = np.arange(40) < 30
    seen = []
    real = sctk.calculate_qc

    def spy(host_adata, **kw):
        seen.append(list(host_adata.obs_names))
        return real(host_adata, **kw)

    monkeypatch.setattr(sctk, "calculate_qc", spy)
    add_scautoqc(adata, random_state=1, cells=called)
    assert seen == [list(adata.obs_names[:30])]
    assert adata.n_obs == 40
    assert adata.obs["scautoqc_cell_passed_qc"].iloc[30:].isna().all()
    assert adata.obs["scautoqc_cell_passed_qc"].iloc[:30].notna().all()
    assert np.isnan(adata.obsm["scautoqc_X_umap_qc"][30:]).all()
    assert np.isfinite(adata.obsm["scautoqc_X_umap_qc"][:30]).all()
    assert adata.uns["scautoqc"]["n_cells_scored"] == 30
    assert "called cells" in adata.uns["scautoqc"]["cell_set"]
    assert sparse.issparse(adata.obsm["viral_groups_unique"])


def test_host_only_metrics_and_curated_globins_without_leiden():
    ad = pytest.importorskip("anndata")
    pytest.importorskip("sctk")

    from viralscan._internal.scautoqc import add_scautoqc

    adata = _toy(ad, 5)
    names = list(adata.var_names)
    names[3] = "HBEGF"
    names[4] = "mt-Nd5"  # mouse-style lowercase symbol
    adata.var_names = names
    adata.var["gene_name"] = names
    host_sum = np.asarray(adata.X[:, :600].sum(axis=1)).ravel()
    all_sum = np.asarray(adata.X.sum(axis=1)).ravel()
    add_scautoqc(adata)
    assert not adata.var.loc["HBEGF", "scautoqc_hb"]
    assert adata.var.loc["HBA1", "scautoqc_hb"]
    assert adata.var.loc["mt-Nd5", "scautoqc_mito"]
    assert not adata.var.loc["V1", "scautoqc_mito"]
    np.testing.assert_allclose(adata.obs["scautoqc_n_counts"], host_sum)
    assert not np.allclose(host_sum, all_sum)


def test_biomart_failure_is_actionable(monkeypatch):
    sc = pytest.importorskip("scanpy")

    from viralscan._internal.scautoqc import query_gene_annotations

    def down(*_a, **_k):
        raise ConnectionError("no route")

    monkeypatch.setattr(sc.queries, "biomart_annotations", down)
    with pytest.raises(RuntimeError, match="BioMart"):
        query_gene_annotations(["ENSG00000000001"])


def _flaky_biomart(monkeypatch, fail_times):
    import xml.etree.ElementTree as ET

    sc = pytest.importorskip("scanpy")
    calls = []
    monkeypatch.setattr("time.sleep", lambda s: None)

    def biomart(*_a, **_k):
        calls.append(1)
        if len(calls) <= fail_times:
            raise ET.ParseError("mismatched tag")
        return pd.DataFrame(
            {
                "ensembl_gene_id": ["ENSG00000000001"],
                "external_gene_name": ["A"],
                "gene_biotype": ["protein_coding"],
                "chromosome_name": ["1"],
            }
        )

    monkeypatch.setattr(sc.queries, "biomart_annotations", biomart)
    monkeypatch.setattr(
        sc.queries,
        "mitochondrial_genes",
        lambda *_a, **_k: pd.DataFrame({"ensembl_gene_id": []}),
    )
    return calls


def test_biomart_transient_error_is_retried(monkeypatch):
    from viralscan._internal.scautoqc import query_gene_annotations

    calls = _flaky_biomart(monkeypatch, fail_times=2)
    out = query_gene_annotations(["ENSG00000000001"])
    assert len(calls) == 3
    assert out["gene_symbol"].tolist() == ["A"]


def test_biomart_persistent_error_raises_after_all_attempts(monkeypatch):
    from viralscan._internal.scautoqc import query_gene_annotations

    calls = _flaky_biomart(monkeypatch, fail_times=99)
    with pytest.raises(RuntimeError, match="after 3 attempts.*scautoqc_gene_annotations.tsv"):
        query_gene_annotations(["ENSG00000000001"])
    assert len(calls) == 3


def test_globin_pattern_matches_human_and_mouse_but_not_lookalikes():
    import re

    from viralscan._internal.scautoqc import GLOBIN_PATTERN

    hits = ["HBA1", "HBB", "HBG2", "HBZ", "HBA-A1", "HBA-A2", "HBB-BS", "HBB-BT", "HBB-Y", "HBQ1A"]
    misses = ["HBEGF", "HBP1", "HBS1L", "HBB-FOO", "HBA-A3"]
    assert all(re.match(GLOBIN_PATTERN, s) for s in hits)
    assert not any(re.match(GLOBIN_PATTERN, s) for s in misses)


def test_sctk_gmm_retry_accepts_warm_start():
    # sctk 0.2.0 retries a non-converged GMM with fit(x, warm_start=True); sklearn's fit has no such kwarg.
    pytest.importorskip("sctk")
    from sctk import _pipeline

    from viralscan._internal.scautoqc import _patch_sctk_gmm

    _patch_sctk_gmm()
    x = np.random.default_rng(0).normal(size=(200, 1))
    # max_iter=1, tol=0: the first fit cannot converge, so sctk would retry forever.
    gmm = _pipeline.GaussianMixture(n_components=2, max_iter=1, tol=0.0, random_state=0)
    gmm.fit(x)
    assert not gmm.converged_
    gmm.fit(x, warm_start=True)
    assert gmm.warm_start is True
    assert gmm.converged_  # one warm-started round, then accepted: the loop ends


def test_zero_host_count_cells_do_not_crash_qc_clustering():
    """E2E-SCAUTOQC-NAN-01: two-step called cells with 0 host reads yield NaN %mito/%ribo/%hb."""
    ad = pytest.importorskip("anndata")
    pytest.importorskip("sctk")
    pytest.importorskip("leidenalg")

    from viralscan._internal.scautoqc import add_scautoqc

    adata = _toy(ad, 40)
    # Zero out host counts in 5 called cells and zero HBA1 everywhere (constant 0% hb).
    X = adata.X.tolil()
    X[:5, :600] = 0
    X[:, 2] = 0
    adata.X = X.tocsr()
    called = np.arange(40) < 30

    add_scautoqc(adata, random_state=1, cells=called)

    assert adata.obs["scautoqc_percent_mito"].iloc[:5].isna().all()
    assert np.isfinite(adata.obsm["scautoqc_X_umap_qc"][:30]).all()
    assert adata.uns["scautoqc"]["clusterwise_status"] == "complete"


def test_all_zero_host_counts_skips_clustering_gracefully():
    """E2E-SCAUTOQC-NAN-01: < 2 variable QC metrics skips clustering instead of crashing PCA."""
    ad = pytest.importorskip("anndata")
    pytest.importorskip("sctk")
    from scipy import sparse

    from viralscan._internal.scautoqc import add_scautoqc

    adata = _toy(ad, 10)
    adata.X = sparse.csr_matrix(adata.X.shape, dtype=np.float32)

    add_scautoqc(adata, random_state=1)

    assert (
        adata.uns["scautoqc"]["clusterwise_status"] == "skipped: fewer than two variable QC metrics"
    )
    assert (adata.obs["scautoqc_qc_cluster"] == "unavailable").all()
    assert adata.obs["scautoqc_cluster_passed_qc"].isna().all()
