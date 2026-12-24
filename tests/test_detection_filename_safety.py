"""Display names with path characters must not break plot saving (detection-3)."""

import anndata as ad
import numpy as np
from scipy import sparse

from viralscan._internal.runconfig import RunConfig
from viralscan._internal.scripts import detection as d

NAME = "Influenza A virus (A/Perth/16/2009(H3N2))"


def _adata():
    a = ad.AnnData(sparse.csr_matrix(np.array([[1.0, 10.0], [3.0, 2.0]])))
    a.var_names = ["host", "virus"]
    a.obs_names = ["C0", "C1"]
    return a


def test_super_expressor_slash_name_saves(tmp_path):
    d.super_expressor(
        _adata(),
        NAME,
        ["virus"],
        tmp_path,
        RunConfig(),
        host_gene_mask=np.array([True, False]),
        called_mask=np.ones(2, dtype=bool),
    )
    pngs = list((tmp_path / "plots").glob("SuperExpressor_*.png"))
    assert len(pngs) == 1 and "/" not in pngs[0].name


def test_histogram_slash_name_saves(tmp_path):
    a = _adata()
    found = {"virus": 12}
    ident = {"virus": NAME}
    # group_genes reads the identity table; stub it to one group.
    orig = d.group_genes
    d.group_genes = lambda f, t: ({NAME: ["virus"]}, ["virus"])
    try:
        d.histogram(a, found, ident, str(tmp_path), RunConfig(visual=True))
    finally:
        d.group_genes = orig
    pngs = list((tmp_path / "plots").glob("*_histogram.png"))
    assert len(pngs) == 1 and "/" not in pngs[0].name
