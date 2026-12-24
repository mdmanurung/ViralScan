"""Input validation found by the 2026-12-24 review (counting-3, counting-10)."""

import math

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from viralscan._internal.multimapping import build_multimap_layers
from viralscan._internal.runconfig import RunConfig
from viralscan._internal.scripts import multimap


@pytest.fixture
def config_yaml(tmp_path):
    cfg = RunConfig.from_snakemake_config(RunConfig(output=str(tmp_path / "out") + "/").to_dict())
    return cfg, None


def _config(config_yaml, **kw):
    cfg, _ = config_yaml
    return cfg.with_overrides(**kw)


@pytest.mark.parametrize("bad", [math.nan, math.inf])
def test_runconfig_rejects_non_finite_pseudocount(config_yaml, bad):
    with pytest.raises(ValueError, match="multimap_pseudocount must be"):
        _config(config_yaml, multimap_pseudocount=bad)


@pytest.mark.parametrize("bad", [math.nan, math.inf])
def test_runconfig_rejects_non_finite_em_tol(config_yaml, bad):
    with pytest.raises(ValueError, match="multimap_em_tol must be"):
        _config(config_yaml, multimap_em_tol=bad)


@pytest.mark.parametrize("kw", [{"pseudocount": math.nan}, {"em_tol": math.inf}])
def test_build_multimap_layers_rejects_non_finite(kw):
    bus = pd.DataFrame({"barcode": [], "umi": [], "ec": [], "count": []})
    with pytest.raises(ValueError, match="multimap_(pseudocount|em_tol) must be"):
        build_multimap_layers(
            bus,
            {},
            {},
            1,
            1,
            {0},
            sp.csr_matrix(np.zeros((1, 1))),
            method="em-global",
            **kw,
        )


def test_load_genes_length_mismatch_raises_value_error(tmp_path):
    (tmp_path / "g.txt").write_text("a\nb\n")
    (tmp_path / "n.txt").write_text("a\nb\n")
    with pytest.raises(ValueError, match="gene"):
        multimap.load_genes(tmp_path / "g.txt", tmp_path / "n.txt", 3)


def test_load_transcripts_rejects_conflicting_duplicate_transcript(tmp_path):
    (tmp_path / "t.txt").write_text("T1\nT2\n")
    (tmp_path / "t2g.txt").write_text("T1\tG1\nT2\tG2\nT1\tG3\n")
    with pytest.raises(ValueError, match="T1"):
        multimap.load_transcripts(tmp_path / "t.txt", tmp_path / "t2g.txt")
