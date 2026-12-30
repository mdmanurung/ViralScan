"""Tests for viralscan._internal.scripts.hostresponse."""

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from viralscan._internal.scripts.hostresponse import (
    DEFAULT_SEEDS,
    MIN_VIRUS_CELLS,
    _balanced_split,
    _depth_alone_auc,
    _depth_match_indices,
    _detect_and_normalize,
    _e_value,
    _load_viral_accessions,
    _mt_gene_mask,
    _panel_depth_adjusted_auc,
    _per_gene_evalues,
    _run_l2_regression,
    _run_stability_selection,
    _safe_name,
    _select_features,
    _virus_presence_label,
    run_hostresponse,
)

# ── fixtures ──────────────────────────────────────────────────────────────────


def _make_host_adata(n_obs: int = 80, n_vars: int = 50, seed: int = 0, raw: bool = True):
    """Synthetic host gene-expression matrix."""
    rng = np.random.default_rng(seed)
    if raw:
        X = rng.negative_binomial(5, 0.3, size=(n_obs, n_vars)).astype(np.float32)
    else:
        # pre-normalized (float, relatively small values)
        X = rng.gamma(1.0, 0.5, size=(n_obs, n_vars)).astype(np.float32)
    obs = pd.DataFrame(index=[f"cell_{i}" for i in range(n_obs)])
    var = pd.DataFrame(index=[f"gene_{j}" for j in range(n_vars)])
    return ad.AnnData(X=sp.csr_matrix(X), obs=obs, var=var)


def _make_virus_adata(n_obs: int = 80, viruses=("VIRUS_A", "VIRUS_B"), seed: int = 1):
    """Synthetic virus count matrix; VIRUS_A is detectable, VIRUS_B is absent."""
    rng = np.random.default_rng(seed)
    counts = np.zeros((n_obs, len(viruses)), dtype=np.float32)
    # First virus: 20 positive cells
    pos_cells = rng.choice(n_obs, size=20, replace=False)
    counts[pos_cells, 0] = rng.integers(1, 10, size=20).astype(np.float32)
    obs = pd.DataFrame(index=[f"cell_{i}" for i in range(n_obs)])
    var = pd.DataFrame(index=list(viruses))
    return ad.AnnData(X=sp.csr_matrix(counts), obs=obs, var=var)


@pytest.fixture()
def analysis_txt(tmp_path):
    f = tmp_path / "analysis.txt"
    f.write_text("VIRUS_A\nVIRUS_B\n")
    return str(f)


@pytest.fixture()
def host_h5ad_path(tmp_path):
    adata = _make_host_adata(raw=True)
    p = tmp_path / "host.h5ad"
    adata.write_h5ad(p)
    return str(p)


@pytest.fixture()
def virus_h5ad_path(tmp_path):
    adata = _make_virus_adata()
    p = tmp_path / "virus.h5ad"
    adata.write_h5ad(p)
    return str(p)


# ── unit tests ────────────────────────────────────────────────────────────────


class TestSafeName:
    def test_slashes(self):
        assert _safe_name("NC/001/1") == "NC_001_1"

    def test_spaces(self):
        assert _safe_name("Human herpesvirus 1") == "Human_herpesvirus_1"

    def test_colons(self):
        assert _safe_name("virus:strain") == "virus_strain"

    def test_no_change(self):
        assert _safe_name("VIRUS_A") == "VIRUS_A"


class TestLoadViralAccessions:
    def test_reads_lines(self, tmp_path):
        f = tmp_path / "analysis.txt"
        f.write_text("ACC_1\nACC_2\nACC_3\n")
        result = _load_viral_accessions(str(f))
        assert result == {"ACC_1", "ACC_2", "ACC_3"}

    def test_strips_whitespace(self, tmp_path):
        f = tmp_path / "analysis.txt"
        f.write_text("  ACC_1  \nACC_2\n")
        assert "ACC_1" in _load_viral_accessions(str(f))

    def test_skips_blank_lines(self, tmp_path):
        f = tmp_path / "analysis.txt"
        f.write_text("ACC_1\n\nACC_2\n")
        assert len(_load_viral_accessions(str(f))) == 2


class TestDetectAndNormalize:
    def test_raw_counts_get_normalized(self):
        adata = _make_host_adata(raw=True)
        _detect_and_normalize(adata)
        assert "log1p" in adata.uns
        assert "_raw_depth" in adata.obs.columns

    def test_already_normalized_not_double_normalized(self):
        adata = _make_host_adata(raw=False)
        adata.uns["log1p"] = {}
        X_before = adata.X.toarray().copy()
        _detect_and_normalize(adata)
        np.testing.assert_array_equal(adata.X.toarray(), X_before)

    def test_raw_depth_stored_before_normalization(self):
        adata = _make_host_adata(raw=True)
        expected_depth = np.asarray(adata.X.sum(axis=1)).flatten()
        _detect_and_normalize(adata)
        np.testing.assert_allclose(adata.obs["_raw_depth"].values, expected_depth)

    def test_raw_depth_is_not_normalized_values(self):
        adata = _make_host_adata(raw=True)
        _detect_and_normalize(adata)
        # Raw depth remains the original library size after shifted-log normalization.
        depth = adata.obs["_raw_depth"].values
        assert depth.max() > 100  # integer counts, not normalized


class TestSelectFeatures:
    def test_hvg_returns_subset(self):
        adata = _make_host_adata(n_obs=100, n_vars=200)
        _detect_and_normalize(adata)
        X, names = _select_features(adata, use_hvg=True)
        assert X.shape[0] == 100
        assert X.shape[1] == len(names)
        assert X.shape[1] <= 200

    def test_all_genes_returns_full_matrix(self):
        adata = _make_host_adata(n_obs=80, n_vars=50)
        _detect_and_normalize(adata)
        X, names = _select_features(adata, use_hvg=False)
        assert X.shape == (80, 50)
        assert len(names) == 50

    def test_returns_dense_float32(self):
        adata = _make_host_adata()
        _detect_and_normalize(adata)
        X, _ = _select_features(adata, use_hvg=False)
        assert isinstance(X, np.ndarray)
        assert X.dtype == np.float32


class TestBalancedSplit:
    def setup_method(self):
        rng = np.random.default_rng(0)
        n = 80
        self.X = rng.standard_normal((n, 20)).astype(np.float32)
        self.depth = rng.integers(500, 5000, size=n).astype(float)
        self.pos_idx = np.arange(20)
        self.neg_idx = np.arange(20, n)

    def test_returns_four_parts(self):
        result = _balanced_split(self.pos_idx, self.neg_idx, self.depth, self.X, seed=0)
        assert result is not None
        X_train, y_train, X_test_pos, X_test_neg = result
        assert X_train.shape[1] == 20

    def test_y_train_is_balanced(self):
        _, y_train, _, _ = _balanced_split(self.pos_idx, self.neg_idx, self.depth, self.X, seed=0)
        assert y_train.sum() == (y_train == 0).sum()

    def test_returns_none_when_too_few_cells(self):
        result = _balanced_split(np.arange(2), np.arange(2, 4), self.depth, self.X, seed=0)
        assert result is None


class TestL2Regression:
    def setup_method(self):
        rng = np.random.default_rng(42)
        n = 100
        self.n_features = 30
        self.X = rng.standard_normal((n, self.n_features)).astype(np.float32)
        # First 5 features strongly predictive of virus presence
        virus_score = self.X[:, :5].sum(axis=1)
        self.virus_presence = virus_score > np.percentile(virus_score, 70)
        self.depth = rng.integers(500, 5000, size=n).astype(float)
        self.feature_names = [f"gene_{i}" for i in range(self.n_features)]

    def test_returns_dataframe_and_metrics(self):
        weights_df, metrics = _run_l2_regression(
            self.X, self.virus_presence, self.depth, DEFAULT_SEEDS[:2], self.feature_names
        )
        assert weights_df is not None
        assert metrics is not None
        assert set(weights_df.columns) >= {"gene", "weight_mean", "weight_sd"}
        assert len(weights_df) == self.n_features

    def test_metrics_contain_expected_keys(self):
        _, metrics = _run_l2_regression(
            self.X, self.virus_presence, self.depth, DEFAULT_SEEDS[:2], self.feature_names
        )
        assert "sensitivity" in metrics
        assert "specificity" in metrics
        assert "balanced_acc" in metrics

    def test_returns_none_below_min_cells(self):
        virus_presence = np.zeros(len(self.virus_presence), dtype=bool)
        virus_presence[: MIN_VIRUS_CELLS - 1] = True
        weights_df, metrics = _run_l2_regression(
            self.X, virus_presence, self.depth, DEFAULT_SEEDS[:2], self.feature_names
        )
        assert weights_df is None
        assert metrics is None

    def test_auc_in_range(self):
        _, metrics = _run_l2_regression(
            self.X, self.virus_presence, self.depth, DEFAULT_SEEDS[:2], self.feature_names
        )
        if "auc" in metrics:
            assert 0.0 <= metrics["auc"]["mean"] <= 1.0


class TestStabilitySelection:
    def setup_method(self):
        rng = np.random.default_rng(7)
        n = 100
        self.n_features = 20
        self.X = rng.standard_normal((n, self.n_features)).astype(np.float32)
        score = self.X[:, 0] + self.X[:, 1]
        self.virus_presence = score > np.percentile(score, 75)

    def test_returns_probabilities_in_unit_interval(self):
        probs = _run_stability_selection(self.X, self.virus_presence, n_iter=20, seed=0)
        assert probs.shape == (self.n_features,)
        assert probs.min() >= 0.0
        assert probs.max() <= 1.0

    def test_strong_predictors_have_higher_prob(self):
        # Features 0 and 1 are predictive; feature 19 should have lower selection probability
        probs = _run_stability_selection(self.X, self.virus_presence, n_iter=30, seed=42)
        assert probs[0] >= probs[-1], "predictive feature should have higher stability probability"

    @pytest.mark.parametrize("failed_iteration", [1, 2])
    def test_failed_fit_does_not_drop_a_requested_iteration(self, monkeypatch, failed_iteration):
        from types import SimpleNamespace

        from viralscan._internal.scripts import hostresponse as hr

        calls = []

        def make_model(**kwargs):
            def fit(*args):
                calls.append(1)
                if len(calls) == failed_iteration:
                    raise ValueError("injected stability fit failure")
                return model

            model = SimpleNamespace(coef_=np.ones((1, self.n_features)), fit=fit)
            return model

        monkeypatch.setattr(hr, "LogisticRegression", make_model)
        with pytest.raises(
            RuntimeError, match=f"Stability selection fit {failed_iteration}/3 failed"
        ) as exc:
            _run_stability_selection(self.X, self.virus_presence, n_iter=3, seed=0)
        assert len(calls) == failed_iteration
        assert isinstance(exc.value.__cause__, ValueError)

    def test_fold_local_panel_does_not_hide_a_failed_stability_fit(self, monkeypatch):
        from types import SimpleNamespace

        from viralscan._internal.scripts import hostresponse as hr

        def failed_fit(*args):
            raise ValueError("injected fold-local fit failure")

        monkeypatch.setattr(hr, "LogisticRegression", lambda **kw: SimpleNamespace(fit=failed_fit))
        with pytest.raises(RuntimeError, match="Stability selection fit 1/3 failed"):
            hr._panel_depth_fold_prob(
                self.X,
                self.virus_presence,
                self.X[:5],
                np.ones(100),
                np.ones(5),
                iters=3,
                min_prob=0.5,
                seed=0,
            )


class TestRunHostresponse:
    """End-to-end integration tests over synthetic data."""

    def _setup_files(self, tmp_path):
        n_cells = 80
        n_genes = 50

        host_adata = _make_host_adata(n_obs=n_cells, n_vars=n_genes, raw=True)
        virus_adata = _make_virus_adata(n_obs=n_cells)

        host_h5ad = tmp_path / "host.h5ad"
        virus_h5ad = tmp_path / "virus.h5ad"
        host_adata.write_h5ad(host_h5ad)
        virus_adata.write_h5ad(virus_h5ad)

        analysis_txt = tmp_path / "analysis.txt"
        analysis_txt.write_text("VIRUS_A\nVIRUS_B\n")

        out_dir = tmp_path / "hostresponse"
        return str(virus_h5ad), str(host_h5ad), str(analysis_txt), str(out_dir)

    def test_creates_output_files(self, tmp_path):
        virus_h5ad, host_h5ad, analysis_txt, out_dir = self._setup_files(tmp_path)
        run_hostresponse(
            virus_h5ad=virus_h5ad,
            host_h5ad=host_h5ad,
            viral_accessions_file=analysis_txt,
            out_dir=out_dir,
            use_hvg=False,  # avoid HVG selection on tiny synthetic data
            seeds=DEFAULT_SEEDS[:2],
            n_stab_iter=10,
            stab_min_prob=0.5,
            detection_threshold=1,
        )
        assert Path(out_dir).exists()
        # VIRUS_A has 20 positive cells → should produce output
        assert (Path(out_dir) / "VIRUS_A_gene_weights.csv").exists()
        assert (Path(out_dir) / "VIRUS_A_stability.csv").exists()
        # Summary metrics file
        assert (Path(out_dir) / "hostresponse_metrics.csv").exists()

    def test_failed_stability_does_not_publish_a_stability_table(self, tmp_path, monkeypatch):
        from types import SimpleNamespace

        from viralscan._internal.scripts import hostresponse as hr

        def failed_fit(*args):
            raise ValueError("injected cohort fit failure")

        monkeypatch.setattr(hr, "LogisticRegression", lambda **kw: SimpleNamespace(fit=failed_fit))
        names = [f"gene_{i}" for i in range(50)]
        weights = pd.DataFrame({"gene": names, "weight_mean": 0.0, "weight_sd": 0.0})
        monkeypatch.setattr(hr, "_run_l2_regression", lambda *a, **kw: (weights, {}))
        virus_h5ad, host_h5ad, analysis_txt, out_dir = self._setup_files(tmp_path)
        with pytest.raises(RuntimeError, match="Stability selection fit 1/3 failed"):
            run_hostresponse(
                virus_h5ad,
                host_h5ad,
                analysis_txt,
                out_dir,
                use_hvg=False,
                seeds=[0],
                n_stab_iter=3,
                detection_threshold=1,
            )
        assert not list(Path(out_dir).glob("*_stability.csv"))
        assert not (Path(out_dir) / "hostresponse_metrics.csv").exists()

    def _capture_cohort(self, monkeypatch):
        from viralscan._internal.scripts import hostresponse as hr

        seen = []

        def cohort(viral, host, *args):
            seen.append((viral, host))
            return [], []

        monkeypatch.setattr(hr, "_run_cohort", cohort)
        return seen

    def _run(self, virus_h5ad, host_h5ad, analysis_txt, out_dir, **kwargs):
        return run_hostresponse(
            virus_h5ad,
            host_h5ad,
            analysis_txt,
            out_dir,
            use_hvg=False,
            seeds=[0],
            n_stab_iter=1,
            detection_threshold=1,
            **kwargs,
        )

    def test_b19_zero_fills_host_cells_and_drops_viral_only_barcodes(self, tmp_path, monkeypatch):
        """B-19: host cells absent from the viral matrix are zero-filled negatives; viral-only
        barcodes (no host observation) are dropped; counts and fractions are recorded."""
        import json

        from viralscan._internal.scripts import hostresponse as hr

        virus_h5ad, host_h5ad, analysis_txt, out_dir = self._setup_files(tmp_path)
        full = ad.read_h5ad(virus_h5ad)
        virus = full[:77].copy()  # cell_77..cell_79 are absent from the viral matrix
        names = virus.obs_names.tolist()
        names[0] = "viral_only"  # cell_0 is now absent too; "viral_only" is not host-called
        virus.obs_names = names
        virus.write_h5ad(virus_h5ad)
        host = ad.read_h5ad(host_h5ad)
        seen = self._capture_cohort(monkeypatch)
        result = self._run(virus_h5ad, host_h5ad, analysis_txt, out_dir)

        expected = sorted(host.obs_names)
        ((viral, host_seen),) = seen
        assert viral.obs_names.tolist() == expected == host_seen.obs_names.tolist()
        assert "viral_only" not in viral.obs_names
        missing = [b for b in expected if b not in set(names)]
        assert sorted(missing) == ["cell_0", "cell_77", "cell_78", "cell_79"]
        assert viral[missing].X.sum() == 0
        kept = virus[1:]  # carries its original viral counts
        assert (viral[kept.obs_names].X != kept.X).nnz == 0
        accounting = {
            "policy": "host_cell_universe_zero_fill",
            "n_host": 80,
            "n_viral": 77,
            "n_shared": 76,
            "n_viral_zero_filled": 4,
            "frac_viral_zero_filled": 4 / 80,
            "n_viral_dropped_not_host_called": 1,
            "frac_viral_dropped_not_host_called": 1 / 77,
        }
        assert result["barcode_alignment"] == accounting
        written = json.loads((Path(out_dir) / hr.MANIFEST_FILENAME).read_text())
        assert written["barcode_alignment"] == accounting
        assert result["n_cells_aligned"] == 80

    def test_b19_zero_filled_cells_become_negatives(self, tmp_path):
        """Two-step shape: only the positive cells are in the viral matrix. The old
        intersection left them as the whole analysed set, so no negatives existed."""
        virus_h5ad, host_h5ad, analysis_txt, out_dir = self._setup_files(tmp_path)
        virus = ad.read_h5ad(virus_h5ad)
        positive = virus.X[:, 0].toarray().ravel() > 0
        virus[positive].copy().write_h5ad(virus_h5ad)
        assert positive.sum() == 20
        self._run(virus_h5ad, host_h5ad, analysis_txt, out_dir, depth_match=False)
        metrics = pd.read_csv(Path(out_dir) / "hostresponse_status.tsv", sep="\t")
        row = metrics[metrics["virus"] == "VIRUS_A"].iloc[0]
        assert row["n_positive"] == 20 and row["n_negative"] == 60

    def test_b19_empty_host_cell_set_is_an_error(self, tmp_path):
        virus_h5ad, host_h5ad, analysis_txt, out_dir = self._setup_files(tmp_path)
        ad.read_h5ad(host_h5ad)[:0].copy().write_h5ad(host_h5ad)
        with pytest.raises(ValueError, match="host cell set is unknown"):
            self._run(virus_h5ad, host_h5ad, analysis_txt, out_dir)

    def test_viral_genes_are_pooled_per_virus(self, tmp_path):
        """AUD-04 / B-01: gene columns of one virus are summed into ONE analysed virus.

        Virus A has two genes with 7 positive cells each (disjoint): per gene both fall
        below MIN_VIRUS_CELLS, and the other gene's positives would be counted as
        negatives. Pooled, it has 14 positive cells and one status row named
        after the virus.
        """
        from viralscan._internal.virus_identity import GeneIdentity, VirusIdentityTable

        n = 80
        host = _make_host_adata(n_obs=n, n_vars=50, raw=True)
        counts = np.zeros((n, 3), dtype=np.float32)
        counts[:7, 0] = 3
        counts[7:14, 1] = 3
        counts[20:40, 2] = 3  # virus B, single gene
        virus = ad.AnnData(
            X=sp.csr_matrix(counts),
            obs=pd.DataFrame(index=[f"cell_{i}" for i in range(n)]),
            var=pd.DataFrame(index=["vA_g1", "vA_g2", "vB_g1"]),
        )
        host.write_h5ad(tmp_path / "host.h5ad")
        virus.write_h5ad(tmp_path / "virus.h5ad")
        ident = tmp_path / "virus_identity.tsv"
        VirusIdentityTable(
            tuple(
                GeneIdentity(g, acc, "catalogued", True, f"accession:{acc}", name)
                for g, acc, name in (
                    ("vA_g1", "A1", "Virus A"),
                    ("vA_g2", "A1", "Virus A"),
                    ("vB_g1", "B1", "Virus B"),
                )
            )
        ).write_tsv(ident)
        out_dir = tmp_path / "hr"
        run_hostresponse(
            virus_h5ad=str(tmp_path / "virus.h5ad"),
            host_h5ad=str(tmp_path / "host.h5ad"),
            viral_accessions_file=str(ident),
            out_dir=str(out_dir),
            use_hvg=False,
            seeds=DEFAULT_SEEDS[:2],
            n_stab_iter=5,
            detection_threshold=1,
            depth_match=False,
        )
        status = pd.read_csv(out_dir / "hostresponse_status.tsv", sep="\t")
        assert sorted(status["virus"]) == ["Virus A", "Virus B"]
        a = status.set_index("virus").loc["Virus A"]
        assert a["status"] == "ok" and a["n_positive"] == 14 and a["n_negative"] == n - 14
        assert (out_dir / "Virus_A_gene_weights.csv").exists()
        assert not (out_dir / "vA_g1_gene_weights.csv").exists()

    def test_colliding_virus_output_names_are_disambiguated(self, tmp_path):
        """EEEV: "Eastern equine encephalitis virus" (name map) and
        "Eastern_equine_encephalitis_virus" (raw gene id) sanitise to one file stem; the run
        used to raise 'viral output names collide'. Now each gets a stable hash suffix."""
        import hashlib

        from viralscan._internal.virus_identity import GeneIdentity, VirusIdentityTable

        n = 80
        host = _make_host_adata(n_obs=n, n_vars=50, raw=True)
        counts = np.zeros((n, 2), dtype=np.float32)
        counts[:20, 0] = 3
        counts[30:50, 1] = 3
        virus = ad.AnnData(
            X=sp.csr_matrix(counts),
            obs=pd.DataFrame(index=[f"cell_{i}" for i in range(n)]),
            var=pd.DataFrame(index=["e_g1", "e_g2"]),
        )
        host.write_h5ad(tmp_path / "host.h5ad")
        virus.write_h5ad(tmp_path / "virus.h5ad")
        names = ("Eastern equine encephalitis virus", "Eastern_equine_encephalitis_virus")
        ident = tmp_path / "virus_identity.tsv"
        VirusIdentityTable(
            tuple(
                GeneIdentity(g, acc, "catalogued", True, f"accession:{acc}", name)
                for g, acc, name in (("e_g1", "E1", names[0]), ("e_g2", "E2", names[1]))
            )
        ).write_tsv(ident)
        out_dir = tmp_path / "hr"
        run_hostresponse(
            virus_h5ad=str(tmp_path / "virus.h5ad"),
            host_h5ad=str(tmp_path / "host.h5ad"),
            viral_accessions_file=str(ident),
            out_dir=str(out_dir),
            use_hvg=False,
            seeds=DEFAULT_SEEDS[:2],
            n_stab_iter=5,
            detection_threshold=1,
        )
        stems = [
            "Eastern_equine_encephalitis_virus_"
            + hashlib.sha256(name.encode("utf-8")).hexdigest()[:8]
            for name in names
        ]
        assert stems[0] != stems[1]
        for stem in stems:
            assert (out_dir / f"{stem}_gene_weights.csv").exists(), stem
        assert not (out_dir / "Eastern_equine_encephalitis_virus_gene_weights.csv").exists()
        from viralscan._internal.scripts import hostresponse

        hostresponse._SAFE_NAME_OVERRIDES.clear()  # per-run state; do not leak into other tests

    def test_disambiguate_names_is_order_independent_and_leaves_unique_names(self):
        from viralscan._internal.scripts.hostresponse import _disambiguate_names

        a, b = "Eastern equine encephalitis virus", "Eastern_equine_encephalitis_virus"
        assert _disambiguate_names([a, "Epstein-Barr virus", b]) == _disambiguate_names(
            [b, a, "Epstein-Barr virus"]
        )
        assert set(_disambiguate_names([a, b, "Epstein-Barr virus"])) == {a, b}
        assert _disambiguate_names([a, a, "Epstein-Barr virus"]) == {}

    def test_legacy_gene_list_pools_by_name_rule(self, tmp_path):
        """AUD-04: with a legacy analysis.txt (CLI subcommand path) genes the name
        rule maps to one virus are pooled too; the EBV-matched helper's single
        already-pooled column keeps its name."""
        n = 80
        host = _make_host_adata(n_obs=n, n_vars=50, raw=True)
        counts = np.zeros((n, 2), dtype=np.float32)
        counts[:7, 0] = 3
        counts[7:14, 1] = 3
        virus = ad.AnnData(
            X=sp.csr_matrix(counts),
            obs=pd.DataFrame(index=[f"cell_{i}" for i in range(n)]),
            var=pd.DataFrame(index=["AB026929", "AB026930"]),  # both -> "Betatorquevirus"
        )
        host.write_h5ad(tmp_path / "host.h5ad")
        virus.write_h5ad(tmp_path / "virus.h5ad")
        (tmp_path / "analysis.txt").write_text("AB026929\nAB026930\n")
        out_dir = tmp_path / "hr"
        run_hostresponse(
            virus_h5ad=str(tmp_path / "virus.h5ad"),
            host_h5ad=str(tmp_path / "host.h5ad"),
            viral_accessions_file=str(tmp_path / "analysis.txt"),
            out_dir=str(out_dir),
            use_hvg=False,
            seeds=DEFAULT_SEEDS[:2],
            n_stab_iter=5,
            detection_threshold=1,
        )
        status = pd.read_csv(out_dir / "hostresponse_status.tsv", sep="\t")
        assert status["virus"].tolist() == ["Betatorquevirus"]
        assert status["n_positive"].tolist() == [14]

    def test_pre_pooled_name_is_unchanged_by_grouping(self):
        from viralscan._internal.virus_catalog import merged_name_map
        from viralscan._internal.virus_grouping import group_genes_by_virus

        name = "Epstein-Barr virus"
        assert group_genes_by_virus([name], merged_name_map())[0] == {name: [name]}

    def test_gene_weights_csv_has_expected_columns(self, tmp_path):
        virus_h5ad, host_h5ad, analysis_txt, out_dir = self._setup_files(tmp_path)
        run_hostresponse(
            virus_h5ad=virus_h5ad,
            host_h5ad=host_h5ad,
            viral_accessions_file=analysis_txt,
            out_dir=out_dir,
            use_hvg=False,
            seeds=DEFAULT_SEEDS[:2],
            n_stab_iter=10,
            detection_threshold=1,
        )
        df = pd.read_csv(Path(out_dir) / "VIRUS_A_gene_weights.csv")
        assert {"gene", "weight_mean", "weight_sd", "virus"}.issubset(df.columns)

    def test_stability_csv_has_stable_column(self, tmp_path):
        virus_h5ad, host_h5ad, analysis_txt, out_dir = self._setup_files(tmp_path)
        run_hostresponse(
            virus_h5ad=virus_h5ad,
            host_h5ad=host_h5ad,
            viral_accessions_file=analysis_txt,
            out_dir=out_dir,
            use_hvg=False,
            seeds=DEFAULT_SEEDS[:2],
            n_stab_iter=10,
            stab_min_prob=0.5,
            detection_threshold=1,
        )
        df = pd.read_csv(Path(out_dir) / "VIRUS_A_stability.csv")
        assert "stable" in df.columns
        assert "stab_prob" in df.columns

    def test_skips_virus_below_min_cells(self, tmp_path):
        virus_h5ad, host_h5ad, analysis_txt, out_dir = self._setup_files(tmp_path)
        run_hostresponse(
            virus_h5ad=virus_h5ad,
            host_h5ad=host_h5ad,
            viral_accessions_file=analysis_txt,
            out_dir=out_dir,
            use_hvg=False,
            seeds=DEFAULT_SEEDS[:2],
            n_stab_iter=5,
            detection_threshold=1,
        )
        # VIRUS_B has all-zero counts → no output files
        assert not (Path(out_dir) / "VIRUS_B_gene_weights.csv").exists()

    def test_no_shared_barcodes_is_an_error(self, tmp_path):
        n_cells = 80
        host_adata = _make_host_adata(n_obs=n_cells, raw=True)
        # Give host completely different barcodes
        host_adata.obs.index = [f"OTHER_{i}" for i in range(n_cells)]
        virus_adata = _make_virus_adata(n_obs=n_cells)

        host_h5ad = tmp_path / "host.h5ad"
        virus_h5ad_p = tmp_path / "virus.h5ad"
        host_adata.write_h5ad(host_h5ad)
        virus_adata.write_h5ad(virus_h5ad_p)
        analysis_txt = tmp_path / "analysis.txt"
        analysis_txt.write_text("VIRUS_A\n")
        out_dir = str(tmp_path / "out")

        # B-19: with no shared barcode the host cell set would be zero-filled wholesale
        # (e.g. mismatched barcode strings), so this is an error, not a silent all-negative run.
        with pytest.raises(ValueError, match="no viral barcode matches"):
            run_hostresponse(
                virus_h5ad=str(virus_h5ad_p),
                host_h5ad=str(host_h5ad),
                viral_accessions_file=str(analysis_txt),
                out_dir=out_dir,
                use_hvg=False,
                seeds=DEFAULT_SEEDS[:2],
                n_stab_iter=5,
            )
        # No output files are produced
        assert not (Path(out_dir) / "VIRUS_A_gene_weights.csv").exists()

    def test_unknown_viral_accessions_returns_early(self, tmp_path):
        virus_adata = _make_virus_adata()
        virus_h5ad_p = tmp_path / "virus.h5ad"
        virus_adata.write_h5ad(virus_h5ad_p)

        host_adata = _make_host_adata()
        host_h5ad_p = tmp_path / "host.h5ad"
        host_adata.write_h5ad(host_h5ad_p)

        analysis_txt = tmp_path / "analysis.txt"
        analysis_txt.write_text("NOT_A_REAL_VIRUS\n")
        out_dir = str(tmp_path / "out")

        run_hostresponse(
            virus_h5ad=str(virus_h5ad_p),
            host_h5ad=str(host_h5ad_p),
            viral_accessions_file=str(analysis_txt),
            out_dir=out_dir,
            use_hvg=False,
            seeds=DEFAULT_SEEDS[:1],
            n_stab_iter=5,
        )
        assert not (Path(out_dir) / "NOT_A_REAL_VIRUS_gene_weights.csv").exists()


class TestHostresponsePlantedSignal:
    """Sanity check: planted predictive genes should rank highly in stability selection."""

    def test_planted_genes_rank_high_in_stability(self, tmp_path):
        rng = np.random.default_rng(99)
        n_obs = 200
        n_vars = 100
        n_planted = 5
        n_pos = 40

        X = rng.negative_binomial(5, 0.3, size=(n_obs, n_vars)).astype(np.float32)
        pos_cells = rng.choice(n_obs, size=n_pos, replace=False)
        X[np.ix_(pos_cells, np.arange(n_planted))] *= 10.0

        obs = pd.DataFrame(index=[f"cell_{i}" for i in range(n_obs)])
        var = pd.DataFrame(
            index=[f"planted_{j}" if j < n_planted else f"noise_{j}" for j in range(n_vars)]
        )
        host_adata = ad.AnnData(X=sp.csr_matrix(X), obs=obs, var=var)

        virus_counts = np.zeros((n_obs, 1), dtype=np.float32)
        virus_counts[pos_cells, 0] = rng.integers(1, 20, size=n_pos).astype(np.float32)
        virus_adata = ad.AnnData(
            X=sp.csr_matrix(virus_counts),
            obs=obs.copy(),
            var=pd.DataFrame(index=["VIRUS_A"]),
        )

        host_h5ad = tmp_path / "host.h5ad"
        virus_h5ad = tmp_path / "virus.h5ad"
        host_adata.write_h5ad(host_h5ad)
        virus_adata.write_h5ad(virus_h5ad)

        analysis_txt = tmp_path / "analysis.txt"
        analysis_txt.write_text("VIRUS_A\n")
        out_dir = tmp_path / "out"

        run_hostresponse(
            virus_h5ad=str(virus_h5ad),
            host_h5ad=str(host_h5ad),
            viral_accessions_file=str(analysis_txt),
            out_dir=str(out_dir),
            use_hvg=False,
            seeds=DEFAULT_SEEDS[:2],
            n_stab_iter=30,
            stab_min_prob=0.5,
            detection_threshold=1,
            depth_match=False,
        )

        stab_csv = out_dir / "VIRUS_A_stability.csv"
        assert stab_csv.exists()
        stab_df = pd.read_csv(stab_csv).sort_values("stab_prob", ascending=False)
        top10_genes = set(stab_df.head(10)["gene"])
        planted_genes = {f"planted_{j}" for j in range(n_planted)}
        n_recovered = len(top10_genes & planted_genes)
        assert n_recovered >= 3, (
            f"Expected ≥3 planted genes in top-10 by stability probability; "
            f"got {n_recovered}. Top-10: {top10_genes}"
        )


# ── SH1.1 depth-confound diagnostics ──────────────────────────────────────────


class TestEValue:
    """Ding & VanderWeele E-value formula."""

    def test_or_one_is_evalue_one(self):
        assert _e_value(1.0) == pytest.approx(1.0)

    def test_symmetric_in_inverse(self):
        # E-value depends on the risk ratio magnitude, not its direction.
        assert _e_value(3.0) == pytest.approx(_e_value(1.0 / 3.0))

    def test_larger_or_gives_larger_evalue(self):
        assert _e_value(5.0) > _e_value(2.0) > _e_value(1.2)

    def test_invalid_or_is_nan(self):
        assert np.isnan(_e_value(0.0))
        assert np.isnan(_e_value(-1.0))
        assert np.isnan(_e_value(float("nan")))

    def test_common_outcome_uses_sqrt_or_conversion(self):
        # At 50% prevalence (default --depth-match), VanderWeele & Ding use RR ≈ sqrt(OR):
        # OR=4 -> RR=2 -> E = 2 + sqrt(2) ≈ 3.414 (not 4 + sqrt(12) ≈ 7.464).
        e_rare = _e_value(4.0, prevalence=0.05)
        e_common = _e_value(4.0, prevalence=0.50)
        assert e_rare == pytest.approx(4.0 + np.sqrt(12.0))
        assert e_common == pytest.approx(2.0 + np.sqrt(2.0))
        assert e_common < e_rare
        # Inverse symmetry holds for common outcomes too.
        assert _e_value(0.25, prevalence=0.50) == pytest.approx(e_common)

    def test_per_gene_evalues_reports_ci_and_common_scale(self):
        rng = np.random.default_rng(11)
        n = 400
        depth = rng.uniform(500, 5000, size=n)
        y = np.array([0] * (n // 2) + [1] * (n // 2))
        noise = rng.normal(0, 1.0, size=n)
        signal = y * 2.5 + rng.normal(0, 1.0, size=n)
        df = _per_gene_evalues(np.column_stack([noise, signal]), ["noise", "signal"], y, depth)
        assert set(df.columns) >= {
            "adj_OR_ci_low",
            "adj_OR_ci_high",
            "E_value",
            "E_value_ci",
            "evalue_scale",
        }
        assert (df["evalue_scale"] == "common_outcome_sqrt_or").all()
        assert df.loc[0, "E_value_ci"] == pytest.approx(1.0)
        assert 1.0 < df.loc[1, "E_value_ci"] <= df.loc[1, "E_value"]


class TestDepthDiagnostics:
    """Depth-alone baseline and per-gene E-values (SH1.1)."""

    def test_depth_alone_auc_detects_depth_signal(self):
        # Construct a case where depth IS the label: positives are the
        # high-depth cells. Depth-alone AUC should be well above chance.
        rng = np.random.default_rng(0)
        n = 200
        depth = rng.uniform(500, 5000, size=n)
        y = (depth >= np.median(depth)).astype(int)
        pos_idx = np.where(y == 1)[0]
        neg_idx = np.where(y == 0)[0]
        res = _depth_alone_auc(pos_idx, neg_idx, depth, DEFAULT_SEEDS)
        assert res is not None
        assert res["mean"] > 0.8

    def test_synthetic_depth_only_gene_is_not_robust(self):
        # A gene that is only a NOISY proxy of depth (its apparent association
        # with the depth-driven label is entirely mediated by depth) should,
        # after adjusting for depth, collapse to an odds ratio ~1 and a small
        # E-value — the guard against silently re-confounding.
        rng = np.random.default_rng(1)
        n = 600
        depth = rng.uniform(500, 5000, size=n)
        y = (depth >= np.median(depth)).astype(int)
        zlogd = (np.log1p(depth) - np.log1p(depth).mean()) / np.log1p(depth).std()
        gene = zlogd + rng.normal(0, 1.0, size=n)  # correlated with depth, not collinear
        df = _per_gene_evalues(gene.reshape(-1, 1), ["depth_proxy"], y, depth)
        assert abs(df.loc[0, "adj_OR"] - 1.0) < 0.5
        assert df.loc[0, "E_value"] < 1.8

    def test_independent_gene_signal_survives_adjustment(self):
        # A gene carrying label information NOT explained by depth should keep a
        # non-trivial odds ratio and an E-value above 1 after depth adjustment.
        rng = np.random.default_rng(2)
        n = 400
        depth = rng.uniform(500, 5000, size=n)
        y = rng.integers(0, 2, size=n)  # label independent of depth
        gene = y * 2.0 + rng.normal(0, 1.0, size=n)  # strong, depth-free signal
        df = _per_gene_evalues(gene.reshape(-1, 1), ["real_gene"], y, depth)
        assert df.loc[0, "adj_OR"] > 1.5
        assert df.loc[0, "E_value"] > 2.0


class TestDepthDiagnosticsIntegration:
    """The end-to-end run emits the depth diagnostics."""

    def _setup_files(self, tmp_path):
        host_adata = _make_host_adata(n_obs=80, n_vars=50, raw=True)
        virus_adata = _make_virus_adata(n_obs=80)
        host_h5ad = tmp_path / "host.h5ad"
        virus_h5ad = tmp_path / "virus.h5ad"
        host_adata.write_h5ad(host_h5ad)
        virus_adata.write_h5ad(virus_h5ad)
        analysis_txt = tmp_path / "analysis.txt"
        analysis_txt.write_text("VIRUS_A\nVIRUS_B\n")
        return str(virus_h5ad), str(host_h5ad), str(analysis_txt), str(tmp_path / "hostresponse")

    def test_metrics_has_depth_alone_columns(self, tmp_path):
        virus_h5ad, host_h5ad, analysis_txt, out_dir = self._setup_files(tmp_path)
        run_hostresponse(
            virus_h5ad=virus_h5ad,
            host_h5ad=host_h5ad,
            viral_accessions_file=analysis_txt,
            out_dir=out_dir,
            use_hvg=False,
            seeds=DEFAULT_SEEDS[:3],
            n_stab_iter=10,
            stab_min_prob=0.3,
            detection_threshold=1,
        )
        df = pd.read_csv(Path(out_dir) / "hostresponse_metrics.csv")
        assert "depth_alone_auc_mean" in df.columns
        assert "n_genes_evalue_ge2" in df.columns
        assert "n_stable_genes" in df.columns


# ── SH1.2 depth-independent label + depth-matched design ──────────────────────


class TestVirusPresenceLabel:
    """Label definitions: raw vs depth-normalized (cpm/fraction)."""

    def test_raw_is_threshold(self):
        counts = np.array([0, 5, 10, 20], dtype=float)
        depth = np.array([1000, 1000, 1000, 1000], dtype=float)
        vp = _virus_presence_label(counts, depth, detection_threshold=10, label="raw")
        assert vp.tolist() == [False, False, True, True]

    def test_cpm_preserves_prevalence(self):
        rng = np.random.default_rng(0)
        counts = rng.integers(0, 40, size=200).astype(float)
        depth = rng.uniform(500, 5000, size=200)
        n_raw = int((counts >= 10).sum())
        vp = _virus_presence_label(counts, depth, detection_threshold=10, label="cpm")
        # Same number of positives as the raw label (prevalence-matched).
        assert int(vp.sum()) == n_raw

    def test_cpm_ties_at_cutoff_keep_exactly_n_pos(self):
        """B-14: tied cells at the cutoff must not inflate the positive count."""
        # raw prevalence at threshold 3 is 2 (cells 0 and 1, which tie); cell 2 (1/1000)
        # ties the cutoff ratio, so the old ">= cutoff" rule returned 3 positives.
        counts = np.array([3, 3, 1, 0, 0, 0], dtype=float)
        depth = np.array([3000, 3000, 1000, 5000, 5000, 5000], dtype=float)
        vp = _virus_presence_label(counts, depth, 3, "cpm")
        assert int(vp.sum()) == 2
        # Deterministic: of three cells tied at the top ratio, the earliest wins.
        counts2 = np.array([2, 2, 4, 0, 0, 0], dtype=float)
        depth2 = np.array([1000, 1000, 2000, 5000, 5000, 5000], dtype=float)
        vp2 = _virus_presence_label(counts2, depth2, 4, "cpm")
        assert vp2.tolist() == [True, False, False, False, False, False]

    def test_cpm_and_fraction_select_same_cells(self):
        rng = np.random.default_rng(1)
        counts = rng.integers(0, 40, size=150).astype(float)
        depth = rng.uniform(500, 5000, size=150)
        vp_cpm = _virus_presence_label(counts, depth, 10, "cpm")
        vp_frac = _virus_presence_label(counts, depth, 10, "fraction")
        np.testing.assert_array_equal(vp_cpm, vp_frac)

    def test_cpm_differs_from_raw_when_depth_varies(self):
        # A high-count-but-deep cell (low CPM) and a low-count-but-shallow cell
        # (high CPM) should swap positivity between raw and cpm labels.
        counts = np.array([12, 8, 12, 8], dtype=float)
        depth = np.array([100_000, 1000, 100_000, 1000], dtype=float)
        raw = _virus_presence_label(counts, depth, 10, "raw")
        cpm = _virus_presence_label(counts, depth, 10, "cpm")
        assert not np.array_equal(raw, cpm)

    def test_invalid_label_raises(self):
        with pytest.raises(ValueError, match="label must be one of"):
            _virus_presence_label(np.array([1.0]), np.array([1.0]), 1, "bogus")


class TestDepthMatchIndices:
    """Coarsened-exact depth matching equalizes class depth."""

    def test_matched_classes_have_equal_counts(self):
        rng = np.random.default_rng(0)
        depth = rng.uniform(500, 5000, size=400)
        # Label is depth-driven: positives are deep cells.
        vp = depth >= np.median(depth)
        idx = _depth_match_indices(vp, depth, n_bins=10)
        assert vp[idx].sum() == (~vp[idx]).sum()

    def test_matching_removes_depth_gap(self):
        # Label is depth-BIASED but not a step function of depth, so bins contain
        # both classes and matching can equalize them.
        rng = np.random.default_rng(2)
        depth = rng.uniform(500, 5000, size=1500)
        p = (depth - depth.min()) / (depth.max() - depth.min())  # deeper → more likely +
        vp = rng.random(len(depth)) < p
        gap_before = abs(np.median(depth[vp]) - np.median(depth[~vp]))
        idx = _depth_match_indices(vp, depth, n_bins=20)
        matched_pos = depth[idx][vp[idx]]
        matched_neg = depth[idx][~vp[idx]]
        gap_after = abs(np.median(matched_pos) - np.median(matched_neg))
        assert gap_after < gap_before


class TestLabelDepthMatchIntegration:
    """End-to-end: label and depth_match options run and are recorded."""

    def _setup_files(self, tmp_path):
        host_adata = _make_host_adata(n_obs=120, n_vars=50, raw=True)
        virus_adata = _make_virus_adata(n_obs=120)
        host_h5ad = tmp_path / "host.h5ad"
        virus_h5ad = tmp_path / "virus.h5ad"
        host_adata.write_h5ad(host_h5ad)
        virus_adata.write_h5ad(virus_h5ad)
        analysis_txt = tmp_path / "analysis.txt"
        analysis_txt.write_text("VIRUS_A\nVIRUS_B\n")
        return str(virus_h5ad), str(host_h5ad), str(analysis_txt), str(tmp_path / "hr")

    def test_cpm_label_recorded_in_metrics(self, tmp_path):
        virus_h5ad, host_h5ad, analysis_txt, out_dir = self._setup_files(tmp_path)
        run_hostresponse(
            virus_h5ad=virus_h5ad,
            host_h5ad=host_h5ad,
            viral_accessions_file=analysis_txt,
            out_dir=out_dir,
            use_hvg=False,
            seeds=DEFAULT_SEEDS[:3],
            n_stab_iter=10,
            stab_min_prob=0.3,
            detection_threshold=1,
            label="cpm",
        )
        df = pd.read_csv(Path(out_dir) / "hostresponse_metrics.csv")
        assert (df["label"] == "cpm").all()

    def test_depth_match_recorded_in_metrics(self, tmp_path):
        virus_h5ad, host_h5ad, analysis_txt, out_dir = self._setup_files(tmp_path)
        run_hostresponse(
            virus_h5ad=virus_h5ad,
            host_h5ad=host_h5ad,
            viral_accessions_file=analysis_txt,
            out_dir=out_dir,
            use_hvg=False,
            seeds=DEFAULT_SEEDS[:3],
            n_stab_iter=10,
            stab_min_prob=0.3,
            detection_threshold=1,
            depth_match=True,
        )
        df = pd.read_csv(Path(out_dir) / "hostresponse_metrics.csv")
        assert bool(df["depth_matched"].iloc[0]) is True

    def test_invalid_label_raises_at_entry(self, tmp_path):
        virus_h5ad, host_h5ad, analysis_txt, out_dir = self._setup_files(tmp_path)
        with pytest.raises(ValueError, match="label must be one of"):
            run_hostresponse(
                virus_h5ad=virus_h5ad,
                host_h5ad=host_h5ad,
                viral_accessions_file=analysis_txt,
                out_dir=out_dir,
                label="nonsense",
            )


# ── SH1.3 %mito control ───────────────────────────────────────────────────────


class TestMitoGeneMask:
    def test_matches_mt_symbol_prefix(self):
        mask = _mt_gene_mask(["ACTB", "MT-CO1", "mt-nd2", "GAPDH"])
        assert mask.tolist() == [False, True, True, False]

    def test_matches_ensembl_mt_id_with_and_without_version(self):
        mask = _mt_gene_mask(["ENSG00000198804", "ENSG00000198804.2", "ENSG00000075624"])
        assert mask.tolist() == [True, True, False]


class TestMitoControlEValues:
    def test_mito_covariate_removes_mito_driven_signal(self):
        # Label is driven by %mito; a gene that is only a noisy proxy of %mito
        # should collapse to OR~1 once %mito is a covariate.
        rng = np.random.default_rng(0)
        n = 600
        depth = rng.uniform(500, 5000, size=n)
        pct_mito = rng.uniform(1, 30, size=n)
        y = (pct_mito >= np.median(pct_mito)).astype(int)
        zpm = (pct_mito - pct_mito.mean()) / pct_mito.std()
        gene = zpm + rng.normal(0, 1.0, size=n)  # proxy of %mito
        without = _per_gene_evalues(gene.reshape(-1, 1), ["g"], y, depth)
        with_mito = _per_gene_evalues(gene.reshape(-1, 1), ["g"], y, depth, pct_mito=pct_mito)
        # Adjusting for %mito pulls the odds ratio closer to 1.
        assert abs(with_mito.loc[0, "adj_OR"] - 1.0) < abs(without.loc[0, "adj_OR"] - 1.0)

    def test_leave_one_out_avoids_self_suppression(self):
        # An MT gene tested against a %mito covariate that INCLUDES it is trivially
        # suppressed (circularity). Leave-one-out should give a less-suppressed,
        # finite odds ratio than naive inclusion.
        rng = np.random.default_rng(1)
        n = 500
        depth = rng.uniform(500, 5000, size=n)
        mt_gene_raw = rng.integers(0, 50, size=n).astype(float)
        other_mt = rng.integers(0, 200, size=n).astype(float)
        raw_total = depth
        mt_total = mt_gene_raw + other_mt
        pct_mito = mt_total / np.maximum(raw_total, 1) * 100
        y = (mt_gene_raw >= np.median(mt_gene_raw)).astype(int)
        gene = np.log1p(mt_gene_raw)
        naive = _per_gene_evalues(gene.reshape(-1, 1), ["MT-XX"], y, depth, pct_mito=pct_mito)
        loo = _per_gene_evalues(
            gene.reshape(-1, 1),
            ["MT-XX"],
            y,
            depth,
            pct_mito=pct_mito,
            mt_total_counts=mt_total,
            raw_total=raw_total,
            mt_self_counts={"MT-XX": mt_gene_raw},
        )
        assert np.isfinite(loo.loc[0, "adj_OR"])
        assert loo.loc[0, "adj_OR"] >= naive.loc[0, "adj_OR"]


class TestMitoControlIntegration:
    def _setup_files(self, tmp_path, mt: bool):
        n_obs, n_vars = 120, 40
        host = _make_host_adata(n_obs=n_obs, n_vars=n_vars, raw=True)
        if mt:
            # Rename a few genes to mitochondrial symbols.
            names = list(host.var_names)
            for i, sym in enumerate(["MT-CO1", "MT-ND2", "MT-CYB"]):
                names[i] = sym
            host.var_names = names
        virus = _make_virus_adata(n_obs=n_obs)
        host_p, virus_p = tmp_path / "host.h5ad", tmp_path / "virus.h5ad"
        host.write_h5ad(host_p)
        virus.write_h5ad(virus_p)
        atxt = tmp_path / "analysis.txt"
        atxt.write_text("VIRUS_A\nVIRUS_B\n")
        return str(virus_p), str(host_p), str(atxt), str(tmp_path / "hr")

    def test_mito_controlled_true_when_mt_genes_present(self, tmp_path):
        virus_h5ad, host_h5ad, atxt, out_dir = self._setup_files(tmp_path, mt=True)
        run_hostresponse(
            virus_h5ad=virus_h5ad,
            host_h5ad=host_h5ad,
            viral_accessions_file=atxt,
            out_dir=out_dir,
            use_hvg=False,
            seeds=DEFAULT_SEEDS[:3],
            n_stab_iter=10,
            stab_min_prob=0.3,
            detection_threshold=1,
            control_mito=True,
        )
        df = pd.read_csv(Path(out_dir) / "hostresponse_metrics.csv")
        assert "mito_controlled" in df.columns
        assert bool(df["mito_controlled"].iloc[0]) is True

    def test_mito_controlled_false_when_no_mt_genes(self, tmp_path):
        virus_h5ad, host_h5ad, atxt, out_dir = self._setup_files(tmp_path, mt=False)
        run_hostresponse(
            virus_h5ad=virus_h5ad,
            host_h5ad=host_h5ad,
            viral_accessions_file=atxt,
            out_dir=out_dir,
            use_hvg=False,
            seeds=DEFAULT_SEEDS[:3],
            n_stab_iter=10,
            stab_min_prob=0.3,
            detection_threshold=1,
            control_mito=True,
        )
        df = pd.read_csv(Path(out_dir) / "hostresponse_metrics.csv")
        assert bool(df["mito_controlled"].iloc[0]) is False


# ── SH2.1 gene-symbol annotation ──────────────────────────────────────────────


class TestSymbolAnnotation:
    def test_looks_like_ensembl_true(self):
        from viralscan._internal.scripts.hostresponse import _looks_like_ensembl

        assert _looks_like_ensembl(["ENSG00000141510", "ENSG00000012048"])

    def test_looks_like_ensembl_false_for_symbols(self):
        from viralscan._internal.scripts.hostresponse import _looks_like_ensembl

        assert not _looks_like_ensembl(["TP53", "BRCA1", "ACTB"])

    def test_add_symbol_column_maps_and_positions(self):
        from viralscan._internal.scripts.hostresponse import _add_symbol_column

        df = pd.DataFrame(
            {"gene": ["ENSG00000141510.1", "ENSG00000012048"], "weight_mean": [1.0, 2.0]}
        )
        out = _add_symbol_column(df, {"ENSG00000141510": "TP53", "ENSG00000012048": "BRCA1"})
        assert list(out.columns) == ["gene", "symbol", "weight_mean"]
        assert out["symbol"].tolist() == ["TP53", "BRCA1"]

    def test_add_symbol_column_noop_without_map(self):
        from viralscan._internal.scripts.hostresponse import _add_symbol_column

        df = pd.DataFrame({"gene": ["ENSG1"], "weight_mean": [1.0]})
        out = _add_symbol_column(df, {})
        assert "symbol" not in out.columns

    def test_map_empty_returns_empty(self):
        from viralscan._internal.scripts.hostresponse import _map_ensembl_to_symbols

        assert _map_ensembl_to_symbols([]) == {}


# ── SH2.2 genome-wide depth-adjusted differential test ────────────────────────


class TestBHFdr:
    def test_monotone_and_bounded(self):
        from viralscan._internal.scripts.hostresponse import _bh_fdr

        p = np.array([0.001, 0.01, 0.5, 0.9])
        fdr = _bh_fdr(p)
        assert np.all(fdr >= p)  # BH-adjusted >= raw p
        assert np.all((fdr >= 0) & (fdr <= 1))

    def test_empty(self):
        from viralscan._internal.scripts.hostresponse import _bh_fdr

        assert _bh_fdr(np.array([])).size == 0

    def test_nan_p_value_stays_nan_and_does_not_poison_the_rest(self, caplog):
        """B-12: one NaN p must not turn the whole FDR column NaN."""
        from viralscan._internal.scripts.hostresponse import _bh_fdr

        fdr = _bh_fdr([0.01, 0.02, np.nan])
        np.testing.assert_allclose(fdr[:2], [0.02, 0.02])  # BH over the two finite p
        assert np.isnan(fdr[2])
        assert "NaN" in caplog.text


class TestGenomeWideDifferential:
    def test_recovers_true_gene_and_adjusts_depth(self):
        from viralscan._internal.scripts.hostresponse import _genome_wide_differential

        rng = np.random.default_rng(0)
        n = 400
        depth = rng.uniform(500, 5000, size=n)
        y = rng.integers(0, 2, size=n)
        real = y * 1.5 + rng.normal(0, 1, size=n)  # true, depth-free signal
        depth_proxy = (np.log1p(depth) - np.log1p(depth).mean()) + rng.normal(0, 0.1, n)  # ~depth
        noise = rng.normal(0, 1, size=n)
        X = np.column_stack([real, depth_proxy, noise])
        df = _genome_wide_differential(X, ["real", "depth_proxy", "noise"], y, depth)
        assert set(df.columns) >= {"gene", "partial_r", "p_value", "fdr", "direction"}
        # The real gene is significant; the depth proxy is not (adjusted away).
        real_fdr = df.loc[df["gene"] == "real", "fdr"].iloc[0]
        proxy_fdr = df.loc[df["gene"] == "depth_proxy", "fdr"].iloc[0]
        assert real_fdr < 0.05
        assert proxy_fdr > real_fdr

    def test_pvalue_matches_ols_with_covariate_dof(self):
        """B-13: df = n - 2 - k, i.e. the exact OLS t-test of y on the covariates."""
        from scipy import stats

        from viralscan._internal.scripts.hostresponse import _genome_wide_differential

        rng = np.random.default_rng(3)
        n = 14
        y = np.r_[np.ones(7), np.zeros(7)].astype(int)
        depth = rng.integers(1000, 5000, n).astype(float)
        x = rng.normal(size=(n, 1)) + 0.8 * y[:, None]
        got = _genome_wide_differential(x, ["g"], y, depth)["p_value"].iloc[0]
        design = np.column_stack([y, np.ones(n), np.log1p(depth)]).astype(float)
        beta, *_ = np.linalg.lstsq(design, x[:, 0], rcond=None)
        resid = x[:, 0] - design @ beta
        dof = n - design.shape[1]
        se = np.sqrt(resid @ resid / dof * np.linalg.inv(design.T @ design)[0, 0])
        expected = 2 * stats.t.sf(abs(beta[0] / se), dof)
        assert got == pytest.approx(expected, rel=1e-6)

    def test_zero_variance_gene_has_no_direction_and_is_outside_bh_family(self):
        from viralscan._internal.scripts.hostresponse import _genome_wide_differential

        rng = np.random.default_rng(1)
        n = 60
        y = np.r_[np.ones(15), np.zeros(45)].astype(int)
        X = np.column_stack([np.full(n, 3.0), y + rng.normal(0, 0.5, n), rng.normal(size=n)])
        df = _genome_wide_differential(X, ["const", "sig", "noise"], y, rng.uniform(1e3, 5e3, n))
        const = df[df["gene"] == "const"].iloc[0]
        assert const["direction"] == "none"
        assert np.isnan(const["partial_r"]) and np.isnan(const["p_value"])
        assert np.isnan(const["fdr"])
        assert df.loc[df["gene"] == "sig", "fdr"].iloc[0] < 0.05

    def test_too_few_cells_returns_nan_table(self, caplog):
        from viralscan._internal.scripts.hostresponse import _genome_wide_differential

        df = _genome_wide_differential(
            np.random.default_rng(0).normal(size=(4, 2)),
            ["a", "b"],
            np.array([1, 1, 0, 0]),
            np.array([10.0, 20.0, 30.0, 40.0]),
        )  # n=4 <= k+3 (k=1)
        assert df["p_value"].isna().all() and df["fdr"].isna().all()
        assert (df["direction"] == "none").all()
        assert "too few" in caplog.text

    def test_integration_writes_differential(self, tmp_path):
        host = _make_host_adata(n_obs=120, n_vars=40, raw=True)
        virus = _make_virus_adata(n_obs=120)
        host_p, virus_p = tmp_path / "host.h5ad", tmp_path / "virus.h5ad"
        host.write_h5ad(host_p)
        virus.write_h5ad(virus_p)
        atxt = tmp_path / "analysis.txt"
        atxt.write_text("VIRUS_A\nVIRUS_B\n")
        out_dir = tmp_path / "hr"
        run_hostresponse(
            virus_h5ad=str(virus_p),
            host_h5ad=str(host_p),
            viral_accessions_file=str(atxt),
            out_dir=str(out_dir),
            use_hvg=False,
            seeds=DEFAULT_SEEDS[:3],
            n_stab_iter=10,
            stab_min_prob=0.3,
            detection_threshold=1,
            differential=True,
        )
        diff = pd.read_csv(out_dir / "VIRUS_A_differential.csv")
        assert {"gene", "partial_r", "p_value", "fdr", "direction"}.issubset(diff.columns)
        assert len(diff) == 40  # genome-wide (all genes)

    @pytest.mark.parametrize(
        "use_hvg, family, n_genes", [(True, "selected_host_hvg", 4), (False, "all_host_genes", 40)]
    )
    def test_differential_reports_actual_test_family_and_cell_inference(
        self, tmp_path, monkeypatch, use_hvg, family, n_genes
    ):
        from viralscan._internal.scripts import hostresponse as hr

        host = _make_host_adata(n_obs=80, n_vars=40, raw=True)
        virus = _make_virus_adata(n_obs=80)
        host_p, virus_p = tmp_path / "host.h5ad", tmp_path / "virus.h5ad"
        host.write_h5ad(host_p)
        virus.write_h5ad(virus_p)
        atxt = tmp_path / "analysis.txt"
        atxt.write_text("VIRUS_A\nVIRUS_B\n")
        original = hr._select_features

        def select(adata, use_hvg):
            matrix, genes = original(adata, use_hvg=False)
            return (matrix[:, :4], genes[:4]) if use_hvg else (matrix, genes)

        monkeypatch.setattr(hr, "_select_features", select)
        out = tmp_path / "hr"
        run_hostresponse(
            str(virus_p),
            str(host_p),
            str(atxt),
            str(out),
            use_hvg=use_hvg,
            seeds=[0],
            n_stab_iter=1,
            detection_threshold=1,
            differential=True,
        )
        diff = pd.read_csv(out / "VIRUS_A_differential.csv")
        assert len(diff) == n_genes
        assert set(diff["gene"]) == {f"gene_{i}" for i in range(n_genes)}
        assert diff["fdr_family"].eq(family).all()
        assert diff["n_genes_tested"].eq(n_genes).all()
        assert diff["n_finite_pvalues"].eq(np.isfinite(diff["p_value"]).sum()).all()
        assert diff["inference_unit"].eq("cell").all()
        assert not diff["donor_adjusted"].any()


# ── SH1.1 close-out: evalue_flag + model_auc_depth_adjusted ──────────────────


class TestEvalueFlag:
    """Per-gene E-value flag column (fragile / moderate / robust)."""

    def test_evalue_flag_column_exists(self):
        rng = np.random.default_rng(5)
        n = 200
        depth = rng.uniform(500, 5000, size=n)
        y = rng.integers(0, 2, size=n)
        gene = y * 2.0 + rng.normal(0, 1, size=n)
        df = _per_gene_evalues(gene.reshape(-1, 1), ["gene_0"], y, depth)
        assert "evalue_flag" in df.columns

    def test_depth_proxy_gene_is_not_robust(self):
        # Gene correlated with depth → depth-adjusted OR collapses → E-value < 3 → fragile or moderate
        # (adjusting for depth removes the apparent signal, so the gene cannot be "robust")
        rng = np.random.default_rng(6)
        n = 600
        depth = rng.uniform(500, 5000, size=n)
        y = (depth >= np.median(depth)).astype(int)
        zlogd = (np.log1p(depth) - np.log1p(depth).mean()) / np.log1p(depth).std()
        gene = zlogd + rng.normal(0, 1.0, size=n)
        df = _per_gene_evalues(gene.reshape(-1, 1), ["depth_proxy"], y, depth)
        assert df.loc[0, "evalue_flag"] != "robust", (
            f"expected not 'robust', got '{df.loc[0, 'evalue_flag']}' "
            f"(E_value={df.loc[0, 'E_value']:.3f})"
        )

    def test_independent_gene_is_robust(self):
        # Gene carrying genuine label information (depth-free) → large adj_OR → robust
        rng = np.random.default_rng(7)
        n = 400
        depth = rng.uniform(500, 5000, size=n)
        y = rng.integers(0, 2, size=n)
        gene = y * 3.0 + rng.normal(0, 0.5, size=n)  # very strong depth-free signal
        df = _per_gene_evalues(gene.reshape(-1, 1), ["real_gene"], y, depth)
        assert df.loc[0, "evalue_flag"] == "robust", (
            f"expected 'robust', got '{df.loc[0, 'evalue_flag']}' "
            f"(E_value={df.loc[0, 'E_value']:.3f})"
        )

    def test_flag_values_are_valid(self):
        rng = np.random.default_rng(8)
        n = 200
        depth = rng.uniform(500, 5000, size=n)
        y = rng.integers(0, 2, size=n)
        X = rng.normal(0, 1, size=(n, 5))
        df = _per_gene_evalues(X, [f"g{i}" for i in range(5)], y, depth)
        assert set(df["evalue_flag"].unique()).issubset({"fragile", "moderate", "robust"})

    def test_evalue_flag_written_to_depth_diagnostics_csv(self, tmp_path):
        """Integration: depth_diagnostics.csv contains evalue_flag."""
        host = _make_host_adata(n_obs=80, n_vars=30, raw=True)
        virus = _make_virus_adata(n_obs=80)
        host_p, virus_p = tmp_path / "host.h5ad", tmp_path / "virus.h5ad"
        host.write_h5ad(host_p)
        virus.write_h5ad(virus_p)
        atxt = tmp_path / "analysis.txt"
        atxt.write_text("VIRUS_A\nVIRUS_B\n")
        out_dir = tmp_path / "hr"
        run_hostresponse(
            virus_h5ad=str(virus_p),
            host_h5ad=str(host_p),
            viral_accessions_file=str(atxt),
            out_dir=str(out_dir),
            use_hvg=False,
            seeds=DEFAULT_SEEDS[:2],
            n_stab_iter=10,
            stab_min_prob=0.3,
            detection_threshold=1,
        )
        diag = out_dir / "VIRUS_A_depth_diagnostics.csv"
        assert diag.exists(), "depth_diagnostics.csv not written for VIRUS_A"
        df = pd.read_csv(diag)
        assert "evalue_flag" in df.columns
        assert set(df["evalue_flag"].unique()).issubset({"fragile", "moderate", "robust"})


class TestPanelDepthAdjustedAuc:
    """model_auc_depth_adjusted: stable-gene panel with log(depth) covariate."""

    def test_depth_driven_label_returns_high_adj_auc(self):
        # When the label IS depth, adding depth as covariate makes the panel's
        # apparent AUC high — the depth channel alone explains the label.
        rng = np.random.default_rng(10)
        n = 300
        depth = rng.uniform(500, 5000, size=n)
        y_bool = depth >= np.median(depth)
        pos_idx = np.where(y_bool)[0]
        neg_idx = np.where(~y_bool)[0]
        # Construct a panel gene that correlates with depth
        gene = np.log1p(depth) + rng.normal(0, 0.1, size=n)
        X_panel = gene.reshape(-1, 1).astype(np.float32)
        result = _panel_depth_adjusted_auc(pos_idx, neg_idx, X_panel, depth, DEFAULT_SEEDS[:3])
        assert result is not None
        assert result["mean"] > 0.8

    def test_returns_none_when_too_few_cells(self):
        # With only 1 positive cell _balanced_split always returns None, so
        # _panel_depth_adjusted_auc should propagate None gracefully.
        rng = np.random.default_rng(11)
        n = 10
        depth = rng.uniform(500, 5000, size=n)
        pos_idx = np.array([0])  # only 1 positive
        neg_idx = np.arange(1, n)
        X_panel = rng.normal(0, 1, size=(n, 2)).astype(np.float32)
        result = _panel_depth_adjusted_auc(pos_idx, neg_idx, X_panel, depth, DEFAULT_SEEDS[:2])
        assert result is None

    def test_metrics_has_depth_adjusted_auc_columns(self, tmp_path):
        """Integration: hostresponse_metrics.csv contains model_auc_depth_adjusted_mean/sd."""
        host = _make_host_adata(n_obs=80, n_vars=30, raw=True)
        virus = _make_virus_adata(n_obs=80)
        host_p, virus_p = tmp_path / "host.h5ad", tmp_path / "virus.h5ad"
        host.write_h5ad(host_p)
        virus.write_h5ad(virus_p)
        atxt = tmp_path / "analysis.txt"
        atxt.write_text("VIRUS_A\nVIRUS_B\n")
        out_dir = tmp_path / "hr"
        run_hostresponse(
            virus_h5ad=str(virus_p),
            host_h5ad=str(host_p),
            viral_accessions_file=str(atxt),
            out_dir=str(out_dir),
            use_hvg=False,
            seeds=DEFAULT_SEEDS[:2],
            n_stab_iter=10,
            stab_min_prob=0.3,
            detection_threshold=1,
        )
        df = pd.read_csv(out_dir / "hostresponse_metrics.csv")
        # VIRUS_A has ≥20 positive cells — depth_adj_auc should be computed.
        virus_a = df[df["virus"] == "VIRUS_A"]
        assert not virus_a.empty
        assert "model_auc_depth_adjusted_mean" in df.columns
        assert "model_auc_depth_adjusted_sd" in df.columns


class TestRunConfigNewHostresponseFields:
    """New hostresponse RunConfig fields default and round-trip correctly."""

    def test_defaults_match_spec(self):
        from viralscan._internal.defaults import DEFAULTS
        from viralscan._internal.runconfig import RunConfig

        rc = RunConfig()
        assert rc.hostresponse_label == DEFAULTS["hostresponse_label"]
        assert rc.hostresponse_depth_match == DEFAULTS["hostresponse_depth_match"]
        assert rc.hostresponse_control_mito == DEFAULTS["hostresponse_control_mito"]
        assert rc.hostresponse_differential == DEFAULTS["hostresponse_differential"]

    def test_fields_serialize_to_the_config_dict(self):
        from viralscan._internal.runconfig import RunConfig

        rc = RunConfig(
            hostresponse_label="cpm",
            hostresponse_depth_match=True,
            hostresponse_control_mito=False,
            hostresponse_differential=True,
        )
        args = rc.to_dict()
        assert args["hostresponse_label"] == "cpm"
        assert args["hostresponse_depth_match"] is True
        assert args["hostresponse_control_mito"] is False
        assert args["hostresponse_differential"] is True


class TestStaleHostresponseOutputs:
    """SW-04: a virus below MIN_VIRUS_CELLS under the new method is skipped with
    a bare `continue`, so its previous CSVs survived into the rerun tree.
    """

    def test_removes_per_virus_csvs_including_configurable_enrichment(self, tmp_path):
        from viralscan._internal.scripts.hostresponse import clear_stale_virus_outputs

        owned = [
            "EBV_gene_weights.csv",
            "EBV_stability.csv",
            "EBV_depth_diagnostics.csv",
            "EBV_differential.csv",
            "EBV_enrichment_GO_Biological_Process_2023.csv",
        ]
        for name in owned:
            (tmp_path / name).write_text("x", encoding="utf-8")
        (tmp_path / "hostresponse_metrics.csv").write_text("keep", encoding="utf-8")

        removed = clear_stale_virus_outputs(tmp_path)

        assert len(removed) == len(owned)
        # The run-level metrics summary is rewritten wholesale, not per virus.
        assert (tmp_path / "hostresponse_metrics.csv").is_file()
        for name in owned:
            assert not (tmp_path / name).exists()

    def test_absent_directory_is_not_an_error(self, tmp_path):
        from viralscan._internal.scripts.hostresponse import clear_stale_virus_outputs

        assert clear_stale_virus_outputs(tmp_path / "nope") == []
