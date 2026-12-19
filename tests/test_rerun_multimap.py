"""Tests for _swap_multimap_layer and the rerun-multimap CLI subcommand."""

from __future__ import annotations

import os
from pathlib import Path
from unittest.mock import patch

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

ALIAS_LAYERS = {
    "counts_corrected",
    "counts_original",
    "counts_combined",
    "counts_host_viral_selected_sibling_weighted",
}


def _make_multimap_h5ad(path: Path) -> None:
    """Write a minimal multimap h5ad with all three pre-stored non-EM layers."""
    n_cells, n_genes = 4, 6
    base = sparse.csr_matrix(np.zeros((n_cells, n_genes), dtype=np.float32))

    # Distinct sentinel data so we can tell layers apart after the swap.
    equal = sparse.csr_matrix(np.ones((n_cells, n_genes), dtype=np.float32) * 1.0)
    hc = sparse.csr_matrix(np.ones((n_cells, n_genes), dtype=np.float32) * 2.0)
    uw = sparse.csr_matrix(np.ones((n_cells, n_genes), dtype=np.float32) * 3.0)

    # Per-method host-viral evidence layers (B3): distinct sentinels so a swap
    # that leaves counts_host_viral_selected stale is visible.
    hv_equal = sparse.csr_matrix(np.ones((n_cells, n_genes), dtype=np.float32) * 4.0)
    hv_hc = sparse.csr_matrix(np.ones((n_cells, n_genes), dtype=np.float32) * 5.0)
    hv_uw = sparse.csr_matrix(np.ones((n_cells, n_genes), dtype=np.float32) * 6.0)

    adata = ad.AnnData(
        X=base,
        obs=pd.DataFrame(index=[f"cell{i}" for i in range(n_cells)]),
        var=pd.DataFrame(index=[f"gene{i}" for i in range(n_genes)]),
    )
    adata.layers["counts_ambiguous_allocated"] = base.copy()
    adata.layers["counts_unique"] = base.copy()
    adata.layers["counts_multimap_equal"] = equal
    adata.layers["counts_multimap_host_conservative"] = hc
    adata.layers["counts_multimap_unique_weighted"] = uw
    adata.layers["counts_host_viral_selected"] = hv_equal.copy()
    adata.layers["counts_host_viral_selected_equal"] = hv_equal
    adata.layers["counts_host_viral_selected_host_conservative"] = hv_hc
    adata.layers["counts_host_viral_selected_unique_weighted"] = hv_uw
    adata.uns["multimap_method"] = "equal"
    adata.uns["count_schema_version"] = "3.0.0"
    adata.write_h5ad(str(path))


class TestSwapMultimapLayer:
    def test_swap_to_host_conservative(self, tmp_path: Path) -> None:
        from viralscan._internal.menu import _swap_multimap_layer

        h5ad = tmp_path / "multimap.h5ad"
        _make_multimap_h5ad(h5ad)

        result = _swap_multimap_layer(h5ad, "host-conservative")

        assert result is True
        adata = ad.read_h5ad(str(h5ad))
        # the allocation must now hold the host-conservative data (sentinel = 2.0)
        assert adata.layers["counts_ambiguous_allocated"].toarray().max() == pytest.approx(2.0)
        assert adata.X.toarray().max() == pytest.approx(2.0)
        # B3: the method-dependent host-viral evidence layer must swap too
        # (host-conservative sentinel = 5.0), not stay at the equal-method one.
        assert adata.layers["counts_host_viral_selected"].toarray().max() == pytest.approx(5.0)
        assert adata.uns["multimap_method"] == "host-conservative"

    def test_swap_to_equal(self, tmp_path: Path) -> None:
        from viralscan._internal.menu import _swap_multimap_layer

        h5ad = tmp_path / "multimap.h5ad"
        _make_multimap_h5ad(h5ad)

        result = _swap_multimap_layer(h5ad, "equal")

        assert result is True
        adata = ad.read_h5ad(str(h5ad))
        assert adata.layers["counts_ambiguous_allocated"].toarray().max() == pytest.approx(1.0)
        assert adata.uns["multimap_method"] == "equal"

    def test_swap_to_unique_weighted(self, tmp_path: Path) -> None:
        from viralscan._internal.menu import _swap_multimap_layer

        h5ad = tmp_path / "multimap.h5ad"
        _make_multimap_h5ad(h5ad)

        result = _swap_multimap_layer(h5ad, "unique-weighted")

        assert result is True
        adata = ad.read_h5ad(str(h5ad))
        assert adata.layers["counts_ambiguous_allocated"].toarray().max() == pytest.approx(3.0)
        assert adata.layers["counts_host_viral_selected"].toarray().max() == pytest.approx(6.0)
        assert adata.uns["multimap_method"] == "unique-weighted"

    def test_returns_false_when_host_viral_layer_missing(self, tmp_path: Path) -> None:
        """B3: a v3 h5ad with the count layers but without the per-method
        host-viral layers must NOT be swapped — the stale evidence tier would
        mislabel the new method. Caller falls back to a full rerun."""
        from viralscan._internal.menu import _swap_multimap_layer

        h5ad = tmp_path / "multimap.h5ad"
        _make_multimap_h5ad(h5ad)
        adata = ad.read_h5ad(h5ad)
        for layer in (
            "counts_host_viral_selected_equal",
            "counts_host_viral_selected_host_conservative",
            "counts_host_viral_selected_unique_weighted",
        ):
            del adata.layers[layer]
        adata.write_h5ad(h5ad)

        assert _swap_multimap_layer(h5ad, "host-conservative") is False
        adata2 = ad.read_h5ad(h5ad)
        assert adata2.uns["multimap_method"] == "equal"

    def test_swap_writes_no_alias_layers(self, tmp_path: Path) -> None:
        from viralscan._internal.menu import _swap_multimap_layer

        h5ad = tmp_path / "multimap.h5ad"
        _make_multimap_h5ad(h5ad)
        assert _swap_multimap_layer(h5ad, "host-conservative") is True
        assert not ALIAS_LAYERS & set(ad.read_h5ad(h5ad).layers)

    def test_old_run_with_only_alias_names_still_swaps(self, tmp_path: Path) -> None:
        """An earlier version wrote counts_original / counts_corrected / counts_combined
        and a sibling-weighted copy of the equal layer, and may lack the canonical names."""
        from viralscan._internal.menu import _swap_multimap_layer

        h5ad = tmp_path / "multimap.h5ad"
        _make_multimap_h5ad(h5ad)
        adata = ad.read_h5ad(h5ad)
        adata.layers["counts_original"] = adata.layers.pop("counts_unique")
        adata.layers["counts_corrected"] = adata.layers.pop("counts_ambiguous_allocated")
        adata.layers["counts_combined"] = adata.X.copy()
        adata.layers["counts_host_viral_selected_sibling_weighted"] = adata.layers.pop(
            "counts_host_viral_selected_equal"
        )
        adata.uns["multimap_diagnostics"] = {"sibling_identity_available": True}
        adata.write_h5ad(h5ad)

        assert _swap_multimap_layer(h5ad, "host-conservative") is True
        out = ad.read_h5ad(h5ad)
        assert out.layers["counts_ambiguous_allocated"].toarray().max() == pytest.approx(2.0)
        assert "counts_corrected" not in out.layers and "counts_combined" not in out.layers
        assert out.X.toarray().max() == pytest.approx(2.0)

        assert _swap_multimap_layer(h5ad, "sibling-weighted") is False  # no sibling layer here
        adata = ad.read_h5ad(h5ad)
        adata.layers["counts_multimap_sibling_weighted"] = adata.layers["counts_multimap_equal"]
        adata.write_h5ad(h5ad)
        assert _swap_multimap_layer(h5ad, "sibling-weighted") is True
        out = ad.read_h5ad(h5ad)
        assert out.layers["counts_host_viral_selected"].toarray().max() == pytest.approx(4.0)

    def test_sibling_weighted_uses_the_equal_host_viral_layer(self, tmp_path: Path) -> None:
        from viralscan._internal.menu import _swap_multimap_layer

        h5ad = tmp_path / "multimap.h5ad"
        _make_multimap_h5ad(h5ad)
        adata = ad.read_h5ad(h5ad)
        adata.layers["counts_multimap_sibling_weighted"] = adata.layers["counts_multimap_equal"]
        adata.uns["multimap_diagnostics"] = {"sibling_identity_available": True}
        adata.write_h5ad(h5ad)
        assert _swap_multimap_layer(h5ad, "sibling-weighted") is True
        out = ad.read_h5ad(h5ad)
        assert out.layers["counts_host_viral_selected"].toarray().max() == pytest.approx(4.0)
        assert out.uns["multimap_method"] == "sibling-weighted"

    def test_returns_false_when_layer_missing(self, tmp_path: Path) -> None:
        from viralscan._internal.menu import _swap_multimap_layer

        # Write h5ad without the pre-stored layers (simulates an older run).
        n_cells, n_genes = 2, 3
        adata = ad.AnnData(
            X=sparse.csr_matrix((n_cells, n_genes)),
            obs=pd.DataFrame(index=["c0", "c1"]),
            var=pd.DataFrame(index=["g0", "g1", "g2"]),
        )
        h5ad = tmp_path / "old.h5ad"
        adata.write_h5ad(str(h5ad))

        result = _swap_multimap_layer(h5ad, "host-conservative")

        assert result is False
        # File must be unchanged (no counts_ambiguous_allocated written).
        adata2 = ad.read_h5ad(str(h5ad))
        assert "counts_ambiguous_allocated" not in adata2.layers

    def test_pre_v3_h5ad_is_not_numerically_migrated(self, tmp_path: Path) -> None:
        from viralscan._internal.menu import _swap_multimap_layer

        h5ad = tmp_path / "legacy.h5ad"
        _make_multimap_h5ad(h5ad)
        adata = ad.read_h5ad(h5ad)
        del adata.uns["count_schema_version"]
        before = adata.X.copy()
        adata.write_h5ad(h5ad)

        assert _swap_multimap_layer(h5ad, "host-conservative") is False
        np.testing.assert_array_equal(ad.read_h5ad(h5ad).X.toarray(), before.toarray())

    def test_other_layers_preserved_after_swap(self, tmp_path: Path) -> None:
        from viralscan._internal.menu import _swap_multimap_layer

        h5ad = tmp_path / "multimap.h5ad"
        _make_multimap_h5ad(h5ad)

        _swap_multimap_layer(h5ad, "host-conservative")

        adata = ad.read_h5ad(str(h5ad))
        assert "counts_multimap_equal" in adata.layers
        assert "counts_multimap_unique_weighted" in adata.layers


class TestRerunMultimapParser:
    def test_rerun_multimap_help(self) -> None:
        with patch("sys.argv", ["viralscan", "rerun", "multimap", "--help"]):
            from viralscan._internal.menu import create_help

            with pytest.raises(SystemExit) as exc:
                create_help()
        assert exc.value.code == 0

    def test_rerun_multimap_parses_method(self) -> None:
        with patch(
            "sys.argv",
            [
                "viralscan",
                "rerun",
                "multimap",
                "--run-dir",
                "source/",
                "-o",
                "out/",
                "--multimap-method",
                "host-conservative",
            ],
        ):
            from viralscan._internal.menu import create_help

            args = create_help()
        assert args._subcommand == "rerun-multimap"
        assert args.multimap_method == "host-conservative"
        assert args.run_dir == "source/"
        assert args.output == "out/"

    def test_rerun_multimap_rejects_unknown_method(self) -> None:
        with patch(
            "sys.argv",
            [
                "viralscan",
                "rerun",
                "multimap",
                "--run-dir",
                "source/",
                "-o",
                "out/",
                "--multimap-method",
                "bogus",
            ],
        ):
            from viralscan._internal.menu import create_help

            with pytest.raises(SystemExit):
                create_help()


class TestRerunLeavesSourceUntouched:
    """SW-19: drive the real ``_run_rerun_multimap``, with snakemake stubbed out."""

    @staticmethod
    def _source_run(root: Path) -> Path:
        from viralscan._internal.runconfig import RunConfig

        sample = root / "source" / "SAMPLE"
        (sample / "log").mkdir(parents=True)
        (sample / "log" / "multimap.done").touch()
        h5ad = sample / "kb-python" / "counts_unfiltered" / "adata_multimap.h5ad"
        h5ad.parent.mkdir(parents=True)
        _make_multimap_h5ad(h5ad)
        RunConfig(output=str(sample) + "/", cell_calling="none").to_yaml(sample / "config.yaml")
        return root / "source"

    @staticmethod
    def _sha(path: Path) -> str:
        import hashlib

        return hashlib.sha256(path.read_bytes()).hexdigest()

    def test_fast_layer_swap_writes_the_copy_not_the_source(self, tmp_path: Path) -> None:
        import argparse

        from viralscan._internal import menu

        source = self._source_run(tmp_path)
        rel = Path("SAMPLE/kb-python/counts_unfiltered/adata_multimap.h5ad")
        before = self._sha(source / rel)
        args = argparse.Namespace(
            run_dir=str(source),
            output=str(tmp_path / "rerun"),
            multimap_method="host-conservative",
            multimap_em_max_iter=None,
            multimap_em_tol=None,
            cores=1,
            verbose=False,
            quiet=True,
        )
        with (
            patch.object(menu, "_check_required_tools"),
            patch.object(menu, "_check_cell_caller_tools"),
            patch.object(menu, "_run_snakemake") as run,
        ):
            menu._run_rerun_multimap(args)

        assert self._sha(source / rel) == before, "rerun-multimap modified the source run"
        swapped = ad.read_h5ad(
            tmp_path
            / "rerun"
            / "SAMPLE"
            / "intermediate"
            / "kb-python"
            / "counts_unfiltered"
            / "adata_multimap.h5ad"
        )
        assert swapped.uns["multimap_method"] == "host-conservative"

        # snakemake reads the copy's config.yaml, whose `output` is the copy's sample dir
        # with the trailing separator the Snakefile's f"{config['output']}log/..." paths need.
        snakemake_argv = run.call_args_list[0].args[0]
        from viralscan._internal.runconfig import RunConfig

        config_file = tmp_path / "rerun" / "SAMPLE" / "config.yaml"
        assert snakemake_argv[-2:] == ["--configfile", str(config_file)]
        assert "--config" not in snakemake_argv
        assert RunConfig.from_yaml(config_file).output == f"{tmp_path / 'rerun' / 'SAMPLE'}{os.sep}"

    def test_rewritten_config_keeps_its_mtime_so_kb_count_is_not_rerun(
        self, tmp_path: Path
    ) -> None:
        """SW-22: config.yaml is an input of kb_count, host_filter and analysis.

        Rewriting it with a fresh mtime made snakemake's mtime trigger re-run
        kallisto and STAR on the FASTQs for what should be a layer swap.
        """
        import argparse

        from viralscan._internal import menu

        source = self._source_run(tmp_path)
        old = 1_000_000_000
        os.utime(source / "SAMPLE" / "config.yaml", (old, old))
        args = argparse.Namespace(
            run_dir=str(source),
            output=str(tmp_path / "rerun"),
            multimap_method="host-conservative",
            multimap_em_max_iter=None,
            multimap_em_tol=None,
            cores=1,
            verbose=False,
            quiet=True,
        )
        with (
            patch.object(menu, "_check_required_tools"),
            patch.object(menu, "_check_cell_caller_tools"),
            patch.object(menu, "_run_snakemake"),
        ):
            menu._run_rerun_multimap(args)

        copied = tmp_path / "rerun" / "SAMPLE" / "config.yaml"
        assert "host-conservative" in copied.read_text()  # it was rewritten
        assert copied.stat().st_mtime == old, "rewrite made config.yaml newer than outputs"

    @pytest.mark.parametrize("has_assignments", [False, True])
    def test_molecule_assignments_force_a_full_multimap_rerun(
        self, tmp_path: Path, has_assignments: bool
    ) -> None:
        """SW-03: a layer swap never re-reads the BUS file, so the per-molecule weights of the old
        method would survive in a tree labelled with the new one. Only a full pass rewrites them."""
        import argparse

        from viralscan._internal import menu

        source = self._source_run(tmp_path)
        if has_assignments:
            evidence = source / "SAMPLE" / "results" / "molecule_assignments.tsv.gz"
            evidence.parent.mkdir(parents=True)
            evidence.write_bytes(b"old method weights")
        args = argparse.Namespace(
            run_dir=str(source),
            output=str(tmp_path / "rerun"),
            multimap_method="host-conservative",
            multimap_em_max_iter=None,
            multimap_em_tol=None,
            cores=1,
            verbose=False,
            quiet=True,
        )
        with (
            patch.object(menu, "_check_required_tools"),
            patch.object(menu, "_check_cell_caller_tools"),
            patch.object(menu, "_run_snakemake"),
            patch.object(menu, "_swap_multimap_layer", wraps=menu._swap_multimap_layer) as swap,
        ):
            menu._run_rerun_multimap(args)

        marker = tmp_path / "rerun" / "SAMPLE" / "log" / "multimap.done"
        # fast swap keeps the multimap marker; a full rerun drops it so snakemake re-runs multimap
        assert marker.exists() is not has_assignments
        assert swap.called is not has_assignments


class TestRerunMultimapEmCellAf:
    """CI-TOOLS-01: ``rerun multimap --multimap-method em-cell-af`` (EM-CELL-AF-01) had no test."""

    def test_parser_accepts_the_hidden_method(self) -> None:
        argv = ["viralscan", "rerun", "multimap", "--run-dir", "source/", "-o", "out/"]
        with patch("sys.argv", [*argv, "--multimap-method", "em-cell-af"]):
            from viralscan._internal.menu import create_help

            assert create_help().multimap_method == "em-cell-af"

    @pytest.mark.parametrize(
        "method", ["em-cell-af", "em-global", "em-cell", "host-conservative-em-cell-af"]
    )
    def test_em_methods_take_the_full_rerun_and_write_the_method(
        self, tmp_path: Path, method: str
    ) -> None:
        """No layer stores an EM allocation, so the swap path must not run; the copy's
        config.yaml names the method that snakemake's multimap rule then computes."""
        import argparse

        from viralscan._internal import menu
        from viralscan._internal.runconfig import RunConfig

        source = TestRerunLeavesSourceUntouched._source_run(tmp_path)
        args = argparse.Namespace(
            run_dir=str(source),
            output=str(tmp_path / "rerun"),
            multimap_method=method,
            multimap_em_max_iter=None,
            multimap_em_tol=None,
            cores=1,
            verbose=False,
            quiet=True,
        )
        with (
            patch.object(menu, "_check_required_tools"),
            patch.object(menu, "_check_cell_caller_tools"),
            patch.object(menu, "_run_snakemake") as run,
            patch.object(menu, "_swap_multimap_layer") as swap,
        ):
            menu._run_rerun_multimap(args)

        assert not swap.called
        assert not (tmp_path / "rerun" / "SAMPLE" / "log" / "multimap.done").exists()
        config = RunConfig.from_yaml(tmp_path / "rerun" / "SAMPLE" / "config.yaml")
        assert config.multimap_method == method
        assert run.called
