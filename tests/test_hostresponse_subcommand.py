"""Tests for the 'viralscan rerun hostresponse' subcommand (parser + dispatch)."""

from __future__ import annotations

from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest

# ── Parser tests (no heavy deps) ──────────────────────────────────────────────


class TestHostresponseParser:
    def test_help_exits_zero(self) -> None:
        with patch("sys.argv", ["viralscan", "rerun", "hostresponse", "--help"]):
            from viralscan._internal.menu import create_help

            with pytest.raises(SystemExit) as exc:
                create_help()
        assert exc.value.code == 0

    def test_parses_required_args(self) -> None:
        with patch(
            "sys.argv",
            ["viralscan", "rerun", "hostresponse", "--run-dir", "out/", "--host-h5ad", "host.h5ad"],
        ):
            from viralscan._internal.menu import create_help

            args = create_help()
        assert args._subcommand == "hostresponse"
        assert args.run_dir == "out/"
        assert args.output is None
        assert args.host_h5ad == "host.h5ad"

    def test_requires_output(self) -> None:
        with patch("sys.argv", ["viralscan", "rerun", "hostresponse", "--host-h5ad", "host.h5ad"]):
            from viralscan._internal.menu import create_help

            with pytest.raises(SystemExit):
                create_help()

    def test_requires_host_h5ad(self) -> None:
        with patch("sys.argv", ["viralscan", "rerun", "hostresponse", "--run-dir", "out/"]):
            from viralscan._internal.menu import create_help

            with pytest.raises(SystemExit):
                create_help()

    def test_no_use_hvg_flag(self) -> None:
        with patch(
            "sys.argv",
            [
                "viralscan",
                "rerun",
                "hostresponse",
                "--run-dir",
                "out/",
                "--host-h5ad",
                "h.h5ad",
                "--no-use-hvg",
            ],
        ):
            from viralscan._internal.menu import create_help

            args = create_help()
        assert args.use_hvg is False

    def test_use_hvg_default_true(self) -> None:
        with patch(
            "sys.argv",
            ["viralscan", "rerun", "hostresponse", "--run-dir", "out/", "--host-h5ad", "h.h5ad"],
        ):
            from viralscan._internal.menu import create_help

            args = create_help()
        assert args.use_hvg is True

    def test_n_seeds_override(self) -> None:
        with patch(
            "sys.argv",
            [
                "viralscan",
                "rerun",
                "hostresponse",
                "--run-dir",
                "out/",
                "--host-h5ad",
                "h.h5ad",
                "--n-seeds",
                "3",
            ],
        ):
            from viralscan._internal.menu import create_help

            args = create_help()
        assert args.n_seeds == 3

    def test_n_seeds_default_none(self) -> None:
        with patch(
            "sys.argv",
            ["viralscan", "rerun", "hostresponse", "--run-dir", "out/", "--host-h5ad", "h.h5ad"],
        ):
            from viralscan._internal.menu import create_help

            args = create_help()
        assert args.n_seeds is None

    def test_enrichment_flag(self) -> None:
        with patch(
            "sys.argv",
            [
                "viralscan",
                "rerun",
                "hostresponse",
                "--run-dir",
                "out/",
                "--host-h5ad",
                "h.h5ad",
                "--enrichment",
            ],
        ):
            from viralscan._internal.menu import create_help

            args = create_help()
        assert args.enrichment is True

    def test_enrichment_default_false(self) -> None:
        with patch(
            "sys.argv",
            ["viralscan", "rerun", "hostresponse", "--run-dir", "out/", "--host-h5ad", "h.h5ad"],
        ):
            from viralscan._internal.menu import create_help

            args = create_help()
        assert args.enrichment is False

    def test_stab_min_prob_override(self) -> None:
        with patch(
            "sys.argv",
            [
                "viralscan",
                "rerun",
                "hostresponse",
                "--run-dir",
                "o/",
                "--host-h5ad",
                "h.h5ad",
                "--stab-min-prob",
                "0.75",
            ],
        ):
            from viralscan._internal.menu import create_help

            args = create_help()
        assert args.stab_min_prob == pytest.approx(0.75)

    def test_min_umi_override(self) -> None:
        with patch(
            "sys.argv",
            [
                "viralscan",
                "rerun",
                "hostresponse",
                "--run-dir",
                "o/",
                "--host-h5ad",
                "h.h5ad",
                "--min-molecules",
                "3",
            ],
        ):
            from viralscan._internal.menu import create_help

            args = create_help()
        assert args.hostresponse_min_umi == 3


# ── Dispatch tests ────────────────────────────────────────────────────────────


def _make_sample_dir(tmp_path: Path, output_suffix: str = "/") -> Path:
    """Create a minimal viralscan output dir with config.yaml and analysis.txt."""
    from viralscan._internal.runconfig import RunConfig

    sample_dir = tmp_path / "sample"
    sample_dir.mkdir()
    log_dir = sample_dir / "log"
    log_dir.mkdir()

    cfg = RunConfig(
        output=str(sample_dir) + "/",
        multimapping=True,
        detection_threshold=1,
    )
    cfg.to_yaml(sample_dir / "config.yaml")
    (log_dir / "analysis.txt").write_text("NC_001806.2\n")
    return sample_dir


def _make_args(sample_dir: Path, **overrides) -> MagicMock:
    """Build a minimal argparse Namespace for _run_hostresponse_subcommand."""
    args = MagicMock()
    args.run_dir = str(sample_dir)
    args.output = None
    args.host_h5ad = "host.h5ad"
    args.n_seeds = None
    args.n_stab_iter = None
    args.use_hvg = True
    args.stab_min_prob = None
    args.top_n_genes = None
    args.detection_threshold = None
    args.hostresponse_min_umi = None
    args.enrichment = False
    args.enrichment_db = None
    args.verbose = False
    args.quiet = False
    args.label = "raw"
    # The parser leaves these None; the run's config then decides.
    for name in (
        "cv",
        "groups",
        "cv_folds",
        "cell_type_column",
        "cell_types",
        "panel_in_fold",
        "permutations",
        "permutation_unit",
        "permutation_block",
        "min_negative_cells",
        "min_groups",
    ):
        setattr(args, name, None)
    for k, v in overrides.items():
        setattr(args, k, v)
    return args


class TestRunHostresponseSubcommand:
    def test_calls_run_hostresponse(self, tmp_path: Path) -> None:
        sample_dir = _make_sample_dir(tmp_path)
        fake_h5ad = sample_dir / "virus.h5ad"
        fake_h5ad.touch()

        mock_kb = MagicMock()
        mock_kb.current_adata.return_value = fake_h5ad

        with (
            patch(
                "viralscan._internal.kb_outputs.KbCountOutputs.from_config_output",
                return_value=mock_kb,
            ),
            patch("viralscan._internal.scripts.hostresponse.run_hostresponse") as mock_run,
        ):
            from viralscan._internal.menu import _run_hostresponse_subcommand

            _run_hostresponse_subcommand(_make_args(sample_dir))

        mock_run.assert_called_once()

    def test_default_out_dir_is_posthoc_and_output_overrides(self, tmp_path: Path) -> None:
        sample_dir = _make_sample_dir(tmp_path)
        fake_h5ad = sample_dir / "virus.h5ad"
        fake_h5ad.touch()
        mock_kb = MagicMock()
        mock_kb.current_adata.return_value = fake_h5ad
        from viralscan._internal.menu import _run_hostresponse_subcommand

        for output, expected in (
            (None, (sample_dir / "posthoc" / "hostresponse").resolve()),
            (str(tmp_path / "elsewhere"), (tmp_path / "elsewhere").resolve()),
        ):
            args = _make_args(sample_dir)
            args.output = output
            with (
                patch(
                    "viralscan._internal.kb_outputs.KbCountOutputs.from_config_output",
                    return_value=mock_kb,
                ),
                patch("viralscan._internal.scripts.hostresponse.run_hostresponse") as mock_run,
            ):
                _run_hostresponse_subcommand(args)
            assert Path(mock_run.call_args.kwargs["out_dir"]) == expected

    def test_passes_host_h5ad_to_run_hostresponse(self, tmp_path: Path) -> None:
        sample_dir = _make_sample_dir(tmp_path)
        fake_h5ad = sample_dir / "virus.h5ad"
        fake_h5ad.touch()

        mock_kb = MagicMock()
        mock_kb.current_adata.return_value = fake_h5ad

        with (
            patch(
                "viralscan._internal.kb_outputs.KbCountOutputs.from_config_output",
                return_value=mock_kb,
            ),
            patch("viralscan._internal.scripts.hostresponse.run_hostresponse") as mock_run,
        ):
            from viralscan._internal.menu import _run_hostresponse_subcommand

            _run_hostresponse_subcommand(_make_args(sample_dir, host_h5ad="custom_host.h5ad"))

        _, call_kwargs = mock_run.call_args
        assert call_kwargs["host_h5ad"] == "custom_host.h5ad"

    def test_out_dir_is_under_sample_dir(self, tmp_path: Path) -> None:
        sample_dir = _make_sample_dir(tmp_path)
        fake_h5ad = sample_dir / "virus.h5ad"
        fake_h5ad.touch()

        mock_kb = MagicMock()
        mock_kb.current_adata.return_value = fake_h5ad

        with (
            patch(
                "viralscan._internal.kb_outputs.KbCountOutputs.from_config_output",
                return_value=mock_kb,
            ),
            patch("viralscan._internal.scripts.hostresponse.run_hostresponse") as mock_run,
        ):
            from viralscan._internal.menu import _run_hostresponse_subcommand

            _run_hostresponse_subcommand(_make_args(sample_dir))

        _, call_kwargs = mock_run.call_args
        assert call_kwargs["out_dir"].endswith("hostresponse")

    def test_cli_n_seeds_overrides_config(self, tmp_path: Path) -> None:
        sample_dir = _make_sample_dir(tmp_path)
        fake_h5ad = sample_dir / "virus.h5ad"
        fake_h5ad.touch()

        mock_kb = MagicMock()
        mock_kb.current_adata.return_value = fake_h5ad

        with (
            patch(
                "viralscan._internal.kb_outputs.KbCountOutputs.from_config_output",
                return_value=mock_kb,
            ),
            patch("viralscan._internal.scripts.hostresponse.run_hostresponse") as mock_run,
        ):
            from viralscan._internal.menu import _run_hostresponse_subcommand

            _run_hostresponse_subcommand(_make_args(sample_dir, n_seeds=2))

        _, call_kwargs = mock_run.call_args
        assert len(call_kwargs["seeds"]) == 2

    def test_enrichment_flag_forwarded(self, tmp_path: Path) -> None:
        sample_dir = _make_sample_dir(tmp_path)
        fake_h5ad = sample_dir / "virus.h5ad"
        fake_h5ad.touch()

        mock_kb = MagicMock()
        mock_kb.current_adata.return_value = fake_h5ad

        with (
            patch(
                "viralscan._internal.kb_outputs.KbCountOutputs.from_config_output",
                return_value=mock_kb,
            ),
            patch("viralscan._internal.scripts.hostresponse.run_hostresponse") as mock_run,
        ):
            from viralscan._internal.menu import _run_hostresponse_subcommand

            _run_hostresponse_subcommand(_make_args(sample_dir, enrichment=True))

        _, call_kwargs = mock_run.call_args
        assert call_kwargs["do_enrichment"] is True

    def test_dies_when_config_yaml_missing(self, tmp_path: Path) -> None:
        empty_dir = tmp_path / "empty"
        empty_dir.mkdir()

        with pytest.raises(SystemExit) as exc:
            from viralscan._internal.menu import _run_hostresponse_subcommand

            _run_hostresponse_subcommand(_make_args(empty_dir))
        assert exc.value.code == 1

    def test_dies_when_analysis_txt_missing(self, tmp_path: Path) -> None:
        from viralscan._internal.runconfig import RunConfig

        sample_dir = tmp_path / "sample"
        sample_dir.mkdir()
        cfg = RunConfig(output=str(sample_dir) + "/")
        cfg.to_yaml(sample_dir / "config.yaml")
        # log/analysis.txt deliberately absent

        with pytest.raises(SystemExit) as exc:
            from viralscan._internal.menu import _run_hostresponse_subcommand

            _run_hostresponse_subcommand(_make_args(sample_dir))
        assert exc.value.code == 1

    def test_dies_when_virus_h5ad_missing(self, tmp_path: Path) -> None:
        sample_dir = _make_sample_dir(tmp_path)
        # virus h5ad does NOT exist

        mock_kb = MagicMock()
        mock_kb.current_adata.return_value = sample_dir / "nonexistent.h5ad"

        with (
            patch(
                "viralscan._internal.kb_outputs.KbCountOutputs.from_config_output",
                return_value=mock_kb,
            ),
            pytest.raises(SystemExit) as exc,
        ):
            from viralscan._internal.menu import _run_hostresponse_subcommand

            _run_hostresponse_subcommand(_make_args(sample_dir))
        assert exc.value.code == 1


# ── --n-seeds validation (wave 3) ─────────────────────────────────────────────


def _wire(**overrides) -> dict:
    from viralscan._internal.runconfig import RunConfig

    cfg = RunConfig(output="out/", multimapping=True, detection_threshold=1)
    return {**cfg.to_dict(), **overrides}


class TestNSeedsValidation:
    def test_max_seeds_matches_fixed_seed_list(self) -> None:
        from viralscan._internal.defaults import HOSTRESPONSE_MAX_SEEDS
        from viralscan._internal.scripts.hostresponse import DEFAULT_SEEDS

        assert len(DEFAULT_SEEDS) == HOSTRESPONSE_MAX_SEEDS

    @pytest.mark.parametrize("bad", [0, -1, 7, 100])
    def test_resolve_seeds_rejects_out_of_range(self, bad: int) -> None:
        from viralscan._internal.scripts.hostresponse import resolve_seeds

        with pytest.raises(ValueError, match="--n-seeds"):
            resolve_seeds(bad)

    @pytest.mark.parametrize("n", [1, 3, 6])
    def test_resolve_seeds_takes_prefix(self, n: int) -> None:
        from viralscan._internal.scripts.hostresponse import DEFAULT_SEEDS, resolve_seeds

        assert resolve_seeds(n) == DEFAULT_SEEDS[:n]

    @pytest.mark.parametrize("bad", [0, -1, 7])
    def test_runconfig_rejects_bad_value(self, bad: int) -> None:
        from viralscan._internal.runconfig import RunConfig

        with pytest.raises(ValueError, match="hostresponse_n_seeds"):
            RunConfig.from_snakemake_config(_wire(hostresponse_n_seeds=bad))

    def test_runconfig_zero_is_not_defaulted(self) -> None:
        from viralscan._internal.runconfig import RunConfig

        with pytest.raises(ValueError):
            RunConfig.from_snakemake_config(_wire(hostresponse_n_seeds=0))

    def test_runconfig_absent_means_default(self) -> None:
        from viralscan._internal.runconfig import RunConfig

        wire = _wire()
        wire.pop("hostresponse_n_seeds", None)
        assert RunConfig.from_snakemake_config(wire).hostresponse_n_seeds == 6

    def test_subcommand_rejects_seven(self, tmp_path: Path) -> None:
        sample_dir = _make_sample_dir(tmp_path)
        fake_h5ad = sample_dir / "virus.h5ad"
        fake_h5ad.touch()
        mock_kb = MagicMock()
        mock_kb.current_adata.return_value = fake_h5ad
        with (
            patch(
                "viralscan._internal.kb_outputs.KbCountOutputs.from_config_output",
                return_value=mock_kb,
            ),
            patch("viralscan._internal.scripts.hostresponse.run_hostresponse") as mock_run,
        ):
            from viralscan._internal.menu import _run_hostresponse_subcommand

            with pytest.raises(SystemExit):
                _run_hostresponse_subcommand(_make_args(sample_dir, n_seeds=7))
        mock_run.assert_not_called()


class TestEvaluationSettingsValidation:
    def test_permutations_without_group_cv_exits_2_and_writes_nothing(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        sample_dir = _make_sample_dir(tmp_path)
        fake_h5ad = sample_dir / "virus.h5ad"
        fake_h5ad.touch()
        mock_kb = MagicMock()
        mock_kb.current_adata.return_value = fake_h5ad
        args = _make_args(
            sample_dir,
            cv="cell",
            permutations=3,
            permutation_unit="cell_within_block",
            permutation_block="donor",
        )
        with patch(
            "viralscan._internal.kb_outputs.KbCountOutputs.from_config_output", return_value=mock_kb
        ):
            from viralscan._internal.menu import _run_hostresponse_subcommand

            with pytest.raises(SystemExit) as exc:
                _run_hostresponse_subcommand(args)
        assert exc.value.code == 2
        assert "permutations > 0 requires" in capsys.readouterr().err
        assert not (sample_dir / "posthoc").exists()


class TestViralFileChoice:
    """The subcommand names viruses like the Snakemake rule: identity table first."""

    def test_prefers_the_identity_table_when_present(self, tmp_path: Path) -> None:
        from viralscan._internal.menu import _hostresponse_viral_file

        sample_dir = _make_sample_dir(tmp_path)
        table = sample_dir / "results" / "virus_identity.tsv"
        table.parent.mkdir(exist_ok=True)
        table.write_text("x\n")
        analysis = sample_dir / "log" / "analysis.txt"
        assert _hostresponse_viral_file(sample_dir, analysis) == table

    def test_falls_back_to_analysis_txt(self, tmp_path: Path) -> None:
        from viralscan._internal.menu import _hostresponse_viral_file

        sample_dir = _make_sample_dir(tmp_path)
        analysis = sample_dir / "log" / "analysis.txt"
        assert _hostresponse_viral_file(sample_dir, analysis) == analysis
