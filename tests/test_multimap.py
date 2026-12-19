"""Tests for barcode processing and multimapping matrix logic in scripts/multimap.py.

``multimap.py`` now guards its Snakemake wiring behind ``run(ctx)``, so it is
importable in the test environment. These tests exercise ``strip_gem_group``
directly; only the ``*_buggy`` helpers below remain re-implementations — deliberate
negative controls.

Audit findings covered:
  §2.3 — ``load_barcodes()`` and ``normalize_barcodes()`` use
          ``str.replace("-1", "")`` which is a global substitution that corrupts
          any barcode containing the substring "-1" at a non-trailing position.

Regression for: https://github.com/mdmanurung/ViralScan-reproducibility/blob/main/audits/2026-05-08-full-pipeline.md §2.3
"""

from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

# ---------------------------------------------------------------------------
# The REAL barcode-stripping + matrix logic (multimap.py is now importable
# without Snakemake). The "fixed" helpers delegate to production code; only the
# *_buggy helpers below remain re-implementations — deliberate negative controls
# that reproduce the original bug for contrast.
# ---------------------------------------------------------------------------
from viralscan._internal.multimapping import build_multimap_layers
from viralscan._internal.scripts import multimap
from viralscan._internal.scripts.multimap import prepare_resolved_bus
from viralscan._internal.utils import strip_gem_group as _strip_10x_suffix


def _fake_bustools_run(calls: list[list[str]]):
    def run(command, check):
        assert check is True
        calls.append(command)
        output = Path(command[command.index("-o") + 1])
        output.write_bytes((command[1] + "\n").encode())

    return run


class TestPrepareResolvedBus:
    def test_sorts_raw_bus_before_text_conversion(self, tmp_path: Path, monkeypatch) -> None:
        raw = tmp_path / "output.bus"
        raw.write_bytes(b"raw")
        calls: list[list[str]] = []
        monkeypatch.setattr(multimap.subprocess, "run", _fake_bustools_run(calls))
        # Hermetic: the real resolver would run `kb info` through the fake.
        monkeypatch.setattr(multimap, "tool_path", lambda name: name)

        prepare_resolved_bus(
            raw,
            tmp_path / "resolved.bus",
            tmp_path / "resolved.bus.txt",
            whitelist=None,
            threads=3,
        )

        assert [call[1] for call in calls] == ["sort", "text"]
        assert calls[0][calls[0].index("-t") + 1] == "3"
        assert (tmp_path / "resolved.bus").is_file()
        assert (tmp_path / "resolved.bus.txt").is_file()

    def test_corrects_with_gzipped_whitelist_then_sorts(self, tmp_path: Path, monkeypatch) -> None:
        raw = tmp_path / "output.bus"
        raw.write_bytes(b"raw")
        whitelist = tmp_path / "onlist.txt.gz"
        with gzip.open(whitelist, "wt") as handle:
            handle.write("ACGT\n")
        calls: list[list[str]] = []
        monkeypatch.setattr(multimap.subprocess, "run", _fake_bustools_run(calls))
        # Hermetic: the real resolver would run `kb info` through the fake.
        monkeypatch.setattr(multimap, "tool_path", lambda name: name)

        prepare_resolved_bus(
            raw,
            tmp_path / "resolved.bus",
            tmp_path / "resolved.bus.txt",
            whitelist=str(whitelist),
            threads=2,
            corrected_bus=tmp_path / "corrected.bus",
        )

        assert [call[1] for call in calls] == ["correct", "sort", "text"]
        assert (tmp_path / "corrected.bus").is_file()
        assert not (tmp_path / "v3_whitelist.txt").exists()


class TestSelectBusInput:
    """SW-20: without -w the multimap matrix was built from the raw, uncorrected BUS."""

    def test_user_onlist_means_viralscan_corrects_the_raw_bus(self, tmp_path: Path) -> None:
        raw, kb_corrected = tmp_path / "output.bus", tmp_path / "output.unfiltered.bus"
        raw.write_bytes(b"raw")
        kb_corrected.write_bytes(b"kb")

        assert multimap.select_bus_input(raw, kb_corrected, "/x/onlist.txt") == (raw, "viralscan")

    def test_no_onlist_uses_kbs_corrected_bus(self, tmp_path: Path) -> None:
        raw, kb_corrected = tmp_path / "output.bus", tmp_path / "output.unfiltered.bus"
        raw.write_bytes(b"raw")
        kb_corrected.write_bytes(b"kb")

        assert multimap.select_bus_input(raw, kb_corrected, None) == (kb_corrected, "kb")
        assert multimap.select_bus_input(raw, kb_corrected, "") == (kb_corrected, "kb")

    def test_no_onlist_and_no_kb_correction_is_reported_as_none(self, tmp_path: Path) -> None:
        raw = tmp_path / "output.bus"
        raw.write_bytes(b"raw")

        path, correction = multimap.select_bus_input(raw, tmp_path / "missing.bus", None)

        assert (path, correction) == (raw, "none")


def _load_barcodes_fixed(barcodes: list[str]) -> dict[str, int]:
    """Index barcodes after the real trailing-'-1' strip (matches load_barcodes)."""
    stripped = [_strip_10x_suffix(bc) for bc in barcodes]
    return {bc: i for i, bc in enumerate(stripped)}


def _normalize_barcodes_fixed(bus_df: pd.DataFrame) -> pd.DataFrame:
    """Apply the real strip to a bus_df barcode column (matches normalize_barcodes)."""
    bus_df = bus_df.copy()
    bus_df["barcode"] = bus_df["barcode"].map(_strip_10x_suffix)
    return bus_df


def _load_barcodes_buggy(barcodes: list[str]) -> dict[str, int]:
    """Mirror of the *original* buggy load_barcodes() for comparison."""
    stripped = [bc.replace("-1", "") for bc in barcodes]
    return {bc: i for i, bc in enumerate(stripped)}


def _normalize_barcodes_buggy(bus_df: pd.DataFrame) -> pd.DataFrame:
    """Mirror of the *original* buggy normalize_barcodes() for comparison."""
    bus_df = bus_df.copy()
    bus_df["barcode"] = bus_df["barcode"].str.replace("-1", "", regex=False)
    return bus_df


# `_build_multimap_matrix` is now the real function imported above — the UMI
# conservation tests (§3.4 / integration) exercise production code directly.


# ---------------------------------------------------------------------------
# Tests — §2.3 barcode suffix stripping
# ---------------------------------------------------------------------------


class TestLoadBarcodes:
    """Audit §2.3: only the *trailing* '-1' suffix must be removed from barcodes.

    The original code uses ``bc.replace("-1", "")`` which removes ALL occurrences
    of the substring "-1" anywhere in the barcode string.

    Regression for: https://github.com/mdmanurung/ViralScan-reproducibility/blob/main/audits/2026-05-08-full-pipeline.md §2.3
    """

    def test_standard_10x_suffix_removed(self) -> None:
        """Standard 10x barcodes ending in '-1' must have the suffix removed."""
        barcodes = ["ACGTACGTACGT-1", "TTGGCCAATTGG-1"]
        result = _load_barcodes_fixed(barcodes)
        assert "ACGTACGTACGT" in result
        assert "TTGGCCAATTGG" in result

    def test_barcode_without_suffix_unchanged(self) -> None:
        """Barcodes without a '-1' suffix must pass through unchanged."""
        barcodes = ["ACGTACGTACGT", "TTGGCCAATTGG"]
        result = _load_barcodes_fixed(barcodes)
        assert "ACGTACGTACGT" in result
        assert "TTGGCCAATTGG" in result

    def test_internal_minus_one_not_removed(self) -> None:
        """
        GIVEN: a barcode with '-1' at an internal position (not the trailing suffix)
        WHEN:  the fixed strip function is applied
        THEN:  only the *trailing* '-1' is removed; the internal '-1' is preserved

        This test would FAIL against the original buggy implementation.
        Regression for: https://github.com/mdmanurung/ViralScan-reproducibility/blob/main/audits/2026-05-08-full-pipeline.md §2.3
        """
        barcode = "ACGT-1GCTA-1"  # '-1' appears mid-string AND as trailing suffix
        result = _strip_10x_suffix(barcode)
        # Only the trailing '-1' must be removed
        assert result == "ACGT-1GCTA", (
            f"Expected 'ACGT-1GCTA' (trailing '-1' only removed), got {result!r}. "
            "Internal '-1' must not be stripped."
        )

    def test_buggy_implementation_mangles_internal_minus_one(self) -> None:
        """Confirm that the *original* buggy implementation does strip internal '-1'.

        This test documents the known-bad behaviour we are fixing.
        """
        barcode = "ACGT-1GCTA-1"
        buggy_result = barcode.replace("-1", "")
        # The buggy code removes ALL '-1' occurrences
        assert buggy_result == "ACGTGCTA", (
            "This documents the bug: .replace() strips all '-1' occurrences"
        )

    def test_fixed_vs_buggy_differ_on_adversarial_barcode(self) -> None:
        """The fixed and buggy implementations must produce different results
        for a barcode with an internal '-1'."""
        barcode = "ACGT-1GCTA-1"
        fixed = _strip_10x_suffix(barcode)
        buggy = barcode.replace("-1", "")
        assert fixed != buggy, (
            "Fixed and buggy implementations agree on adversarial input — "
            "the fix may not have been applied."
        )

    def test_empty_barcode_safe(self) -> None:
        """Empty string barcode must not crash."""
        result = _strip_10x_suffix("")
        assert result == ""

    def test_only_suffix_barcode(self) -> None:
        """Barcode that IS just '-1' must become empty string."""
        result = _strip_10x_suffix("-1")
        assert result == ""


class TestNormalizeBarcodes:
    """Audit §2.3: normalize_barcodes in a BUS DataFrame strips only trailing '-1'."""

    def test_trailing_suffix_stripped_in_dataframe(self) -> None:
        df = pd.DataFrame({"barcode": ["AAAA-1", "CCCC-1"], "ec": [0, 1], "count": [5, 3]})
        result = _normalize_barcodes_fixed(df)
        assert list(result["barcode"]) == ["AAAA", "CCCC"]

    def test_internal_minus_one_preserved_in_dataframe(self) -> None:
        """
        GIVEN: a DataFrame row with a barcode having internal '-1'
        WHEN:  normalize_barcodes is applied
        THEN:  only the trailing '-1' is removed; internal '-1' is preserved
        """
        df = pd.DataFrame(
            {
                "barcode": ["ACGT-1GCTA-1"],
                "ec": [0],
                "count": [5],
            }
        )
        result = _normalize_barcodes_fixed(df)
        assert result["barcode"].iloc[0] == "ACGT-1GCTA", (
            f"Got {result['barcode'].iloc[0]!r}, expected 'ACGT-1GCTA'"
        )


# ---------------------------------------------------------------------------
# Tests — multimapping matrix UMI conservation (§3.4 / audit trace A)
# ---------------------------------------------------------------------------


def _corrected(bus_df, barcode_to_idx, ec_map, n_cells, n_genes):
    """Build the equal-split corrected layer via the production build_multimap_layers."""
    return build_multimap_layers(
        bus_df=bus_df,
        barcode_to_idx=barcode_to_idx,
        ec_map=ec_map,
        n_cells=n_cells,
        n_genes=n_genes,
        viral_gene_indices=set(),
        original_counts=sparse.csr_matrix((n_cells, n_genes)),
        method="equal",
    ).corrected


class TestBuildMultimapMatrix:
    """Verify UMI count conservation properties of the multimapping matrix.

    Audit trace A confirms: unique-mapping ECs (len==1) are SKIPPED so that
    counts_ambiguous_allocated holds only the redistributed multimapper fraction.
    The final X = counts_ambiguous_allocated + counts_unique is NOT double-counting.

    Regression for: https://github.com/mdmanurung/ViralScan-reproducibility/blob/main/audits/2026-05-08-full-pipeline.md §3.4
    """

    def test_unique_ec_contributes_zero_to_corrected(self) -> None:
        """
        GIVEN: a BUS record mapping to a single gene (EC with len==1)
        WHEN:  build_multimap_layers processes it
        THEN:  the corrected matrix has 0.0 for that gene (unique reads go
               into counts_unique, not counts_ambiguous_allocated)
        """
        bus_df = pd.DataFrame(
            [
                {"barcode": "BC1", "umi": "U1", "ec": 0, "count": 5},
            ]
        )
        barcode_to_idx = {"BC1": 0}
        ec_map = {0: [0]}  # EC0 maps to gene_A only
        corrected = _corrected(bus_df, barcode_to_idx, ec_map, n_cells=1, n_genes=2)
        assert corrected[0, 0] == 0.0, (
            f"Unique-mapping EC must contribute 0 to counts_ambiguous_allocated; got {corrected[0, 0]}"
        )

    def test_multi_ec_redistributed_equally(self) -> None:
        """
        GIVEN: a BUS record mapping to two genes (EC with len==2)
        WHEN:  build_multimap_layers processes it with method="equal"
        THEN:  each gene receives half of one molecule; read multiplicity does
               not inflate molecule mass
        """
        bus_df = pd.DataFrame(
            [
                {"barcode": "BC1", "umi": "U1", "ec": 1, "count": 4},
            ]
        )
        barcode_to_idx = {"BC1": 0}
        ec_map = {1: [0, 1]}  # EC1 maps to gene_A (idx 0) and gene_B (idx 1)
        corrected = _corrected(bus_df, barcode_to_idx, ec_map, n_cells=1, n_genes=2)
        assert corrected[0, 0] == 0.5
        assert corrected[0, 1] == 0.5

    def test_final_x_not_double_counting_unique_reads(self) -> None:
        """
        GIVEN: one unique molecule and one multi-mapping molecule, with PCR duplicates
        WHEN:  counts_ambiguous_allocated + counts_unique is computed
        THEN:  gene_A total is 1.5, gene_B total is 0.5, and total
               molecule mass is exactly 2

        Regression for: https://github.com/mdmanurung/ViralScan-reproducibility/blob/main/audits/2026-05-08-full-pipeline.md §3.4
        """
        n_cells, n_genes = 1, 2
        bus_df_unique = pd.DataFrame([{"barcode": "BC1", "umi": "U1", "ec": 0, "count": 5}])
        bus_df_multi = pd.DataFrame([{"barcode": "BC1", "umi": "U2", "ec": 1, "count": 4}])
        bus_df = pd.concat([bus_df_unique, bus_df_multi], ignore_index=True)

        barcode_to_idx = {"BC1": 0}
        ec_map = {0: [0], 1: [0, 1]}  # EC0 unique → gene_A; EC1 multi → gene_A, gene_B

        corrected = _corrected(bus_df, barcode_to_idx, ec_map, n_cells, n_genes)

        counts_unique = sparse.csr_matrix(np.array([[1.0, 0.0]]))

        final_x = corrected + counts_unique

        assert final_x[0, 0] == 1.5
        assert final_x[0, 1] == 0.5
        total_input_umis = 2
        total_output_umis = final_x.sum()
        assert abs(total_output_umis - total_input_umis) < 1e-6, (
            f"UMI count not conserved: input={total_input_umis}, "
            f"output={total_output_umis}. No double-counting expected."
        )
