"""Tests for viral gene detection threshold logic in scripts/detection.py.

``detection.py`` now guards its Snakemake wiring behind ``run(ctx)``, so it is
importable in the test environment. These tests exercise the real
``detect_genes`` / ``_count_value`` directly. The cell-type enrichment helpers
come from the already-importable ``viralscan._internal.enrichment`` module.

Audit findings covered:
  §2.1 — ``preprocessing()`` uses ``total_count >= threshold``.  We guard against
          regressions where the comparison is changed (e.g. to ``>`` which would
          silently break at threshold=1) or where threshold is read incorrectly.

Regression for: https://github.com/mdmanurung/ViralScan-reproducibility/blob/main/audits/2026-05-08-full-pipeline.md §2.1
"""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from viralscan._internal.enrichment import _bh_adjust, cell_type_enrichment
from viralscan._internal.runconfig import RunConfig

# ---------------------------------------------------------------------------
# Standalone re-implementation of the detection filtering logic
# (mirrors the relevant section of preprocessing() in detection.py)
# ---------------------------------------------------------------------------
# detection.py is now importable without Snakemake, so these tests exercise the
# real detect_genes / _count_value instead of mirror re-implementations.
from viralscan._internal.scripts.detection import (
    _count_value,  # noqa: F401  (re-exported for the tests below)
)
from viralscan._internal.scripts.detection import (
    detect_genes as _detect_genes,
)
from viralscan._internal.scripts.detection import (
    infected_cell_count as _infected_cell_count,
)

# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------


@pytest.fixture()
def simple_count_setup():
    """Three cells, three genes: host_A, viral_X, viral_Y.

    UMI counts:
        host_A  : [10, 20, 5]  — never viral
        viral_X : [0,  0,  5]  — total = 5
        viral_Y : [0,  0,  0]  — total = 0
    """
    var_names = ["host_A", "viral_X", "viral_Y"]
    counts = np.array(
        [
            [10, 0, 0],
            [20, 0, 0],
            [5, 5, 0],
        ],
        dtype=float,
    )
    viral_accessions = {"viral_X", "viral_Y"}
    return var_names, counts, viral_accessions


# ---------------------------------------------------------------------------
# §2.1 regression tests
# ---------------------------------------------------------------------------


class TestDetectionThreshold:
    """Audit §2.1: detection_threshold filters genes correctly using >=.

    Regression for: https://github.com/mdmanurung/ViralScan-reproducibility/blob/main/audits/2026-05-08-full-pipeline.md §2.1
    """

    def test_gene_with_zero_counts_never_detected(self, simple_count_setup) -> None:
        """
        GIVEN: a viral gene with total_count == 0
        WHEN:  threshold is 1 (default)
        THEN:  gene is NOT in found_genes

        Regression for: https://github.com/mdmanurung/ViralScan-reproducibility/blob/main/audits/2026-05-08-full-pipeline.md §2.1
        """
        var_names, counts, viral_accessions = simple_count_setup
        found = _detect_genes(var_names, counts, viral_accessions, threshold=1)
        assert "viral_Y" not in found, (
            "viral_Y has total_count=0 and must never be detected (would be FP)."
        )

    def test_gene_at_threshold_is_detected(self, simple_count_setup) -> None:
        """
        GIVEN: a viral gene with total_count == threshold
        WHEN:  the detection function is called
        THEN:  gene IS in found_genes ('>=' comparison, inclusive)

        This guards against an accidental change to strict '>' which would
        silently drop genes at exactly the threshold (common off-by-one).
        """
        var_names, counts, viral_accessions = simple_count_setup
        # viral_X has total_count=5; set threshold to 5 → still detected
        found = _detect_genes(var_names, counts, viral_accessions, threshold=5)
        assert "viral_X" in found, (
            "viral_X has total_count==threshold (5); must be detected (inclusive >=). "
            "Bug: comparison may have been changed from '>=' to '>'."
        )
        assert found["viral_X"] == 5.0

    def test_gene_below_threshold_excluded(self, simple_count_setup) -> None:
        """
        GIVEN: a viral gene with total_count == 5
        WHEN:  threshold is 6
        THEN:  gene is NOT in found_genes
        """
        var_names, counts, viral_accessions = simple_count_setup
        found = _detect_genes(var_names, counts, viral_accessions, threshold=6)
        assert "viral_X" not in found, (
            f"viral_X has total_count=5 < threshold=6; must not be detected. Got: {found}"
        )

    def test_host_genes_never_in_found_even_when_high_count(self, simple_count_setup) -> None:
        """
        GIVEN: a gene with high UMI counts that is NOT in viral_accessions
        WHEN:  detection is run
        THEN:  it is never in found_genes regardless of count

        Regression for: https://github.com/mdmanurung/ViralScan-reproducibility/blob/main/audits/2026-05-08-full-pipeline.md §2.1
        """
        var_names, counts, viral_accessions = simple_count_setup
        # host_A has total_count=35 but is not in viral_accessions
        found = _detect_genes(var_names, counts, viral_accessions, threshold=1)
        assert "host_A" not in found, (
            "host_A is not a viral accession and must never appear in found_genes."
        )

    def test_unknown_viral_accession_silently_skipped(self, simple_count_setup) -> None:
        """
        GIVEN: viral_accessions contains an ID not in var_names
        WHEN:  detection is run
        THEN:  the unknown ID is absent from found_genes (no KeyError)
        """
        var_names, counts, viral_accessions = simple_count_setup
        accessions_with_unknown = {"viral_X", "viral_UNKNOWN_123"}
        found = _detect_genes(var_names, counts, accessions_with_unknown, threshold=1)
        assert "viral_UNKNOWN_123" not in found
        assert "viral_X" in found

    def test_sparse_input_handled_identically(self, simple_count_setup) -> None:
        """
        GIVEN: counts_matrix is a scipy sparse matrix (csr)
        WHEN:  detection is run
        THEN:  results are identical to the dense matrix case
        """
        var_names, counts, viral_accessions = simple_count_setup
        sparse_counts = sp.csr_matrix(counts)
        found_dense = _detect_genes(var_names, counts, viral_accessions, threshold=1)
        found_sparse = _detect_genes(var_names, sparse_counts, viral_accessions, threshold=1)
        assert found_dense == found_sparse, (
            f"Dense and sparse inputs give different results: {found_dense} vs {found_sparse}"
        )

    def test_total_count_value_is_sum_across_all_cells(self) -> None:
        """
        GIVEN: viral_X has UMIs [1, 2, 3] in three cells
        WHEN:  detection is run
        THEN:  found_genes['viral_X'] == 6.0 (sum across all cells)
        """
        var_names = ["viral_X"]
        counts = np.array([[1], [2], [3]], dtype=float)
        found = _detect_genes(var_names, counts, {"viral_X"}, threshold=1)
        assert "viral_X" in found
        assert found["viral_X"] == 6.0, (
            f"Expected total_count=6.0 (sum across cells), got {found['viral_X']}"
        )


class TestCellTypeEnrichment:
    """Task 2: verify enrichment math and adjusted p-values schema.

    Uses the real ``cell_type_enrichment`` from ``viralscan._internal.enrichment``
    (extracted from detection.py so it can be imported without Snakemake globals).
    """

    @pytest.mark.parametrize("second_type", ["T", "B"])
    def test_duplicate_barcode_labels_must_agree(self, tmp_path, second_type):
        import anndata as ad

        adata = ad.AnnData(
            X=np.array([[2.0], [0.0]]),
            obs=pd.DataFrame(index=["BC1", "BC2"]),
            var=pd.DataFrame(index=["virus_a"]),
        )
        csv_path = tmp_path / "cell_types.csv"
        pd.DataFrame(
            {"barcode": ["BC1", "BC1", "BC2"], "cell_type": ["T", second_type, "B"]}
        ).to_csv(csv_path, index=False)
        cfg = RunConfig(cell_types=str(csv_path))
        if second_type != "T":
            with pytest.raises(ValueError, match="Conflicting cell_type labels.*BC1"):
                cell_type_enrichment(adata, {"VirusA": ["virus_a"]}, cfg)
        else:
            result = cell_type_enrichment(adata, {"VirusA": ["virus_a"]}, cfg)
            assert result["n_total"].sum() == 2

    @pytest.mark.parametrize("obs_suffix, label_suffix", [("-1", ""), ("", "-1")])
    def test_suffix_mismatch_keeps_cells(self, tmp_path, obs_suffix, label_suffix):
        import anndata as ad

        names = ["AAAC", "CCCG", "GGGT", "TTTA"]
        adata = ad.AnnData(
            X=np.array([[3.0], [1.0], [0.0], [0.0]]),
            obs=pd.DataFrame(index=[n + obs_suffix for n in names]),
            var=pd.DataFrame(index=["virus_a"]),
        )
        csv_path = tmp_path / "cell_types.csv"
        pd.DataFrame(
            {"barcode": [n + label_suffix for n in names], "cell_type": ["T", "T", "B", "B"]}
        ).to_csv(csv_path, index=False)
        result = cell_type_enrichment(
            adata, {"VirusA": ["virus_a"]}, RunConfig(cell_types=str(csv_path))
        )
        assert result["n_total"].sum() == 4

    def test_enrichment_outputs_expected_columns(self, tmp_path) -> None:
        import anndata as ad

        var_names = ["virus_a", "host"]
        counts = np.array([[3.0, 0.0], [1.0, 5.0], [0.0, 2.0], [0.0, 4.0]])
        barcodes = ["BC1", "BC2", "BC3", "BC4"]
        adata = ad.AnnData(
            X=counts,
            obs=pd.DataFrame(index=barcodes),
            var=pd.DataFrame(index=var_names),
        )

        labels_df = pd.DataFrame({"barcode": barcodes, "cell_type": ["T", "T", "B", "B"]})
        csv_path = tmp_path / "cell_types.csv"
        labels_df.to_csv(csv_path, index=False)

        cfg = RunConfig(cell_types=str(csv_path))
        group_by_virus = {"VirusA": ["virus_a"]}

        result = cell_type_enrichment(adata, group_by_virus, cfg)
        assert len(result) == 2
        assert set(result.columns) == {
            "virus",
            "cell_type",
            "n_infected",
            "n_total",
            "pct",
            "OR",
            "pvalue",
            "padj",
        }

    def test_bh_adjust_matches_reference_step_up(self) -> None:
        """scipy's BH equals the step-up loop it replaced (SIMP-03), ties and edges included."""

        def reference(p: np.ndarray) -> np.ndarray:
            order = np.argsort(p)
            adjusted = np.minimum.accumulate((p[order] * p.size / np.arange(1, p.size + 1))[::-1])[
                ::-1
            ]
            out = np.empty(p.size)
            out[order] = np.clip(adjusted, 0.0, 1.0)
            return out

        rng = np.random.default_rng(0)
        cases = [np.array([]), np.array([0.3]), np.array([0.0, 1.0, 1.0, 0.0]), np.full(7, 0.05)]
        cases += [rng.choice([0.001, 0.01, 0.2, 1.0], size=n) for n in (5, 50)]
        cases += [rng.uniform(size=n) for n in (2, 17, 500)]
        for p in cases:
            np.testing.assert_allclose(_bh_adjust(p), reference(p), rtol=0, atol=1e-12)

    def test_bh_adjust_is_monotonic_and_bounded(self) -> None:
        pvals = [0.001, 0.01, 0.2, 0.8]
        adj = _bh_adjust(pvals)
        assert len(adj) == len(pvals)
        assert np.all(adj >= 0.0)
        assert np.all(adj <= 1.0)
        assert np.all(np.diff(np.sort(adj)) >= 0.0)

    def test_cell_type_without_infected_cells_has_zero_pct(self, tmp_path) -> None:
        import anndata as ad

        var_names = ["virus_a"]
        counts = np.array([[2.0], [0.0], [0.0]])
        barcodes = ["BC1", "BC2", "BC3"]
        adata = ad.AnnData(
            X=counts,
            obs=pd.DataFrame(index=barcodes),
            var=pd.DataFrame(index=var_names),
        )

        labels_df = pd.DataFrame({"barcode": barcodes, "cell_type": ["Mono", "B", "B"]})
        csv_path = tmp_path / "cell_types.csv"
        labels_df.to_csv(csv_path, index=False)

        cfg = RunConfig(cell_types=str(csv_path))
        group_by_virus = {"VirusA": ["virus_a"]}

        result = cell_type_enrichment(adata, group_by_virus, cfg)
        b_row = result[result["cell_type"] == "B"].iloc[0]
        assert b_row["n_infected"] == 0
        assert b_row["pct"] == 0.0


class TestFractionalMultimapCounts:
    def test_whole_counts_stay_integer_like(self) -> None:
        assert _count_value(5.0) == 5

    def test_fractional_counts_are_not_truncated(self) -> None:
        assert _count_value(2.5) == 2.5

    def test_fractional_counts_are_rounded_not_floored(self) -> None:
        assert _count_value(1.0 / 3.0) == 0.333333


class TestHtmlReportCounts:
    def test_infected_cell_count_counts_unique_barcodes_not_cell_virus_rows(self) -> None:
        per_cell = pd.DataFrame(
            {
                "barcode": ["bc1", "bc1", "bc2"],
                "virus_name": ["virusA", "virusB", "virusA"],
            }
        )

        assert _infected_cell_count(per_cell) == 2

    def test_infected_cell_count_skips_candidate_only_viruses(self) -> None:
        """AUD-21: the report's "Infected cells (any virus)" counts detected viruses only."""
        per_cell = pd.DataFrame(
            {"barcode": ["BC1", "BC2", "BC2"], "virus_name": ["EBV", "EBV", "CAND"]}
        )

        assert _infected_cell_count(per_cell, ["EBV"]) == 2
        assert _infected_cell_count(per_cell, ["CAND"]) == 1
        assert _infected_cell_count(per_cell, []) == 0


class TestSiblingCrossmapping:
    """check_sibling_crossmapping flags the weaker of two closely-related siblings.

    The ratio is on unique molecules (PLAN SIBLING-UNIQUE-01); allocated totals are
    only named in the note.
    """

    def _make_stats(self, **virus_umis):
        """Build a minimal virus_stats dict with allocated molecule estimates."""
        return {v: {"viral_molecules_total_est": value} for v, value in virus_umis.items()}

    def test_flags_weaker_sibling_above_threshold(self) -> None:
        from viralscan._internal.scripts.detection import check_sibling_crossmapping

        stats = self._make_stats(**{"Human herpesvirus 6b": 6944, "Human herpesvirus 6A": 33})
        unique = {"Human herpesvirus 6b": 6900.0, "Human herpesvirus 6A": 30.0}
        notes = check_sibling_crossmapping(stats, None, unique)
        assert "Human herpesvirus 6A" in notes
        assert "possible_em_bleed" in notes["Human herpesvirus 6A"]
        assert "Human herpesvirus 6b" not in notes

    def test_no_flag_below_threshold(self) -> None:
        from viralscan._internal.scripts.detection import check_sibling_crossmapping

        stats = self._make_stats(**{"Human herpesvirus 6b": 200, "Human herpesvirus 6A": 10})
        unique = {"Human herpesvirus 6b": 200.0, "Human herpesvirus 6A": 10.0}
        # 200/10 = 20:1, below SIBLING_CROSSMAP_RATIO_THRESHOLD=50
        assert check_sibling_crossmapping(stats, None, unique) == {}

    def test_no_flag_when_sibling_absent(self) -> None:
        from viralscan._internal.scripts.detection import check_sibling_crossmapping

        stats = self._make_stats(**{"Human herpesvirus 6b": 6944})
        assert check_sibling_crossmapping(stats, None, {"Human herpesvirus 6b": 6900.0}) == {}

    def test_no_flag_for_non_sibling_viruses(self) -> None:
        from viralscan._internal.scripts.detection import check_sibling_crossmapping

        stats = self._make_stats(**{"Epstein-Barr virus": 5000, "Zika virus": 10})
        unique = {"Epstein-Barr virus": 5000.0, "Zika virus": 10.0}
        assert check_sibling_crossmapping(stats, None, unique) == {}

    def test_hsv1_hsv2_also_flagged(self) -> None:
        from viralscan._internal.scripts.detection import check_sibling_crossmapping

        stats = self._make_stats(**{"Human herpesvirus 1": 3000, "Human herpesvirus 2": 30})
        unique = {"Human herpesvirus 1": 3000.0, "Human herpesvirus 2": 30.0}
        assert "Human herpesvirus 2" in check_sibling_crossmapping(stats, None, unique)

    def test_ebv_case_flags_on_unique_not_allocated(self) -> None:
        """EBV SRR12682296: allocated about 5:1 (no flag before), unique about 396:1."""
        from viralscan._internal.scripts.detection import check_sibling_crossmapping

        ebv1, ebv2 = "Epstein-Barr virus", "Human gammaherpesvirus 4 type 2"
        stats = self._make_stats(**{ebv1: 594328, ebv2: 111538})
        groups = {ebv1: "HHV-4", ebv2: "HHV-4"}
        notes = check_sibling_crossmapping(stats, groups, {ebv1: 448380.0, ebv2: 1132.0})
        assert set(notes) == {ebv2}
        note = notes[ebv2]
        assert "396:1 ratio of unique molecules" in note
        assert "448380 vs 1132" in note
        assert "allocated totals 594328 vs 111538" in note

    def test_allocated_ratio_alone_does_not_flag(self) -> None:
        """A large allocated ratio with a small unique ratio gives no note."""
        from viralscan._internal.scripts.detection import check_sibling_crossmapping

        stats = self._make_stats(**{"Human herpesvirus 1": 6000, "Human herpesvirus 2": 30})
        unique = {"Human herpesvirus 1": 600.0, "Human herpesvirus 2": 300.0}
        assert check_sibling_crossmapping(stats, None, unique) == {}

    def test_zero_unique_weaker_with_allocated_is_flagged(self) -> None:
        from viralscan._internal.scripts.detection import check_sibling_crossmapping

        stats = self._make_stats(**{"Human herpesvirus 1": 3000, "Human herpesvirus 2": 40})
        unique = {"Human herpesvirus 1": 2900.0, "Human herpesvirus 2": 0.0}
        notes = check_sibling_crossmapping(stats, None, unique)
        assert set(notes) == {"Human herpesvirus 2"}
        assert "no unique support" in notes["Human herpesvirus 2"]
        assert "allocated totals 3000 vs 40" in notes["Human herpesvirus 2"]

    def test_dominant_is_chosen_by_unique_molecules(self) -> None:
        """The member with more allocated molecules is the weaker one by unique count."""
        from viralscan._internal.scripts.detection import check_sibling_crossmapping

        stats = self._make_stats(**{"Human herpesvirus 1": 900, "Human herpesvirus 2": 800})
        unique = {"Human herpesvirus 1": 5.0, "Human herpesvirus 2": 700.0}
        notes = check_sibling_crossmapping(stats, None, unique)
        assert set(notes) == {"Human herpesvirus 1"}
        assert "vs Human herpesvirus 2" in notes["Human herpesvirus 1"]

    def test_both_zero_unique_gives_no_note(self) -> None:
        from viralscan._internal.scripts.detection import check_sibling_crossmapping

        stats = self._make_stats(**{"Human herpesvirus 1": 900, "Human herpesvirus 2": 800})
        unique = {"Human herpesvirus 1": 0.0, "Human herpesvirus 2": 0.0}
        assert check_sibling_crossmapping(stats, None, unique) == {}

    def test_zero_unique_and_zero_allocated_gives_no_note(self) -> None:
        from viralscan._internal.scripts.detection import check_sibling_crossmapping

        stats = self._make_stats(**{"Human herpesvirus 1": 900, "Human herpesvirus 2": 0})
        unique = {"Human herpesvirus 1": 900.0, "Human herpesvirus 2": 0.0}
        assert check_sibling_crossmapping(stats, None, unique) == {}

    def test_threshold_is_unchanged_and_inclusive(self) -> None:
        from viralscan._internal.constants import SIBLING_CROSSMAP_RATIO_THRESHOLD
        from viralscan._internal.scripts.detection import check_sibling_crossmapping

        assert SIBLING_CROSSMAP_RATIO_THRESHOLD == 50.0
        stats = self._make_stats(**{"Human herpesvirus 1": 500, "Human herpesvirus 2": 10})
        at = {"Human herpesvirus 1": 500.0, "Human herpesvirus 2": 10.0}
        below = {"Human herpesvirus 1": 499.0, "Human herpesvirus 2": 10.0}
        assert "Human herpesvirus 2" in check_sibling_crossmapping(stats, None, at)
        assert check_sibling_crossmapping(stats, None, below) == {}

    def test_without_unique_counts_falls_back_to_allocated_and_says_so(self) -> None:
        """No multimap step (no unique counts): the old allocated ratio, labelled as such."""
        from viralscan._internal.scripts.detection import check_sibling_crossmapping

        stats = self._make_stats(**{"Human herpesvirus 6b": 6944, "Human herpesvirus 6A": 33})
        notes = check_sibling_crossmapping(stats)
        assert "no unique count" in notes["Human herpesvirus 6A"]
        assert "unique molecules" not in notes["Human herpesvirus 6A"].split(";")[0]


# ---------------------------------------------------------------------------
# SW-04 — summary.txt headline totals
# ---------------------------------------------------------------------------
class TestHeadlineTotals:
    """multimap.py wrote these three totals to summary.txt with mode "w", and
    detection.py — which runs later in the DAG — opened the same path the same
    way. The totals were therefore computed and destroyed on every run, never
    published. detection now derives them from the H5AD, which also keeps them
    correct after `rerun-multimap` swaps the selected layer in place.
    """

    @staticmethod
    def _adata():
        import anndata as ad

        unique = sp.csr_matrix([[2.0, 0.0, 5.0], [0.0, 0.0, 3.0]])
        allocated = sp.csr_matrix([[0.5, 0.5, 0.0], [1.0, 0.0, 0.0]])
        adata = ad.AnnData(
            X=unique + allocated,
            obs=pd.DataFrame(index=["BC1", "BC2"]),
            var=pd.DataFrame(index=["V1", "V2", "HOST"]),
        )
        adata.layers["counts_unique"] = unique
        adata.layers["counts_ambiguous_allocated"] = allocated
        return adata

    def test_totals_cover_only_viral_genes(self):
        from viralscan._internal.scripts.detection import _headline_totals

        totals = _headline_totals(
            self._adata(), {"A": ["V1"], "B": ["V2"]}, infected_min_molecules=1.0
        )

        # X restricted to V1/V2: BC1 = 2.5 + 0.5, BC2 = 1.0
        assert totals["selected"] == 4.0
        assert totals["unique"] == 2.0
        assert totals["cells_with_virus"] == 2
        assert totals["cells_with_virus_called"] == 2
        assert totals["n_cells"] == 2

    def test_candidate_only_virus_is_not_headlined(self):
        """AUD-21: only detected viruses are passed in; V2 (candidate-only) adds nothing."""
        from viralscan._internal.scripts.detection import _headline_totals

        totals = _headline_totals(self._adata(), {"A": ["V1"]})

        assert totals["selected"] == 3.5  # V1 only: 2.5 + 1.0, not 4.0
        assert totals["unique"] == 2.0

    def test_cells_follow_the_infected_rule_not_any_weight(self):
        """AUD-21: BC1 holds 0.5 V2 molecules, under the minimum of 1, so it is no infected cell."""
        from viralscan._internal.scripts.detection import _headline_totals

        totals = _headline_totals(self._adata(), {"B": ["V2"]}, infected_min_molecules=1.0)

        assert totals["selected"] == 0.5
        assert totals["cells_with_virus"] == 0
        assert (
            _headline_totals(self._adata(), {"B": ["V2"]}, infected_min_molecules=0.5)[
                "cells_with_virus"
            ]
            == 1
        )

    def test_cells_are_split_by_called_mask_and_counted_once_across_viruses(self):
        from viralscan._internal.scripts.detection import _headline_totals

        totals = _headline_totals(
            self._adata(),
            {"A": ["V1"], "B": ["V2"]},
            called_mask=np.array([False, True]),
            infected_min_molecules=1.0,
        )

        # BC1 is infected by A (2.5) but not called; BC2 is infected by A (1.0) and called.
        assert totals["cells_with_virus"] == 2
        assert totals["cells_with_virus_called"] == 1

    def test_subthreshold_weights_are_not_pooled_across_viruses(self):
        from viralscan._internal.scripts.detection import _headline_totals

        adata = self._adata()
        adata.X = sp.csr_matrix([[0.6, 0.6, 0], [0, 0, 0]])
        totals = _headline_totals(adata, {"A": ["V1"], "B": ["V2"]})
        assert totals["selected"] == 1.2
        assert totals["cells_with_virus"] == 0

    def test_totals_follow_the_selected_layer(self):
        """A rerun that swaps the allocation layer must move these numbers."""
        from viralscan._internal.scripts.detection import _headline_totals

        adata = self._adata()
        swapped = sp.csr_matrix([[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
        groups = {"A": ["V1"], "B": ["V2"]}

        before = _headline_totals(adata, groups, adata.X)
        after = _headline_totals(adata, groups, adata.layers["counts_unique"] + swapped)

        assert before["selected"] == 4.0
        assert after["selected"] == 2.0

    def test_no_detected_viral_genes_is_not_an_error(self):
        from viralscan._internal.scripts.detection import _headline_totals

        totals = _headline_totals(self._adata(), {})

        assert totals == {
            "unique": 0,
            "selected": 0,
            "cells_with_virus": 0,
            "cells_with_virus_called": 0,
            "n_cells": 2,
        }

    def test_genes_absent_from_the_matrix_are_ignored(self):
        from viralscan._internal.scripts.detection import _headline_totals

        totals = _headline_totals(
            self._adata(), {"A": ["V1", "NOT_IN_MATRIX"]}, infected_min_molecules=1.0
        )

        assert totals["cells_with_virus"] == 2

    def test_virus_names_instead_of_gene_ids_raise(self):
        """SW-16: main() passed virus *names*, so every headline read 0 molecules."""
        from viralscan._internal.scripts.detection import _headline_totals

        with pytest.raises(ValueError, match="gene IDs"):
            _headline_totals(self._adata(), {"Epstein-Barr virus": ["Epstein-Barr virus"]})


class TestStaleVirusPlots:
    """SW-04: which viruses clear detection_threshold is method-dependent, so a
    rerun can demote one. plots/ was only ever created with exist_ok=True, and
    generate_html_report globs it, so a demoted virus's figure was re-embedded
    into a report whose own table no longer listed it.
    """

    @staticmethod
    def _plots(tmp_path):
        plots = tmp_path / "plots"
        plots.mkdir()
        for name in (
            "EBV_histogram.png",
            "SuperExpressor_EBV.png",
            "HHV-6B_histogram.png",
            "qc_hist_total_counts.png",
        ):
            (plots / name).write_bytes(b"png")
        return plots

    def test_removes_only_detection_owned_plots(self, tmp_path):
        from viralscan._internal.scripts.detection import clear_stale_virus_plots

        plots = self._plots(tmp_path)
        removed = clear_stale_virus_plots(tmp_path)

        assert len(removed) == 3
        # umap.py writes into the same directory; its output must survive.
        assert (plots / "qc_hist_total_counts.png").is_file()
        assert not (plots / "EBV_histogram.png").exists()
        assert not (plots / "SuperExpressor_EBV.png").exists()
        assert not (plots / "HHV-6B_histogram.png").exists()

    def test_absent_plots_directory_is_not_an_error(self, tmp_path):
        from viralscan._internal.scripts.detection import clear_stale_virus_plots

        assert clear_stale_virus_plots(tmp_path) == []


class TestVirusLevelThreshold:
    """MECH-B: the detection threshold applies to a virus's summed count, not per gene."""

    VAR = ["host", "a1", "a2", "a3", "b1"]
    # one cell per row; totals: a1=2, a2=2, a3=0, b1=3
    COUNTS = np.array([[9, 1, 1, 0, 3], [9, 1, 1, 0, 0]], dtype=float)
    GROUPS = {"Virus A": ["a1", "a2", "a3"], "Virus B": ["b1"]}

    def test_genes_below_threshold_that_sum_above_it_are_detected(self) -> None:
        per_gene = _detect_genes(self.VAR, self.COUNTS, {"a1", "a2", "a3", "b1"}, threshold=3)
        assert set(per_gene) == {"b1"}  # the old rule loses Virus A
        found = _detect_genes(
            self.VAR, self.COUNTS, {"a1", "a2", "a3", "b1"}, threshold=3, groups=self.GROUPS
        )
        assert set(found) == {"a1", "a2", "b1"}  # zero-count a3 is not reported
        assert sum(found[g] for g in self.GROUPS["Virus A"] if g in found) == 4

    def test_virus_whose_sum_is_below_threshold_is_not_detected(self) -> None:
        found = _detect_genes(
            self.VAR, self.COUNTS, {"a1", "a2", "a3", "b1"}, threshold=5, groups=self.GROUPS
        )
        assert found == {}

    def test_default_threshold_matches_the_per_gene_rule(self) -> None:
        acc = {"a1", "a2", "a3", "b1"}
        assert _detect_genes(self.VAR, self.COUNTS, acc, groups=self.GROUPS) == _detect_genes(
            self.VAR, self.COUNTS, acc
        )

    def test_fractional_layer_can_add_calls_at_the_default_threshold(self) -> None:
        """On an EM layer, three genes at 0.4 each sum to a call the per-gene rule missed."""
        counts = np.array([[0.4, 0.4, 0.4, 1e-6]])
        var, acc = ["c1", "c2", "c3", "c4"], {"c1", "c2", "c3", "c4"}
        assert _detect_genes(var, counts, acc) == {}
        found = _detect_genes(var, counts, acc, groups={"Virus C": var})
        assert set(found) == {"c1", "c2", "c3", "c4"}  # EM bleed gene included


def test_enrichment_table_removed_when_rerun_has_no_rows(tmp_path) -> None:
    from viralscan._internal.enrichment import write_cell_type_enrichment

    (tmp_path / "results").mkdir()
    stale = tmp_path / "results" / "cell_type_enrichment.tsv"
    stale.write_text("old\n")
    assert write_cell_type_enrichment(pd.DataFrame(), str(tmp_path)) is None
    assert not stale.exists()


def test_enrichment_refuses_obs_barcodes_that_collide_after_suffix_strip(tmp_path) -> None:
    from types import SimpleNamespace

    p = tmp_path / "ct.csv"
    pd.DataFrame({"barcode": ["AAAC-1", "GGGT"], "cell_type": ["T", "B"]}).to_csv(p, index=False)
    a = ad.AnnData(
        X=np.ones((4, 1), dtype=np.float32),
        obs=pd.DataFrame(index=["AAAC-1", "AAAC", "GGGT-1", "GGGT"]),
        var=pd.DataFrame(index=["v1"]),
    )
    cfg = SimpleNamespace(cell_types=str(p), infected_min_molecules=1.0)
    with pytest.raises(ValueError, match="AAAC"):
        cell_type_enrichment(a, {"V": ["v1"]}, cfg)


def test_default_infected_rule_needs_two_molecules():
    """INFECTED-MINMOL-02: one molecule is sub-threshold by default, two infect the cell."""
    import anndata as ad

    from viralscan._internal.defaults import DEFAULTS
    from viralscan._internal.scripts.detection import compute_stats

    X = sp.csr_matrix([[1.0, 5.0], [2.0, 5.0], [0.0, 5.0]])
    a = ad.AnnData(
        X=X, obs=pd.DataFrame(index=["C1", "C2", "C3"]), var=pd.DataFrame(index=["v1", "h1"])
    )
    stats, _ = compute_stats(a, {}, {"V": ["v1"]}, [])
    assert DEFAULTS["infected_min_molecules"] == 2.0
    assert stats["V"]["infected_barcodes"] == 1  # C2 only
    assert stats["V"]["infected_subthreshold_cells"] == 1  # C1 (1 molecule)
    stats1, _ = compute_stats(a, {}, {"V": ["v1"]}, [], infected_min_molecules=1.0)
    assert stats1["V"]["infected_barcodes"] == 2
