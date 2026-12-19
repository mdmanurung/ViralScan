"""``host-conservative-em-cell-af``: the default multimap method (PLAN MULTIMAP-DEFAULT-01).

Host-virus ambiguous classes follow ``host-conservative`` (viral genes get nothing). Every other
ambiguous class is allocated by the ``em-cell-af`` per-cell EM, fitted on those classes only.

Genes: 0 = host A, 1 = viral B, 2 = viral C (B's sibling), 3 = host H.
"""

import argparse
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from viralscan._internal.defaults import DEFAULTS, MULTIMAP_METHOD_ALIASES, MULTIMAP_METHODS
from viralscan._internal.multimapping import build_multimap_layers

METHOD = "host-conservative-em-cell-af"
EC_MAP = {0: [0], 1: [1], 2: [2], 3: [3], 4: [1, 2], 5: [0, 1], 6: [0, 3]}
VIRAL = {1, 2}


def _bus(rows: list[tuple[str, int, int]]) -> pd.DataFrame:
    """(barcode, n molecules, ec) rows -> one record per molecule with distinct UMIs."""
    records = []
    for barcode, n, ec in rows:
        records += [(barcode, f"{barcode}{ec}{i:03d}", ec, 1) for i in range(n)]
    return pd.DataFrame(records, columns=["barcode", "umi", "ec", "count"])


def _build(bus: pd.DataFrame, method: str = METHOD, n_cells: int = 1, **kwargs):
    return build_multimap_layers(
        bus,
        {f"C{i}": i for i in range(n_cells)},
        EC_MAP,
        n_cells,
        4,
        VIRAL,
        sparse.csr_matrix((n_cells, 4)),
        method=method,
        **kwargs,
    )


# C0: B has 99 unique molecules, C none; {B,C} sibling class of 10; {A,B} host-virus class of 6.
BUS = _bus(
    [("C0", 99, 1), ("C0", 10, 4), ("C0", 6, 5), ("C0", 14, 0), ("C0", 1, 3)]
    + [("C0", 10, 6), ("C1", 4, 2), ("C1", 4, 4), ("C1", 3, 5)]
)


def test_host_virus_class_gives_viral_genes_zero() -> None:
    result = _build(_bus([("C0", 5, 1), ("C0", 6, 5)]))
    corrected = result.corrected.toarray()
    assert corrected[0, 1] == 0.0  # the ambiguous layer holds no mass from {A,B} for B
    assert corrected[0, 0] == pytest.approx(6.0)  # all of {A,B} goes to the host gene
    assert result.host_viral_selected.sum() == 0.0
    assert result.host_viral_ambiguous.toarray()[0, 1] == pytest.approx(6.0)  # upper bound kept


def test_virus_virus_sibling_class_follows_unique_support_like_em_cell_af() -> None:
    hybrid = _build(BUS, n_cells=2).corrected.toarray()
    af = _build(_bus([("C0", 99, 1), ("C0", 10, 4)]), "em-cell-af").corrected.toarray()
    assert hybrid[0, 1] == pytest.approx(10.0, abs=1e-2)  # B takes the sibling class
    assert hybrid[0, 2] < 1e-2
    np.testing.assert_allclose(hybrid[0, [1, 2]], af[0, [1, 2]], atol=1e-6)
    # host-conservative splits the siblings equally.
    equal_split = _build(BUS, "host-conservative", n_cells=2).corrected.toarray()
    assert equal_split[0, 2] == pytest.approx(5.0)


def test_host_host_class_follows_unique_support() -> None:
    hybrid = _build(BUS, n_cells=2).corrected.toarray()
    # {A,H}: A has 14 unique, H has 1 -> fixed point shares the 10 molecules 14:1 (A 9.33, H 0.67),
    # plus A gets the 6 host-virus molecules.
    assert hybrid[0, 3] == pytest.approx(10 / 15, abs=1e-2)
    assert hybrid[0, 0] == pytest.approx(10 * 14 / 15 + 6, abs=1e-2)


def test_host_virus_classes_are_excluded_from_the_fit() -> None:
    # Moving mass into the host-virus class must not change the sibling allocation.
    few = _build(_bus([("C0", 5, 1), ("C0", 4, 4), ("C0", 1, 5)])).corrected.toarray()
    many = _build(_bus([("C0", 5, 1), ("C0", 4, 4), ("C0", 50, 5)])).corrected.toarray()
    np.testing.assert_allclose(few[0, [1, 2]], many[0, [1, 2]], atol=1e-9)


def test_molecules_are_conserved_per_cell() -> None:
    result = _build(BUS, n_cells=2)
    expected = np.array([99 + 10 + 6 + 14 + 1 + 10, 4 + 4 + 3], dtype=float)
    total = result.unique.toarray() + result.corrected.toarray()
    np.testing.assert_allclose(total.sum(axis=1), expected, atol=1e-6)
    assert result.corrected.sum() == pytest.approx(result.audit.ambiguous_molecules)


def test_results_are_deterministic() -> None:
    first = _build(BUS, n_cells=2).corrected.toarray()
    second = _build(BUS.sample(frac=1, random_state=3), n_cells=2).corrected.toarray()
    np.testing.assert_array_equal(first, second)


def test_diagnostics_and_layers_are_coherent() -> None:
    result = _build(BUS, n_cells=2, em_max_iter=50, em_tol=1e-4)
    diag = result.method_diagnostics
    assert diag["method"] == METHOD
    assert diag["model_scope"] == "cell"
    assert (diag["max_iter"], diag["tolerance"]) == (50, 1e-4)
    assert "global_model" not in diag
    assert diag["cell_models"]["n_cells"] == 2
    # the hybrid's selected layer is not the plain host-conservative layer.
    assert not np.allclose(result.corrected.toarray(), result.host_conservative.toarray())
    # a cell with only host-virus classes is not fitted.
    only_hv = _build(_bus([("C0", 3, 5)]))
    assert only_hv.method_diagnostics["cell_models"]["n_cells"] == 0
    np.testing.assert_allclose(only_hv.corrected.toarray(), [[3.0, 0.0, 0.0, 0.0]])


def test_molecule_assignments_sum_to_the_corrected_layer(tmp_path: Path) -> None:
    path = tmp_path / "assignments.tsv.gz"
    result = _build(BUS, n_cells=2, molecule_assignments=path, gene_names=["A", "B", "C", "H"])
    table = pd.read_csv(path, sep="\t")
    assert len(table) > 0
    assert result.method_diagnostics["molecule_assignments"] is not None
    amb = table[table["status"] == "ambiguous"]
    summed = dict.fromkeys("ABCH", 0.0)
    for genes, weights in zip(amb["genes"], amb["weights"].astype(str), strict=True):
        for gene, weight in zip(genes.split(";"), weights.split(";"), strict=True):
            summed[gene] += float(weight)
    np.testing.assert_allclose(
        [summed[g] for g in "ABCH"], result.corrected.toarray().sum(axis=0), atol=1e-6
    )
    # a host-virus molecule {A,B} puts all of its weight on the host gene A.
    hv = table[table["ec_ids"].astype(str) == "5"]
    assert len(hv) == 9
    assert set(hv["weights"].astype(str)) == {"1;0"}


def test_names_default_alias_and_rerun_parser() -> None:
    assert DEFAULTS["multimap_method"] == METHOD
    assert METHOD in MULTIMAP_METHODS
    assert MULTIMAP_METHOD_ALIASES["conservative-em"] == METHOD
    assert MULTIMAP_METHOD_ALIASES["conservative"] == "host-conservative"
    argv = ["viralscan", "rerun", "multimap", "--run-dir", "s/", "-o", "o/"]
    for name in ("conservative-em", METHOD):
        with patch("sys.argv", [*argv, "--multimap-method", name]):
            from viralscan._internal.menu import create_help

            assert create_help().multimap_method == METHOD


def test_rerun_round_trip_takes_the_full_rerun(tmp_path: Path) -> None:
    from tests.test_rerun_multimap import TestRerunLeavesSourceUntouched
    from viralscan._internal import menu
    from viralscan._internal.runconfig import RunConfig

    source = TestRerunLeavesSourceUntouched._source_run(tmp_path)
    args = argparse.Namespace(
        run_dir=str(source),
        output=str(tmp_path / "rerun"),
        multimap_method=METHOD,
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
    config = RunConfig.from_yaml(tmp_path / "rerun" / "SAMPLE" / "config.yaml")
    assert config.multimap_method == METHOD
    assert run.called


# EMAF-SMALL-01: the tiny-cell rule applies to the hybrid. C0 has 3 unique B and a 4-molecule
# {B,C} class, so B would take all 4 if fitted; C0 also holds 2 {A,B} host-virus molecules.
SMALL_BUS = _bus([("C0", 3, 1), ("C0", 4, 4), ("C0", 2, 5)])


def test_small_thresh_splits_a_tiny_cell_equally_and_keeps_host_virus_at_zero() -> None:
    fitted = _build(SMALL_BUS).corrected.toarray()
    assert fitted[0, 1] > 3.9  # fitted: unique support sends the sibling class to B
    small = _build(SMALL_BUS, af_small_thresh=100)
    got = small.corrected.toarray()
    assert got[0, 1] == pytest.approx(2.0)  # {B,C} split equally
    assert got[0, 2] == pytest.approx(2.0)
    assert got[0, 0] == pytest.approx(2.0)  # {A,B} all to the host gene A
    assert small.host_viral_selected.sum() == 0.0
    assert small.method_diagnostics["af_small_thresh"] == 100
    assert small.method_diagnostics["af_small_cells"] == 1


def test_small_thresh_below_the_cell_size_changes_nothing() -> None:
    base = _build(SMALL_BUS).corrected.toarray()
    same = _build(SMALL_BUS, af_small_thresh=2).corrected.toarray()
    np.testing.assert_allclose(base, same)
