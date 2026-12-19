"""``--multimap-af-resolution parsimony``: alevin-fry molecule resolution (PLAN EMAF-PARSIMONY-01).

Genes: 0 = A, 1 = B. ECs: 0 -> {A}, 1 -> {B}, 2 -> {A, B}. Four-base UMIs; ``AAAA`` and ``AAAC`` are
one substitution apart.
"""

import argparse
import random
from collections import Counter
from pathlib import Path

import pandas as pd
import pytest
from scipy import sparse

from tests.test_createconfig import _minimal_cfg_in
from tests.test_run_safety import _args
from viralscan._internal.multimapping import build_multimap_layers
from viralscan._internal.run_safety import build_run_manifest
from viralscan._internal.runconfig import RunConfig
from viralscan._internal.umi_parsimony import hamming1_pairs, iter_parsimony_molecules

EC_MAP = {0: [0], 1: [1], 2: [0, 1]}


def _bus(rows: list[tuple[str, str, int, int]]) -> pd.DataFrame:
    return pd.DataFrame(rows, columns=["barcode", "umi", "ec", "count"])


def _build(
    rows, resolution="cb-umi", method="em-cell-af", ec_map=None, n_genes=2, viral=(1,), **kwargs
):
    return build_multimap_layers(
        _bus(rows),
        {"C0": 0, "C1": 1, "C2": 2},
        ec_map or EC_MAP,
        3,
        n_genes,
        set(viral),
        sparse.csr_matrix((3, n_genes)),
        method=method,
        af_resolution=resolution,
        **kwargs,
    )


def _molecules(rows, labels=None, label_gene=None, **kwargs):
    audit = _Audit()
    out = list(
        iter_parsimony_molecules(
            [tuple(r) for r in rows],
            {"C0": 0, "C1": 1, "C2": 2},
            labels or {ec: tuple(g) for ec, g in EC_MAP.items()},
            label_gene,
            audit,
            **kwargs,
        )
    )
    return out, audit


class _Audit:
    input_molecules = resolved_molecules = unique_molecules = ambiguous_molecules = 0
    unresolved_molecules = ignored_read_multiplicity = offlist_barcode_molecules = 0


def test_hamming1_pairs_finds_single_substitutions_once() -> None:
    pairs = {frozenset(p) for p in hamming1_pairs(["AAAA", "AAAC", "AACC", "TTTT", "AAA"])}
    assert pairs == {frozenset(("AAAA", "AAAC")), frozenset(("AAAC", "AACC"))}
    assert len(list(hamming1_pairs(["AAAA", "AAAC", "AACC"]))) == 2


def test_error_umi_is_absorbed_and_the_molecule_turns_unique() -> None:
    # X (5 reads, {A, B}) points to X' (1 read, {B}): one arborescence over B covers both.
    rows = [("C0", "AAAA", 2, 5), ("C0", "AAAC", 1, 1)]
    cb = _build(rows)
    pars = _build(rows, "parsimony")
    assert (cb.audit.input_molecules, cb.audit.unique_molecules, cb.audit.ambiguous_molecules) == (
        2,
        1,
        1,
    )
    assert (
        pars.audit.input_molecules,
        pars.audit.unique_molecules,
        pars.audit.ambiguous_molecules,
    ) == (1, 1, 0)
    assert pars.unique.toarray()[0].tolist() == [0.0, 1.0]
    assert pars.corrected.sum() == 0.0
    assert cb.corrected.toarray()[0].sum() == pytest.approx(1.0)  # cb-umi keeps one ambiguous


def test_equal_counts_make_a_bidirected_edge_and_still_merge() -> None:
    # 1 read each: neither has twice the other's reads, so the edge goes both ways.
    molecules, _ = _molecules([("C0", "AAAA", 2, 1), ("C0", "AAAC", 0, 1)])
    assert molecules == [(0, (0,))]


def test_same_umi_in_disjoint_classes_is_two_molecules_not_a_collision() -> None:
    rows = [("C0", "AAAA", 0, 1), ("C0", "AAAA", 1, 1)]
    cb = _build(rows)
    pars = _build(rows, "parsimony")
    assert (cb.audit.unresolved_molecules, cb.audit.unique_molecules) == (1, 0)
    assert (pars.audit.unresolved_molecules, pars.audit.unique_molecules) == (0, 2)


def test_two_one_edit_umis_of_one_gene_are_one_molecule() -> None:
    rows = [("C0", "AAAA", 0, 1), ("C0", "AAAC", 0, 1), ("C0", "TTTT", 0, 1)]
    assert _build(rows).audit.unique_molecules == 3
    assert _build(rows, "parsimony").audit.unique_molecules == 2


def test_umis_two_edits_apart_do_not_merge() -> None:
    molecules, _ = _molecules([("C0", "AAAA", 0, 1), ("C0", "AACC", 0, 1)])
    assert molecules == [(0, (0,)), (0, (0,))]


def test_gene_less_ec_only_cb_umi_is_unresolved() -> None:
    molecules, audit = _molecules([("C0", "AAAA", 9, 1), ("C0", "TTTT", 0, 1)])
    assert molecules == [(0, (0,))]
    assert (audit.input_molecules, audit.unresolved_molecules) == (2, 1)


def test_transcript_level_labels_do_not_merge_across_isoforms() -> None:
    # One gene, two transcripts, each in its own EC: a transcript-level graph has no shared
    # label, so no edge; the gene-level labels overlap and merge.
    ec_map = {0: [0], 1: [0]}
    rows = [("C0", "AAAA", 0, 1), ("C0", "AAAC", 1, 1)]
    gene_level = _build(rows, "parsimony", ec_map=ec_map, n_genes=1)
    transcript_level = _build(
        rows,
        "parsimony",
        ec_map=ec_map,
        n_genes=1,
        ec_transcripts={0: (0,), 1: (1,)},
        transcript_gene={0: 0, 1: 0},
    )
    assert gene_level.audit.unique_molecules == 1
    assert transcript_level.audit.unique_molecules == 2
    assert gene_level.method_diagnostics["umi_resolution"]["label_level"] == "gene"
    assert transcript_level.method_diagnostics["umi_resolution"]["label_level"] == "transcript"


def test_large_component_falls_back_to_the_cr_like_rule() -> None:
    # Three chained UMIs, limit 2: per UMI the best-supported gene(s), no UMI merging.
    rows = [("C0", "AAAA", 2, 4), ("C0", "AAAC", 0, 1), ("C0", "AACC", 2, 1)]
    stats: Counter[str] = Counter()
    molecules, _ = _molecules(rows, stats=stats, large_graph_thresh=2)
    assert stats["large_components"] == 1
    assert sorted(g for _, g in molecules) == [(0,), (0, 1), (0, 1)]


def _random_rows(seed: int) -> list[tuple[str, str, int, int]]:
    rng = random.Random(seed)
    umis = ["AAAA", "AAAC", "AAAG", "AACA", "ACAA", "TTTT", "TTTA", "CCCC"]
    rows = {
        (f"C{c}", rng.choice(umis), rng.choice([0, 1, 2])): rng.randint(1, 6)
        for c in range(3)
        for _ in range(12)
    }
    return [(b, u, e, n) for (b, u, e), n in sorted(rows.items())]


@pytest.mark.parametrize("seed", range(5))
def test_molecules_are_conserved_and_the_run_is_deterministic(seed: int) -> None:
    rows = _random_rows(seed)
    first = _build(rows, "parsimony")
    second = _build(rows, "parsimony")
    audit = first.audit
    assert audit.input_molecules == audit.unique_molecules + audit.ambiguous_molecules
    total = first.unique.sum() + first.corrected.sum()
    assert total == pytest.approx(audit.resolved_molecules)
    assert first.corrected.sum() == pytest.approx(audit.ambiguous_molecules)
    assert (first.corrected != second.corrected).nnz == 0
    assert (first.unique != second.unique).nnz == 0
    assert first.method_diagnostics == second.method_diagnostics
    umi = first.method_diagnostics["umi_resolution"]
    assert umi["molecules"] == audit.resolved_molecules


def test_default_resolution_is_the_cb_umi_resolution() -> None:
    rows = _random_rows(1)
    unset = build_multimap_layers(
        _bus(rows),
        {"C0": 0, "C1": 1, "C2": 2},
        EC_MAP,
        3,
        2,
        {1},
        sparse.csr_matrix((3, 2)),
        method="em-cell-af",
    )
    explicit = _build(rows, "cb-umi")
    assert (unset.corrected != explicit.corrected).nnz == 0
    assert (unset.unique != explicit.unique).nnz == 0
    assert unset.audit == explicit.audit
    assert unset.method_diagnostics == explicit.method_diagnostics
    assert "umi_resolution" not in unset.method_diagnostics


def test_parsimony_is_refused_where_it_is_not_defined() -> None:
    rows = [("C0", "AAAA", 2, 1)]
    with pytest.raises(ValueError, match="host-conservative-em-cell-af only"):
        _build(rows, "parsimony", method="equal")
    with pytest.raises(ValueError, match="molecule_assignments"):
        _build(
            rows,
            "parsimony",
            molecule_assignments=Path("assignments.tsv.gz"),
            gene_names=["A", "B"],
        )
    with pytest.raises(ValueError, match="Unknown multimap_af_resolution"):
        _build(rows, "graph")


def test_unsorted_bus_text_is_refused() -> None:
    with pytest.raises(ValueError, match="sorted"):
        _molecules([("C0", "TTTT", 0, 1), ("C0", "AAAA", 0, 1)])


def test_runconfig_default_is_left_out_of_config_yaml_and_round_trips() -> None:
    base = RunConfig.from_snakemake_config(_minimal_cfg_in())
    assert "multimap_af_resolution" not in base.to_dict()
    chosen = RunConfig.from_snakemake_config(
        _minimal_cfg_in(multimap_method="em-cell-af", multimap_af_resolution="parsimony")
    )
    assert chosen.to_dict()["multimap_af_resolution"] == "parsimony"
    again = RunConfig.from_snakemake_config(chosen.to_dict())
    assert again.multimap_af_resolution == "parsimony"
    # The default method is the hybrid, which accepts parsimony; a method outside the list refuses it.
    hybrid = RunConfig.from_snakemake_config(_minimal_cfg_in(multimap_af_resolution="parsimony"))
    assert hybrid.multimap_af_resolution == "parsimony"
    with pytest.raises(ValueError, match="em-cell-af"):
        RunConfig.from_snakemake_config(
            _minimal_cfg_in(multimap_method="equal", multimap_af_resolution="parsimony")
        )
    with pytest.raises(ValueError, match="must be one of"):
        RunConfig.from_snakemake_config(_minimal_cfg_in(multimap_af_resolution="graph"))


def test_unset_flag_leaves_the_run_fingerprint_unchanged(tmp_path: Path) -> None:
    plain = build_run_manifest(_args(tmp_path))
    unset = build_run_manifest(_args(tmp_path, multimap_af_resolution=None))
    chosen = build_run_manifest(_args(tmp_path, multimap_af_resolution="parsimony"))
    assert unset["run_fingerprint"] == plain["run_fingerprint"]
    assert "multimap_af_resolution" not in unset["options"]
    assert chosen["run_fingerprint"] != plain["run_fingerprint"]
    assert chosen["options"]["multimap_af_resolution"] == "parsimony"
    explicit = build_run_manifest(_args(tmp_path, multimap_af_resolution="cb-umi"))
    assert explicit["run_fingerprint"] == plain["run_fingerprint"]


def test_cli_flag_defaults_to_none_on_run_and_rerun() -> None:
    from viralscan._internal.menu import build_parser

    parser = build_parser()
    rerun = parser.parse_args(
        ["rerun", "multimap", "--run-dir", "r", "--multimap-method", "em-cell-af"]
    )
    assert rerun.multimap_af_resolution is None
    rerun = parser.parse_args(
        [
            "rerun",
            "multimap",
            "--run-dir",
            "r",
            "--multimap-method",
            "em-cell-af",
            "--multimap-af-resolution",
            "parsimony",
        ]
    )
    assert rerun.multimap_af_resolution == "parsimony"


def test_rerun_overrides_carry_the_resolution_only_when_given() -> None:
    from viralscan._internal.menu import _rerun_overrides

    base = {"multimap_method": "em-cell-af", "cores": 1, "multimap_em_max_iter": None}
    unset = argparse.Namespace(**base, multimap_em_tol=None)
    given = argparse.Namespace(**base, multimap_em_tol=None, multimap_af_resolution="parsimony")
    assert "multimap_af_resolution" not in _rerun_overrides(unset)
    assert _rerun_overrides(given)["multimap_af_resolution"] == "parsimony"
    # Rerunning a parsimony run with another method falls back to cb-umi instead of refusing.
    other = argparse.Namespace(**{**base, "multimap_method": "em-cell"}, multimap_em_tol=None)
    assert _rerun_overrides(other)["multimap_af_resolution"] == "cb-umi"


def test_hybrid_default_conserves_molecules_and_keeps_host_virus_off_viral_genes() -> None:
    # C0: the 5-read {A,B} molecule absorbs a 1-read {B} error UMI, so it turns unique to B.
    # C1: a lone {A,B} host-virus molecule survives resolution and must give B nothing.
    rows = [
        ("C0", "AAAA", 2, 5),
        ("C0", "AAAC", 1, 1),
        ("C1", "AAAA", 2, 1),
        ("C1", "CCCC", 0, 1),
    ]
    hybrid_method = "host-conservative-em-cell-af"
    pars = _build(rows, "parsimony", method=hybrid_method)
    cb = _build(rows, method=hybrid_method)
    unique, corrected = pars.unique.toarray(), pars.corrected.toarray()
    # Parsimony merged C0's two CB-UMIs into one molecule; cb-umi keeps both.
    assert (pars.audit.input_molecules, cb.audit.input_molecules) == (3, 4)
    assert unique[0].tolist() == [0.0, 1.0]
    assert corrected[0].tolist() == [0.0, 0.0]
    # Every resolved molecule is counted once, and the host-virus molecule goes to host gene A.
    assert (unique + corrected).sum() == pars.audit.input_molecules
    assert corrected[1].tolist() == [1.0, 0.0]
    assert pars.host_viral_selected.sum() == 0.0
    assert pars.method_diagnostics["umi_resolution"]["mode"] == "parsimony"


@pytest.mark.parametrize("method", ["em-cell-af", "host-conservative-em-cell-af"])
def test_parsimony_and_small_thresh_combine_and_conserve_molecules(method: str) -> None:
    # Genes A, B host and C, D viral. C0 holds three unique-A molecules, one {A,B} molecule, one
    # {C,D} molecule and a 1-read error UMI one edit from the {C,D} molecule that parsimony absorbs.
    ec_map = {0: [0], 1: [1], 2: [0, 1], 3: [2], 4: [3], 5: [2, 3]}
    rows = [
        ("C0", "AAAA", 0, 1),
        ("C0", "CCCC", 0, 1),
        ("C0", "GGGG", 0, 1),
        ("C0", "TTTT", 2, 1),
        ("C0", "ACGT", 5, 5),
        ("C0", "ACGA", 5, 1),
    ]

    def build(small_thresh):
        return _build(
            rows,
            "parsimony",
            method=method,
            ec_map=ec_map,
            n_genes=4,
            viral=(2, 3),
            af_small_thresh=small_thresh,
        )

    fitted, split = build(None), build(100)
    for run in (fitted, split):
        total = (run.unique + run.corrected).toarray().sum()
        assert total == run.audit.input_molecules == 6 - 1  # the error UMI merged
        assert run.method_diagnostics["umi_resolution"]["mode"] == "parsimony"
    # Under the threshold, the cell is not fitted: {A,B} and {C,D} each split equally.
    assert split.corrected.toarray()[0].tolist() == [0.5, 0.5, 0.5, 0.5]
    # Fitted, the three unique-A molecules pull the {A,B} molecule towards A.
    assert fitted.corrected.toarray()[0][0] > 0.5
    assert split.method_diagnostics["af_small_thresh"] == 100
