"""Symbol fallback of ``resolve_markers`` (PLAN PROG-SYMBOL-01).

A ``build ref`` index names RefSeq genes ``NC_000898.1_HhV6Bgp094`` while the catalogue names the
HHV-6B markers ``HUM_HERP6B_U94``; the index ``t2g.txt`` carries the symbol ``U94``.
"""

from __future__ import annotations

from pathlib import Path

from viralscan._internal.gene_programs import load_catalogue, load_gene_symbols, resolve_markers

VIRUS = "Human herpesvirus 6b"
KEY = "taxid:32604"
G94 = "NC_000898.1_HhV6Bgp094"
G01 = "NC_000898.1_HhV6Bgp001"


class _Identity:
    """The two methods ``resolve_markers`` reads from a Virus Identity table."""

    def __init__(self, groups: dict[str, list[str]]) -> None:
        self._groups = groups

    def virus_names(self) -> dict[str, str]:
        return {KEY: VIRUS, "taxid:99": "Other virus"}

    def groups(self) -> dict[str, list[str]]:
        return self._groups


def _u94_rows() -> list[dict[str, str]]:
    row = dict(
        next(r for r in load_catalogue() if r["virus"] == VIRUS and r["refseq_gene"] == "U94")
    )
    return [row]


def test_symbol_resolves_a_build_ref_gene_when_no_id_form_matches() -> None:
    ident = _Identity({KEY: [G94, G01], "taxid:99": []})
    resolved, unresolved = resolve_markers(
        VIRUS,
        [G94, G01],
        "bundled",
        catalogue=_u94_rows(),
        identity=ident,
        gene_symbols={G94: "U94", G01: "DR1"},
    )
    assert [m.var_name for m in resolved] == [G94]
    assert unresolved == []


def test_without_symbols_the_marker_stays_unresolved() -> None:
    ident = _Identity({KEY: [G94, G01]})
    resolved, unresolved = resolve_markers(
        VIRUS, [G94, G01], "bundled", catalogue=_u94_rows(), identity=ident
    )
    assert resolved == [] and len(unresolved) == 1


def test_symbols_need_the_identity_table() -> None:
    resolved, _ = resolve_markers(
        VIRUS, [G94], "bundled", catalogue=_u94_rows(), gene_symbols={G94: "U94"}
    )
    assert resolved == []


def test_a_symbol_on_another_viruss_gene_is_never_used() -> None:
    other = "NC_001664.4_HHV6gp085"
    ident = _Identity({KEY: [G01], "taxid:99": [other]})
    resolved, unresolved = resolve_markers(
        VIRUS,
        [G01, other],
        "bundled",
        catalogue=_u94_rows(),
        identity=ident,
        gene_symbols={G01: "DR1", other: "U94"},
    )
    assert resolved == [] and len(unresolved) == 1


def test_two_genes_with_one_symbol_are_not_guessed() -> None:
    second = "NC_000898.1_HhV6Bgp200"
    ident = _Identity({KEY: [G94, second]})
    resolved, unresolved = resolve_markers(
        VIRUS,
        [G94, second],
        "bundled",
        catalogue=_u94_rows(),
        identity=ident,
        gene_symbols={G94: "U94", second: "U94"},
    )
    assert resolved == []
    assert "symbol" in unresolved[0].reason and G94 in unresolved[0].reason


def test_an_id_form_still_wins_over_the_symbol() -> None:
    row = _u94_rows()[0]
    exact = row["gene_id_bundled"]
    ident = _Identity({KEY: [exact, G94]})
    resolved, _ = resolve_markers(
        VIRUS,
        [exact, G94],
        "bundled",
        catalogue=[row],
        identity=ident,
        gene_symbols={G94: "U94"},
    )
    assert [m.var_name for m in resolved] == [exact]


def test_load_gene_symbols_reads_column_three_for_wanted_ids(tmp_path: Path) -> None:
    t2g = tmp_path / "t2g.txt"
    t2g.write_text(
        f"NP_1\t{G94}\tU94\t\tNC_000898.1\t1\t2\t+\n"
        f"NP_2\t{G01}\t{G01}\t\tNC_000898.1\t3\t4\t+\n"
        "ENST1\tENSG1\tTP53\n"
    )
    assert load_gene_symbols(t2g, [G94, G01]) == {G94: "U94"}
    assert load_gene_symbols(tmp_path / "missing.txt", [G94]) == {}
    assert load_gene_symbols(t2g, []) == {}
