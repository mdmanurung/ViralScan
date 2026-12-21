"""PalmDB members carrying a translated sequencing adapter are left out (PLAN PALMDB-ADAPTER-01)."""

from __future__ import annotations

from pathlib import Path

import pytest

from viralscan._internal import translated
from viralscan._internal.translated import (
    ADAPTER_KMER_AA,
    TECHNICAL_SEQUENCES,
    adapter_members,
    technical_kmers,
)

# Frame 0 of the TruSeq read 2 adapter: RSEERRVGKECRSRWSPYH (the stretch found in PalmDB u226460).
_R2 = TECHNICAL_SEQUENCES["truseq_read2"]
_ADAPTER_AA = "RSEERRVGKECRSRWSPYH"
_CLEAN = "MKVLAAGIVGLLSQPTYWRNDEFHC" * 3  # no adapter word of 9 aa


def test_the_adapter_translation_is_in_the_word_set() -> None:
    words = technical_kmers(ADAPTER_KMER_AA)
    assert _ADAPTER_AA[:ADAPTER_KMER_AA] in words
    assert "truseq_read2" in words[_ADAPTER_AA[:ADAPTER_KMER_AA]]


def test_a_member_with_an_adapter_word_is_found_and_a_clean_one_is_not() -> None:
    seqs = {"bad": "MKV" + _ADAPTER_AA + "LLLL", "good": _CLEAN}
    assert adapter_members(seqs) == {"bad": ["truseq_read2"]}


def test_a_shorter_stretch_than_k_is_not_enough() -> None:
    seqs = {"short": "MKV" + _ADAPTER_AA[: ADAPTER_KMER_AA - 1] + "LLLL"}
    assert adapter_members(seqs) == {}


def test_reverse_strand_translation_is_covered() -> None:
    rev = translated._revcomp(_R2)
    prot = "".join(translated._CODONS[rev[i : i + 3]] for i in range(0, len(rev) - 2, 3))
    word = next(w for w in (prot[i : i + 12] for i in range(len(prot) - 12)) if "*" not in w)
    assert "rev" in adapter_members({"rev": "MM" + word})


def test_poly_f_and_poly_k_are_not_technical() -> None:
    assert adapter_members({"polyF": "FFFFFFFFFFFF", "polyK": "KKKKKKKKKKKK"}) == {}


def _inputs(tmp_path: Path, seqs: dict[str, str]) -> tuple[Path, Path]:
    ann, palm = tmp_path / "ann", tmp_path / "palm"
    ann.mkdir()
    palm.mkdir()
    (ann / "proteins.faa").write_text(">A\nMKV\n")
    (ann / "proteins.tsv").write_text(
        "target\tprotein_id\tvirus_id\tspecies\tfamily\tgene\tproduct\tlength_aa\n"
        "A\tP0\ttaxon_10\tVirus 0\tF\tg\tprod\t3\n"
    )
    (ann / "viruses.t2g").write_text("A\ttaxon_10\tVirus 0\n")
    (palm / "palmdb_rdrp_seqs.fa").write_text("".join(f">{i}\n{s}\n" for i, s in seqs.items()))
    (palm / "palmdb_clustered_t2g.txt").write_text("u1\tu1\nu2\tu1\nu3\tu3\n")
    (palm / "ID_to_taxonomy_mapping.csv").write_text(
        "ID,rep_ID,phylum,class,order,family,genus,species,strandedness\n"
        "u1,u1,P,C,O,Picornaviridae,G,Virus one,+ssRNA\n"
        "u2,u1,P,C,O,Picornaviridae,G,Virus one,+ssRNA\n"
        "u3,u3,P,C,O,Coronaviridae,G,Virus three,+ssRNA\n"
    )
    return ann, palm


def test_combine_palmdb_drops_and_records_the_adapter_member(tmp_path: Path) -> None:
    seqs = {"u1": _CLEAN, "u2": "MKV" + _ADAPTER_AA + "LLLL", "u3": _CLEAN[::-1]}
    ann, palm = _inputs(tmp_path, seqs)
    receipt = translated.combine_palmdb(ann, palm, tmp_path / "out")
    faa = (tmp_path / "out" / "combined_proteins.faa").read_text()
    assert ">u2\n" not in faa and ">u1\n" in faa and ">u3\n" in faa
    t2g = (tmp_path / "out" / "combined.t2g").read_text()
    assert "u2\t" not in t2g
    af = receipt["adapter_filter"]
    assert af["k_aa"] == ADAPTER_KMER_AA and af["members_dropped"] == 1
    assert af["members_before"] == 3 and af["dropped"] == {"u2": ["truseq_read2"]}
    assert receipt["overlap"]["palmdb"]["sequences"] == 2
    tax = translated._read_tsv(tmp_path / "out" / "palmdb_taxonomy.tsv")
    assert {r["gene"]: r["n_sequences"] for r in tax} == {"palmdb_u1": "1", "palmdb_u3": "1"}


def test_the_filter_can_be_turned_off(tmp_path: Path) -> None:
    seqs = {"u1": _CLEAN, "u2": "MKV" + _ADAPTER_AA + "LLLL", "u3": _CLEAN[::-1]}
    ann, palm = _inputs(tmp_path, seqs)
    receipt = translated.combine_palmdb(ann, palm, tmp_path / "out", adapter_k=None)
    assert ">u2\n" in (tmp_path / "out" / "combined_proteins.faa").read_text()
    assert receipt["adapter_filter"]["members_dropped"] == 0
    assert receipt["adapter_filter"]["k_aa"] is None


def test_a_cluster_with_no_member_left_is_not_listed(tmp_path: Path) -> None:
    seqs = {"u1": _CLEAN, "u2": _CLEAN[::-1], "u3": "MKV" + _ADAPTER_AA + "LLLL"}
    ann, palm = _inputs(tmp_path, seqs)
    translated.combine_palmdb(ann, palm, tmp_path / "out")
    tax = translated._read_tsv(tmp_path / "out" / "palmdb_taxonomy.tsv")
    assert {r["gene"] for r in tax} == {"palmdb_u1"}


def test_the_default_flag_is_on() -> None:
    from viralscan._internal.cli.parsers import build_parser

    ns = build_parser().parse_args(
        ["build", "translated-index", "--proteins-dir", "p", "--host-mask", "m"]
    )
    assert ns.palmdb_adapter_filter is True
    ns = build_parser().parse_args(
        ["build", "translated-index", "--proteins-dir", "p", "--host-mask", "m",
         "--no-palmdb-adapter-filter"]
    )  # fmt: skip
    assert ns.palmdb_adapter_filter is False


@pytest.mark.parametrize("name", sorted(TECHNICAL_SEQUENCES))
def test_technical_sequences_are_dna(name: str) -> None:
    assert set(TECHNICAL_SEQUENCES[name]) <= set("ACGT")


def test_every_member_dropped_raises_a_clear_error(tmp_path: Path) -> None:
    bad = "MKV" + _ADAPTER_AA + "LLLL"
    ann, palm = _inputs(tmp_path, {"u1": bad, "u2": bad, "u3": bad})
    with pytest.raises(translated.TranslatedError, match="No PalmDB member is left"):
        translated.combine_palmdb(ann, palm, tmp_path / "out")


def test_a_lowercase_adapter_stretch_is_still_found() -> None:
    seqs = {"low": "MKV" + _ADAPTER_AA.lower() + "LLLL"}
    assert adapter_members(seqs) == {"low": ["truseq_read2"]}


def test_a_non_positive_k_is_refused(tmp_path: Path) -> None:
    ann, palm = _inputs(tmp_path, {"u1": _CLEAN, "u2": _CLEAN, "u3": _CLEAN[::-1]})
    with pytest.raises(translated.TranslatedError, match="adapter_k"):
        translated.combine_palmdb(ann, palm, tmp_path / "out", adapter_k=0)
