"""PalmDB members carrying a translated sequencing adapter are left out (PLAN PALMDB-ADAPTER-01)."""

from __future__ import annotations

from pathlib import Path

import pytest

from viralscan._internal import translated
from viralscan._internal.translated import (
    ADAPTER_KMER_AA,
    ADAPTER_TERMINAL_KMER_AA,
    ADAPTER_TERMINAL_WINDOW_AA,
    TECHNICAL_SEQUENCES,
    adapter_members,
    technical_kmers,
    terminal_adapter_members,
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
    from viralscan._internal.cli.parsers import build_parser, parse_args

    ns = build_parser().parse_args(
        ["build", "translated-index", "--proteins-dir", "p", "--host-mask", "m"]
    )
    assert ns.palmdb_adapter_filter is True
    with pytest.raises(SystemExit) as exc:
        parse_args(
            [
                "build",
                "translated-index",
                "--proteins-dir",
                "p",
                "--host-mask",
                "m",
                "--no-palmdb-adapter-filter",
            ]
        )
    assert exc.value.code == 2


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


# A 7-aa stretch of the adapter translation: too short for the 9-aa rule, found only at an end.
_FRAG = _ADAPTER_AA[:ADAPTER_TERMINAL_KMER_AA]
# The word is shared by TruSeq read 2 and the 10x read 1 primer.
_SRC = sorted(technical_kmers(ADAPTER_TERMINAL_KMER_AA)[_FRAG])
_MIDDLE = _CLEAN[:30] + _FRAG + _CLEAN[:30]


def test_a_short_fragment_at_either_end_is_found_but_not_in_the_middle() -> None:
    seqs = {
        "start": "M" + _FRAG + _CLEAN,
        "end": _CLEAN + _FRAG + "L",
        "middle": _MIDDLE,
        "clean": _CLEAN,
    }
    assert adapter_members(seqs) == {}
    assert terminal_adapter_members(seqs) == {"end": _SRC, "start": _SRC}


def test_the_terminal_window_is_a_hard_edge() -> None:
    inside = "L" * (ADAPTER_TERMINAL_WINDOW_AA - ADAPTER_TERMINAL_KMER_AA) + _FRAG + _CLEAN
    outside = "L" * (ADAPTER_TERMINAL_WINDOW_AA - ADAPTER_TERMINAL_KMER_AA + 1) + _FRAG + _CLEAN
    assert terminal_adapter_members({"in": inside, "out": outside}) == {"in": _SRC}


def test_a_member_shorter_than_the_window_is_checked_once() -> None:
    assert terminal_adapter_members({"tiny": _FRAG}) == {"tiny": _SRC}
    assert terminal_adapter_members({"tiny": _FRAG[:-1]}) == {}


def test_combine_palmdb_drops_a_terminal_fragment_and_records_it(tmp_path: Path) -> None:
    seqs = {"u1": _CLEAN, "u2": "M" + _FRAG + _CLEAN, "u3": _CLEAN[::-1]}
    ann, palm = _inputs(tmp_path, seqs)
    af = translated.combine_palmdb(ann, palm, tmp_path / "out")["adapter_filter"]
    assert ">u2\n" not in (tmp_path / "out" / "combined_proteins.faa").read_text()
    assert af["dropped"] == {"u2": _SRC} and af["dropped_terminal_only"] == ["u2"]
    assert af["terminal_k_aa"] == ADAPTER_TERMINAL_KMER_AA
    assert af["terminal_window_aa"] == ADAPTER_TERMINAL_WINDOW_AA


def test_the_terminal_rule_can_be_turned_off_alone(tmp_path: Path) -> None:
    seqs = {"u1": _CLEAN, "u2": "M" + _FRAG + _CLEAN, "u3": _CLEAN[::-1]}
    ann, palm = _inputs(tmp_path, seqs)
    af = translated.combine_palmdb(ann, palm, tmp_path / "out", terminal_k=None)["adapter_filter"]
    assert ">u2\n" in (tmp_path / "out" / "combined_proteins.faa").read_text()
    assert af["members_dropped"] == 0 and af["terminal_k_aa"] is None


def test_a_member_caught_by_both_rules_is_not_terminal_only(tmp_path: Path) -> None:
    seqs = {"u1": _CLEAN, "u2": "MKV" + _ADAPTER_AA + "LLLL", "u3": _CLEAN[::-1]}
    ann, palm = _inputs(tmp_path, seqs)
    af = translated.combine_palmdb(ann, palm, tmp_path / "out")["adapter_filter"]
    assert af["dropped_terminal_only"] == [] and list(af["dropped"]) == ["u2"]


def test_a_window_shorter_than_the_word_is_refused(tmp_path: Path) -> None:
    ann, palm = _inputs(tmp_path, {"u1": _CLEAN, "u2": _CLEAN, "u3": _CLEAN})
    with pytest.raises(translated.TranslatedError, match="terminal_window"):
        translated.combine_palmdb(ann, palm, tmp_path / "out", terminal_window=3)


def test_overlap_count_builds_the_palmdb_set_once(tmp_path: Path, monkeypatch) -> None:
    """ARMS-3: the identical-sequence counter must not rebuild a set per protein."""
    ann, palm = _inputs(tmp_path, {"u1": _CLEAN, "u2": _CLEAN[::-1], "u3": "MKV"})
    (ann / "proteins.faa").write_text(">A\nMKV\n>B\n" + _CLEAN + "\n>C\nQQQ\n")
    (ann / "viruses.t2g").write_text("A\ttaxon_10\tV\nB\ttaxon_10\tV\nC\ttaxon_10\tV\n")
    calls = {"n": 0}

    class Counted(str):
        def __hash__(self) -> int:
            calls["n"] += 1
            return super().__hash__()

    real = translated.read_fasta
    monkeypatch.setattr(
        translated,
        "read_fasta",
        lambda p: (
            {k: Counted(v) for k, v in real(p).items()}
            if p.name == "palmdb_rdrp_seqs.fa"
            else real(p)
        ),
    )
    receipt = translated.combine_palmdb(ann, palm, tmp_path / "out", adapter_k=None)
    assert receipt["overlap"]["annotated_proteins_identical_to_a_palmdb_sequence"] == 2
    assert calls["n"] <= 4  # one set build hashes each of the 3 PalmDB values once
