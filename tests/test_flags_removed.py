"""FLAGS-01: removed no-effect flags, deprecated renames and the essential ``run --help``."""

import argparse
import re
from pathlib import Path

import pytest

import viralscan._internal.run_safety as rs
from viralscan._internal.cli.parsers import (
    DEPRECATED_OPTIONS,
    RUN_ESSENTIAL_DESTS,
    build_parser,
    parse_args,
)

RUN = ["run", "-o", "o", "--r1", "a", "--r2", "b", "-t", "t", "-i", "i"]


@pytest.mark.parametrize(
    ("extra", "needle"),
    [
        (["--f1", "x.fa"], "--f1 was removed"),
        (["-f1", "x.fa"], "-f1 was removed"),
        (["--se-threshold", "3"], "--se-threshold was removed"),
        (["--multimap-primary-call", "selected-method"], "--multimap-primary-call was removed"),
        (["--positive-control-scope", "virus_key"], "virus_key was removed"),
        (["--positive-control-scope=virus_key"], "virus_key was removed"),
    ],
)
def test_removed_flag_gives_a_clear_error(extra, needle, capsys):
    with pytest.raises(SystemExit) as exc:
        parse_args(RUN + extra)
    assert exc.value.code == 2
    err = capsys.readouterr().err
    assert needle in err
    assert "unrecognized arguments" not in err and "invalid choice" not in err


def test_virus_key_error_names_the_replacements(capsys):
    with pytest.raises(SystemExit):
        parse_args(RUN + ["--positive-control-scope", "virus_key"])
    assert "exact_sequence" in capsys.readouterr().err


@pytest.mark.parametrize(
    ("argv", "needle"),
    [
        (["run", "--programme-min-breadth", "2"], "--program-min-breadth"),
        (["run", "--overwrite"], "--force"),
        (["rerun", "programs", "--run-dir", "r", "--programme-min-breadth", "2"], "--program-min-breadth"),
        (["rerun", "hostresponse", "--run-dir", "r", "--host-h5ad", "h", "--min-umi", "5"], "--min-molecules"),
        (["discover", "run", "--run-dir", "r", "--kraken2-db", "k", "--host-subtract", "starsolo"], "--host-filter"),
        (["discover", "run", "--run-dir", "r", "--kraken2-db", "k", "--called-cells=c.tsv"], "--called-cells-file"),
        (["discover", "run", "--run-dir", "r", "--kraken2-db", "k", "--threads", "2"], "--cores"),
        (
            ["discover", "translated", "--run-dir", "r", "--index", "d", "--cells", "c.tsv"],
            "--called-cells-file",
        ),
        (["discover", "translated", "--run-dir", "r", "--index-dir", "d"], "--index"),
        (["discover", "translated", "--run-dir", "r", "--index", "d", "--threads", "2"], "--cores"),
        (["data", "fetch-sra", "SRR1", "-o", "o", "--t2g", "t"], "--transcripts"),
        (["build", "star-index", "--host-fasta", "a", "--host-gtf", "b", "--viral-fasta", "c", "--viral-gtf", "d", "--out-dir", "o"], "--output"),
        (["build", "star-index", "--host-fasta", "a", "--host-gtf", "b", "--viral-fasta", "c", "--viral-gtf", "d", "-o", "o", "--kb-t2g", "t"], "--transcripts"),
        (["build", "star-index", "--host-fasta", "a", "--host-gtf", "b", "--viral-fasta", "c", "--viral-gtf", "d", "-o", "o", "--threads", "2"], "--cores"),
        (["build", "translated-index", "--proteins-dir", "p", "--host-mask", "m", "--out-dir", "o"], "--output"),
        (["build", "translated-index", "--proteins-dir", "p", "--host-mask", "m", "-o", "o", "--threads", "2"], "--cores"),
    ],
)  # fmt: skip
def test_removed_old_spellings_exit_2_and_name_replacement(argv, needle, capsys):
    if argv[0] == "run":
        argv = RUN + argv[1:]
    with pytest.raises(SystemExit) as exc:
        parse_args(argv)
    assert exc.value.code == 2
    err = capsys.readouterr().err
    assert "was removed; use" in err and needle in err


@pytest.mark.parametrize(
    ("argv", "needle"),
    [
        (["run", "--multimap-em-tol", "1e-4"], "--multimap-em-tol was removed:"),
        (["run", "--programme-min-umi", "2"], "--programme-min-umi was removed:"),
        (["run", "--hostresponse-min-umi", "7"], "viralscan rerun hostresponse"),
        (["run", "--hostresponse-depth-match"], "viralscan rerun hostresponse"),
        (["rerun", "hostresponse", "--run-dir", "r", "--host-h5ad", "h", "--n-stab-iter", "50"], "--n-stab-iter was removed:"),
        (["bulk", "-o", "o", "-i", "i", "-t", "t", "--r1", "a", "--fragment-length", "200"], "--fragment-length was removed:"),
        (["rerun", "multimap", "--run-dir", "r", "--multimap-method", "em", "--multimap-em-tol", "1e-4"], "--multimap-em-tol was removed:"),
        (["rerun", "programs", "--run-dir", "r", "--program-min-molecules", "2"], "--program-min-molecules was removed:"),
        (["evidence", "run", "--run-dir", "r", "--virus", "EBV", "--dedup", "umi"], "--dedup was removed:"),
        (["evidence", "plot", "--evidence-dir", "e", "--max-lanes", "30"], "--max-lanes was removed:"),
        (["build", "ref", "--host", "human", "--cluster"], "--cluster was removed:"),
        (["build", "star-index", "--host-fasta", "a", "--host-gtf", "b", "--viral-fasta", "c", "--viral-gtf", "d", "-o", "o", "--ram-bytes", "100"], "--ram-bytes was removed:"),
        (["build", "translated-index", "--proteins-dir", "p", "--host-mask", "m", "--no-palmdb-adapter-filter"], "--no-palmdb-adapter-filter was removed:"),
        (["discover", "run", "--run-dir", "r", "--kraken2-db", "k", "--confidence", "0.1"], "--confidence was removed:"),
        (["check", "whitelist", "--r1", "a", "-w", "w", "-x", "10xv3", "--n-sample", "1000"], "--n-sample was removed:"),
        (["data", "fetch-sra", "SRR1", "-o", "o", "--max-sra-gb", "10"], "--max-sra-gb was removed:"),
    ],
)  # fmt: skip
def test_simplified_micro_knobs_exit_2_with_reason(argv, needle, capsys):
    if argv[0] == "run":
        argv = RUN + argv[1:]
    with pytest.raises(SystemExit) as exc:
        parse_args(argv)
    assert exc.value.code == 2
    assert needle in capsys.readouterr().err


def test_deprecated_options_is_empty_in_3_0():
    assert DEPRECATED_OPTIONS == {}


def test_every_new_spelling_parses_without_a_warning(capsys):
    args = parse_args(RUN + ["--program-min-breadth", "3"])
    hr = parse_args(
        ["rerun", "hostresponse", "--run-dir", "r", "--host-h5ad", "h", "--min-molecules", "7"]
    )
    assert (args.programme_min_breadth, hr.hostresponse_min_umi) == (3, 7)
    assert capsys.readouterr().err == ""


def test_each_alias_points_at_a_real_option():
    sub = next(
        a for a in build_parser()._actions if isinstance(a, argparse._SubParsersAction)
    ).choices
    canonical = {"rerun-programs": "rerun programs", "hostresponse": "rerun hostresponse"}
    for verb, renames in DEPRECATED_OPTIONS.items():
        parser = sub[verb] if verb in sub else sub[canonical[verb].split()[0]]
        if verb in canonical:
            group = sub[canonical[verb].split()[0]]
            parser = next(
                a for a in group._actions if isinstance(a, argparse._SubParsersAction)
            ).choices[canonical[verb].split()[1]]
        if verb == "discover":
            group = sub["discover"]
            parser = next(
                a for a in group._actions if isinstance(a, argparse._SubParsersAction)
            ).choices["run"]
        options = {o for a in parser._actions for o in a.option_strings}
        for old, new in renames.items():
            assert new in options and old not in options, (verb, old, new)


def _run_parser(essential: bool) -> argparse.ArgumentParser:
    root = build_parser(essential_help=essential)
    return next(a for a in root._actions if isinstance(a, argparse._SubParsersAction)).choices[
        "run"
    ]


def test_run_help_lists_only_the_essential_flags_and_help_all_the_rest():
    essential_dests = {
        a.dest
        for a in _run_parser(True)._actions
        if a.help != argparse.SUPPRESS and a.option_strings
    }
    assert essential_dests == RUN_ESSENTIAL_DESTS | {"help", "help_all"}
    assert 14 <= len(RUN_ESSENTIAL_DESTS) <= 17
    shown = _run_parser(True).format_help()
    full = _run_parser(False).format_help()
    assert "--gene-programs" not in shown and "--gene-programs" in full
    assert "--help-all" in shown


def test_hidden_flags_still_parse():
    args = parse_args(RUN + ["--gene-programs", "--emptydrops-seed", "5"])
    assert args.gene_programs is True and args.emptydrops_seed == 5


def test_help_all_prints_every_option(capsys):
    with pytest.raises(SystemExit) as exc:
        parse_args(["run", "--help-all"])
    assert exc.value.code == 0
    out = capsys.readouterr().out
    for flag in ("--gene-programs", "--program-min-breadth", "--emptydrops-seed"):
        assert flag in out
    for gone in (
        "--f1",
        "--se-threshold",
        "--multimap-primary-call",
        "--multimap-em-tol",
        "--hostresponse-depth-match",
    ):
        assert gone not in out


def test_fingerprint_of_kept_flags_is_unchanged(tmp_path, monkeypatch):
    """The digest was taken on origin/main before FLAGS-01 with the same resolved options."""
    monkeypatch.setattr(rs, "__version__", "0.0.test")
    monkeypatch.chdir(tmp_path)
    for name in ("R1.fastq", "R2.fastq", "idx.idx"):
        Path(name).write_text("x\n")
    Path("t2g.txt").write_text("a\tb\n")
    argv = [
        "run", "-t", "t2g.txt", "-i", "idx.idx", "-o", "o", "--r1", "R1.fastq",
        "--r2", "R2.fastq", "--technology", "10xv3", "--strand", "forward",
        "--detection-threshold", "3", "--program-min-breadth", "3",
        "--multimap-method", "equal", "--cell-calling", "none", "--umap",
        "--min-counts", "1000",
    ]  # fmt: skip
    args = parse_args(argv)
    # Removed flags stay populated at their calibrated defaults on the namespace:
    assert args.multimap_em_tol == 1e-4
    assert args.hostresponse_depth_match is True
    # Restoring the pre-DEFAULTS-CALIBRATION-01 values reproduces the historical digest verbatim:
    args.multimap_em_tol = 1e-6
    args.hostresponse_depth_match = False
    manifest = rs.build_run_manifest(args)
    assert re.fullmatch(r"[0-9a-f]{64}", manifest["run_fingerprint"])
    assert manifest["run_fingerprint"] == (
        "5281c53c4d30f81811aac9f1fef71ee564c97c98baf5d8ef8e48820fb5bb75ab"
    )
    # The removed flags stay hashed at their fixed values, which is what keeps the digest.
    assert manifest["options"]["se_threshold"] == 10
    assert manifest["options"]["multimap_primary_call"] == "selected-method"
    assert not any(key.startswith("f1:") for key in manifest["input_fingerprints"])


def test_accession_lists_take_commas_or_spaces():
    base = ["build", "ref", "--host", "human"]
    for tokens in (["A", "B"], ["A,B"], ["A,", "B"]):
        assert parse_args(base + ["--virus-accessions", *tokens]).virus_accessions == ["A", "B"]


def test_restored_audit_flags_parse_cleanly():
    hr = parse_args(
        [
            "rerun",
            "hostresponse",
            "--run-dir",
            "r",
            "--host-h5ad",
            "h.h5ad",
            "--cv",
            "group",
            "--groups",
            "donor",
            "--cv-folds",
            "3",
            "--panel-in-fold",
            "--permutations",
            "100",
            "--permutation-unit",
            "group",
        ]
    )
    assert hr.cv_folds == 3
    assert hr.panel_in_fold is True
    assert hr.permutations == 100
    assert hr.permutation_unit == "group"

    br = parse_args(
        [
            "build",
            "ref",
            "--host",
            "human",
            "--genome-dlist",
            "GRCh38.fa",
            "--strict-reference",
            "--allow-partial-panel",
        ]
    )
    assert br.genome_dlist == "GRCh38.fa"
    assert br.strict_reference is True
    assert br.allow_partial_panel is True
