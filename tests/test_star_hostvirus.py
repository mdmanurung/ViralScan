"""STARsolo host-unmapped alignment against a combined HOST|/VIRUS| index (STAR-HOSTVIRUS-01)."""

import gzip
import json
import random
import shutil
import subprocess
from pathlib import Path

import pytest

from viralscan._internal import chemistry, star_hostvirus, star_run
from viralscan._internal.star_hostvirus import (
    STAR_SUMMARY_COLUMNS,
    align_cmd,
    align_host_unmapped,
    build_star_hostvirus_index,
    prune_to_viral,
    resolve_whitelist,
    summarise_by_virus,
    write_reference,
    write_summary,
)

needs_samtools = pytest.mark.skipif(shutil.which("samtools") is None, reason="needs samtools")


def _seq(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def test_write_reference_prefixes(tmp_path):
    (tmp_path / "h.fa").write_text(">chr1 x\nACGT\n")
    (tmp_path / "v.fa").write_text(">AB1.1\nACGT\n")
    (tmp_path / "h.gtf").write_text('chr1\ts\texon\t1\t4\t.\t+\t.\tgene_id "g";\n')
    (tmp_path / "v.gtf").write_text('AB1.1\ts\texon\t1\t4\t.\t+\t.\tgene_id "v";\n')
    fa, gtf = write_reference(
        tmp_path / "h.fa", tmp_path / "v.fa", tmp_path / "h.gtf", tmp_path / "v.gtf", tmp_path / "o"
    )
    assert [x for x in fa.read_text().splitlines() if x[0] == ">"] == [
        ">HOST|chr1 x",
        ">VIRUS|AB1.1",
    ]
    assert [x.split("\t")[0] for x in gtf.read_text().splitlines()] == ["HOST|chr1", "VIRUS|AB1.1"]


def test_align_cmd_geometry_and_multimappers():
    cmd = align_cmd("STAR", "idx", "r1.fq.gz", "r2.fq.gz", "10xv2", "out/", 4)
    assert cmd[cmd.index("--readFilesIn") + 1 : cmd.index("--readFilesIn") + 3] == [
        "r2.fq.gz",
        "r1.fq.gz",
    ]
    assert cmd[cmd.index("--soloCBlen") + 1] == "16" and cmd[cmd.index("--soloUMIlen") + 1] == "10"
    assert cmd[cmd.index("--outFilterMultimapNmax") + 1] == "100"
    assert cmd[cmd.index("--soloCBwhitelist") + 1] == "None"
    assert cmd[cmd.index("--soloStrand") + 1] == "Unstranded"


@pytest.mark.parametrize(
    "strand,solo", [("forward", "Forward"), ("reverse", "Reverse"), ("unstranded", "Unstranded")]
)
def test_align_cmd_strand(strand, solo):
    cmd = align_cmd("STAR", "idx", "r1", "r2", "10xv2", "o/", 1, strand=strand)
    assert cmd.count("--soloStrand") == 1 and cmd[cmd.index("--soloStrand") + 1] == solo


def test_align_cmd_rejects_unknown_strand():
    with pytest.raises(ValueError, match="strand"):
        align_cmd("STAR", "idx", "r1", "r2", "10xv2", "o/", 1, strand="Forward")


def test_resolve_whitelist_default_explicit_and_none(tmp_path, monkeypatch):
    gz = tmp_path / "list.txt.gz"
    with gzip.open(gz, "wt") as fh:
        fh.write("ACGT\nTTTT\n")
    monkeypatch.setattr(chemistry, "onlist_path", lambda tech: str(gz))
    plain = resolve_whitelist("10xv2", None, tmp_path)
    assert plain == str(tmp_path / "whitelist.txt")  # gunzipped: STAR cannot read .gz
    assert (tmp_path / "whitelist.txt").read_text() == "ACGT\nTTTT\n"
    assert resolve_whitelist("10xv2", "/x/mine.txt", tmp_path) == "/x/mine.txt"  # explicit wins


def test_resolve_whitelist_none_without_list(tmp_path):
    # Drop-seq has no on-list; a geometry string is not a named chemistry (SW-21).
    assert resolve_whitelist("dropseq", None, tmp_path) is None
    assert resolve_whitelist("0,0,12:0,12,20:1,0,0", None, tmp_path) is None


FINAL_ZERO = "Uniquely mapped reads number |\t0\nNumber of reads mapped to multiple loci |\t0\n"
FINAL_MAPPED = "Uniquely mapped reads number |\t3\nNumber of reads mapped to multiple loci |\t0\n"


def _fake_run(monkeypatch, work, codes, final):
    calls = []

    def run(cmd, check=True):
        calls.append(list(cmd))
        code = codes[len(calls) - 1]
        if code:
            raise subprocess.CalledProcessError(code, cmd)
        (work / "Log.final.out").write_text(final)

    monkeypatch.setattr(star_run.subprocess, "run", run)
    return calls


def test_star139_retry_uses_barcode_length_dummy(tmp_path, monkeypatch):
    calls = _fake_run(monkeypatch, tmp_path, [139, 0], FINAL_ZERO)
    star_run.run_star(["STAR", "--soloCBwhitelist", "None"], tmp_path, cb_len=16)
    assert len(calls) == 2
    dummy = tmp_path / "dummy_whitelist.txt"
    assert calls[1][calls[1].index("--soloCBwhitelist") + 1] == str(dummy)
    assert dummy.read_text() == "A" * 16 + "\n"
    assert (tmp_path / "star139_fallback.txt").is_file()


def test_star139_retry_that_maps_reads_is_refused(tmp_path, monkeypatch):
    _fake_run(monkeypatch, tmp_path, [139, 0], FINAL_MAPPED)
    with pytest.raises(RuntimeError, match="refusing to drop barcodes"):
        star_run.run_star(["STAR", "--soloCBwhitelist", "None"], tmp_path)


@pytest.mark.parametrize("code,whitelist", [(139, "wl.txt"), (1, "None")])
def test_star139_other_failures_reraised(tmp_path, monkeypatch, code, whitelist):
    calls = _fake_run(monkeypatch, tmp_path, [code], FINAL_ZERO)
    with pytest.raises(subprocess.CalledProcessError):
        star_run.run_star(["STAR", "--soloCBwhitelist", whitelist], tmp_path)
    assert len(calls) == 1


def _capture_align(tmp_path, monkeypatch, technology, whitelist=None):
    """Run align_host_unmapped with STAR/samtools stubbed; return (cmd, run_star kwargs)."""
    seen = {}

    def fake_run_star(cmd, work, cb_len=12):
        seen["cmd"], seen["cb_len"] = cmd, cb_len

    monkeypatch.setattr(star_hostvirus, "run_star", fake_run_star)
    monkeypatch.setattr(star_hostvirus.subprocess, "run", lambda *a, **k: None)
    align_host_unmapped(
        "r1", "r2", "idx", tmp_path / "o", technology, whitelist=whitelist, threads=1
    )
    return seen["cmd"], seen["cb_len"]


def test_align_host_unmapped_default_onlist_reaches_star(tmp_path, monkeypatch):
    gz = tmp_path / "list.txt.gz"
    with gzip.open(gz, "wt") as fh:
        fh.write("ACGT\n")
    monkeypatch.setattr(chemistry, "onlist_path", lambda tech: str(gz))
    cmd, _ = _capture_align(tmp_path, monkeypatch, "10xv2")
    wl = cmd[cmd.index("--soloCBwhitelist") + 1]
    assert wl == str(tmp_path / "o" / "whitelist.txt")  # not STAR's raw "None"


@pytest.mark.parametrize(
    "technology,cb_len", [("10xv2", 16), ("dropseq", 12), ("0,0,14:0,14,24:1,0,0", 14)]
)
def test_align_host_unmapped_passes_barcode_length_to_run_star(
    tmp_path, monkeypatch, technology, cb_len
):
    monkeypatch.setattr(chemistry, "onlist_path", lambda tech: "None")
    cmd, got = _capture_align(tmp_path, monkeypatch, technology, whitelist="wl.txt")
    assert got == cb_len
    assert cmd[cmd.index("--soloCBlen") + 1] == str(cb_len)


def _rec(q, flag, ref, pos, nh, hi, cb, ub):
    return (
        f"{q}\t{flag}\t{ref}\t{pos}\t255\t10M\t*\t0\t0\t{'A' * 10}\t{'I' * 10}"
        f"\tNH:i:{nh}\tHI:i:{hi}\tCB:Z:{cb}\tUB:Z:{ub}\n"
    )


def _synthetic_bam(tmp_path):
    """Hand-computable STAR-style BAM; see test_summarise_by_virus for the expected counts."""
    head = "@HD\tVN:1.6\tSO:coordinate\n" + "".join(
        f"@SQ\tSN:{c}\tLN:1000\n" for c in ("HOST|chr1", "VIRUS|V1", "VIRUS|V2")
    )
    recs = [
        _rec("u1", 0, "VIRUS|V1", 10, 1, 1, "AAAA", "UUU1"),
        _rec("u2", 16, "VIRUS|V1", 20, 1, 1, "AAAA", "UUU1"),  # same molecule as u1
        _rec("u3", 0, "VIRUS|V1", 30, 1, 1, "BBBB", "UUU2"),
        _rec("mh", 0, "VIRUS|V1", 40, 2, 1, "CCCC", "UUU3"),  # V1 primary, host partner
        _rec("mh", 256, "HOST|chr1", 50, 2, 2, "CCCC", "UUU3"),
        _rec("mv", 0, "VIRUS|V1", 60, 2, 1, "DDDD", "UUU4"),  # V1 primary, V2 secondary
        _rec("mv", 256, "VIRUS|V2", 60, 2, 2, "DDDD", "UUU4"),
        _rec("nocb", 0, "VIRUS|V2", 70, 1, 1, "-", "-"),
        _rec("sh", 0, "HOST|chr1", 80, 2, 1, "EEEE", "UUU5"),  # host primary, V2 secondary
        _rec("sh", 256, "VIRUS|V2", 90, 2, 2, "EEEE", "UUU5"),
        _rec("hostonly", 0, "HOST|chr1", 100, 1, 1, "FFFF", "UUU6"),
    ]
    sam = tmp_path / "x.sam"
    sam.write_text(head + "".join(recs))
    bam = tmp_path / "Aligned.sortedByCoord.out.bam"
    subprocess.run(["samtools", "sort", "-o", str(bam), str(sam)], check=True)
    subprocess.run(["samtools", "index", str(bam)], check=True)
    return bam


@needs_samtools
def test_summarise_by_virus(tmp_path):
    rows = summarise_by_virus(_synthetic_bam(tmp_path))
    # V1: u1 u2 u3 mh mv (all primary on V1); molecules (A,1) (B,2) (C,3) (D,4);
    #     host_competing = mh; other_virus = mv.
    # V2: mv (secondary), nocb (primary, CB "-"), sh (secondary); molecules (D,4) (E,5);
    #     host_competing = sh; other_virus = mv.
    assert rows == [
        {"accession": "V1", "star_reads_primary": 5, "star_reads_any": 5, "star_molecules": 4,
         "star_host_competing": 1, "star_other_virus": 1},
        {"accession": "V2", "star_reads_primary": 1, "star_reads_any": 3, "star_molecules": 2,
         "star_host_competing": 1, "star_other_virus": 1},
    ]  # fmt: skip
    tsv = write_summary(rows, tmp_path / "s.tsv").read_text().splitlines()
    assert tsv[0].split("\t") == list(STAR_SUMMARY_COLUMNS)
    assert tsv[1].split("\t") == ["V1", "5", "5", "4", "1", "1"]


@needs_samtools
def test_summarise_by_virus_without_viral_reads(tmp_path):
    sam = tmp_path / "h.sam"
    sam.write_text(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:HOST|chr1\tLN:1000\n@SQ\tSN:VIRUS|V1\tLN:1000\n"
        + _rec("h", 0, "HOST|chr1", 5, 1, 1, "AAAA", "UUU1")
    )
    bam = tmp_path / "h.bam"
    subprocess.run(["samtools", "sort", "-o", str(bam), str(sam)], check=True)
    subprocess.run(["samtools", "index", str(bam)], check=True)
    assert summarise_by_virus(bam) == []
    viral = prune_to_viral(bam)
    out = subprocess.run(["samtools", "view", str(viral)], capture_output=True, text=True)
    assert out.stdout == "" and not bam.exists()


@needs_samtools
def test_prune_keeps_only_viral_records(tmp_path):
    bam = _synthetic_bam(tmp_path)
    (tmp_path / "_STARtmp").mkdir()
    (tmp_path / "_STARtmp" / "junk").write_text("x")
    viral = prune_to_viral(bam)
    assert viral.is_file() and viral.with_name(viral.name + ".bai").is_file()
    assert not bam.exists() and not bam.with_name(bam.name + ".bai").exists()
    assert not (tmp_path / "_STARtmp").exists()
    view = subprocess.run(["samtools", "view", str(viral)], capture_output=True, text=True)
    refs = [ln.split("\t")[2] for ln in view.stdout.splitlines()]
    assert len(refs) == 8 and all(r.startswith("VIRUS|") for r in refs)


@pytest.mark.integration
@pytest.mark.skipif(
    shutil.which("STAR") is None or shutil.which("samtools") is None, reason="needs STAR, samtools"
)
def test_end_to_end_viral_and_host_reads(tmp_path):
    host, virus = _seq(20000, 1), _seq(3000, 2)
    (tmp_path / "h.fa").write_text(f">chr1\n{host}\n")
    (tmp_path / "v.fa").write_text(f">V1.1\n{virus}\n")
    (tmp_path / "h.gtf").write_text(
        'chr1\ts\texon\t100\t900\t.\t+\t.\tgene_id "g"; transcript_id "t";\n'
    )
    (tmp_path / "v.gtf").write_text(
        'V1.1\ts\texon\t100\t900\t.\t+\t.\tgene_id "v"; transcript_id "tv";\n'
    )
    fa, gtf = write_reference(
        tmp_path / "h.fa",
        tmp_path / "v.fa",
        tmp_path / "h.gtf",
        tmp_path / "v.gtf",
        tmp_path / "ref",
    )
    index = build_star_hostvirus_index(fa, gtf, tmp_path / "idx", threads=1, sa_index_nbases=6)
    cb, umi = "ACGTACGTACGTACGT", "TTGCAATTGC"
    r1, r2 = [], []
    for i, src in enumerate([virus] * 3 + [host] * 2):
        pos = 200 + 10 * i
        r2.append(f"@r{i}\n{src[pos : pos + 90]}\n+\n{'I' * 90}\n")
        r1.append(f"@r{i}\n{cb}{umi}\n+\n{'I' * 26}\n")
    (tmp_path / "R1.fq").write_text("".join(r1))
    (tmp_path / "R2.fq").write_text("".join(r2))
    (tmp_path / "wl.txt").write_text(f"{cb}\n")
    bam = align_host_unmapped(
        tmp_path / "R1.fq",
        tmp_path / "R2.fq",
        index,
        tmp_path / "aln",
        "10xv2",
        whitelist=tmp_path / "wl.txt",
        threads=1,
        strand="forward",
    )
    assert bam.with_name(bam.name + ".bai").exists()
    sam = subprocess.run(["samtools", "view", str(bam)], capture_output=True, text=True, check=True)
    rows = [line.split("\t") for line in sam.stdout.splitlines()]
    assert sorted(r[2] for r in rows) == ["HOST|chr1"] * 2 + ["VIRUS|V1.1"] * 3
    assert all(f"CB:Z:{cb}" in r and f"UB:Z:{umi}" in r for r in rows)
    # The same BAM through the summary and the prune path.
    assert summarise_by_virus(bam) == [{
        "accession": "V1.1", "star_reads_primary": 3, "star_reads_any": 3, "star_molecules": 1,
        "star_host_competing": 0, "star_other_virus": 0,
    }]  # fmt: skip
    pruned = prune_to_viral(bam)
    view = subprocess.run(["samtools", "view", str(pruned)], capture_output=True, text=True)
    assert [ln.split("\t")[2] for ln in view.stdout.splitlines()] == ["VIRUS|V1.1"] * 3


# ── star-index verb + manifest (STAR-03) ────────────────────────────────────────────
def _inputs(tmp_path):
    files = {
        "host_fasta": (">chr1\nACGTACGTAC\n>chr2\nTTGGCCAATT\n", "h.fa"),
        "host_gtf": ('chr1\tx\tgene\t1\t9\t.\t+\t.\tgene_id "g";\n', "h.gtf"),
        "viral_fasta": (">NC_1.1\nACGTACGTAC\n", "v.fa"),
        "viral_gtf": ('NC_1.1\tx\tgene\t1\t9\t.\t+\t.\tgene_id "v";\n', "v.gtf"),
    }
    out = {}
    for key, (text, name) in files.items():
        (tmp_path / name).write_text(text)
        out[key] = str(tmp_path / name)
    return out


def _fake_build(monkeypatch):
    def build(fasta, gtf, index_dir, threads=8, ram_bytes=0, star="STAR", sa_index_nbases=14):
        index_dir.mkdir(parents=True, exist_ok=True)
        for f in star_hostvirus._INDEX_FILES:
            (index_dir / f).write_text("x")
        return index_dir

    monkeypatch.setattr(star_hostvirus, "build_star_hostvirus_index", build)
    monkeypatch.setattr(star_hostvirus, "star_version", lambda star="STAR": "2.7.11b")


def _run_verb(monkeypatch, tmp_path, *extra, which="/usr/bin/STAR"):
    import shutil as _shutil

    from viralscan._internal import menu

    ins = _inputs(tmp_path)
    argv = ["viralscan", "build", "star-index", "--output", str(tmp_path / "out"), *extra]
    for key, path in ins.items():
        argv += ["--" + key.replace("_", "-"), path]
    monkeypatch.setattr("sys.argv", argv)
    monkeypatch.setattr(_shutil, "which", lambda name: which)
    menu.main()
    return ins


def test_star_index_parser_options():
    from viralscan._internal.cli.parsers import build_parser

    ns = build_parser().parse_args(
        [
            "build",
            "star-index",
            "--host-fasta",
            "a",
            "--host-gtf",
            "b",
            "--viral-fasta",
            "c",
            "--viral-gtf",
            "d",
            "--output",
            "o",
        ]  # fmt: skip
    )
    assert ns._subcommand == "star-index"
    assert (ns.threads, ns.force) == (4, False)
    assert ns.ram_bytes == star_hostvirus.DEFAULT_RAM_BYTES
    with pytest.raises(SystemExit):
        build_parser().parse_args(["build", "star-index", "--output", "o"])


def test_star_index_verb_writes_manifest(monkeypatch, tmp_path):
    _fake_build(monkeypatch)
    ins = _run_verb(monkeypatch, tmp_path, "--cores", "3")
    index = tmp_path / "out" / "index"
    m = star_hostvirus.read_index_manifest(index)
    assert star_hostvirus.validate_index_manifest(index, verify_inputs=True) == []
    assert m["contigs"] == {"host": 2, "virus": 1}
    assert m["star_version"] == "2.7.11b" and m["threads"] == 3
    import hashlib

    digest = hashlib.sha256(Path(ins["host_fasta"]).read_bytes()).hexdigest()
    assert m["inputs"]["host_fasta"]["sha256"] == digest
    cmd = m["genome_generate_args"]
    assert cmd[cmd.index("--runMode") + 1] == "genomeGenerate"
    assert cmd[cmd.index("--runThreadN") + 1] == "3"
    assert cmd[cmd.index("--genomeDir") + 1] == str(index)


def test_star_index_verb_requires_star(monkeypatch, tmp_path, capsys):
    _fake_build(monkeypatch)
    with pytest.raises(SystemExit) as exc:
        _run_verb(monkeypatch, tmp_path, which=None)
    assert exc.value.code == 1
    assert "STAR" in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


def test_star_index_refuses_overwrite_then_force(monkeypatch, tmp_path):
    _fake_build(monkeypatch)
    _run_verb(monkeypatch, tmp_path)
    with pytest.raises(SystemExit):
        _run_verb(monkeypatch, tmp_path)
    _run_verb(monkeypatch, tmp_path, "--force")
    assert star_hostvirus.validate_index_manifest(tmp_path / "out" / "index") == []


def test_star_index_force_spares_foreign_dir(monkeypatch, tmp_path):
    _fake_build(monkeypatch)
    foreign = tmp_path / "out" / "index"
    foreign.mkdir(parents=True)
    (foreign / "precious.txt").write_text("keep")
    with pytest.raises(SystemExit):
        _run_verb(monkeypatch, tmp_path, "--force")
    assert (foreign / "precious.txt").exists()


def test_star_index_force_rebuilds_an_unfinished_build(monkeypatch, tmp_path):
    """ARMS-6: STAR files with no manifest are a crashed build, not a foreign dir."""
    _fake_build(monkeypatch)
    partial = tmp_path / "out" / "index"
    partial.mkdir(parents=True)
    for name in ("Genome", "SA", "genomeParameters.txt"):
        (partial / name).write_text("partial")
    _run_verb(monkeypatch, tmp_path, "--force")
    assert star_hostvirus.validate_index_manifest(partial) == []


def test_validate_index_manifest_reports_problems(monkeypatch, tmp_path):
    assert "missing" in star_hostvirus.validate_index_manifest(tmp_path)[0]
    _fake_build(monkeypatch)
    ins = _run_verb(monkeypatch, tmp_path)
    index = tmp_path / "out" / "index"
    (index / "SA").unlink()
    with Path(ins["viral_gtf"]).open("a") as handle:
        handle.write("# changed\n")
    problems = star_hostvirus.validate_index_manifest(index, verify_inputs=True)
    assert any("SA missing" in p for p in problems)
    assert any("viral_gtf changed" in p for p in problems)


@pytest.mark.parametrize(
    "tamper,expect",
    [
        (lambda m, p, ins: p.write_text("{"), "not valid JSON"),
        (lambda m, p, ins: m.update(schema="other/9"), "schema 'other/9'"),
        (lambda m, p, ins: m.pop("threads"), "manifest field 'threads' missing"),
        (lambda m, p, ins: m.update(contigs={"host": 0, "virus": 3}), "no HOST| contigs"),
        (lambda m, p, ins: m.update(contigs={"host": 3, "virus": 0}), "no VIRUS| contigs"),
        (lambda m, p, ins: Path(ins["viral_gtf"]).unlink(), "viral_gtf not readable"),
    ],
)
def test_validate_index_manifest_problem_branches(monkeypatch, tmp_path, tamper, expect):
    import json

    _fake_build(monkeypatch)
    ins = _run_verb(monkeypatch, tmp_path)
    index = tmp_path / "out" / "index"
    assert star_hostvirus.validate_index_manifest(index, verify_inputs=True) == []
    path = index / star_hostvirus.INDEX_MANIFEST
    m = json.loads(path.read_text())
    tamper(m, path, ins)
    if path.read_text() != "{":
        path.write_text(json.dumps(m))
    problems = star_hostvirus.validate_index_manifest(index, verify_inputs=True)
    assert any(expect in p for p in problems), problems


def test_write_index_manifest_rejects_wrong_input_keys(tmp_path):
    with pytest.raises(ValueError, match="exactly the keys"):
        star_hostvirus.write_index_manifest(
            tmp_path, {"host_fasta": "x"}, {"host": 1, "virus": 1}, ["STAR"], "2.7", 1, 1
        )


def _bam_from(tmp_path, recs, contigs):
    head = "@HD\tVN:1.6\tSO:coordinate\n" + "".join(f"@SQ\tSN:{c}\tLN:1000\n" for c in contigs)
    sam = tmp_path / "y.sam"
    sam.write_text(head + "".join(recs))
    bam = tmp_path / "Aligned.sortedByCoord.out.bam"
    subprocess.run(["samtools", "sort", "-o", str(bam), str(sam)], check=True)
    subprocess.run(["samtools", "index", str(bam)], check=True)
    return bam


def _strain_bam(tmp_path):
    """V1a and V1b are two accessions of virus V1; V2 is another virus; V3 is not in the map."""
    recs = [
        _rec("d1", 0, "VIRUS|V1a", 10, 2, 1, "AAAA", "U1"),  # same-virus pair: not "other virus"
        _rec("d1", 256, "VIRUS|V1b", 5, 2, 2, "AAAA", "U1"),
        _rec("d2", 0, "VIRUS|V1a", 20, 2, 1, "BBBB", "U2"),  # V1 primary, V2 secondary
        _rec("d2", 256, "VIRUS|V2", 20, 2, 2, "BBBB", "U2"),
        _rec("m1", 0, "VIRUS|V1a", 30, 1, 1, "-", "U9"),  # UB but no CB: not a molecule
        _rec("m2", 0, "VIRUS|V1a", 40, 1, 1, "GGGG", "-"),  # CB but no UB: not a molecule
        _rec("m3", 0, "VIRUS|V1a", 50, 1, 1, "HHHH", "U8"),
        _rec("lo", 256, "VIRUS|V1a", 6, 2, 2, "CCCC", "U3"),  # secondary sorts before its primary
        _rec("lo", 0, "VIRUS|V2", 500, 2, 1, "CCCC", "U3"),
        _rec("x", 0, "VIRUS|V3", 60, 1, 1, "DDDD", "U4"),
    ]
    return _bam_from(
        tmp_path, recs, ("HOST|chr1", "VIRUS|V1a", "VIRUS|V1b", "VIRUS|V2", "VIRUS|V3")
    )


@needs_samtools
def test_summarise_by_virus_counts_each_read_once_per_virus(tmp_path):
    rows = summarise_by_virus(_strain_bam(tmp_path), virus_of={"V1a": "V1", "V1b": "V1"})
    got = {r["accession"]: [r[c] for c in STAR_SUMMARY_COLUMNS[1:]] for r in rows}
    # columns: primary, any, molecules, host_competing, other_virus
    assert got == {
        "V1": [5, 6, 4, 0, 2],  # d1 counted once; other_virus = d2, lo (not d1)
        "V2": [1, 2, 2, 0, 2],
        "V3": [1, 1, 1, 0, 0],  # accession missing from the map keeps its own name
    }
    assert [r["accession"] for r in rows] == ["V1", "V2", "V3"]


@needs_samtools
def test_summarise_by_virus_per_accession_default(tmp_path):
    got = {r["accession"]: r for r in summarise_by_virus(_strain_bam(tmp_path))}
    assert got["V1a"]["star_other_virus"] == 3 and got["V1a"]["star_molecules"] == 4
    assert got["V1b"]["star_reads_any"] == 1


@needs_samtools
def test_align_host_unmapped_prune_writes_summary_before_pruning(tmp_path, monkeypatch):
    out = tmp_path / "o"
    src = _strain_bam(tmp_path)

    def fake_run_star(cmd, work, cb_len=12):
        shutil.copy(src, work / "Aligned.sortedByCoord.out.bam")

    monkeypatch.setattr(star_hostvirus, "run_star", fake_run_star)
    viral = align_host_unmapped(
        "r1", "r2", "idx", out, "10xv3", whitelist="wl.txt", prune=True,
        virus_of={"V1a": "V1", "V1b": "V1"},
    )  # fmt: skip
    assert viral.name == "Aligned.viral.bam" and viral.is_file()
    assert not (out / "Aligned.sortedByCoord.out.bam").exists()
    tsv = (out / "star_support_by_virus.tsv").read_text().splitlines()
    assert tsv[0].split("\t") == list(STAR_SUMMARY_COLUMNS)
    assert [ln.split("\t")[0] for ln in tsv[1:]] == ["V1", "V2", "V3"]
    assert tsv[1].split("\t") == ["V1", "5", "6", "4", "0", "2"]


FINAL_MULTI = "Uniquely mapped reads number |\t0\nNumber of reads mapped to multiple loci |\t5\n"


def test_star139_retry_that_maps_only_multimappers_is_refused(tmp_path, monkeypatch):
    _fake_run(monkeypatch, tmp_path, [139, 0], FINAL_MULTI)
    with pytest.raises(RuntimeError, match="mapped 5 reads"):
        star_run.run_star(["STAR", "--soloCBwhitelist", "None"], tmp_path)


def test_star139_retry_clears_the_crashed_runs_leftovers(tmp_path, monkeypatch):
    for leftover in ("_STARtmp", "_STARgenome", "_STARpass1", "Solo.out"):
        (tmp_path / leftover).mkdir()
    seen = []
    codes = iter([139, 0])

    def run(cmd, check=True):
        seen.append([(tmp_path / n).exists() for n in ("_STARtmp", "Solo.out")])
        if next(codes):
            raise subprocess.CalledProcessError(139, cmd)
        (tmp_path / "Log.final.out").write_text(FINAL_ZERO)

    monkeypatch.setattr(star_run.subprocess, "run", run)
    star_run.run_star(["STAR", "--soloCBwhitelist", "None"], tmp_path)
    assert seen == [
        [False, True],
        [False, False],
    ]  # scratch gone before each start, Solo.out only before the retry


@needs_samtools
def test_read_fates_written_before_prune(tmp_path):
    """STAR-FATE-01: per-read fates (host partners included) survive the prune."""
    import csv
    import gzip

    from viralscan._internal.star_hostvirus import (
        READ_FATE_COLUMNS,
        _collect_viral_reads,
        write_read_fates,
    )

    bam = _synthetic_bam(tmp_path)
    reads = _collect_viral_reads(bam)
    path = write_read_fates(reads, tmp_path / "star_read_fates.tsv.gz")
    with gzip.open(path, "rt") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        rows = {r["read_id"]: r for r in reader}
        assert list(reader.fieldnames or ()) == list(READ_FATE_COLUMNS)
    assert "hostonly" not in rows  # no VIRUS| record: not a viral read
    assert rows["mh"]["host_competing"] == "1" and rows["mh"]["viral_contigs"] == "V1"
    assert rows["mv"]["viral_contigs"] == "V1;V2" and rows["mv"]["host_competing"] == "0"
    assert rows["sh"]["primary"] == "HOST|chr1" and rows["sh"]["host_competing"] == "1"
    assert rows["nocb"]["cb"] == "-" and rows["nocb"]["ub"] == "-"
    # Same reads object feeds the summary (no second BAM pass), same numbers as before.
    assert summarise_by_virus(bam, reads=reads) == summarise_by_virus(bam)
    prune_to_viral(bam)
    assert path.is_file()


# ── CDS-only viral genes get exons (STAR-CDS-EXON-01) ───────────────────────────────
#: V1.1: gene A has exons; gene B is CDS-only (gene row 11..40 wider than its CDS 15..35,
#: as kb indexes it); gene C is CDS-only on two gene rows (terminal repeats); gene D has a
#: CDS but no gene row (kb drops it). Exons made: B 1, C 2.
_CDS_ONLY_GTF = (
    'V1.1\tx\tgene\t1\t10\t.\t+\t.\tgene_id "A";\n'
    'V1.1\tx\texon\t1\t10\t.\t+\t.\tgene_id "A"; transcript_id "tA";\n'
    'V1.1\tx\tgene\t11\t40\t.\t-\t.\tgene_id "B";\n'
    'V1.1\tx\tCDS\t15\t35\t.\t-\t0\tgene_id "B"; transcript_id "unassigned_transcript_1";\n'
    'V1.1\tx\tgene\t50\t60\t.\t+\t.\tgene_id "C";\n'
    'V1.1\tx\tgene\t90\t100\t.\t+\t.\tgene_id "C";\n'
    'V1.1\tx\tCDS\t50\t60\t.\t+\t0\tgene_id "C"; transcript_id "unassigned_transcript_2";\n'
    'V1.1\tx\tCDS\t70\t80\t.\t+\t0\tgene_id "D"; transcript_id "unassigned_transcript_3";\n'
)


def _prepared(tmp_path, text=_CDS_ONLY_GTF, prefix="VIRUS"):
    src = tmp_path / "v.gtf"
    src.write_text(text)
    stats = {}
    with open(tmp_path / "p.gtf", "w") as target:
        genes = star_hostvirus.prepare_viral_gtf(src, target, prefix, stats)
    rows = [ln.split("\t") for ln in (tmp_path / "p.gtf").read_text().splitlines()]
    return rows, genes, stats


def test_prepare_viral_gtf_adds_exons_for_cds_only_genes(tmp_path):
    rows, genes, stats = _prepared(tmp_path)
    exons = [(r[0], r[3], r[4], r[6]) for r in rows if r[2] == "exon"]
    assert exons == [
        ("VIRUS|V1.1", "1", "10", "+"),  # A, as given
        ("VIRUS|V1.1", "11", "40", "-"),  # B: the gene span, strand kept
        ("VIRUS|V1.1", "50", "60", "+"),  # C copy 1
        ("VIRUS|V1.1", "90", "100", "+"),  # C copy 2
    ]
    assert len(rows) == 8 + 3  # every input line kept, three exons added
    assert genes == {("V1.1", "A"), ("V1.1", "B"), ("V1.1", "C")}
    assert stats == {
        "viral_genes": 3,
        "viral_genes_cds_only": 2,
        "viral_exons_synthesized": 3,
        "viral_genes_skipped_no_gene_row": 1,
    }
    new = [r[8] for r in rows[-3:]]
    assert 'gene_id "B"; transcript_id "B";' in new[0]
    assert 'transcript_id "C-c2";' in new[2]


def test_prepare_viral_gtf_is_idempotent(tmp_path):
    rows, _, _ = _prepared(tmp_path)
    text = "\n".join("\t".join(r) for r in rows) + "\n"
    rows2, _, stats2 = _prepared(tmp_path, text, prefix=None)
    assert stats2["viral_exons_synthesized"] == 0
    assert len(rows2) == len(rows)


def test_write_reference_synthesizes_viral_exons_not_host(tmp_path):
    (tmp_path / "h.fa").write_text(">chr1\nACGT\n")
    (tmp_path / "v.fa").write_text(">V1.1\nACGT\n")
    host = 'chr1\ts\tgene\t1\t4\t.\t+\t.\tgene_id "g";\n'
    (tmp_path / "h.gtf").write_text(host)
    (tmp_path / "v.gtf").write_text(_CDS_ONLY_GTF)
    stats = {}
    _, gtf = write_reference(
        tmp_path / "h.fa", tmp_path / "v.fa", tmp_path / "h.gtf", tmp_path / "v.gtf",
        tmp_path / "o", stats=stats,
    )  # fmt: skip
    lines = gtf.read_text().splitlines()
    assert lines[0] == "HOST|" + host.strip()  # host untouched
    assert sum(ln.startswith("HOST|") and "\texon\t" in ln for ln in lines) == 0
    assert stats["viral_exons_synthesized"] == 3


def test_kb_t2g_comparison_and_failure(tmp_path):
    t2g = tmp_path / "t2g"
    # cols: tx, gene, '', '', seqid, start, end, strand; host rows are ignored
    rows = [("A", "A", "V1.1"), ("B", "B", "V1.1"), ("C", "C", "V1.1"), ("ENST1", "ENSG1", "chr1")]
    t2g.write_text("".join(f"{t}\t{g}\t\t\t{s}\t1\t9\t+\n" for t, g, s in rows))
    _, genes, _ = _prepared(tmp_path)
    cmp = star_hostvirus.compare_gene_sets_to_t2g(genes, t2g)
    assert (cmp["viral_genes_star"], cmp["viral_genes_kb"], cmp["n_only_star"]) == (3, 3, 0)
    (tmp_path / "h.fa").write_text(">chr1\nACGT\n")
    (tmp_path / "v.fa").write_text(">V1.1\nACGT\n")
    (tmp_path / "h.gtf").write_text("")
    (tmp_path / "v.gtf").write_text(_CDS_ONLY_GTF)
    stats = {}
    args = (tmp_path / "h.fa", tmp_path / "v.fa", tmp_path / "h.gtf", tmp_path / "v.gtf")
    write_reference(*args, tmp_path / "ok", kb_t2g=t2g, stats=stats)
    assert stats["kb_t2g"]["n_only_kb"] == 0
    t2g.write_text(t2g.read_text() + "X\tE\t\t\tV1.1\t1\t9\t+\n")
    with pytest.raises(ValueError, match="only in kb"):
        write_reference(*args, tmp_path / "bad", kb_t2g=t2g)


def test_star_index_manifest_records_synthesized_exons(monkeypatch, tmp_path):
    _fake_build(monkeypatch)
    _run_verb(monkeypatch, tmp_path)
    m = star_hostvirus.read_index_manifest(tmp_path / "out" / "index")
    # the fixture viral GTF has one gene row and no exon: one exon is made
    assert m["schema"].endswith("/2")
    assert m["viral_gtf_prep"] == {
        "viral_genes": 1,
        "viral_genes_cds_only": 1,
        "viral_exons_synthesized": 1,
        "viral_genes_skipped_no_gene_row": 0,
    }


def test_old_schema_index_is_refused(monkeypatch, tmp_path):
    _fake_build(monkeypatch)
    _run_verb(monkeypatch, tmp_path)
    index = tmp_path / "out" / "index"
    path = index / star_hostvirus.INDEX_MANIFEST
    m = json.loads(path.read_text())
    m["schema"] = "viralscan.star_hostvirus_index/1"
    path.write_text(json.dumps(m))
    problems = star_hostvirus.validate_index_manifest(index)
    assert any("rebuild" in p for p in problems)


def test_prepare_only_writes_reference_and_stops(monkeypatch, tmp_path):
    import shutil as _shutil

    from viralscan._internal import menu
    from viralscan._internal.cli.parsers import build_parser

    _fake_build(monkeypatch)
    ins = _inputs(tmp_path)
    argv = ["build", "star-index", "--output", str(tmp_path / "out")]
    for key, path in ins.items():
        argv += ["--" + key.replace("_", "-"), path]
    ns = build_parser().parse_args(argv)
    ns.prepare_only = True
    monkeypatch.setattr(_shutil, "which", lambda name: None)  # no STAR needed
    menu._run_star_index(ns)
    out = tmp_path / "out"
    assert (out / "reference" / "hostvirus.gtf").exists()
    assert not (out / "index").exists()


def test_resolve_and_validate_accept_parent_output_dir(monkeypatch, tmp_path):
    """E2E-HANDOFF-01: `build star-index -o DIR` puts the manifest in DIR/index/."""
    _fake_build(monkeypatch)
    _run_verb(monkeypatch, tmp_path)
    parent = tmp_path / "out"
    assert star_hostvirus.resolve_index_dir(parent) == parent / "index"
    assert star_hostvirus.resolve_index_dir(parent / "index") == parent / "index"
    assert star_hostvirus.validate_index_manifest(parent) == []
    assert star_hostvirus.read_index_manifest(parent)["schema"] == (
        star_hostvirus.INDEX_MANIFEST_SCHEMA
    )
