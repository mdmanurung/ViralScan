"""Regression tests for the evidence-dimension review of 2026-12-24 (evidence-N ids)."""

import shutil
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path
from unittest.mock import patch

import pytest

from tests.test_strand_qc import HOST_GTF, TECH, VIRAL_GTF, Lib, viral_mix
from viralscan._internal import chemistry, evidence, splice, tchem
from viralscan._internal.evidence import (
    CoverageMapError,
    coverage_map_figure,
    write_competitive_fasta,
    write_igv_session,
)
from viralscan._internal.strand_qc import load_features, strand_qc_rows


@pytest.mark.parametrize("mode", ["markdup", "none"])
def test_evidence_2_coverage_map_with_non_umi_dedup(tmp_path: Path, mode: str) -> None:
    # --dedup markdup/none writes both <mode>_dedup.bam and umi_dedup.bam (dedup_layers).
    if not shutil.which("samtools"):
        pytest.skip("samtools required")
    sam = tmp_path / "reads.sam"
    sam.write_text(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:TARGET|X\tLN:100\n"
        "r0\t0\tTARGET|X\t5\t60\t1M\t*\t0\t0\tA\tI\n"
    )
    for name in ("raw", f"{mode}_dedup", "umi_dedup"):
        subprocess.run(
            [
                "samtools",
                "view",
                "-b",
                "-o",
                str(tmp_path / f"competitive_reads.{name}.bam"),
                str(sam),
            ],
            check=True,
        )
    assert coverage_map_figure(tmp_path)["status"] == "annotation_missing"


def test_evidence_2_missing_umi_layer_has_its_own_status(tmp_path: Path) -> None:
    (tmp_path / "competitive_reads.raw.bam").write_bytes(b"")
    with pytest.raises(CoverageMapError) as exc:
        coverage_map_figure(tmp_path)
    assert exc.value.status == "dedup_bam_missing"


def test_evidence_3_same_contig_sa_is_not_competition() -> None:
    from viralscan._internal.evidence import _read_category

    sa = "TARGET|X,500,+,1M,60,0;"
    assert _read_category(sa, reference="TARGET|X") == "unique"
    assert _read_category(sa + "VIRUS|Y,5,+,1M,60,0;", reference="TARGET|X") == "other_virus"
    assert _read_category(sa + "HOST|chr1,5,+,1M,60,0;", reference="TARGET|X") == "host_competing"


def test_evidence_4_blast_tools_are_checked_before_the_replay(tmp_path: Path, caplog) -> None:
    from viralscan._internal.menu import create_help
    from viralscan._internal.scripts import evidence_run

    argv = [
        "viralscan", "evidence", "run", "--run-dir", str(tmp_path / "missing"),
        "-o", str(tmp_path / "out"), "--virus", "EBV",
        "--viral-fasta", "v.fa", "--host-fasta", "h.fa", "--blast",
    ]  # fmt: skip
    with patch("sys.argv", argv):
        args = create_help()
    with patch.object(
        evidence_run, "have_tools", lambda tools: [t for t in tools if t == "blastn"]
    ):
        with pytest.raises(SystemExit):
            evidence_run.run_evidence(args)
    assert "--blast requires blastn" in caplog.text


@pytest.mark.parametrize("spec", ["0,0,16:0,16,0:1,0,0", "0,0,16:0,16,10:1,0,0"])
def test_evidence_6_explicit_geometry_rejects_non_positive_lengths(spec: str) -> None:
    with pytest.raises(chemistry.ChemistryError):
        chemistry.cb_umi_geometry(spec)


def test_evidence_8_bad_explicit_tchem_path_is_named(tmp_path: Path) -> None:
    bad = str(tmp_path / "tchem-typo")
    op = tchem.second_opinion("10xv3", "r1.fq", None, mode="auto", binary=bad)
    assert op.status == "unavailable" and bad in op.reason and "not installed" not in op.reason
    with pytest.raises(tchem.TchemError, match="tchem-typo"):
        tchem.second_opinion("10xv3", "r1.fq", None, mode="require", binary=bad)
    assert tchem.find_binary(str(tmp_path)) is None  # a directory is not a binary


@pytest.mark.parametrize("payload", ["null", "[]", "3"])
def test_evidence_9_non_object_tchem_report(payload: str, monkeypatch) -> None:
    class Proc:
        returncode, stdout, stderr = 0, payload, ""

    monkeypatch.setattr(tchem, "_run", lambda *_a, **_k: Proc())
    with pytest.raises(tchem.TchemError):
        tchem.call("r1.fq", None, binary="tchem", whitelists=None)


def test_evidence_11_host_gtf_contig_mismatch_reason(tmp_path: Path) -> None:
    lib = Lib()
    lib.host(1100, 0, 300)
    viral_mix(lib)
    (tmp_path / "host.gtf").write_text(HOST_GTF.replace("chr1\t", "1\t"))  # Ensembl vs UCSC
    (tmp_path / "viral.gtf").write_text(VIRAL_GTF)
    rows = strand_qc_rows(
        lib.sam, lib.verdicts, lib.lineage, technology=TECH,
        host_features=load_features([tmp_path / "host.gtf"], ("exon",)),
        viral_features=load_features([tmp_path / "viral.gtf"], ("gene", "exon", "CDS")),
    )  # fmt: skip
    row = next(r for r in rows if r["reference"] == "VIRUS|V1")
    assert (row["status"], row["reason"]) == ("not_assessed", "host_gtf_contigs_not_in_bam")


def test_evidence_12_igv_session_escapes_paths(tmp_path: Path) -> None:
    odd = tmp_path / 'run&1 "x" <y>'
    odd.mkdir()
    bam = odd / "a.bam"
    bam.write_bytes(b"")
    out = tmp_path / "s.xml"
    write_igv_session(str(odd / "r.fa"), [str(bam)], str(out))
    root = ET.parse(out).getroot()
    assert root.find("Resources/Resource").get("path") == str(bam.resolve())


def test_evidence_13_overlapping_exons_do_not_make_false_introns(tmp_path: Path) -> None:
    gtf = tmp_path / "a.gtf"
    gtf.write_text(
        "".join(
            f'c1\tt\texon\t{s}\t{e}\t.\t+\t.\tgene_id "G"; transcript_id "T1";\n'
            for s, e in [(1, 100), (50, 60), (200, 300)]
        )
    )
    introns, _ = splice.annotated_introns([gtf], ["c1"])
    assert introns == {"c1": {(101, 199): ["T1"]}}


def test_evidence_15_depth_is_limited_to_the_target(tmp_path: Path, monkeypatch) -> None:
    bam = tmp_path / "a.bam"
    bam.write_bytes(b"")
    (tmp_path / "a.bam.bai").write_bytes(b"")
    seen: list[list[str]] = []

    def fake_run(cmd, **_kw):
        seen.append(cmd)
        return b"TARGET|X\t5\t2\n"

    monkeypatch.setattr(evidence, "_run", fake_run)
    evidence.coverage_depth_points(str(bam), region="TARGET|X")
    assert seen[0][seen[0].index("-r") + 1] == "TARGET|X"


@pytest.mark.parametrize("bad", [">\nACGT\n", ">   \nACGT\n"])
def test_evidence_16_empty_fasta_header_names_the_file(tmp_path: Path, bad: str) -> None:
    host = tmp_path / "host.fa"
    host.write_text(bad)
    virus = tmp_path / "virus.fa"
    virus.write_text(">V\nACGT\n")
    with pytest.raises(ValueError, match="host.fa"):
        write_competitive_fasta(str(host), str(virus), str(tmp_path / "o.fa"))
