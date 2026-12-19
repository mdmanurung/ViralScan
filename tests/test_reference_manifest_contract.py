"""Frozen-input reference contracts, independent of kb and remote services."""

import json
import subprocess
from pathlib import Path

import pytest

from viralscan._internal.scripts import build_reference as builder
from viralscan._internal.scripts import ncbi_fetch


def test_local_input_does_not_fabricate_retrieval_or_database(tmp_path):
    fasta = tmp_path / "local.fa"
    fasta.write_text(">V1\nACGTCAGTAC\n")
    manifest = builder.write_reference_manifest(
        fasta,
        tmp_path / "manifest.json",
        profile="curated",
        host_species="none",
        viral_identifiers={"V1"},
    )
    row = json.loads(manifest.read_text())["sequences"][0]
    assert row["retrieved_at"] is None
    assert row["retrieval_status"] == "unknown_local_input"
    assert row["source"] == "local_input"
    assert row["taxonomy"]["organism"] is None
    assert row["source_licence"]["status"] == "reviewed"
    assert row["source_licence"]["review_required"] is False
    assert row["source_licence"]["terms"].startswith("User-supplied FASTA/GTF;")


def test_cached_provenance_retains_recorded_retrieval_and_taxonomy(tmp_path):
    acc = "NC_999999.1"
    cache = tmp_path / "cache"
    entry = cache / acc
    entry.mkdir(parents=True)
    fasta = entry / f"{acc}.fasta"
    gb = entry / f"{acc}.gb"
    ncbi_fetch._write_cached(fasta, f">{acc}\nACGTCAGTAC\n")
    ncbi_fetch._write_cached(
        gb,
        f'LOCUS       {acc} 10 bp DNA linear\nVERSION     {acc}\nFEATURES             Location/Qualifiers\n     source          1..10\n                     /organism="Synthetic virus"\n                     /db_xref="taxon:1234"\nORIGIN\n//\n',
    )
    known = ncbi_fetch.cached_accession_provenance(acc, cache)
    assert known["taxonomy"] == {"organism": "Synthetic virus", "taxid": 1234}
    date = known["retrieved_at"]
    assert date is not None
    assert ncbi_fetch.cached_accession_provenance(acc, cache)["retrieved_at"] == date
    fasta.with_suffix(".fasta.retrieval.json").unlink()
    unknown = ncbi_fetch.cached_accession_provenance(acc, cache)
    assert unknown["retrieved_at"] is None
    assert unknown["retrieval_status"] == "unknown_legacy_cache"


def _inputs(tmp_path):
    fasta = tmp_path / "input.fa"
    fasta.write_text(">ENST1\n" + "A" * 60 + "\n>V1\n" + "ACGTCAGTACGT" * 5 + "\n")
    gtf = tmp_path / "input.gtf"
    gtf.write_text(
        'ENST1\ts\texon\t1\t60\t.\t+\t.\tgene_id "ENSG1"; transcript_id "ENST1";\n'
        'V1\ts\texon\t1\t60\t.\t+\t.\tgene_id "V1_g"; transcript_id "V1_tx";\n'
    )
    return fasta, gtf


def test_production_preparation_masks_only_viral_records_and_preserves_gtf(tmp_path, monkeypatch):
    fasta, gtf = _inputs(tmp_path)
    original_gtf = gtf.read_bytes()
    seen = []

    def fake_mask(source, output):
        records = builder.validate_reference_records(source)
        seen.extend(records)
        builder._write_fasta(output, [(name, "N" * len(seq)) for name, seq in records])
        return True

    monkeypatch.setattr(builder, "mask_low_complexity", fake_mask)
    prepared, manifest = builder.prepare_reference_inputs(
        fasta, gtf, tmp_path / "out", viral_gene_ids={"ENSG1", "V1_g"}
    )
    assert [name for name, _ in seen] == ["V1"]
    assert dict(builder.validate_reference_records(prepared)) == {"ENST1": "A" * 60, "V1": "N" * 60}
    assert gtf.read_bytes() == original_gtf
    data = json.loads(manifest.read_text())
    assert data["input_fasta_sha256"] == builder.sha256_file(fasta)
    assert data["masking"]["windows"] == [64, 30]


@pytest.mark.parametrize("failure", ["duplicate_id", "duplicate_sequence", "mask_unavailable"])
def test_production_preparation_fails_before_indexing(tmp_path, monkeypatch, failure):
    fasta, gtf = _inputs(tmp_path)
    if failure == "duplicate_id":
        fasta.write_text(">V1\nACGT\n>V1\nTGCA\n")
    elif failure == "duplicate_sequence":
        fasta.write_text(">V1\nACGT\n>V2\nACGT\n")
    monkeypatch.setattr(builder, "mask_low_complexity", lambda *args: False)
    with pytest.raises((ValueError, RuntimeError)):
        builder.prepare_reference_inputs(fasta, gtf, tmp_path / "out", viral_gene_ids={"V1_g"})


def test_frozen_reference_content_digest_ignores_build_time_and_output_location(
    tmp_path, monkeypatch
):
    fasta, gtf = _inputs(tmp_path)
    monkeypatch.setattr(
        builder,
        "mask_low_complexity",
        lambda source, output: builder._write_fasta(output, [("V1", "N" * 60)]) or True,
    )
    audits = []
    contents = []
    for name in ("one", "two"):
        prepared, manifest = builder.prepare_reference_inputs(
            fasta, gtf, tmp_path / name, viral_gene_ids={"V1_g"}
        )
        t2g = tmp_path / name / "t2g.txt"
        t2g.write_text("ENST1\tENSG1\nV1_tx\tV1_g\n")
        builder.record_reference_build(manifest, fasta=prepared, gtf=gtf, t2g=t2g)
        audits.append((tmp_path / name / "reference_reproducibility.json").read_bytes())
        contents.append(prepared.read_bytes())
    assert contents[0] == contents[1]
    assert audits[0] == audits[1]


def test_cluster_member_decisions_retain_the_selected_representative(tmp_path):
    report = tmp_path / "panel.fa.clstr"
    report.write_text(">Cluster 0\n0\t60nt, >NC_1.1... *\n1\t60nt, >NC_2.1... at +/96.0%\n")
    data = builder._cluster_provenance(report)
    assert data["NC_1.1"]["representative_status"] == "representative"
    assert data["NC_2.1"] == {
        "cluster": "0",
        "representative_accession": "NC_1.1",
        "representative_status": "excluded_cluster_member",
    }


def test_reference_receipt_resources_and_index_do_not_change_content_hash(tmp_path):
    fasta = tmp_path / "input.fa"
    fasta.write_text(">V1\nACGTCAGTAC\n")
    gtf = tmp_path / "input.gtf"
    gtf.write_text('V1\ts\texon\t1\t10\t.\t+\t.\tgene_id "V1_g"; transcript_id "V1_tx";\n')
    manifest = builder.write_reference_manifest(
        fasta,
        tmp_path / "reference_manifest.json",
        profile="curated",
        host_species="none",
        viral_identifiers={"V1"},
    )
    builder.record_reference_build(manifest, fasta=fasta, gtf=gtf)
    first = json.loads(manifest.read_text())["content_sha256"]
    index = tmp_path / "index.idx"
    index.write_bytes(b"toy binary index")
    builder.record_reference_build(
        manifest,
        fasta=fasta,
        gtf=gtf,
        index=index,
        resources={"elapsed_seconds": 2.5},
        command=["kb", "ref", "toy.fa"],
    )
    data = json.loads(manifest.read_text())
    assert data["content_sha256"] == first
    assert data["build_receipt"]["index"]["sha256"] == builder.sha256_file(index)
    assert data["build_receipt"]["resources"]["elapsed_seconds"] == 2.5


def test_kb_ref_resources_record_child_peak_rss(tmp_path, monkeypatch):
    monkeypatch.setattr(builder, "run_in_group", lambda *a, **k: None)
    resources = builder._run_kb_ref(["kb", "ref", "x"], tmp_path)
    assert resources["peak_rss_kib"] > 0
    assert resources["peak_rss_scope"] == "max_over_all_child_processes"


def test_build_receipt_records_tool_versions(tmp_path, monkeypatch):
    fasta = tmp_path / "input.fa"
    fasta.write_text(">V1\nACGTCAGTAC\n")
    gtf = tmp_path / "input.gtf"
    gtf.write_text('V1\ts\texon\t1\t10\t.\t+\t.\tgene_id "V1_g"; transcript_id "V1_tx";\n')
    manifest = builder.write_reference_manifest(
        fasta,
        tmp_path / "reference_manifest.json",
        profile="curated",
        host_species="none",
        viral_identifiers={"V1"},
    )
    monkeypatch.setattr(
        builder,
        "tool_provenance",
        lambda names: (
            {n: {"path": f"/bin/{n}", "version": None, "sha256": "0"} for n in names}
            | {"cd-hit-est": None}
        ),
    )

    def fake_run(cmd, **kwargs):
        text = {
            "kb": "kb_python 9.9.9",
            "dustmasker": "dustmasker: 1.2.3\n Package: blast",
        }.get(Path(cmd[0]).name, "")
        return subprocess.CompletedProcess(cmd, 0, stdout=text, stderr="")

    monkeypatch.setattr(builder.subprocess, "run", fake_run)
    builder.record_reference_build(manifest, fasta=fasta, gtf=gtf, command=["kb", "ref"])
    tools = json.loads(manifest.read_text())["build_receipt"]["tools"]
    assert tools["kb"]["version"] == "9.9.9"
    assert tools["dustmasker"]["version"] == "1.2.3"
    assert tools["cd-hit-est"] is None
    assert set(tools) == {"kb", "kallisto", "bustools", "dustmasker", "cd-hit-est"}


def test_production_preparation_rejects_a_reference_with_no_viral_records(tmp_path, monkeypatch):
    fasta, gtf = _inputs(tmp_path)
    monkeypatch.setattr(builder, "mask_low_complexity", lambda *args: True)
    with pytest.raises(ValueError, match="No viral sequence"):
        builder.prepare_reference_inputs(fasta, gtf, tmp_path / "out", viral_gene_ids={"other"})
    assert not (tmp_path / "out" / "reference.prepared.fa").exists()


def _host_genome_inputs(tmp_path, seqname):
    fasta = tmp_path / "host.fa"
    fasta.write_text(f">{seqname}\n" + "ACGTTGCAAGCT" * 10 + "\n")
    gtf = tmp_path / "host.gtf"
    gtf.write_text(
        f'{seqname}\tens\texon\t1\t60\t.\t+\t.\tgene_id "ENSG1"; transcript_id "ENST1";\n'
    )
    return fasta, gtf


@pytest.mark.parametrize(
    "seqname, warns", [("chr1", True), ("7", True), ("KI270728.1", True), ("NC_045512.2", False)]
)
def test_reference_warns_when_gtf_looks_like_a_host_genome(
    tmp_path, monkeypatch, caplog, seqname, warns
):
    """C-17: --reference passes every GTF gene as viral; warn (do not refuse) on a host genome."""
    fasta, gtf = _host_genome_inputs(tmp_path, seqname)

    def fake_mask(source, output):
        builder._write_fasta(output, builder.validate_reference_records(source))
        return True

    monkeypatch.setattr(builder, "mask_low_complexity", fake_mask)
    with caplog.at_level("WARNING", logger="viralscan"):
        builder.prepare_reference_inputs(fasta, gtf, tmp_path / "out", viral_gene_ids={"ENSG1"})
    assert any("host genome annotation" in r.message for r in caplog.records) is warns


def test_whole_genome_only_virus_is_kept_and_warned(tmp_path, monkeypatch, caplog):
    # DEF-04: a whole_genome unit stays (it may be the virus's only gene) but is announced.
    fasta, gtf = _inputs(tmp_path)
    gtf.write_text(
        gtf.read_text().replace(
            'transcript_id "V1_tx";', 'transcript_id "V1_tx"; gene_biotype "whole_genome";'
        )
    )

    def fake_mask(source, output):
        builder._write_fasta(output, builder.validate_reference_records(source))
        return True

    monkeypatch.setattr(builder, "mask_low_complexity", fake_mask)
    with caplog.at_level("WARNING", logger="viralscan"):
        builder.prepare_reference_inputs(
            fasta, gtf, tmp_path / "out", viral_gene_ids={"ENSG1", "V1_g"}
        )
    assert any("whole-genome, not per-gene" in m and "V1" in m for m in caplog.messages)


def test_reviewed_licences_match_the_licence_table():
    """REF-05: known sources are marked reviewed and each source label appears in the doc table."""
    from viralscan._internal.source_licences import SOURCE_LICENCES, source_licence

    doc = (Path(__file__).resolve().parents[1] / "docs" / "reference_licences.md").read_text()
    assert "Status: reviewed" in doc
    for source in SOURCE_LICENCES:
        record = source_licence(source)
        assert record["status"] == "reviewed" and record["review_required"] is False
        assert record["source"] == source and f"`{source}`" in doc
        assert not record["terms"].startswith("DRAFT")
    unknown = source_licence("unknown source")
    assert unknown["terms"] is None
    assert unknown["status"] == "unreviewed" and unknown["review_required"] is True


def test_gzipped_input_fasta_prepares_like_the_plain_file(tmp_path):
    """E2E-GZREF-01: `run --reference --fasta ref.fa.gz` died on a UTF-8 decode of the gzip bytes."""
    import gzip

    fasta, gtf = _inputs(tmp_path)
    gz = tmp_path / "ref.fa.gz"
    gz.write_bytes(gzip.compress(fasta.read_bytes()))
    plain, _ = builder.prepare_reference_inputs(
        fasta, gtf, tmp_path / "plain", viral_gene_ids={"ENSG1", "V1_g"}, mask=False
    )
    zipped, _ = builder.prepare_reference_inputs(
        gz, gtf, tmp_path / "zipped", viral_gene_ids={"ENSG1", "V1_g"}, mask=False
    )
    assert zipped.read_bytes() == plain.read_bytes()


def test_comma_separated_inputs_may_include_a_gzipped_file(tmp_path):
    """Review of #295: `--fasta a.fa,b.fa.gz` wrote the gzip bytes into the joined input."""
    import gzip

    from viralscan._internal import menu

    plain = tmp_path / "a.fa"
    plain.write_bytes(b">A first\nACGT\n")
    zipped = tmp_path / "b.fa.gz"
    zipped.write_bytes(gzip.compress(b">B second\nTTTT\n"))
    renamed = tmp_path / "c.bin"
    renamed.write_bytes(gzip.compress(b">C third\nGGGG\n"))
    joined = menu._materialize_reference_input(
        [str(plain), str(zipped), str(renamed)], tmp_path / "joined.fa"
    )
    assert Path(joined).read_bytes() == b">A first\nACGT\n>B second\nTTTT\n>C third\nGGGG\n"


def test_gzipped_input_keeps_header_descriptions(tmp_path):
    import gzip

    fasta, gtf = _inputs(tmp_path)
    fasta.write_text(fasta.read_text().replace(">V1", ">V1 some description"))
    gz = tmp_path / "ref.fa.gz"
    gz.write_bytes(gzip.compress(fasta.read_bytes()))
    prepared, _ = builder.prepare_reference_inputs(
        gz, gtf, tmp_path / "zipped", viral_gene_ids={"ENSG1", "V1_g"}, mask=False
    )
    assert ">V1 some description" in prepared.read_text()
