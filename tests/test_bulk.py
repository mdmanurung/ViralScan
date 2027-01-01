"""Tests for bulk RNA-seq quantification, rollup, LOD95, open_run API, and evidence."""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import pytest

from viralscan import list_samples, open_run, open_runs
from viralscan._internal import bulk
from viralscan._internal.cli.parsers import build_parser
from viralscan._internal.virus_identity import GeneIdentity, VirusIdentityTable
from viralscan.errors import RunOpenError


def _make_identity_table() -> VirusIdentityTable:
    return VirusIdentityTable(
        genes=(
            GeneIdentity(
                gene_id="HOST_GENE1",
                genome_accession="",
                status="host",
                viral=False,
                virus_key="",
                virus_name="",
            ),
            GeneIdentity(
                gene_id="INFL_A_M1",
                genome_accession="NC_002016.1",
                status="catalogued",
                viral=True,
                virus_key="taxid:11320",
                virus_name="Influenza A virus",
                taxid="11320",
            ),
            GeneIdentity(
                gene_id="INFL_A_NS1",
                genome_accession="NC_002020.1",
                status="catalogued",
                viral=True,
                virus_key="taxid:11320",
                virus_name="Influenza A virus",
                taxid="11320",
            ),
            GeneIdentity(
                gene_id="EBV_EBER1",
                genome_accession="NC_007605.1",
                status="catalogued",
                viral=True,
                virus_key="taxid:10376",
                virus_name="Epstein-Barr virus",
                taxid="10376",
            ),
        ),
    )


def test_parse_bulk_samplesheet_paired_and_single(tmp_path: Path) -> None:
    r1a = tmp_path / "a_R1.fastq.gz"
    r2a = tmp_path / "a_R2.fastq.gz"
    r1b = tmp_path / "b.fastq.gz"
    for p in (r1a, r2a, r1b):
        p.write_text("", encoding="utf-8")
    sheet = tmp_path / "samples.tsv"
    sheet.write_text(
        f"sample\tr1\tr2\nS1\t{r1a.name}\t{r2a.name}\nS2\t{r1b.name}\t\n",
        encoding="utf-8",
    )
    samples = bulk.parse_bulk_samplesheet(sheet)
    assert len(samples) == 2
    assert samples[0].name == "S1" and samples[0].paired and samples[0].r1 == r1a.resolve()
    assert samples[1].name == "S2" and not samples[1].paired and samples[1].r2 is None


def test_parse_bulk_samplesheet_rejects_duplicate_and_unsafe(tmp_path: Path) -> None:
    bad = tmp_path / "dup.tsv"
    bad.write_text("sample\tr1\nS1\ta.fq\nS1\tb.fq\n", encoding="utf-8")
    with pytest.raises(bulk.BulkError, match="Duplicate"):
        bulk.parse_bulk_samplesheet(bad)

    unsafe = tmp_path / "unsafe.tsv"
    unsafe.write_text("sample\tr1\n..\ta.fq\n", encoding="utf-8")
    with pytest.raises(bulk.BulkError, match="Unsafe"):
        bulk.parse_bulk_samplesheet(unsafe)


def test_cli_bulk_parser_and_options_validation(tmp_path: Path) -> None:
    parser = build_parser()
    args = parser.parse_args(
        [
            "bulk",
            "-o",
            str(tmp_path / "out"),
            "-i",
            str(tmp_path / "panel.idx"),
            "-t",
            str(tmp_path / "panel.t2g"),
            "--r1",
            str(tmp_path / "sampleA_R1.fastq.gz"),
            "--r2",
            str(tmp_path / "sampleA_R2.fastq.gz"),
            "--strand",
            "rf-stranded",
            "--min-counts",
            "25",
        ]
    )
    opts = bulk.options_from_args(args)
    assert opts.strand == "rf-stranded"
    assert opts.min_counts == 25.0
    assert opts.min_rpm == bulk.DEFAULT_MIN_RPM
    assert len(opts.samples) == 1
    assert opts.samples[0].name == "sampleA"
    assert opts.samples[0].paired

    args_bad = parser.parse_args(
        [
            "bulk",
            "-o",
            str(tmp_path / "out"),
            "-i",
            str(tmp_path / "panel.idx"),
            "-t",
            str(tmp_path / "panel.t2g"),
            "--r1",
            str(tmp_path / "s.fastq.gz"),
        ]
    )
    with pytest.raises(bulk.BulkError, match="Paired-end bulk requires --r2"):
        bulk.options_from_args(args_bad)


def test_aggregate_and_compute_bulk_virus_tables(tmp_path: Path) -> None:
    abund = tmp_path / "abundance.tsv"
    abund.write_text(
        "target_id\tlength\teff_length\test_counts\ttpm\n"
        "tx_host\t1000\t800\t100000.0\t900000.0\n"
        "tx_m1\t900\t700\t450.5\t4000.0\n"
        "tx_ns1\t800\t600\t150.0\t1500.0\n"
        "tx_ebv\t200\t100\t3.0\t20.0\n",
        encoding="utf-8",
    )
    t2g = {
        "tx_host": "HOST_GENE1",
        "tx_m1": "INFL_A_M1",
        "tx_ns1": "INFL_A_NS1",
        "tx_ebv": "EBV_EBER1",
    }
    counts, tpm = bulk.aggregate_abundance_by_gene(abund, t2g)
    assert counts["INFL_A_M1"] == pytest.approx(450.5)
    assert tpm["INFL_A_NS1"] == pytest.approx(1500.0)

    summary, genes, sens = bulk.compute_bulk_virus_tables(
        sample_name="flu_sample",
        gene_counts=counts,
        gene_tpm=tpm,
        identity_table=_make_identity_table(),
        n_pseudoaligned=100_000,
        min_counts=10.0,
        min_genes=1,
    )
    assert len(summary) == 2
    assert summary[0]["virus_name"] == "Influenza A virus"
    assert summary[0]["detected"] is True
    assert summary[0]["est_counts"] == pytest.approx(600.5)
    assert summary[0]["n_genes_expressed"] == 2
    assert summary[0]["n_genes_indexed"] == 2
    assert summary[0]["gene_breadth"] == 1.0
    assert summary[1]["virus_name"] == "Epstein-Barr virus"
    assert summary[1]["detected"] is False
    assert len(genes) == 3
    assert all(r["unit"] == "fragments" and r["informative_negative"] is False for r in sens)

    # Default --min-rpm (0.5) filters sub-0.5-RPM deep-library host-homologous noise
    # even when est_counts >= min_counts (calibrated on 138M-pair bulk SRR12287753).
    deep_summary, _, _ = bulk.compute_bulk_virus_tables(
        sample_name="deep_bulk",
        gene_counts={"INFL_A_M1": 30.0},
        gene_tpm={"INFL_A_M1": 0.12},
        identity_table=_make_identity_table(),
        n_pseudoaligned=100_000_000,  # 30 / 100M = 0.30 RPM < 0.5
        min_counts=10.0,
        min_genes=1,
    )
    assert deep_summary[0]["rpm"] == pytest.approx(0.3)
    assert deep_summary[0]["detected"] is False
    deep_summary_open, _, _ = bulk.compute_bulk_virus_tables(
        sample_name="deep_bulk",
        gene_counts={"INFL_A_M1": 30.0},
        gene_tpm={"INFL_A_M1": 0.12},
        identity_table=_make_identity_table(),
        n_pseudoaligned=100_000_000,
        min_counts=10.0,
        min_genes=1,
        min_rpm=0.0,
    )
    assert deep_summary_open[0]["detected"] is True


def test_run_bulk_and_open_run_integration(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    idx = tmp_path / "panel.idx"
    t2g = tmp_path / "panel.t2g"
    gtf = tmp_path / "viral.gtf"
    r1 = tmp_path / "flu_R1.fastq.gz"
    r2 = tmp_path / "flu_R2.fastq.gz"
    idx.write_bytes(b"idx")
    t2g.write_text(
        "tx_host\tHOST_GENE1\tHOST_GENE1\ntx_m1\tINFL_A_M1\tM1\ntx_ns1\tINFL_A_NS1\tNS1\n",
        encoding="utf-8",
    )
    gtf.write_text(
        'NC_002016.1\tRefSeq\texon\t1\t500\t.\t+\t.\tgene_id "INFL_A_M1"; transcript_id "tx_m1";\n'
        'NC_002020.1\tRefSeq\texon\t1\t500\t.\t+\t.\tgene_id "INFL_A_NS1"; transcript_id "tx_ns1";\n',
        encoding="utf-8",
    )
    r1.write_bytes(b"")
    r2.write_bytes(b"")

    def fake_quant(
        sample: bulk.BulkSample, *, out_dir: Path, **kwargs: object
    ) -> tuple[Path, Path]:
        out_dir.mkdir(parents=True, exist_ok=True)
        ab = out_dir / "abundance.tsv"
        ab.write_text(
            "target_id\tlength\teff_length\test_counts\ttpm\n"
            "tx_host\t1000\t800\t50000\t950000\n"
            "tx_m1\t500\t350\t200\t30000\n"
            "tx_ns1\t500\t350\t50\t20000\n",
            encoding="utf-8",
        )
        ri = out_dir / "run_info.json"
        ri.write_text(
            json.dumps(
                {
                    "n_processed": 60000,
                    "n_pseudoaligned": 50250,
                    "n_unique": 49000,
                    "p_pseudoaligned": 83.75,
                    "kallisto_version": "0.52.0",
                }
            ),
            encoding="utf-8",
        )
        return ab, ri

    monkeypatch.setattr(bulk, "run_kallisto_quant", fake_quant)

    out_dir = tmp_path / "bulk_out"
    opts = bulk.BulkOptions(
        output=out_dir,
        index=idx,
        transcripts=t2g,
        gtf=gtf,
        samples=(bulk.BulkSample(name="fluA", r1=r1, r2=r2),),
    )
    bulk.run_bulk(opts)

    assert list_samples(out_dir) == ["fluA"]
    runs = open_runs(out_dir)
    assert list(runs) == ["fluA"]

    run = open_run(out_dir)
    assert run.modality == "bulk"
    assert run.manifest()["arm_status"] == "experimental"
    assert len(run.detected(core=False)) == 1
    assert len(run.viral_genes()) == 2
    assert len(run.sensitivity()) >= 1
    assert run.report_path.is_file()
    assert "ViralScan Bulk RNA-seq Report" in run.report_path.read_text(encoding="utf-8")
    assert (out_dir / "combined_summary.tsv").is_file()
    # All TSVs use Unix LF endings, never CRLF.
    for tsv in (
        out_dir / "combined_summary.tsv",
        out_dir / "fluA" / "results" / "viral_summary.tsv",
        out_dir / "fluA" / "results" / "viral_genes.tsv",
        out_dir / "fluA" / "results" / "sensitivity.tsv",
    ):
        assert b"\r" not in tsv.read_bytes(), f"CRLF line ending found in {tsv}"

    from viralscan._internal.validation import validate_run

    val_ok = validate_run(out_dir)
    assert val_ok["ok"] is True
    assert val_ok["modality"] == "bulk"

    # Single-cell post-hoc resolvers reject completed bulk runs cleanly at the boundary.
    from viralscan._internal.discovery import DiscoveryError, resolve_sample_dir
    from viralscan._internal.rundir import resolve_sample

    with pytest.raises(DiscoveryError, match="bulk RNA-seq run"):
        resolve_sample_dir(out_dir, None)
    with pytest.raises(DiscoveryError, match="bulk RNA-seq sample directory"):
        resolve_sample(out_dir / "fluA", sample_dir_ok=True)

    (out_dir / bulk.RUN_COMPLETE).unlink()
    val_missing = validate_run(out_dir)
    assert val_missing["ok"] is False

    with pytest.raises(RunOpenError, match="only available for single-cell runs"):
        run.adata()
    with pytest.raises(RunOpenError, match="only available for single-cell runs"):
        run.cells()
    for method, kwargs in (
        ("called_cells", {}),
        ("multimap_evidence", {}),
        ("count_audit", {}),
        ("programs", {}),
        ("host_response", {}),
        ("discovery", {}),
        ("translated", {}),
        ("coinfection", {}),
    ):
        with pytest.raises(RunOpenError, match="only available for single-cell runs"):
            getattr(run, method)(**kwargs)
    with pytest.raises(RunOpenError, match="only available for single-cell runs"):
        run.enrichment(tmp_path / "ct.csv")
    with pytest.raises(RunOpenError, match="only available for single-cell runs"):
        run.extract_reads("Influenza A virus")

    # Safety guard: --force refuses non-empty non-ViralScan directory.
    foreign = tmp_path / "foreign"
    foreign.mkdir()
    (foreign / "notes.txt").write_text("keep me", encoding="utf-8")
    with pytest.raises(bulk.BulkError, match="Refusing --force"):
        bulk.run_bulk(
            bulk.BulkOptions(
                output=foreign,
                index=idx,
                transcripts=t2g,
                gtf=gtf,
                samples=(bulk.BulkSample(name="fluA", r1=r1, r2=r2),),
                force=True,
            )
        )

    # Safety guard: --force refuses a non-bulk ViralScan run directory (e.g. scRNA).
    scrna_dir = tmp_path / "scrna_run"
    scrna_dir.mkdir()
    (scrna_dir / bulk.RUN_MANIFEST).write_text(
        json.dumps({"schema_version": "3.0.0", "options": {}}), encoding="utf-8"
    )
    with pytest.raises(bulk.BulkError, match="not a ViralScan bulk run"):
        bulk.run_bulk(
            bulk.BulkOptions(
                output=scrna_dir,
                index=idx,
                transcripts=t2g,
                gtf=gtf,
                samples=(bulk.BulkSample(name="fluA", r1=r1, r2=r2),),
                force=True,
            )
        )

    # Safety guard: refuse output containing an input file.
    nested_in = out_dir / "nested_r1.fastq.gz"
    nested_in.write_bytes(b"")
    with pytest.raises(bulk.BulkError, match="lies inside it"):
        bulk.run_bulk(
            bulk.BulkOptions(
                output=out_dir,
                index=idx,
                transcripts=t2g,
                gtf=gtf,
                samples=(bulk.BulkSample(name="fluA", r1=nested_in, r2=r2),),
                force=True,
            )
        )
    nested_in.unlink()

    # --force on an existing bulk run cleans stale sample directories before writing new ones.
    bulk.run_bulk(
        bulk.BulkOptions(
            output=out_dir,
            index=idx,
            transcripts=t2g,
            gtf=gtf,
            samples=(bulk.BulkSample(name="fluB", r1=r1, r2=r2),),
            force=True,
        )
    )
    assert list_samples(out_dir) == ["fluB"]
    assert not (out_dir / "fluA").exists()

    # validate_run catches malformed headers and missing evidence when evidence=True.
    summary_path = out_dir / "fluB" / "results" / "viral_summary.tsv"
    orig_summary = summary_path.read_text(encoding="utf-8")
    summary_path.write_text("bad_col1\tbad_col2\n1\t2\n", encoding="utf-8")
    val_hdr = validate_run(out_dir)
    assert val_hdr["ok"] is False
    assert any(i["code"] == "malformed_tsv_header" for i in val_hdr["issues"])
    summary_path.write_text(orig_summary, encoding="utf-8")

    manifest_path = out_dir / bulk.RUN_MANIFEST
    mdata = json.loads(manifest_path.read_text(encoding="utf-8"))
    mdata["options"]["evidence"] = True
    manifest_path.write_text(json.dumps(mdata), encoding="utf-8")
    val_ev = validate_run(out_dir)
    assert val_ev["ok"] is False
    assert any(i["code"] == "missing_evidence" for i in val_ev["issues"])


def test_bulk_input_validation_bounds_and_errors(tmp_path: Path) -> None:
    idx = tmp_path / "panel.idx"
    t2g = tmp_path / "panel.t2g"
    r1 = tmp_path / "s_R1.fq"
    r2 = tmp_path / "s_R2.fq"
    for p in (idx, t2g, r1, r2):
        p.write_text("x", encoding="utf-8")

    # Reject identical R1 and R2 paths.
    with pytest.raises(bulk.BulkError, match="cannot be the same file"):
        bulk.run_bulk(
            bulk.BulkOptions(
                output=tmp_path / "out_same",
                index=idx,
                transcripts=t2g,
                samples=(bulk.BulkSample(name="s1", r1=r1, r2=r1),),
            )
        )

    # Reject invalid numeric options.
    with pytest.raises(bulk.BulkError, match="--min-counts"):
        bulk.run_bulk(
            bulk.BulkOptions(
                output=tmp_path / "out_mc",
                index=idx,
                transcripts=t2g,
                samples=(bulk.BulkSample(name="s1", r1=r1, r2=r2),),
                min_counts=-1.0,
            )
        )
    with pytest.raises(bulk.BulkError, match="--min-counts"):
        bulk.run_bulk(
            bulk.BulkOptions(
                output=tmp_path / "out_nan",
                index=idx,
                transcripts=t2g,
                samples=(bulk.BulkSample(name="s1", r1=r1, r2=r2),),
                min_counts=float("nan"),
            )
        )
    with pytest.raises(bulk.BulkError, match="--min-rpm"):
        bulk.run_bulk(
            bulk.BulkOptions(
                output=tmp_path / "out_rpm_neg",
                index=idx,
                transcripts=t2g,
                samples=(bulk.BulkSample(name="s1", r1=r1, r2=r2),),
                min_rpm=-0.1,
            )
        )
    with pytest.raises(bulk.BulkError, match="--min-rpm"):
        bulk.run_bulk(
            bulk.BulkOptions(
                output=tmp_path / "out_rpm_nan",
                index=idx,
                transcripts=t2g,
                samples=(bulk.BulkSample(name="s1", r1=r1, r2=r2),),
                min_rpm=float("nan"),
            )
        )
    with pytest.raises(bulk.BulkError, match="fragment_length"):
        bulk.run_bulk(
            bulk.BulkOptions(
                output=tmp_path / "out_fl",
                index=idx,
                transcripts=t2g,
                samples=(bulk.BulkSample(name="s1", r1=r1, r2=None),),
                single=True,
                fragment_length=0.0,
            )
        )

    # Reject --single combined with paired samplesheet.
    sheet = tmp_path / "paired.tsv"
    sheet.write_text(f"sample\tr1\tr2\nS1\t{r1.name}\t{r2.name}\n", encoding="utf-8")
    parser = build_parser()
    args = parser.parse_args(
        [
            "bulk",
            "-o",
            str(tmp_path / "out_ss"),
            "-i",
            str(idx),
            "-t",
            str(t2g),
            "--samplesheet",
            str(sheet),
            "--single",
        ]
    )
    with pytest.raises(bulk.BulkError, match="--single with a samplesheet containing r2"):
        bulk.options_from_args(args)


@pytest.mark.skipif(
    not (shutil.which("minimap2") and shutil.which("samtools")),
    reason="minimap2 and samtools required",
)
def test_run_bulk_competitive_evidence_live(tmp_path: Path) -> None:
    viral_seq = (
        "ATGCGTACGTAGCTAGCTAGCTGATCGATCGTAGCTAGCTAGCGATCGATCGAT"
        "CGTAGCTAGCTAGCATGCGTACGTAGCTAGCTGATCGATCGTAGCTAGCGAATG"
        "CGATCGATCGATCGTAGCTAGCTAGCTGATCGATCGATCGTAGCTAGCGATCGA"
    )
    host_seq = (
        "CCGGTTAACCAAGGTTCCGGTTAACCAAGGTTCCGGTTAACCAAGGTTCCGGTT"
        "AACCGGTTAACCGGTTAACCGGTTCCGGTTAACCAAGGTTCCGGTTAACCAAGG"
        "TTCCGGTTAACCAAGGTTCCGGTTAACCAAGGTTCCGGTTAACCAAGGTTCCGG"
    )
    viral_fa = tmp_path / "viral.fa"
    host_fa = tmp_path / "host.fa"
    viral_fa.write_text(f">NC_002016.1\n{viral_seq}\n", encoding="utf-8")
    host_fa.write_text(f">chr1\n{host_seq}\n", encoding="utf-8")

    # Single-end smoke test
    r1 = tmp_path / "reads.fq"
    r1.write_text(
        f"@read1\n{viral_seq[:100]}\n+\n{'I' * 100}\n"
        f"@read2\n{viral_seq[20:120]}\n+\n{'I' * 100}\n"
        f"@read_host\n{host_seq[:100]}\n+\n{'I' * 100}\n",
        encoding="utf-8",
    )

    ev_dir = tmp_path / "evidence"
    metrics = bulk.run_bulk_competitive_evidence(
        sample=bulk.BulkSample(name="s1", r1=r1, r2=None),
        virus_name="Influenza A virus",
        accessions={"NC_002016.1"},
        viral_fasta=viral_fa,
        host_fasta=host_fa,
        out_dir=ev_dir,
        cores=2,
    )
    assert metrics["evidence_virus_best"] == 2
    assert metrics["evidence_host_best"] == 0
    assert metrics["evidence_status"] == "supported"
    assert metrics["evidence_coverage_breadth"] > 0.5
    assert (ev_dir / "viral_reads.bam").is_file()
    assert (ev_dir / "viral_reads.bam.bai").is_file()
    assert (ev_dir / "interpretation_flags.tsv").is_file()
    assert (ev_dir / "alignment_qc.tsv").is_file()
    assert (ev_dir / "fragment_verdicts.tsv").is_file()
    assert (ev_dir / "coverage.tsv").is_file()

    # Paired-end fragment deduplication + chimeric host-mate competition test:
    # - pair1 & pair2: both mates map cleanly to virus -> counted as 2 fragments (NOT 4!)
    # - pair_chimera: mate1 has 40bp viral suffix (low AS), mate2 is 120bp pure host (high AS)
    #   -> `-G 12 -F 2304` + `-n` retains mate2 under the same fragment ID -> host_best!
    # - pair_host: pure host pair -> dropped in Stage 1.
    def _revcomp(s: str) -> str:
        return s.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]

    pe_r1 = tmp_path / "pe_R1.fq"
    pe_r2 = tmp_path / "pe_R2.fq"
    chimera_m1 = viral_seq[:45] + "A" * 55
    pe_r1.write_text(
        f"@pair1\n{viral_seq[:90]}\n+\n{'I' * 90}\n"
        f"@pair2\n{viral_seq[10:100]}\n+\n{'I' * 90}\n"
        f"@pair_chimera\n{chimera_m1}\n+\n{'I' * len(chimera_m1)}\n"
        f"@pair_host\n{host_seq[:90]}\n+\n{'I' * 90}\n",
        encoding="utf-8",
    )
    pe_r2.write_text(
        f"@pair1\n{_revcomp(viral_seq[50:140])}\n+\n{'I' * 90}\n"
        f"@pair2\n{_revcomp(viral_seq[60:150])}\n+\n{'I' * 90}\n"
        f"@pair_chimera\n{_revcomp(host_seq[:120])}\n+\n{'I' * 120}\n"
        f"@pair_host\n{_revcomp(host_seq[40:130])}\n+\n{'I' * 90}\n",
        encoding="utf-8",
    )
    pe_ev_dir = tmp_path / "evidence_pe"
    pe_metrics = bulk.run_bulk_competitive_evidence(
        sample=bulk.BulkSample(name="s_pe", r1=pe_r1, r2=pe_r2),
        virus_name="Influenza A virus",
        accessions={"NC_002016.1"},
        viral_fasta=viral_fa,
        host_fasta=host_fa,
        out_dir=pe_ev_dir,
        cores=2,
    )
    assert pe_metrics["evidence_virus_best"] == 2
    assert pe_metrics["evidence_host_best"] == 1
    assert pe_metrics["evidence_tie"] == 0
    assert pe_metrics["evidence_status"] == "supported"

    # A single virus-best read cannot be marked "supported" (must be "weak").
    one_r1 = tmp_path / "one.fq"
    one_r1.write_text(f"@only_one\n{viral_seq[:100]}\n+\n{'I' * 100}\n", encoding="utf-8")
    one_metrics = bulk.run_bulk_competitive_evidence(
        sample=bulk.BulkSample(name="s_one", r1=one_r1, r2=None),
        virus_name="Influenza A virus",
        accessions={"NC_002016.1"},
        viral_fasta=viral_fa,
        host_fasta=host_fa,
        out_dir=tmp_path / "evidence_one",
        cores=2,
    )
    assert one_metrics["evidence_virus_best"] == 1
    assert one_metrics["evidence_status"] == "weak"


def test_bulk_lod95_gate_consistent_virus_only_guard_and_em_dust() -> None:
    # Gate-consistent LOD95: at 100M pseudoaligned fragments and min_rpm=0.5 (K=50),
    # 95% Poisson limit exceeds 0.5 RPM (never below the detection gate!).
    summary, genes, sens = bulk.compute_bulk_virus_tables(
        sample_name="deep",
        gene_counts={"INFL_A_M1": 60.0, "INFL_A_NS1": 0.05},  # NS1 is sub-fragment EM dust
        gene_tpm={"INFL_A_M1": 1.0, "INFL_A_NS1": 0.001},
        identity_table=_make_identity_table(),
        n_pseudoaligned=100_000_000,
        min_counts=10.0,
        min_genes=1,
        min_rpm=0.5,
    )
    assert summary[0]["n_genes_expressed"] == 1  # EM dust (0.05 < 1.0) excluded
    assert len(genes) == 1
    assert float(summary[0]["lod95_rpm"]) > 0.5
    assert float(sens[0]["lod95_rpm"]) > 0.5

    # Virus-only index (no host genes): lod95_rpm must be blank (not certifiable).
    virus_only_id = VirusIdentityTable(
        genes=tuple(g for g in _make_identity_table().genes if g.viral)
    )
    vo_sum, _, vo_sens = bulk.compute_bulk_virus_tables(
        sample_name="vo",
        gene_counts={"INFL_A_M1": 50.0},
        gene_tpm={"INFL_A_M1": 100.0},
        identity_table=virus_only_id,
        n_pseudoaligned=50,
        min_counts=10.0,
        min_genes=1,
        min_rpm=0.5,
    )
    assert vo_sum[0]["lod95_rpm"] == ""
    assert vo_sum[0]["lod95_is_floor"] is True
    assert vo_sens[0]["lod95_rpm"] == ""
    assert vo_sens[0]["lod95_is_floor"] is True


def test_bulk_host_homology_loci_counts_actual_loci(tmp_path: Path) -> None:
    """host_homology_loci must count actual retained homology loci, not dict key count (4)."""
    idx = tmp_path / "panel.idx"
    idx.write_text("", encoding="utf-8")
    # Without reference_manifest.json: 0 loci (never 4 from host_homology_by_virus dict keys).
    summary_none, _, _ = bulk.compute_bulk_virus_tables(
        sample_name="no_manifest",
        gene_counts={"INFL_A_M1": 25.0, "EBV_EBER1": 30.0},
        gene_tpm={"INFL_A_M1": 10.0, "EBV_EBER1": 12.0},
        identity_table=_make_identity_table(),
        n_pseudoaligned=1_000_000,
        min_counts=10.0,
        min_genes=1,
        min_rpm=0.5,
        index_path=idx,
    )
    by_virus = {r["virus_name"]: r["host_homology_loci"] for r in summary_none}
    assert by_virus["Influenza A virus"] == 0
    assert by_virus["Epstein-Barr virus"] == 0

    # With reference_manifest.json carrying 2 loci on EBV and 0 on Influenza A:
    manifest = {
        "sequences": [
            {
                "accession_version": "NC_007605.1",
                "host_homology_status": "measured",
                "host_homology_loci": [
                    {"viral_start": 100, "viral_end": 220, "identity": 0.92},
                    {"viral_start": 500, "viral_end": 650, "identity": 0.89},
                ],
            },
            {
                "accession_version": "NC_002016.1",
                "host_homology_status": "measured",
                "host_homology_loci": [],
            },
        ]
    }
    (tmp_path / "reference_manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    summary_with, _, _ = bulk.compute_bulk_virus_tables(
        sample_name="with_manifest",
        gene_counts={"INFL_A_M1": 25.0, "EBV_EBER1": 30.0},
        gene_tpm={"INFL_A_M1": 10.0, "EBV_EBER1": 12.0},
        identity_table=_make_identity_table(),
        n_pseudoaligned=1_000_000,
        min_counts=10.0,
        min_genes=1,
        min_rpm=0.5,
        index_path=idx,
    )
    by_virus2 = {r["virus_name"]: r["host_homology_loci"] for r in summary_with}
    assert by_virus2["Epstein-Barr virus"] == 2
    assert by_virus2["Influenza A virus"] == 0


def test_select_evidence_rows_deduplicates_sibling_groups_before_capping() -> None:
    """Audit Finding #7: split HBV/HCV genotypes must not starve distinct viruses out of evidence."""
    summary_rows = (
        [
            {
                "virus_name": f"Hepatitis C virus genotype {i}",
                "detected": True,
                "est_counts": 5000.0 - i * 100,
            }
            for i in range(1, 8)
        ]
        + [
            {
                "virus_name": f"Hepatitis B virus genotype {g}",
                "detected": True,
                "est_counts": 3000.0 - idx * 100,
            }
            for idx, g in enumerate(("A", "B", "C", "D", "E", "F", "G", "H"))
        ]
        + [
            {"virus_name": "Alphatorquevirus", "detected": True, "est_counts": 80.0},
            {"virus_name": "Betatorquevirus", "detected": True, "est_counts": 40.0},
            {"virus_name": "Undetected virus", "detected": False, "est_counts": 9999.0},
        ]
    )
    sibling_groups = {
        **{f"Hepatitis C virus genotype {i}": "HCV" for i in range(1, 8)},
        **{
            f"Hepatitis B virus genotype {g}": "HBV"
            for g in ("A", "B", "C", "D", "E", "F", "G", "H")
        },
    }

    selected = bulk.select_evidence_rows(
        summary_rows, max_viruses=10, sibling_groups=sibling_groups
    )
    names = [r["virus_name"] for r in selected]
    assert len(names) == 10
    assert len(set(names)) == 10
    # Pass 1 picks the top representative of HCV and HBV plus BOTH distinct anelloviruses first.
    assert names[:4] == [
        "Hepatitis C virus genotype 1",
        "Hepatitis B virus genotype A",
        "Alphatorquevirus",
        "Betatorquevirus",
    ]
    assert "Undetected virus" not in names

    # With cap=3 and 4 distinct groups, Pass 1 stops at cap without taking any secondary sibling.
    capped = bulk.select_evidence_rows(summary_rows, max_viruses=3, sibling_groups=sibling_groups)
    assert [r["virus_name"] for r in capped] == [
        "Hepatitis C virus genotype 1",
        "Hepatitis B virus genotype A",
        "Alphatorquevirus",
    ]


def test_run_bulk_evidence_uses_sibling_groups_from_identity_table(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """End-to-end run_bulk(--evidence) routes identity_table sibling_groups into selection."""
    idx = tmp_path / "index.idx"
    idx.write_text("", encoding="utf-8")
    t2g = tmp_path / "t2g.txt"
    t2g.write_text(
        "tx_hcv1\tHCV1_G\tHCV1_G\t\tNC_004102.1\n"
        "tx_hcv2\tHCV2_G\tHCV2_G\t\tNC_009823.1\n"
        "tx_hcv3\tHCV3_G\tHCV3_G\t\tNC_009824.1\n"
        "tx_ttv\tTTV_G\tTTV_G\t\tNC_002076.2\n"
        "tx_host\tENSG1\tENSG1\t\t\n",
        encoding="utf-8",
    )
    gtf = tmp_path / "viral.gtf"
    gtf.write_text(
        'NC_004102.1\tRefSeq\texon\t1\t500\t.\t+\t.\tgene_id "HCV1_G"; transcript_id "tx_hcv1";\n'
        'NC_009823.1\tRefSeq\texon\t1\t500\t.\t+\t.\tgene_id "HCV2_G"; transcript_id "tx_hcv2";\n'
        'NC_009824.1\tRefSeq\texon\t1\t500\t.\t+\t.\tgene_id "HCV3_G"; transcript_id "tx_hcv3";\n'
        'NC_002076.2\tRefSeq\texon\t1\t500\t.\t+\t.\tgene_id "TTV_G"; transcript_id "tx_ttv";\n',
        encoding="utf-8",
    )
    r1 = tmp_path / "s_R1.fq.gz"
    r1.write_bytes(b"")
    viral_fa = tmp_path / "viral.fa"
    viral_fa.write_text(">NC_004102.1\nACGT\n", encoding="utf-8")
    host_fa = tmp_path / "host.fa"
    host_fa.write_text(">chr1\nACGT\n", encoding="utf-8")

    def fake_kallisto(sample, *, index, out_dir, **_kw):
        out_dir.mkdir(parents=True, exist_ok=True)
        ab = out_dir / "abundance.tsv"
        ab.write_text(
            "target_id\tlength\teff_length\test_counts\ttpm\n"
            "tx_hcv1\t1000\t900\t500\t50\n"
            "tx_hcv2\t1000\t900\t300\t30\n"
            "tx_hcv3\t1000\t900\t200\t20\n"
            "tx_ttv\t1000\t900\t50\t5\n"
            "tx_host\t1000\t900\t99000\t99895\n",
            encoding="utf-8",
        )
        ri = out_dir / "run_info.json"
        ri.write_text(
            json.dumps({"n_processed": 100000, "n_pseudoaligned": 100000, "n_unique": 95000}),
            encoding="utf-8",
        )
        return ab, ri

    ev_called: list[str] = []

    def fake_evidence(*, virus_name, **_kw):
        ev_called.append(virus_name)
        return {
            "evidence_virus_best": 10,
            "evidence_host_best": 0,
            "evidence_tie": 0,
            "evidence_virus_best_frac": 1.0,
            "evidence_coverage_breadth": 0.5,
            "evidence_mean_depth": 2.0,
            "evidence_status": "supported",
        }

    monkeypatch.setattr(bulk, "run_kallisto_quant", fake_kallisto)
    monkeypatch.setattr(bulk, "run_bulk_competitive_evidence", fake_evidence)
    monkeypatch.setattr(bulk.shutil, "which", lambda _tool: "/usr/bin/fake")

    out_dir = tmp_path / "bulk_out"
    opts = bulk.BulkOptions(
        output=out_dir,
        index=idx,
        transcripts=t2g,
        gtf=gtf,
        samples=(bulk.BulkSample(name="s1", r1=r1, r2=None),),
        single=True,
        evidence=True,
        viral_fasta=viral_fa,
        host_fasta=host_fa,
        evidence_max_viruses=2,
    )
    bulk.run_bulk(opts)
    # Cap=2 must pick top HCV genotype + Alphatorquevirus (NOT HCV genotype 1 + HCV genotype 2).
    assert ev_called == ["Hepatitis C virus", "Alphatorquevirus"]
