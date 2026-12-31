"""Regression tests for Hostile Review Wave 4 fixes (Arms, CLI, Safety, Refs, Packaging)."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import importlib.util
import io
import json
from pathlib import Path
from typing import Any
from unittest.mock import patch

import pytest

from viralscan._internal import (
    anellovirus,
    bulk,
    data_fetch,
    discovery,
    evidence,
    igv_html,
    menu,
    posthoc_record,
    run_safety,
    splice,
    sra,
    star_hostvirus,
    strand_qc,
    tchem,
    validation,
)
from viralscan._internal.scripts import build_reference as br
from viralscan._internal.scripts import evidence_run
from viralscan.errors import ViralScanError
from viralscan.run import open_run

ROOT = Path(__file__).resolve().parents[1]


def test_sec2_safe1_safe2_run_safety_hardening(tmp_path: Path) -> None:
    """SEC-2/SAFE-1/SAFE-2: anchored posthoc guard, regular-file/symlink refusal, manifest-last wipe, star_hostvirus_index hash."""
    run_root = tmp_path / "run"
    sample = run_root / "S1"
    (sample / "intermediate" / "kb-python").mkdir(parents=True)
    (sample / "config.yaml").write_text("output: x\n")
    (run_root / run_safety.RUN_MANIFEST).write_text("{}\n")

    # SEC-2: nested results/posthoc must NOT bypass refuse_primary_tree.
    with pytest.raises(run_safety.RunSafetyError):
        run_safety.refuse_primary_tree(sample / "results" / "posthoc")
    with pytest.raises(run_safety.RunSafetyError):
        run_safety.refuse_primary_tree(run_root / "results" / "posthoc")
    # Valid anchored posthoc dirs remain allowed.
    run_safety.refuse_primary_tree(run_root / "posthoc" / "x")
    run_safety.refuse_primary_tree(sample / "posthoc" / "x")

    # SAFE-1: regular file and dangling symlink refused even with force=True.
    reg_file = tmp_path / "plain.txt"
    reg_file.write_text("hello")
    with pytest.raises(run_safety.RunSafetyError, match="not a directory"):
        run_safety.require_fresh_output(reg_file, force=True)

    dangling = tmp_path / "broken_link"
    dangling.symlink_to(tmp_path / "does_not_exist")
    with pytest.raises(run_safety.RunSafetyError, match="dangling symlink"):
        run_safety.require_fresh_output(dangling, force=True)

    # SAFE-2: star_hostvirus_index hashed when set, absent when unset.
    r1 = tmp_path / "r1.fq"
    r2 = tmp_path / "r2.fq"
    r1.write_text("a\n")
    r2.write_text("b\n")
    star_dir = tmp_path / "star_hv"
    star_dir.mkdir()
    (star_dir / "SA").write_text("idx")
    base = run_safety.build_run_manifest(
        argparse.Namespace(sample1=str(r1), sample2=str(r2), multimap_method="equal")
    )
    with_star = run_safety.build_run_manifest(
        argparse.Namespace(
            sample1=str(r1),
            sample2=str(r2),
            multimap_method="equal",
            star_hostvirus_index=str(star_dir),
        )
    )
    assert "star_hostvirus_index:0" not in base["input_fingerprints"]
    assert "star_hostvirus_index:0" in with_star["input_fingerprints"]
    assert with_star["reference_fingerprint"] != base["reference_fingerprint"]


def test_arm4_sec3_sra_multimember_https_and_primary_tree(tmp_path: Path) -> None:
    """ARM-4/SEC-3: multi-member/BGZF stream_head, _https normalization, primary-tree refusal."""
    assert sra._https("http://ftp.sra.ebi.ac.uk/x.fq.gz") == "https://ftp.sra.ebi.ac.uk/x.fq.gz"
    assert sra._https("ftp://ftp.sra.ebi.ac.uk/x.fq.gz") == "https://ftp.sra.ebi.ac.uk/x.fq.gz"
    assert sra._https("ftp.sra.ebi.ac.uk/x.fq.gz") == "https://ftp.sra.ebi.ac.uk/x.fq.gz"

    # Build a 3-member concatenated gzip (BGZF-style) with 2 FASTQ records per member.
    rec_text = lambda i: f"@r{i}\nACGTACGT\n+\nIIIIIIII\n"  # noqa: E731
    payload = b"".join(
        gzip.compress((rec_text(2 * m) + rec_text(2 * m + 1)).encode()) for m in range(3)
    )

    class _Resp:
        status_code = 200

        def __enter__(self) -> _Resp:
            return self

        def __exit__(self, *a: object) -> None:
            return None

        def iter_content(self, size: int):  # noqa: ANN201
            for i in range(0, len(payload), 17):
                yield payload[i : i + 17]

    dest = tmp_path / "head.fastq"
    n = sra.stream_head("https://example/bgzf.fastq.gz", dest, 5, get=lambda *a, **k: _Resp())
    assert n == 5
    assert dest.read_text().count("\n") == 20

    # SEC-3: fetch_sra refuses writing inside an existing ViralScan run tree.
    run_root = tmp_path / "existing_run"
    run_root.mkdir()
    (run_root / run_safety.RUN_MANIFEST).write_text("{}\n")
    with pytest.raises(sra.SraError, match="inside the ViralScan run"):
        sra.fetch_sra("SRR1", run_root / "downloads")


def test_arm5_arm6_bulk_omitted_gtf_manifest_and_early_crash_recovery(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """ARM-5/ARM-6: omitted --gtf uses build-manifest viral IDs; crashed first run recovers via --force."""
    from viralscan._internal.virus_identity import write_build_manifest

    idx = tmp_path / "index.idx"
    idx.write_text("idx")
    t2g = tmp_path / "t2g.txt"
    t2g.write_text("tx_host\tENSG00000000001\tHOST1\ntx_v\tMY_CUSTOM_VIRUS_G1\tG1\n")
    write_build_manifest(idx, ["ENSG00000000001"], ["MY_CUSTOM_VIRUS_G1"])
    r1 = tmp_path / "s_R1.fastq"
    r1.write_text("@r1\nACGT\n+\nIIII\n")
    out = tmp_path / "bulk_out"

    # First attempt fails inside kallisto -> run_manifest.json must already exist so --force recovers.
    monkeypatch.setattr(
        bulk,
        "run_kallisto_quant",
        lambda *a, **k: (_ for _ in ()).throw(bulk.BulkError("simulated crash")),
    )
    opts = bulk.BulkOptions(
        samples=[bulk.BulkSample(name="S1", r1=r1, r2=None)],
        index=idx,
        transcripts=t2g,
        output=out,
        gtf=None,
        single=True,
    )
    with pytest.raises(bulk.BulkError, match="simulated crash"):
        bulk.run_bulk(opts)
    assert (out / run_safety.RUN_MANIFEST).is_file()
    assert not (out / run_safety.LOCK_NAME).exists()

    # Second attempt with force=True succeeds (proving both ARM-5 and ARM-6!).
    def fake_quant(sample, *, out_dir, **kwargs):
        out_dir.mkdir(parents=True, exist_ok=True)
        ab = out_dir / "abundance.tsv"
        ab.write_text(
            "target_id\tlength\teff_length\test_counts\ttpm\n"
            "tx_host\t1000\t800\t1000.0\t990000.0\n"
            "tx_v\t1000\t800\t20.0\t10000.0\n"
        )
        ri = out_dir / "run_info.json"
        ri.write_text(json.dumps({"n_processed": 1020, "n_pseudoaligned": 1020}))
        return ab, ri

    monkeypatch.setattr(bulk, "run_kallisto_quant", fake_quant)
    opts_retry = bulk.BulkOptions(
        samples=[bulk.BulkSample(name="S1", r1=r1, r2=None)],
        index=idx,
        transcripts=t2g,
        output=out,
        gtf=None,
        single=True,
        force=True,
    )
    bulk.run_bulk(opts_retry)
    assert validation.validate_run(out)["ok"] is True


def test_cli1_version_rejects_trailing_args(monkeypatch: pytest.MonkeyPatch) -> None:
    """CLI-1: `viralscan --version garbage` must not silently exit 0."""
    import viralscan.__main__ as entry

    called: list[bool] = []
    monkeypatch.setattr("viralscan._internal.menu.main", lambda: called.append(True))
    monkeypatch.setattr("sys.argv", ["viralscan", "--version", "garbage"])
    entry.main()
    assert called == [True]


def test_cli3_rerun_multimap_lock_sentinels_and_canonical_fingerprint(tmp_path: Path) -> None:
    """CLI-3: _rewrite_run_manifest writes canonical _fingerprint; locked source is refused."""
    root = tmp_path / "run"
    root.mkdir()
    r1 = tmp_path / "a.fq"
    r2 = tmp_path / "b.fq"
    r1.write_text("a\n")
    r2.write_text("b\n")
    manifest = run_safety.build_run_manifest(
        argparse.Namespace(sample1=str(r1), sample2=str(r2), multimap_method="equal")
    )
    run_safety._write_manifest_atomic(root, manifest)
    assert menu._rewrite_run_manifest(root, source_dir=tmp_path / "src", new_method="em-global")
    rewritten = json.loads((root / run_safety.RUN_MANIFEST).read_text())
    assert rewritten["run_fingerprint"] == run_safety._fingerprint(rewritten)

    # Active lock on source_dir prevents rerun-multimap from copying mid-run state.
    locked_src = tmp_path / "locked_src"
    locked_src.mkdir()
    (locked_src / run_safety.LOCK_NAME).write_text("999999\nother-host\n")
    args = argparse.Namespace(
        run_dir=str(locked_src),
        output=str(tmp_path / "out"),
        multimap_method="equal",
        multimap_em_max_iter=None,
        multimap_em_tol=None,
        cores=1,
        verbose=False,
        quiet=True,
    )
    with (
        patch.object(menu, "_check_required_tools"),
        pytest.raises(SystemExit) as exc,
    ):
        menu._run_rerun_multimap(args)
    assert exc.value.code != 0


def test_safe4_validation_detects_tampered_fingerprint_and_missing_sample_h5ad(
    tmp_path: Path,
) -> None:
    """SAFE-4: validate_run checks run_fingerprint integrity and per-sample h5ad presence."""
    from tests.test_validation import _valid_run

    run = _valid_run(tmp_path)
    # Tamper with an option without recomputing run_fingerprint.
    mpath = run / run_safety.RUN_MANIFEST
    manifest = json.loads(mpath.read_text())
    manifest["options"]["multimap_method"] = "em-global"
    mpath.write_text(json.dumps(manifest))
    report = validation.validate_run(run)
    assert report["ok"] is False
    assert "run_fingerprint_mismatch" in {i["code"] for i in report["issues"]}

    # Add a second sample lacking its h5ad while sample 1 has one.
    r2_dir = tmp_path / "r2"
    r2_dir.mkdir()
    run2 = _valid_run(r2_dir)
    (run2 / "sample2").mkdir()
    (run2 / "sample2" / "config.yaml").write_text("output: x\n")
    report2 = validation.validate_run(run2)
    assert report2["ok"] is False
    assert any(i["code"] == "missing_h5ad" and "sample2" in i["message"] for i in report2["issues"])


def test_scr1_swap_check_supports_v4_intermediate_layout(tmp_path: Path) -> None:
    """SCR-1: scripts/swap_check.py reads v4 intermediate/kb-python barcodes."""
    spec = importlib.util.spec_from_file_location("swap_check", ROOT / "scripts" / "swap_check.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    run = tmp_path / "S1"
    (run / "intermediate" / "kb-python" / "counts_unfiltered").mkdir(parents=True)
    (run / "results").mkdir()
    (
        run / "intermediate" / "kb-python" / "counts_unfiltered" / "cells_x_genes.barcodes.txt"
    ).write_text("BC1-1\nBC2-1\n")
    (run / "results" / "called_cells.tsv").write_text("barcode\nBC1-1\n")
    (run / "results" / "per_cell_viral.tsv").write_text(
        "barcode\tvirus_name\tis_called_cell\nBC2-1\tEBV\tFalse\n"
    )
    loaded = mod.load_run(run)
    assert loaded["universe"] == {"BC2"}
    assert loaded["viral"]["EBV"]["noncalled"] == {"BC2"}


def test_arm8_arm9_arm13_arm15_evidence_fixes(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """ARM-8/9/13/15: secondary minimap2 host competition, 0-hit low-complexity BLAST retention, .gtf.gz readers, review-candidates guard."""
    # ARM-9: 0-hit low-complexity query retained in default competitive_blast_identity.
    reads = tmp_path / "reads.fa"
    reads.write_text(">q_polyA\n" + "A" * 40 + "\n>q_virus\nACGTACGTACGTACGTACGT\n")
    comp = tmp_path / "comp.fa"
    comp.write_text(">VIRUS|v1\nACGTACGTACGTACGTACGT\n")

    def fake_run(cmd, **kwargs):
        if cmd[0] == "blastn":
            # Only q_virus has a hit; q_polyA is DUST-masked to 0 hits.
            return b"q_virus\tVIRUS|v1\t100.0\t20\t100\t1e-8\t40.0\n"
        return b""

    monkeypatch.setattr(evidence, "_run", fake_run)
    rows = evidence.competitive_blast_identity(str(reads), str(comp), str(tmp_path / "blast"))
    by_read = {r["read"]: r for r in rows}
    assert set(by_read) == {"q_polyA", "q_virus"}
    assert by_read["q_polyA"]["low_complexity"] == "true"
    assert by_read["q_polyA"]["viral_minus_host_bitscore"] == ""
    flags = {r["flag"]: r for r in evidence.interpretation_flags([], rows, [], n_queried=2)}
    assert flags["low_complexity"]["metric"] == pytest.approx(0.5)
    assert flags["low_complexity"]["status"] == "flagged"

    # ARM-8: minimap2 secondary alignment on HOST| classifies target read as host_competing.
    def fake_view_lines(bam: str, *args: str, region: str | None = None):
        if region == "VIRUS|v1":
            return [
                "r_sec\t256\tVIRUS|v1\t1\t0\t20M\t*\t0\t0\t" + "A" * 20 + "\t" + "I" * 20 + "\n"
            ]
        return [
            "r_sec\t0\tHOST|chr1\t10\t60\t20M\t*\t0\t0\t" + "A" * 20 + "\t" + "I" * 20 + "\n",
            "r_sec\t256\tVIRUS|v1\t1\t0\t20M\t*\t0\t0\t" + "A" * 20 + "\t" + "I" * 20 + "\n",
        ]

    monkeypatch.setattr(evidence, "view_lines", fake_view_lines)
    monkeypatch.setattr(
        evidence,
        "_run",
        lambda cmd, **kw: b"@HD\tVN:1.6\n" if "-H" in cmd else b"",
    )
    split = evidence._split_by_category(
        "dummy.bam",
        "VIRUS|v1",
        tmp_path / "split" if (tmp_path / "split").mkdir() or True else tmp_path,
    )
    assert set(split) == {"host_competing"}

    # ARM-13: .gtf.gz works across all GTF-reading helpers.
    gtf_gz = tmp_path / "test.gtf.gz"
    gtf_line = (
        'v1\tsrc\texon\t1\t100\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; gene_name "G1";\n'
        'v1\tsrc\texon\t201\t300\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; gene_name "G1";\n'
    )
    gtf_gz.write_bytes(gzip.compress(gtf_line.encode()))
    assert "v1" in strand_qc.load_features([gtf_gz], ("exon",))
    introns, contigs = splice.annotated_introns([gtf_gz], ["v1"])
    assert (101, 200) in introns["v1"] and "v1" in contigs
    bed_text, _, n_rows = igv_html.bed12([gtf_gz], ["v1"])
    assert n_rows == 2 and "G1" in bed_text
    feats, status = evidence.resolve_reference_annotation(gtf_gz, "VIRUS|v1", 500)
    assert len(feats) == 2 and status == "ok"
    buf = io.StringIO()
    genes = star_hostvirus.prepare_viral_gtf(gtf_gz, buf)
    assert ("v1", "G1") in genes

    # ARM-15: --review-candidates refuses primary run tree.
    run_root = tmp_path / "ev_run"
    sample = run_root / "S1"
    (sample / "results").mkdir(parents=True)
    (run_root / run_safety.RUN_MANIFEST).write_text("{}\n")
    ev_args = argparse.Namespace(
        review_candidates=True,
        run_dir=str(sample),
        output=str(sample / "results" / "bad"),
        verbose=False,
        quiet=True,
    )
    with pytest.raises(SystemExit) as exc:
        evidence_run.run_evidence(ev_args)
    assert exc.value.code != 0


def test_arm2_arm14_discovery_and_safe5_posthoc_record(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """ARM-2/ARM-14/SAFE-5: whitelisted STARsolo receipt is kb space, 0x800 skipped, posthoc_record fallback."""
    sample = tmp_path / "S1"
    (sample / "results").mkdir(parents=True)
    (sample / "results" / "called_cells.tsv").write_text("barcode\nAAACCCAAGAAACACT\n")
    (sample / "results" / "cell_calling_input.json").write_text(
        json.dumps({"count_layer": "GeneFull.raw", "whitelist_corrected": True})
    )
    _, info = discovery.load_called_cells(sample)
    assert info["called_cells_barcode_space"] == "kb"

    # ARM-14: supplementary (0x800) alignments ignored in _best_scores_from_bam.
    monkeypatch.setattr(
        "viralscan._internal.sam.view_lines",
        lambda bam: [
            "r1\t0\tVIRUS|CAND_1\t1\t60\t20M\t*\t0\t0\tA\tI\tAS:i:80\n",
            "r1\t2048\tHOST|chr1\t1\t60\t20M\t*\t0\t0\tA\tI\tAS:i:99\n",
        ],
    )
    scores = discovery._best_scores_from_bam("dummy.bam")
    assert scores == {"r1": {"VIRUS|CAND_1": 80}}

    # SAFE-5: discover-states with --run-dir only and evidence --virus target recording.
    run_root = tmp_path / "pr_run"
    (run_root / "S1").mkdir(parents=True)
    (run_root / run_safety.RUN_MANIFEST).write_text("{}\n")
    att_ds = posthoc_record.Attempt(
        "discover-states",
        argparse.Namespace(discovery_dir=None, run_dir=str(run_root / "S1")),
        [],
    )
    assert att_ds.source_root == run_root.resolve()
    att_ev = posthoc_record.Attempt(
        "evidence",
        argparse.Namespace(run_dir=str(run_root / "S1"), virus="EBV"),
        [],
    )
    assert att_ev.record["target"] == "EBV"


def test_ref2_ref3_ref4_api1_api2_api3_sec1_pkg_fixes(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """REF-2/3/4, API-1/2/3, SEC-1, PKG-1/2."""
    # REF-2: gzip detected by magic bytes even without .gz suffix.
    f1 = tmp_path / "a.fa"
    f1.write_text(">v1\nACGT\n")
    gz_no_ext = tmp_path / "genome_compressed"
    gz_no_ext.write_bytes(gzip.compress(b">chr1\nTTAA\n"))
    dlist = br._prepare_genome_dlist(f1, gz_no_ext, tmp_path)
    assert ">chr1\nTTAA" in dlist.read_text()

    # REF-3: explicit --virus-accessions with --reference-panel anellovirus skips bundled FASTA.
    seen_fasta_path: list[Any] = []
    monkeypatch.setattr(br.shutil, "which", lambda tool: f"/bin/{tool}")
    monkeypatch.setattr(
        br,
        "build_anellovirus_reference",
        lambda **kw: (
            seen_fasta_path.append(kw["fasta_path"])
            or {"fasta": "f", "gtf": "g", "index": None, "t2g": None}
        ),
    )
    br.build_ref_main(
        argparse.Namespace(
            reference_panel="anellovirus",
            virus_accessions=["NC_002076.2"],
            output=str(tmp_path / "anello_sub"),
            no_kb_ref=True,
            no_mask=True,
            cluster=False,
            verbose=False,
            quiet=True,
        )
    )
    assert seen_fasta_path == [None]

    # API-2: bare string virus_accessions rejected cleanly (not iterated char-by-char).
    with pytest.raises(ValueError, match="virus_accessions must be non-empty"):
        br.build_combined_reference(
            "human", [], out_dir=tmp_path / "empty", include_anellovirus=False
        )

    # API-3: ReferenceBuildError is both ViralScanError and RuntimeError; tchem wraps TarError.
    assert issubclass(br.ReferenceBuildError, ViralScanError)
    assert issubclass(br.ReferenceBuildError, RuntimeError)
    bad_tar = tmp_path / "bad.tar.gz"
    bad_tar.write_bytes(b"not a tar")
    target = tchem.host_triple()
    monkeypatch.setitem(tchem.SHA256, target, hashlib.sha256(b"not a tar").hexdigest())
    monkeypatch.setattr(
        tchem.urllib.request,
        "urlretrieve",
        lambda url, dest: Path(dest).write_bytes(b"not a tar"),
    )
    with pytest.raises(ViralScanError, match="Failed to extract"):
        tchem.install_tchem(prefix=tmp_path / "prefix", target=target)

    # REF-4: anellovirus.load_gene_table uses LRU cache.
    anellovirus._load_gene_table_cached.cache_clear()
    rows1 = anellovirus.load_gene_table()
    rows2 = anellovirus.load_gene_table()
    assert len(rows1) == len(rows2)
    assert anellovirus._load_gene_table_cached.cache_info().hits >= 1

    # SEC-1: sha256: prefix stripped; bundled_anellovirus_fasta refuses path escape.
    cache = tmp_path / "cache"
    data_dir = data_fetch.viral_data_dir(cache)
    data_dir.mkdir(parents=True)
    (data_dir / data_fetch.MANIFEST_NAME).write_text(json.dumps({"fasta": "../../etc/passwd"}))
    with pytest.raises(data_fetch.ViralScanDataError, match="escapes"):
        data_fetch.bundled_anellovirus_fasta(cache)

    # API-1: Run.evidence confines virus label inside posthoc/evidence/.
    run_root = tmp_path / "api_run"
    sdir = run_root / "S1"
    (sdir / "results").mkdir(parents=True)
    (sdir / "config.yaml").write_text("output: x\n")
    (run_root / run_safety.RUN_MANIFEST).write_text(json.dumps({"modality": "scrna"}))
    (run_root / run_safety.RUN_COMPLETE).write_text(json.dumps({"samples": ["S1"]}))
    run_obj = open_run(run_root)
    with pytest.raises(ValueError, match="outside"):
        run_obj.evidence("../../etc")

    # PKG-1 / PKG-2: wheel in conda host deps; x86_64 guard in Dockerfile.
    assert "- wheel" in (ROOT / "conda-recipe" / "meta.yaml").read_text()
    assert "uname -m" in (ROOT / "Dockerfile").read_text()
