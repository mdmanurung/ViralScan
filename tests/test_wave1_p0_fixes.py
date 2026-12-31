"""Regression tests for Wave 1 P0 fixes (CORE-1/5/7, ARM-1/3/7, SCI-2/5/7a)."""

from __future__ import annotations

import gzip
import json
import signal
import subprocess
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from tests._fastq import write_fastq
from viralscan import open_run
from viralscan._internal import bulk, evidence, kb_outputs, star_run, strand, translated
from viralscan._internal.runconfig import RunConfig
from viralscan._internal.scripts import detection, host_filter, hostresponse


def test_core1_starsolo_filter_passes_solo_strand(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """CORE-1: two-step STARsolo must forward --strand (reverse -> Reverse for 10x 5')."""
    write_fastq(tmp_path / "in_R1.fastq.gz", [("kept/1", "A" * 28)])
    write_fastq(tmp_path / "in_R2.fastq.gz", [("kept/2", "ACGT")])
    wl = tmp_path / "wl.txt"
    wl.write_text("AAAAAAAAAAAAAAAA\n", encoding="utf-8")
    seen_cmds: list[list[str]] = []

    def fake_star(cmd, check):
        seen_cmds.append(cmd)
        star_tmp = tmp_path / "star_tmp"
        (star_tmp / "Unmapped.out.mate1").write_text("@kept/2\nACGT\n+\nIIII\n")
        (star_tmp / "Unmapped.out.mate2").write_text(
            "@kept/1\n" + "A" * 28 + "\n+\n" + "I" * 28 + "\n"
        )

    monkeypatch.setattr(host_filter.subprocess, "run", fake_star)
    for vs_strand, expected in [
        ("reverse", "Reverse"),
        ("forward", "Forward"),
        ("unstranded", "Unstranded"),
        (None, "Forward"),
    ]:
        seen_cmds.clear()
        host_filter._starsolo_filter(
            str(tmp_path / "in_R1.fastq.gz"),
            str(tmp_path / "in_R2.fastq.gz"),
            "/host",
            "10xv2",
            str(wl),
            tmp_path,
            str(tmp_path / "R1.fastq.gz"),
            str(tmp_path / "R2.fastq.gz"),
            1,
            "pinned",
            strand=vs_strand,
        )
        cmd = seen_cmds[0]
        assert cmd[cmd.index("--soloStrand") + 1] == expected


def test_core5_zero_pseudoaligned_allowed_for_twostep_and_virus_only(tmp_path: Path) -> None:
    """CORE-5: allow_zero_pseudoaligned + ensure_empty_kb_counts enable clean negative runs."""
    assert kb_outputs.allow_zero_pseudoaligned({"host_index": "/star_host"}) is True
    assert kb_outputs.allow_zero_pseudoaligned({"index": ""}) is False

    from viralscan._internal.virus_identity import write_build_manifest

    idx = tmp_path / "viral.idx"
    idx.write_bytes(b"idx")
    write_build_manifest(idx, host_gene_ids=(), viral_gene_ids=("V1",))
    assert kb_outputs.allow_zero_pseudoaligned({"index": str(idx)}) is True

    combined_idx = tmp_path / "combined.idx"
    combined_idx.write_bytes(b"idx")
    write_build_manifest(combined_idx, host_gene_ids=("H1",), viral_gene_ids=("V1",))
    assert kb_outputs.allow_zero_pseudoaligned({"index": str(combined_idx)}) is False

    t2g = tmp_path / "t2g.txt"
    t2g.write_text("tx1\tG1\tSYM1\ntx2\tG1\tSYM1\ntx3\tG2\tSYM2\n", encoding="utf-8")
    stage = tmp_path / "kb_stage"
    adata_path = kb_outputs.ensure_empty_kb_counts(stage, t2g)
    assert adata_path.is_file() and adata_path.stat().st_size > 0
    adata = ad.read_h5ad(adata_path)
    assert adata.shape == (0, 2)
    assert list(adata.var_names) == ["G1", "G2"]


def test_core7_core6a_arm12_plain_whitelist_strips_gem_and_gunzips(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """CORE-7/CORE-6a/ARM-12: plain_whitelist strips -N suffixes and gunzips everywhere."""
    # Plain with -1/-2 GEM suffixes and duplicates
    gem_plain = tmp_path / "barcodes.tsv"
    gem_plain.write_text(
        "AAACCCAAGAAACACT-1\nAAACCCAAGAAACACT-2\nAAACCCAAGAAACCAT-1\n\n",
        encoding="utf-8",
    )
    norm_plain = star_run.plain_whitelist(str(gem_plain), tmp_path / "work1")
    assert norm_plain is not None and norm_plain != str(gem_plain)
    assert Path(norm_plain).read_text(encoding="utf-8") == "AAACCCAAGAAACACT\nAAACCCAAGAAACCAT\n"

    # Gzipped with -1 GEM suffixes
    gem_gz = tmp_path / "barcodes.tsv.gz"
    with gzip.open(gem_gz, "wt", encoding="utf-8") as fh:
        fh.write("AAACCCAAGAAACACT-1\nAAACCCAAGAAACCAT-1\n")
    norm_gz = star_run.plain_whitelist(str(gem_gz), tmp_path / "work2")
    assert norm_gz is not None and not norm_gz.endswith(".gz")
    assert Path(norm_gz).read_text(encoding="utf-8") == "AAACCCAAGAAACACT\nAAACCCAAGAAACCAT\n"

    # Clean plain file returns unchanged without copying
    clean = tmp_path / "clean.txt"
    clean.write_text("AAACCCAAGAAACACT\nAAACCCAAGAAACCAT\n", encoding="utf-8")
    assert star_run.plain_whitelist(str(clean), tmp_path / "work3") == str(clean)

    # CORE-6a: strand._kb_pilot normalizes .gz/-1 whitelist before calling kb count
    pilot_cmds: list[list[str]] = []

    def fake_run_in_group(cmd, **kwargs):
        pilot_cmds.append(cmd)
        out = Path(cmd[cmd.index("-o") + 1])
        out.mkdir(parents=True, exist_ok=True)
        (out / "run_info.json").write_text(json.dumps({"p_pseudoaligned": 50.0}))

    monkeypatch.setattr(strand, "run_in_group", fake_run_in_group)
    pilot_out = tmp_path / "pilot" / "forward"
    strand._kb_pilot(
        "forward",
        tmp_path / "r1.fq",
        tmp_path / "r2.fq",
        pilot_out,
        "idx",
        "t2g",
        "10xv3",
        str(gem_gz),
        1,
    )
    wl_arg = pilot_cmds[0][pilot_cmds[0].index("-w") + 1]
    assert not wl_arg.endswith(".gz")
    assert Path(wl_arg).read_text(encoding="utf-8") == "AAACCCAAGAAACACT\nAAACCCAAGAAACCAT\n"

    # ARM-12: translated.count_translated normalizes .gz/-1 whitelist before calling kb count
    tr_cmds: list[list[str]] = []
    monkeypatch.setattr(translated, "_kb", lambda: "kb")
    monkeypatch.setattr(translated, "_run_kb", lambda cmd: tr_cmds.append(cmd))
    translated.count_translated(
        "r1.fq",
        "r2.fq",
        "10xv3",
        str(gem_gz),
        tmp_path / "idx",
        tmp_path / "t2g",
        tmp_path / "tr_out",
        1,
    )
    tr_wl = tr_cmds[0][tr_cmds[0].index("-w") + 1]
    assert not tr_wl.endswith(".gz")
    assert Path(tr_wl).read_text(encoding="utf-8") == "AAACCCAAGAAACACT\nAAACCCAAGAAACCAT\n"


def test_arm1_run_star_recovers_on_negative_sigsegv(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """ARM-1: subprocess.run sets returncode=-SIGSEGV (-11) on direct ELF segfaults."""
    calls: list[list[str]] = []

    def fake_run(cmd, check):
        calls.append(list(cmd))
        if len(calls) == 1:
            raise subprocess.CalledProcessError(-signal.SIGSEGV, cmd)
        (tmp_path / "Log.final.out").write_text(
            "Uniquely mapped reads number |\t0\nNumber of reads mapped to multiple loci |\t0\n",
            encoding="utf-8",
        )

    monkeypatch.setattr(star_run.subprocess, "run", fake_run)
    star_run.run_star(["STAR", "--soloCBwhitelist", "None"], tmp_path, cb_len=12)
    assert len(calls) == 2
    assert (tmp_path / "star139_fallback.txt").is_file()


def test_sci2_sensitivity_host_depth_twostep_and_nomultimap() -> None:
    """SCI-2: two-step host_cells totals and --no-multimapping viral_gene_ids drive LOD95 depth."""
    # Two-step virus-only matrix: adata.X has only viral UMIs, while STARsolo has 200k host UMIs
    adata_vo = ad.AnnData(
        X=sp.csr_matrix(np.array([[10.0], [5.0]], dtype=np.float32)),
        obs=pd.DataFrame(index=["C1", "C2"]),
        var=pd.DataFrame({"is_viral": [True]}, index=["V_GENE1"]),
    )
    adata_vo.uns["index_kind"] = "virus_only"
    host_cells = {
        "called": {"C1", "C3"},  # C3 absent from viral matrix!
        "host_totals": {"C1": 100_000.0, "C2": 50.0, "C3": 150_000.0},
    }
    depth = detection._sensitivity_host_depth(
        adata_vo, called_mask=np.array([True, False]), host_cells=host_cells
    )
    assert depth == pytest.approx(250_000.0)
    assert detection._depth_na_reason(adata_vo, host_cells=host_cells) is None

    recs = detection.build_sensitivity_records(
        adata_vo,
        {},
        RunConfig(),
        depth=depth,
        index_viruses=["V"],
        host_cells=host_cells,
    )
    assert recs[0].depth_na_reason is None
    assert np.isfinite(recs[0].lod95_per_10k)

    # Single-step --no-multimapping: adata.var lacks roles/is_viral; viral_gene_ids isolates host
    adata_nomm = ad.AnnData(
        X=sp.csr_matrix(np.array([[1000.0, 200.0], [500.0, 50.0]], dtype=np.float32)),
        obs=pd.DataFrame(index=["C1", "EMPTY1"]),
        var=pd.DataFrame(index=["ENSG00001", "V_GENE1"]),
    )
    adata_nomm.uns["index_kind"] = "combined"
    nomm_depth = detection._sensitivity_host_depth(
        adata_nomm,
        called_mask=np.array([True, False]),
        viral_gene_ids={"V_GENE1"},
    )
    assert nomm_depth == pytest.approx(1000.0)


def test_sci5_permute_group_refuses_partial_tie_unequal_donors() -> None:
    """SCI-5: singleton-size donors must never stay unpermuted with true labels."""
    # g0 (4 cells) and g1 (4 cells) tie in size, while g2 (6 cells) is unique!
    groups = np.array(["g0"] * 4 + ["g1"] * 4 + ["g2"] * 6)
    y = np.array([1, 1, 0, 0, 0, 0, 1, 1, 1, 1, 1, 0, 0, 0])
    ids = np.array([f"c{i:02d}" for i in range(len(y))])
    yp, why = hostresponse.permute_labels(y, ids, groups, unit="group", seed=7)
    assert yp is None
    assert why == "no_exchangeable_groups"


def test_sci7a_coinfection_prefers_host_called_cells_on_twostep_run(tmp_path: Path) -> None:
    """SCI-7a: Run.coinfection() must use host_called_cells.tsv (all host cells), not called_cells.tsv."""
    sample_dir = tmp_path / "s1"
    res = sample_dir / "results"
    res.mkdir(parents=True)
    (sample_dir / "config.yaml").write_text("output: x\n", encoding="utf-8")
    (tmp_path / "run_manifest.json").write_text(
        json.dumps({"schema_version": "3.0.0", "modality": "scrna"}), encoding="utf-8"
    )
    (tmp_path / "run_complete.json").write_text("{}", encoding="utf-8")
    # Viral matrix only had 3 barcodes, while STARsolo called 100 host cells
    (res / "called_cells.tsv").write_text("barcode\nC01\nC02\nC03\n", encoding="utf-8")
    (res / "host_called_cells.tsv").write_text(
        "barcode\n" + "\n".join(f"C{i:03d}" for i in range(1, 101)) + "\n", encoding="utf-8"
    )
    pd.DataFrame(
        [
            {
                "virus_name": "Epstein-Barr virus",
                "role": "virus",
                "detected": True,
                "n_called_cells": 100,
                "sibling_crossmap_note": "",
            },
            {
                "virus_name": "Human herpesvirus 8",
                "role": "virus",
                "detected": True,
                "n_called_cells": 100,
                "sibling_crossmap_note": "",
            },
        ]
    ).to_csv(res / "viral_summary.tsv", sep="\t", index=False)
    pd.DataFrame(
        [
            {
                "barcode": "C01",
                "virus_name": "Epstein-Barr virus",
                "viral_molecules_total_est": 5.0,
                "is_called_cell": True,
            },
            {
                "barcode": "C02",
                "virus_name": "Human herpesvirus 8",
                "viral_molecules_total_est": 5.0,
                "is_called_cell": True,
            },
            {
                "barcode": "C03",
                "virus_name": "Epstein-Barr virus",
                "viral_molecules_total_est": 5.0,
                "is_called_cell": True,
            },
            {
                "barcode": "C03",
                "virus_name": "Human herpesvirus 8",
                "viral_molecules_total_est": 5.0,
                "is_called_cell": True,
            },
        ]
    ).to_csv(res / "per_cell_viral.tsv", sep="\t", index=False)

    pairs = open_run(tmp_path).coinfection()
    assert len(pairs) == 1
    assert int(pairs.iloc[0]["n_total"]) == 100


def test_arm3_default_competitive_blast_scales_max_target_seqs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """ARM-3: default multi_class=False must set -max_target_seqs to full subject count."""
    reads = tmp_path / "reads.fa"
    reads.write_text(">q1\nACGTACGTACGTACGTACGT\n", encoding="utf-8")
    comp = tmp_path / "comp.fa"
    comp.write_text(
        "".join(f">HOST|h{i}\nACGTACGTACGTACGTACGT\n" for i in range(45))
        + ">VIRUS|v1\nACGTACGTACGTACGTACGT\n",
        encoding="utf-8",
    )
    cmds: list[list[str]] = []

    def fake_run(cmd, **kwargs):
        cmds.append(list(cmd))
        if cmd[0] == "blastn":
            return b"q1\tVIRUS|v1\t100.0\t20\t100\t1e-8\t40.0\n"
        return b""

    monkeypatch.setattr(evidence, "_run", fake_run)
    rows = evidence.competitive_blast_identity(str(reads), str(comp), str(tmp_path / "blast"))
    blast_cmd = next(c for c in cmds if c[0] == "blastn")
    assert blast_cmd[blast_cmd.index("-max_target_seqs") + 1] == "46"
    assert len(rows) == 1 and rows[0]["top_viral_hit"] == "VIRUS|v1"


def test_arm7_bulk_samtools_depth_uses_uncapped_d0_and_streaming() -> None:
    """ARM-7: Stage 2 bulk evidence streams samtools view and runs samtools depth -d 0."""
    src = Path(bulk.__file__).read_text(encoding="utf-8")
    assert '["samtools", "depth", "-d", "0", str(bam_path)]' in src
    assert '["samtools", "view", str(bam_path)]' in src
