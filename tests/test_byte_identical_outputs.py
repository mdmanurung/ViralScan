"""Byte-identical output regression suite across ViralScan's core, science, and evidence modules.

Every expected SHA-256 digest below was recorded directly on the unmodified pre-refactor
baseline (commit ``38ab2e59``). Any change to column order, numeric formatting, JSON key
ordering, line endings (``\\n`` vs ``\\r\\n``), sparse matrix entries, CLI flag/default/help
tables, or diagnostic rows causes an immediate test failure.
"""

from __future__ import annotations

import datetime as dt
import hashlib
import json
import sys
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from viralscan._internal import (
    bulk,
    coinfection,
    discovery,
    enrichment,
    evidence,
    gene_programs,
    manifest_io,
    menu,
    multimapping,
    read_support,
    splice,
    star_hostvirus,
)
from viralscan._internal.cli import parsers
from viralscan._internal.runconfig import RunConfig
from viralscan._internal.scripts import build_reference, detection, hostresponse
from viralscan._internal.virus_identity import GeneIdentity, VirusIdentityTable

ROOT = Path(__file__).resolve().parents[1]


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_json(obj: Any) -> str:
    text = json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=True)
    return _sha256_bytes(text.encode("utf-8"))


def _sha256_csr(mat: sparse.spmatrix) -> str:
    csr = sparse.csr_matrix(mat)
    csr.sort_indices()
    h = hashlib.sha256()
    h.update(f"{csr.shape}:{csr.dtype}".encode())
    h.update(csr.indptr.astype(np.int64).tobytes())
    h.update(csr.indices.astype(np.int64).tobytes())
    h.update(csr.data.astype(np.float64).tobytes())
    return h.hexdigest()


def _df_to_stable_tsv(df: pd.DataFrame, decimals: int) -> str:
    """Serialize float columns at fixed precision so cross-BLAS/L-BFGS ULP noise stays deterministic."""
    out = df.copy()
    for col in out.select_dtypes(include=[np.floating]).columns:
        vals = np.round(out[col].to_numpy(dtype=np.float64), decimals)
        out[col] = np.where(vals == 0.0, 0.0, vals)
    return out.to_csv(sep="\t", index=False, float_format=f"%.{decimals}f")


# ── Deterministic builders (one per refactored slice) ────────────────────────


def _build_cli_and_parsers_digests() -> dict[str, str]:
    sys.path.insert(0, str(ROOT / "scripts"))
    try:
        import gen_cli_reference
    finally:
        if str(ROOT / "scripts") in sys.path:
            sys.path.remove(str(ROOT / "scripts"))

    current_doc = gen_cli_reference.DOC.read_text(encoding="utf-8")
    rendered = gen_cli_reference.render(current_doc, gen_cli_reference.tables())

    parsed = menu.build_parser().parse_args(
        [
            "run",
            "--r1",
            "r1.fq.gz",
            "--r2",
            "r2.fq.gz",
            "-i",
            "idx.idx",
            "-t",
            "t2g.txt",
            "-o",
            "out_dir",
            "-x",
            "10xv3",
        ]
    )
    ns_dict = {k: v for k, v in sorted(vars(parsed).items()) if not callable(v)}
    opts = menu._run_config_options(parsed, "out_dir", "idx.idx", "t2g.txt", "r1.fq.gz", "r2.fq.gz")
    return {
        "cli_reference_md": _sha256_bytes(rendered.encode("utf-8")),
        "removed_no_effect": _sha256_json(parsers.REMOVED_NO_EFFECT),
        "run_parser_defaults": _sha256_json(ns_dict),
        "menu_run_config_options": _sha256_json(opts),
    }


def _build_detection_digests(tmp_path: Path) -> dict[str, str]:
    virus_stats = {
        "Human betaherpesvirus 6B": {
            "viral_molecules_total_est": 42.5,
            "infected_called_cells": 3,
            "n_called_cells": 100,
            "pct_infected_called": 3.0,
            "infected_comparable": 3,
            "n_comparable_cells": 90,
            "pct_infected_comparable": 3.3333,
            "infected_barcodes": 4,
            "n_barcodes": 200,
            "pct_infected_barcodes": 2.0,
            "infected_subthreshold_called": 1,
            "infected_subthreshold_barcodes": 2,
            "called_cell_gate_pass": True,
            "mean_umi_in_infected": 14.1667,
            "median_umi_in_infected": 10.0,
            "max_umi_in_cell": 25.0,
            "n_genes_detected": 4,
            "n_genes_indexed": 97,
            "unique_molecules": 40.0,
            "unique_gene_count": 4,
            "multimap_allocated_molecules": 2.5,
            "multimap_fraction": 0.0588,
            "host_viral_ambiguous_molecules": 0.0,
            "host_viral_allocated_molecules": 0.0,
            "host_viral_selected_molecules": 0.0,
            "host_viral_ambiguous_fraction": 0.0,
            "unique_ratio": 0.9412,
            "confidence_tier": "Tier 1",
            "detected": True,
            "viral_molecules_per_10k_est": 425.0,
            "ambient_assessment": "not_ambient",
            "ambient_basis": "empty_droplet_rate",
            "soup_tail_p_cells": 0.0001,
        },
        "Human alphaherpesvirus 1": {
            "viral_molecules_total_est": 5.0,
            "infected_called_cells": 1,
            "n_called_cells": 100,
            "pct_infected_called": 1.0,
            "infected_comparable": 1,
            "n_comparable_cells": 90,
            "pct_infected_comparable": 1.1111,
            "infected_barcodes": 1,
            "n_barcodes": 200,
            "pct_infected_barcodes": 0.5,
            "infected_subthreshold_called": 0,
            "infected_subthreshold_barcodes": 0,
            "called_cell_gate_pass": True,
            "mean_umi_in_infected": 5.0,
            "median_umi_in_infected": 5.0,
            "max_umi_in_cell": 5.0,
            "n_genes_detected": 1,
            "n_genes_indexed": 74,
            "unique_molecules": 5.0,
            "unique_gene_count": 1,
            "multimap_allocated_molecules": 0.0,
            "multimap_fraction": 0.0,
            "host_viral_ambiguous_molecules": 0.0,
            "host_viral_allocated_molecules": 0.0,
            "host_viral_selected_molecules": 0.0,
            "host_viral_ambiguous_fraction": 0.0,
            "unique_ratio": 1.0,
            "confidence_tier": "Tier 2",
            "detected": True,
            "viral_molecules_per_10k_est": 50.0,
            "ambient_assessment": "not_assessed",
            "ambient_basis": "no_empty_droplets",
            "soup_tail_p_cells": "",
        },
    }
    per_cell_df = pd.DataFrame(
        [
            {
                "barcode": "AAAC-1",
                "virus_name": "Human betaherpesvirus 6B",
                "viral_molecules": 25.0,
            },
            {
                "barcode": "AAAG-1",
                "virus_name": "Human betaherpesvirus 6B",
                "viral_molecules": 10.0,
            },
            {"barcode": "AAAT-1", "virus_name": "Human alphaherpesvirus 1", "viral_molecules": 5.0},
        ]
    )
    anello = (
        {
            "Torque teno virus 1": {
                "anello_star_reads": "18",
                "anello_star_molecules": "12",
                "anello_star_cells": "4",
                "anello_star_accessions": "1",
                "anello_star_top_accession": "NC_002076.2",
                "anello_star_mean_identity": "0.91",
                "anello_star_max_span_bp": "610",
                "anello_star_median_span_bp": "420",
            }
        },
        {"Torque teno virus 1"},
        "ran",
    )
    out = tmp_path / "det"
    detection.write_tsv_outputs(virus_stats, per_cell_df, str(out), anello=anello)

    X = sparse.csr_matrix([[10.0, 2.0, 5.0], [20.0, 0.0, 1.0], [5.0, 1.0, 0.0]])
    adata = ad.AnnData(
        X=X,
        obs=pd.DataFrame(index=["AA-1", "BB-1", "CC-1"]),
        var=pd.DataFrame({"gene_role": ["host", "viral", "host"]}, index=["H1", "V1", "H2"]),
    )
    adata_norole = ad.AnnData(
        X=X,
        obs=pd.DataFrame(index=["AA-1", "BB-1", "CC-1"]),
        var=pd.DataFrame(index=["H1", "V1", "H2"]),
    )
    mask = np.array([True, False, True])
    depths = {
        "role_mask": detection._sensitivity_host_depth(adata, called_mask=mask),
        "role_nomask": detection._sensitivity_host_depth(adata, called_mask=None),
        "norole_mask": detection._sensitivity_host_depth(adata_norole, called_mask=mask),
        "norole_nomask": detection._sensitivity_host_depth(adata_norole, called_mask=None),
        "empty_mask": detection._sensitivity_host_depth(adata, called_mask=np.zeros(3, dtype=bool)),
    }
    return {
        "viral_summary_tsv": _sha256_bytes((out / "results" / "viral_summary.tsv").read_bytes()),
        "viral_summary_core_tsv": _sha256_bytes(
            (out / "results" / "viral_summary_core.tsv").read_bytes()
        ),
        "per_cell_viral_tsv": _sha256_bytes((out / "results" / "per_cell_viral.tsv").read_bytes()),
        "sensitivity_host_depth": _sha256_json(depths),
    }


def _build_bulk_digests(tmp_path: Path) -> dict[str, str]:
    table = VirusIdentityTable(
        genes=(
            GeneIdentity(
                gene_id="ENSG000001",
                genome_accession="",
                status="host",
                viral=False,
                role="host",
            ),
            GeneIdentity(
                gene_id="SARS2_N",
                genome_accession="NC_045512.2",
                status="catalogued",
                viral=True,
                virus_key="taxid:2697049",
                virus_name="Severe acute respiratory syndrome coronavirus 2",
                taxid="2697049",
                family="Coronaviridae",
                genus="Betacoronavirus",
                species="Severe acute respiratory syndrome-related coronavirus",
            ),
            GeneIdentity(
                gene_id="SARS2_S",
                genome_accession="NC_045512.2",
                status="catalogued",
                viral=True,
                virus_key="taxid:2697049",
                virus_name="Severe acute respiratory syndrome coronavirus 2",
                taxid="2697049",
                family="Coronaviridae",
                genus="Betacoronavirus",
                species="Severe acute respiratory syndrome-related coronavirus",
            ),
        )
    )
    summary_rows, gene_rows, sens_rows = bulk.compute_bulk_virus_tables(
        sample_name="S1",
        gene_counts={"ENSG000001": 100000.0, "SARS2_N": 120.0, "SARS2_S": 35.0},
        gene_tpm={"ENSG000001": 999000.0, "SARS2_N": 750.0, "SARS2_S": 250.0},
        identity_table=table,
        n_pseudoaligned=100155,
        min_counts=10.0,
        min_genes=2,
        min_rpm=1.0,
    )
    html_path = tmp_path / "bulk_report.html"
    sample = bulk.BulkSample(name="S1", r1="s1_R1.fq.gz", r2="s1_R2.fq.gz")
    bulk._write_report_html(
        html_path,
        sample=sample,
        run_info={
            "n_processed": 120000,
            "n_pseudoaligned": 100155,
            "p_pseudoaligned": 83.46,
            "kallisto_version": "0.51.1",
        },
        summary_rows=summary_rows,
        gene_rows=gene_rows,
        min_counts=10.0,
        min_genes=2,
        min_rpm=1.0,
    )
    return {
        "bulk_tables": _sha256_json(
            {"summary": summary_rows, "genes": gene_rows, "sensitivity": sens_rows}
        ),
        "bulk_report_html": _sha256_bytes(html_path.read_bytes()),
    }


def _build_multimapping_digests() -> dict[str, str]:
    # 3 cells, 5 genes: 0,1 = host; 2,3 = viral sibling group A; 4 = viral B
    barcode_to_idx = {"AAAA": 0, "CCCC": 1, "GGGG": 2}
    gene_names = ["HOST1", "HOST2", "V1_A", "V2_A", "V3_B"]
    viral_gene_indices = {2, 3, 4}
    sibling_groups = {2: "sibA", 3: "sibA"}
    ec_map = {
        0: [0],  # unique host
        1: [2],  # unique viral 2
        2: [3],  # unique viral 3
        3: [2, 3],  # sibling viral ambiguous
        4: [0, 2],  # host-viral ambiguous
        5: [2, 4],  # cross-virus ambiguous
    }
    records = [
        ("AAAA", "U01", 0, 1),
        ("AAAA", "U02", 1, 1),
        ("AAAA", "U03", 1, 1),
        ("AAAA", "U04", 1, 1),
        ("AAAA", "U05", 2, 1),
        ("AAAA", "U06", 3, 1),
        ("AAAA", "U07", 3, 1),
        ("AAAA", "U08", 4, 1),
        ("AAAA", "U09", 5, 1),
        ("CCCC", "U01", 0, 1),
        ("CCCC", "U02", 2, 1),
        ("CCCC", "U03", 2, 1),
        ("CCCC", "U04", 3, 1),
        ("CCCC", "U05", 4, 1),
        ("GGGG", "U01", 0, 1),
        ("GGGG", "U02", 5, 1),
    ]
    bus_df = pd.DataFrame(records, columns=["barcode", "umi", "ec", "count"])
    out: dict[str, str] = {}
    last_viral_keys = None
    for method in (
        "equal",
        "host-conservative",
        "unique-weighted",
        "sibling-weighted",
        "em-cell",
        "host-conservative-em-cell-af",
    ):
        res = multimapping.build_multimap_layers(
            bus_df,
            barcode_to_idx=barcode_to_idx,
            ec_map=ec_map,
            n_cells=len(barcode_to_idx),
            n_genes=len(gene_names),
            viral_gene_indices=viral_gene_indices,
            original_counts=None,
            method=method,
            sibling_groups=sibling_groups,
            gene_names=gene_names,
        )
        last_viral_keys = res.viral_molecule_keys
        layer_hashes = {
            name: _sha256_csr(val)
            for name, val in sorted(vars(res).items())
            if sparse.issparse(val)
        }
        out[f"mm_{method}"] = _sha256_json(
            {
                "layers": layer_hashes,
                "hv_ambig": res.host_virus_ambiguous_molecules,
            }
        )
    assert last_viral_keys is not None
    vg_unique, vg_compat, vg_host = multimapping.viral_group_matrices(
        last_viral_keys,
        {2: 0, 3: 0, 4: 1},
        n_cells=len(barcode_to_idx),
        n_groups=2,
    )
    out["viral_group_matrices"] = _sha256_json(
        {
            "unique": _sha256_csr(vg_unique),
            "compatible": _sha256_csr(vg_compat),
            "host": _sha256_csr(vg_host),
        }
    )
    return out


def _build_gene_programs_digests() -> dict[str, str]:
    markers = [
        gene_programs.Marker(
            var_name="EBNA1",
            programme="latent",
            overlap_group="g_ebna1",
            non_overlapping=True,
            has_cds=True,
            kinetic_class="latent",
            induced_in_lytic=False,
        ),
        gene_programs.Marker(
            var_name="BZLF1",
            programme="productive",
            overlap_group="g_bzlf1",
            non_overlapping=True,
            has_cds=True,
            kinetic_class="immediate_early",
            induced_in_lytic=False,
        ),
        gene_programs.Marker(
            var_name="BLLF1",
            programme="productive",
            overlap_group="g_bllf1",
            non_overlapping=True,
            has_cds=True,
            kinetic_class="late",
            induced_in_lytic=False,
        ),
    ]
    unique_m = sparse.csr_matrix(
        [[5.0, 0.0, 0.0], [1.0, 4.0, 3.0], [0.0, 2.0, 0.0], [0.0, 0.0, 0.0]]
    )
    sel_m = sparse.csr_matrix([[5.0, 1.0, 0.0], [1.0, 4.0, 3.0], [0.0, 2.0, 1.0], [0.0, 0.0, 0.0]])
    veto = gene_programs.VetoSetting(rule="betabinomial", mean=0.05, rho=0.02)
    calls = gene_programs.call_cell_programme(
        unique_m,
        markers,
        selected_matrix=sel_m,
        min_breadth=2,
        latency_observable=True,
        latent_min_breadth=1,
        absence_assessable=True,
        reactivating_applicable=True,
        mixed_veto=veto,
        virus_totals=np.array([10.0, 100.0, 5.0, 1.0]),
        selected_virus_totals=np.array([11.0, 100.0, 6.0, 1.0]),
    )
    cat = gene_programs.load_catalogue()
    cells_df = pd.DataFrame(
        [
            {
                "barcode": f"C{i}",
                "virus_name": "Human gammaherpesvirus 4",
                "state": c["state"],
                "selected_state": c["selected_state"],
                "productive_breadth": c["productive_breadth"],
                "latent_breadth": c["latent_breadth"],
            }
            for i, c in enumerate(calls)
        ]
    )
    summary = gene_programs.summarise_programs(
        cells_df,
        cat,
        viruses=["Human gammaherpesvirus 4", "Unmodelled virus"],
    )
    return {
        "gp_calls": _sha256_json(calls),
        "gp_summary_tsv": _sha256_bytes(summary.to_csv(sep="\t", index=False).encode("utf-8")),
    }


def _build_hostresponse_digests() -> dict[str, str]:
    rng = np.random.default_rng(20261231)
    n_cells, n_genes = 80, 16
    X = np.abs(rng.normal(0.5, 0.5, size=(n_cells, n_genes))).astype(np.float32)
    y = np.array([1] * 25 + [0] * (n_cells - 25), dtype=int)
    X[:25, :3] += 1.5
    depth = rng.uniform(500.0, 5000.0, size=n_cells).astype(np.float32)
    depth[:25] *= 1.4
    pos_idx = np.where(y == 1)[0]
    neg_idx = np.where(y == 0)[0]
    seeds = [1, 2, 3, 4]
    genes = [f"G{i}" for i in range(n_genes)]

    d_auc = hostresponse._depth_alone_auc(pos_idx, neg_idx, depth, seeds)
    p_auc = hostresponse._panel_depth_adjusted_auc(pos_idx, neg_idx, X[:, :3], depth, seeds)
    w_hvg, res_hvg = hostresponse._run_l2_regression(
        X, y.astype(bool), depth, seeds, genes, use_hvg=True
    )
    w_nohvg, res_nohvg = hostresponse._run_l2_regression(
        X, y.astype(bool), depth, seeds, genes, use_hvg=False
    )
    # Include one zero-variance gene column to exercise the NaN row branch.
    X_ev = X[:, :4].copy()
    X_ev[:, 2] = 0.0
    ev = hostresponse._per_gene_evalues(X_ev, ["G0", "G1", "G_CONST", "G3"], y, depth)
    fdr = hostresponse._bh_fdr([0.001, 0.04, np.nan, 0.25]).tolist()

    # LogisticRegression(solver="lbfgs") weights/pinv differ by ~1e-7..1e-14 (and up to ~4.3e-5
    # on single-fold float32 weight_sd) across OpenBLAS/Accelerate/sklearn versions; round float
    # columns to well inside cross-BLAS tolerances while keeping schema, row order, and flags exact.
    return {
        "hr_depth_auc": _sha256_json({"depth": d_auc, "panel": p_auc}),
        "hr_l2_hvg": _sha256_json(
            {
                "metrics": res_hvg,
                "weights": _df_to_stable_tsv(w_hvg, 2) if w_hvg is not None else "",
            }
        ),
        "hr_l2_nohvg": _sha256_json(
            {
                "metrics": res_nohvg,
                "weights": _df_to_stable_tsv(w_nohvg, 2) if w_nohvg is not None else "",
            }
        ),
        "hr_evalues": _sha256_json({"ev": _df_to_stable_tsv(ev, 4), "fdr": fdr}),
    }


def _build_evidence_digests() -> dict[str, str]:
    header = "@HD\tVN:1.6\n@SQ\tSN:VIRUS|V1\tLN:1000\n@SQ\tSN:HOST|chr1\tLN:5000\n"
    seq1 = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT"
    seq2 = "TGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAA"
    sam_lines = [
        f"AAAC_UUUU_1\t0\tVIRUS|V1\t100\t60\t60M\t*\t0\t0\t{seq1}\t{'I' * 60}\tAS:i:120\tNM:i:0",
        f"AAAC_UUUU_1\t256\tHOST|chr1\t500\t0\t60M\t*\t0\t0\t{seq1}\t{'I' * 60}\tAS:i:80\tNM:i:5",
        f"AAAG_VVVV_2\t16\tVIRUS|V1\t200\t60\t60M\t*\t0\t0\t{seq2}\t{'I' * 60}\tAS:i:110\tNM:i:1",
    ]
    sam_text = "\n".join(sam_lines) + "\n"
    depth_text = "\n".join(f"VIRUS|V1\t{p}\t1" for p in range(100, 160)) + "\n"
    lineage_rows = [
        {"cb": "AAAC", "ub": "UUUU", "read_number": 1},
        {"cb": "AAAG", "ub": "VVVV", "read_number": 2},
        {"cb": "AAAT", "ub": "WWWW", "read_number": 3},
    ]
    qc = evidence._alignment_qc_from_text(header, sam_text, depth_text)
    pc_qc = evidence._per_cell_qc_from_text(sam_text)
    comp = evidence.molecule_competition_rows(sam_text, lineage_rows)
    flags = evidence.interpretation_flags(
        qc,
        [
            {
                "query_id": "AAAC_UUUU_1",
                "classification": "target_virus",
                "pident": "100.0",
            },
            {
                "query_id": "AAAG_VVVV_2",
                "classification": "no_hit",
                "pident": "",
            },
        ],
        lineage_rows,
        ambient={
            "ambient_assessment": "not_ambient",
            "ambient_basis": "empty_droplet_rate",
            "soup_tail_p_cells": 0.001,
        },
        n_queried=2,
    )
    return {
        "evidence_qc": _sha256_json({"qc": qc, "per_cell_qc": pc_qc}),
        "evidence_competition": _sha256_json(comp),
        "evidence_flags": _sha256_json(flags),
    }


def _build_discovery_digests(tmp_path: Path) -> dict[str, str]:
    import gzip

    sample_dir = tmp_path / "disc_sample"
    disc_dir = tmp_path / "disc_out"
    (sample_dir / "results").mkdir(parents=True)
    disc_dir.mkdir(parents=True)

    # Minimal taxonomy tree: root(1) -> family(100) -> genus(200) -> species(300) -> strain(301)
    (disc_dir / discovery.TAXONOMY_TSV).write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tR\troot\n"
        "100\t1\tF\tHerpesviridae\n"
        "200\t100\tG\tRoseolovirus\n"
        "300\t200\tS\tHHV6B\n"
        "301\t300\tS1\tHHV6B_Z29\n",
        encoding="utf-8",
    )
    (disc_dir / discovery.CANDIDATES_TSV).write_text("taxid\n300\n", encoding="utf-8")
    from viralscan._internal.scripts.cellcalling import CALLED_CELLS_TSV

    called_path = sample_dir / CALLED_CELLS_TSV
    called_path.parent.mkdir(parents=True, exist_ok=True)
    called_path.write_text("barcode\nAAAC\nAAAG\n", encoding="utf-8")
    (called_path.parent / "cell_calling_input.json").write_text(
        json.dumps({"method": "emptydrops"}), encoding="utf-8"
    )
    with gzip.open(disc_dir / discovery.UMI_GROUPS_TSV, "wt", encoding="utf-8", newline="") as fh:
        fh.write(
            "corrected_cb\tumi\tgroup_class\tresolved_taxid\n"
            "AAAC\tU1\tresolved\t300\n"
            "AAAC\tU2\tresolved\t300\n"
        )
    ident = VirusIdentityTable(
        genes=(
            GeneIdentity(
                gene_id="HHV6B_U1",
                genome_accession="NC_000898.1",
                status="catalogued",
                viral=True,
                virus_key="taxid:300",
                virus_name="HHV6B",
                taxid="300",
                family="Herpesviridae",
                genus="Roseolovirus",
                species="HHV6B",
            ),
        )
    )
    ident.write_tsv(sample_dir / "results" / "virus_identity.tsv")
    mol_path = sample_dir / discovery.MOLECULE_ASSIGNMENTS
    mol_path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(mol_path, "wt", encoding="utf-8", newline="") as fh:
        fh.write(
            "barcode\tumi\tgenes\nAAAC\tU1\tHHV6B_U1\nAAAC\tU2\tHHV6B_U1\nAAAG\tU3\tHHV6B_U1\n"
        )

    kb_ev = discovery.build_kb_evidence(disc_dir, sample_dir)

    # Also test collapse_rank
    ct = ad.AnnData(
        X=sparse.csr_matrix([[2.0, 1.0], [0.0, 3.0]]),
        obs=pd.DataFrame(index=["AAAC", "AAAG"]),
        var=pd.DataFrame(index=["301", "100"]),
    )
    ct.write_h5ad(disc_dir / discovery.CELL_TAXON_H5AD)
    collapsed_path = discovery.collapse_rank(disc_dir, "species")
    collapsed = ad.read_h5ad(collapsed_path)
    return {
        "discovery_kb_evidence_tsv": _sha256_bytes(kb_ev.read_bytes()),
        "discovery_collapse_species": _sha256_json(
            {
                "csr": _sha256_csr(collapsed.X),
                "var_names": list(collapsed.var_names),
                "var": collapsed.var.to_csv(sep="\t"),
            }
        ),
    }


def _build_reference_and_prep_digests(tmp_path: Path) -> dict[str, str]:
    # 1. build_reference.write_reconciliation_report (CRLF)
    rec = build_reference.Reconciliation(
        rows=[
            {
                "accession": "NC_000001.1",
                "family": "Testviridae",
                "species": "Test virus",
                "status": "intentional",
                "reason": "duplicate",
            }
        ],
        intentional=["NC_000001.1"],
        unexplained=[],
        stale_exclusions=[],
        uncatalogued=[],
    )
    rec_path = tmp_path / "catalogued_not_indexed.tsv"
    build_reference.write_reconciliation_report(rec, rec_path)

    # 2. star_hostvirus.write_summary (CRLF) & write_index_manifest (fixed now)
    star_rows = [
        {
            "accession": "NC_000898.1",
            "star_reads_primary": 10,
            "star_reads_any": 12,
            "star_molecules": 8,
            "star_host_competing": 1,
            "star_other_virus": 0,
        }
    ]
    star_tsv = tmp_path / "star_summary.tsv"
    star_hostvirus.write_summary(star_rows, star_tsv)

    in_dir = tmp_path / "star_in"
    in_dir.mkdir()
    inputs = {}
    for k in ("host_fasta", "host_gtf", "viral_fasta", "viral_gtf"):
        p = in_dir / f"{k}.txt"
        p.write_text(f"payload-{k}\n", encoding="utf-8")
        inputs[k] = p
    idx_dir = tmp_path / "star_idx"
    idx_dir.mkdir()
    manifest_p = star_hostvirus.write_index_manifest(
        idx_dir,
        inputs=inputs,
        contigs={"host": 1, "virus": 2},
        cmd=["STAR", "--runMode", "genomeGenerate"],
        version="2.7.11b",
        threads=2,
        ram_bytes=1024,
        now=dt.datetime(2026, 12, 31, 12, 0, 0, tzinfo=dt.timezone.utc),
    )
    # Normalize tmp_path prefix in manifest bytes so digest is path-independent across runs.
    manifest_bytes = manifest_p.read_bytes().replace(str(tmp_path.resolve()).encode(), b"<TMP>")

    # 3. splice._finish (LF + JSON manifest)
    sp_dir = tmp_path / "splice_out"
    sp_dir.mkdir()
    splice._finish(
        sp_dir,
        summary={k: 0 if k.startswith("n_") else "ok" for k in splice.SUMMARY_FIELDS},
        junction_rows=[
            {
                k: (100 if k in ("start", "end", "intron_len", "n_molecules", "n_reads") else "V1")
                for k in splice.JUNCTION_FIELDS
            }
        ],
        manifest={"schema": "test"},
    )

    # 4. read_support.molecule_support_rows + summarise_support
    seq = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT"
    rs_sam = [
        f"AAAC_UUUU_1\t0\tVIRUS|V1\t10\t60\t68M\t*\t0\t0\t{seq}\t{'I' * 68}\tAS:i:136\tNM:i:0",
    ]
    rs_rows = read_support.molecule_support_rows(rs_sam, counted_reads={1})
    rs_sum = read_support.summarise_support(rs_rows, "V1")

    # 5. coinfection
    coin_df = pd.DataFrame(
        [
            {"barcode": "C1", "virus_name": "Human gammaherpesvirus 4", "viral_molecules": 10.0},
            {"barcode": "C1", "virus_name": "Human betaherpesvirus 6B", "viral_molecules": 5.0},
            {"barcode": "C2", "virus_name": "Human gammaherpesvirus 4", "viral_molecules": 8.0},
            {"barcode": "C3", "virus_name": "Human betaherpesvirus 6B", "viral_molecules": 6.0},
        ]
    )
    pairs = coinfection.coinfection_pairs(coin_df, n_total_cells=100)
    cells = coinfection.coinfection_cells(coin_df)

    # 6. enrichment
    ct_csv = tmp_path / "cell_types.csv"
    ct_csv.write_text("barcode,cell_type\nC1,T\nC2,B\nC3,B\nC4,T\n", encoding="utf-8")
    enr_adata = ad.AnnData(
        X=sparse.csr_matrix([[10.0, 0.0], [10.0, 5.0], [10.0, 3.0], [10.0, 0.0]]),
        obs=pd.DataFrame(index=["C1", "C2", "C3", "C4"]),
        var=pd.DataFrame(index=["H1", "V1"]),
    )
    cfg = RunConfig(
        output=str(tmp_path / "enr"),
        sample1="r1.fq.gz",
        sample2="r2.fq.gz",
        index="idx.idx",
        transcripts="t2g.txt",
        cell_types=str(ct_csv),
        infected_min_molecules=1.0,
    )
    enr_df = enrichment.cell_type_enrichment(enr_adata, {"Virus1": ["V1"]}, cfg)

    # 7. manifest_io.write_manifest_atomic
    m_dir = tmp_path / "m_dir"
    m_dir.mkdir()
    manifest_io.write_manifest_atomic(m_dir, {"b": 2, "a": [1, 3]})

    return {
        "reconciliation_tsv": _sha256_bytes(rec_path.read_bytes()),
        "star_summary_tsv": _sha256_bytes(star_tsv.read_bytes()),
        "star_index_manifest_json": _sha256_bytes(manifest_bytes),
        "splice_junctions_tsv": _sha256_bytes((sp_dir / "junctions.tsv").read_bytes()),
        "splice_summary_tsv": _sha256_bytes((sp_dir / "splice_summary.tsv").read_bytes()),
        "splice_manifest_json": _sha256_bytes((sp_dir / "splice_manifest.json").read_bytes()),
        "read_support": _sha256_json({"rows": rs_rows, "summary": rs_sum}),
        "coinfection_pairs_tsv": _sha256_bytes(pairs.to_csv(sep="\t", index=False).encode("utf-8")),
        "coinfection_cells_tsv": _sha256_bytes(cells.to_csv(sep="\t", index=False).encode("utf-8")),
        "enrichment_tsv": _sha256_bytes(enr_df.to_csv(sep="\t", index=False).encode("utf-8")),
        "run_manifest_json": _sha256_bytes((m_dir / manifest_io.RUN_MANIFEST).read_bytes()),
    }


def _collect_all(tmp_path: Path) -> dict[str, str]:
    digests: dict[str, str] = {}
    digests.update(_build_cli_and_parsers_digests())
    digests.update(_build_detection_digests(tmp_path))
    digests.update(_build_bulk_digests(tmp_path))
    digests.update(_build_multimapping_digests())
    digests.update(_build_gene_programs_digests())
    digests.update(_build_hostresponse_digests())
    digests.update(_build_evidence_digests())
    digests.update(_build_discovery_digests(tmp_path))
    digests.update(_build_reference_and_prep_digests(tmp_path))
    return digests


# Recorded directly on unmodified baseline commit 38ab2e59.
EXPECTED_DIGESTS: dict[str, str] = {
    "bulk_report_html": "d54db884ac709d21d3fa362665fc10ac94a4577025c258ebed6a675899f3ca50",
    "bulk_tables": "89462b13be2a3b15ef1b8de101f02c52ba960abb47d5340c35d355c962da10c3",
    "cli_reference_md": "84faadd17358f123b27f15153585dd3f2fae7e9ab032b36aebaf8f321080fe41",
    "coinfection_cells_tsv": "512645f2c6285349084a6ff204639090486b3ace3fcefd2c989a5a96f837915a",
    "coinfection_pairs_tsv": "68269ac0afc4528792ad167f013e199a2a4ef23c16ba21e87e441c2e599e37e9",
    "discovery_collapse_species": "2846915eff71cb25fab36b9f3ff7fe01038d93616cf81660214f182d9697ec51",
    "discovery_kb_evidence_tsv": "d427d3d44700ac1fc115bb5a9c8f42918c1eac75575ef65fcf5450d713608c36",
    "enrichment_tsv": "e49358e66fa286905320f6e9f7ac9bac32df7cfde345dfdcdc537c106bc27e19",
    "evidence_competition": "1da909ecced3e41b27e451cb26825f58d47a1c2bf1299b5ea8582983c9a11ac3",
    "evidence_flags": "4641c1b0c12b6380263154bbc74ca665bef9f4836e4ef3f87e7857602a1b2bab",
    "evidence_qc": "2b6444bf2efcb5e0f6651c0bb5344147b369d4d0292df399ccf60bedae595af0",
    "gp_calls": "716bfe9b13c3555225c1b552de3be190a65728a60187dcf2248394c37b004a93",
    "gp_summary_tsv": "7c3558b41b4b3b7108041606b54363dcdb5107bd914e6858d263156e828f900a",
    "hr_depth_auc": "f247ce5a76c2c4950f4befd54958ab28d3475260629926d066f0a292ef7bec9d",
    "hr_evalues": "97d2a1241c0dc37eaddf1bdd2ebe13f09373a31585b909ca8fc71aca0445c182",
    "hr_l2_hvg": "6016e2e9a0e3a946e09843d9b140fee48434a6ecfb6e54d1cc2ba9a55bb80c6e",
    "hr_l2_nohvg": "8fb34749aa598067d280bf2428d38b7f00c63a7d533588cd75deecaae50b6a1d",
    "menu_run_config_options": "e4836ca3661275c14a534a312921661a62cf7f14cfbd149ee201de3a979accb7",
    "mm_em-cell": "00352d13d0f5eb0f95203f1eb33d4bfb4ae670a1f7ca9f3dffd9e02596ae7983",
    "mm_equal": "2287bf62e055436f2111987664872c133a16deffd728026abe0a632119ab7288",
    "mm_host-conservative": "6ea85006755f13eda0bb57cb5e9c290e215c023f00820802c37c9a132a339446",
    "mm_host-conservative-em-cell-af": "5985c2a855e340f69910a774afe873b279476040edafb2445624011421368b54",
    "mm_sibling-weighted": "3860ba24d8c3061f93dbbab21e659713802fe9ebd477f6feee32ebf59d168249",
    "mm_unique-weighted": "8593c711235f061dc315b37104ce292af99b3262ebfb3b58668a93bd362e0ef8",
    "per_cell_viral_tsv": "a300e0aa69eb2d94458a4b8541fec7829fcb9a9629c264f56af281fd7e05937e",
    "read_support": "d12cdb70cc8a5662f1a79222d22f508629e3b7bce0fde971a01584e6b7092de6",
    "reconciliation_tsv": "2e044a25b82abd4f354afbaa9197a56b0bfa9eb6756e4c45b479caebbaa4f511",
    "removed_no_effect": "560f4dd421554bba0fc2b3658d7a23d4e03b803d40472eb8d384bd56e7f5e49a",
    "run_manifest_json": "6f565988990341f7ecc9a9d8667efbf7b584100565dfeacfffefbdf42e9e461c",
    "run_parser_defaults": "2304eb627337b9a8440c9a48bb086136d3c2004c27e0a99e6a0d78230e2c8a64",
    "sensitivity_host_depth": "870dbeefbc0d578e659568d2e9429d9a99b148f738e6d7e9fa767e79ff3d0e1c",
    "splice_junctions_tsv": "b03302e68fb1ab53bfe0a70d52f38f02d1c32dc5bda179a126967afee431c75b",
    "splice_manifest_json": "c8a18f815a9d3eaadbc3a179159bec435bd63f7862273a37807c17c69d50b1a9",
    "splice_summary_tsv": "097f5db3a800e4d0e6fdb933199d3f1e2bf9090953834f8ac4a7ffb43fa92710",
    "star_index_manifest_json": "75948282c16e6d092296c2d2b98ce1451a75ed67a30fe20e55d6c0938b008e7c",
    "star_summary_tsv": "91034ac337ef0e76fabc3852bf09fc9e5c4307c5cdc9d6ecce6011e2b26c019b",
    "viral_group_matrices": "fea76c18e3dabac2cf418b1a3e6c8e3483ddc42f587fab22276b89bcfb8a23fc",
    "viral_summary_core_tsv": "ee5744853dc55de06660625ca3dcc1a3f0423e45638a17dc8b85af826e0bedd3",
    "viral_summary_tsv": "86931b70bc007020adc3ebba9a71d031281da117f99a77c5c271dae502c235fb",
}


@pytest.fixture(scope="module")
def actual_digests(tmp_path_factory: pytest.TempPathFactory) -> dict[str, str]:
    return _collect_all(tmp_path_factory.mktemp("byte_identical"))


@pytest.mark.parametrize("name", sorted(EXPECTED_DIGESTS) or ["_placeholder"])
def test_byte_identical_digest(name: str, actual_digests: dict[str, str]) -> None:
    if name == "_placeholder":
        pytest.fail("EXPECTED_DIGESTS has not been populated from the pristine baseline yet.")
    assert actual_digests[name] == EXPECTED_DIGESTS[name], f"{name} bytes changed!"


if __name__ == "__main__":
    import tempfile

    with tempfile.TemporaryDirectory() as td1, tempfile.TemporaryDirectory() as td2:
        got1 = _collect_all(Path(td1))
        got2 = _collect_all(Path(td2))
    if got1 != got2:
        diffs = {
            k: (got1.get(k), got2.get(k))
            for k in sorted(got1.keys() | got2.keys())
            if got1.get(k) != got2.get(k)
        }
        raise SystemExit(f"NON-DETERMINISTIC DIGESTS: {diffs}")
    print(json.dumps(got1, indent=4, sort_keys=True))
