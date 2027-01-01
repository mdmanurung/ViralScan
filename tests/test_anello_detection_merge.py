"""ANDET-09c: detection reads the branch's output and merges it into viral_summary.tsv.

The pure merge is covered in ``test_anello_align.py``; this pins the seam the
pipeline actually runs — ``anello_evidence`` locating and parsing the rule's
TSV, and ``write_tsv_outputs`` writing the merged table to disk.
"""

from __future__ import annotations

import csv
from pathlib import Path

import pytest

from viralscan._internal.anello_align import STATUS_NO_HOST_FILTER, STATUS_OK, SUMMARY_COLUMNS
from viralscan._internal.scripts import detection
from viralscan._internal.virus_identity import GeneIdentity, VirusIdentityTable

ANELLO = "Betatorquevirus"
OTHER = "Human gammaherpesvirus 4"


def _gene(gene_id, virus_name, family, accession):
    return GeneIdentity(
        gene_id=gene_id,
        genome_accession=accession,
        status="catalogued",
        viral=True,
        virus_key=f"genus:{virus_name}",
        virus_name=virus_name,
        family=family,
    )


@pytest.fixture
def identity():
    return VirusIdentityTable(
        genes=(
            _gene("AB1_gene1", ANELLO, "Anelloviridae", "AB1.1"),
            _gene("ALPHA_gene1", "Alphatorquevirus", "Anelloviridae", "AB2.1"),
            _gene("EBV_gp1", OTHER, "Orthoherpesviridae", "NC_007605.1"),
        )
    )


class _Config:
    def __init__(self, **kw):
        self.anello_align = kw.get("anello_align", True)
        self.host_index = kw.get("host_index", "/host")
        self.anello_index = kw.get("anello_index", "/anello_star")


def _write_branch_output(run: Path, rows):
    results = run / "results"
    results.mkdir(parents=True, exist_ok=True)
    with open(results / "anello_alignment_by_virus.tsv", "w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["virus_name", *SUMMARY_COLUMNS[2:]])
        for name, values in rows.items():
            writer.writerow([name, *values])


def _stats(name, molecules):
    return {
        "viral_molecules_total_est": molecules,
        "infected_barcodes": 2,
        "n_barcodes": 100,
        "pct_infected_barcodes": 2.0,
        "viral_molecules_per_10k_est": 1.0,
        "n_called_cells": 50,
        "infected_called_cells": 1,
        "pct_infected_called": 2.0,
        "infected_comparable": 1,
        "n_comparable_cells": 40,
        "pct_infected_comparable": 2.5,
        "accession_breadth": 1.0,
        "host_viral_ambig_fraction": 0.0,
    }


def _summary_rows(run: Path):
    with open(run / "results" / "viral_summary.tsv", encoding="utf-8") as fh:
        return {r["virus_name"]: r for r in csv.DictReader(fh, delimiter="\t")}


@pytest.mark.parametrize(
    ("n_comparable", "infected", "pct"),
    [(40, 0, 0), ("", "", ""), (0, 0, "")],
)
def test_alignment_only_row_follows_the_comparable_cell_rule(n_comparable, infected, pct):
    rows = [{**_stats("v", 1.0), "n_comparable_cells": n_comparable}]
    row = detection._alignment_only_template(rows)
    assert row["n_comparable_cells"] == n_comparable
    assert row["infected_comparable"] == infected
    assert row["pct_infected_comparable"] == pct


def test_merge_writes_alignment_columns_and_an_alignment_only_row(tmp_path, identity):
    from viralscan._internal.virus_grouping import VirusFacts

    # Betatorquevirus: kallisto + alignment. Alphatorquevirus: alignment only.
    _write_branch_output(
        tmp_path,
        {
            # reads, unique, molecules, cells, identity, accessions, starts, homopolymer, splice
            ANELLO: [120, 90, 40, 12, 0.97, 3, 55, 0.01, 4],
            "Alphatorquevirus": [30, 25, 7, 5, 0.91, 1, 20, 0.0, 0],
        },
    )
    stats = {ANELLO: _stats(ANELLO, 11.0), OTHER: _stats(OTHER, 900.0)}
    evidence = detection.anello_evidence(_Config(), str(tmp_path), identity)
    assert evidence is not None
    facts = {
        "Alphatorquevirus": VirusFacts(
            "genus:Alphatorquevirus", "Alphatorquevirus", "", False, role="target"
        )
    }
    detection.write_tsv_outputs(
        stats, __import__("pandas").DataFrame(), str(tmp_path), facts=facts, anello=evidence
    )

    rows = _summary_rows(tmp_path)
    assert rows[OTHER]["detection_source"] == "kallisto"
    assert rows[OTHER]["alignment_reads"] == ""  # not an anellovirus row
    assert rows[OTHER]["role"] == ""

    assert rows[ANELLO]["detection_source"] == "kallisto+alignment"
    assert rows[ANELLO]["alignment_status"] == STATUS_OK
    assert rows[ANELLO]["alignment_molecules_unique"] == "40"
    assert rows[ANELLO]["alignment_median_identity"] == "0.97"

    # The case the branch exists for: kallisto never called it.
    alpha = rows["Alphatorquevirus"]
    assert alpha["detection_source"] == "alignment_only"
    assert alpha["role"] == "target"
    assert alpha["alignment_molecules_unique"] == "7"
    assert float(alpha["viral_molecules_total_est"]) == 0.0
    # Run-level denominators are carried over, not blanked.
    assert alpha["n_called_cells"] == "50"


def test_breadth_reaches_viral_summary_as_a_label(tmp_path, identity):
    """ANDET-01: per-virus genome breadth is carried through, never used as a gate."""
    results = tmp_path / "results"
    results.mkdir()
    with open(results / "anello_alignment_by_virus.tsv", "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, ["virus_name", *SUMMARY_COLUMNS[2:]], delimiter="\t")
        writer.writeheader()
        # Breadth 0.02 is below the 3.41 % line yet the row must stay called.
        writer.writerow(
            {
                "virus_name": ANELLO,
                "alignment_molecules_unique": 40,
                "alignment_breadth": 0.02,
                "alignment_breadth_unique": 0.01,
                "alignment_breadth_max": 0.03,
                "alignment_breadth_unique_max": 0.02,
            }
        )
    evidence = detection.anello_evidence(_Config(), str(tmp_path), identity)
    detection.write_tsv_outputs(
        {ANELLO: _stats(ANELLO, 11.0)},
        __import__("pandas").DataFrame(),
        str(tmp_path),
        facts={},
        anello=evidence,
    )
    row = _summary_rows(tmp_path)[ANELLO]
    assert row["alignment_breadth"] == "0.02"
    assert row["alignment_breadth_unique"] == "0.01"
    assert row["alignment_breadth_max"] == "0.03"
    assert row["alignment_breadth_unique_max"] == "0.02"
    assert row["detection_source"] == "kallisto+alignment"


def test_without_a_host_filter_the_status_is_recorded_and_no_row_is_added(tmp_path, identity):
    _write_branch_output(tmp_path, {"Alphatorquevirus": [30, 25, 7, 5, 0.9, 1, 2, 0.0, 0]})
    stats = {ANELLO: _stats(ANELLO, 11.0)}
    evidence = detection.anello_evidence(_Config(host_index=None), str(tmp_path), identity)
    detection.write_tsv_outputs(
        stats, __import__("pandas").DataFrame(), str(tmp_path), facts={}, anello=evidence
    )
    rows = _summary_rows(tmp_path)
    assert rows[ANELLO]["alignment_status"] == STATUS_NO_HOST_FILTER
    assert rows[ANELLO]["alignment_reads"] == ""
    assert "Alphatorquevirus" not in rows


def test_a_legacy_run_without_an_identity_table_keeps_the_old_schema(tmp_path):
    assert detection.anello_evidence(_Config(), str(tmp_path), None) is None
    detection.write_tsv_outputs(
        {ANELLO: _stats(ANELLO, 5.0)},
        __import__("pandas").DataFrame(),
        str(tmp_path),
        facts={},
        anello=None,
    )
    with open(tmp_path / "results" / "viral_summary.tsv", encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
    assert "detection_source" not in header
    # M-03: the nine ambient columns close the core schema; the six before them are unchanged.
    assert header[-9:] == list(detection.AMBIENT_COLUMNS)
    assert header[-15:-9] == [
        "artifact_risk",
        "claim_scope",
        "host_homology_status",
        "host_homology_max_identity",
        "host_homology_max_query_coverage",
        "host_homology_max_aligned_bases",
    ]


def test_an_enabled_branch_with_no_output_is_an_error_not_an_empty_result(tmp_path, identity):
    """A resumed pre-ANDET-09 run directory must not read as 'no anellovirus'."""
    (tmp_path / "results").mkdir()
    with pytest.raises(FileNotFoundError, match="--no-anello-align"):
        detection.anello_evidence(_Config(), str(tmp_path), identity)


def test_alignment_only_rows_keep_fallback_denominators_when_kallisto_finds_nothing(
    tmp_path, identity
):
    """Audit Finding #6: 0 kallisto detections + alignment_only anellovirus still gets denominators."""
    import anndata as ad
    import numpy as np
    import pandas as pd

    _write_branch_output(
        tmp_path,
        {
            "Alphatorquevirus": [30, 25, 7, 5, 0.91, 1, 20, 0.0, 0],
        },
    )
    evidence = detection.anello_evidence(_Config(), str(tmp_path), identity)
    assert evidence is not None

    # Simulate a two-step STARsolo run where kb matrix has 120 host-filtered barcodes,
    # 500 host called cells, and 420 comparable cells, with 0 kallisto viral detections.
    adata = ad.AnnData(
        X=np.zeros((120, 1)),
        obs=pd.DataFrame(index=[f"BC{i}" for i in range(120)]),
        var=pd.DataFrame(index=["AB2_gene1"]),
    )
    host_cells = {
        "called": {f"H{i}" for i in range(500)},
        "comparable": {f"H{i}" for i in range(420)},
    }
    fallback = detection._run_denominators(adata, np.zeros(120, dtype=bool), host_cells)
    assert fallback == {
        "n_called_cells": 500,
        "n_comparable_cells": 420,
        "n_barcodes": 120,
        "denominator_note": detection.TWO_STEP_DENOMINATOR_NOTE,
    }

    detection.write_tsv_outputs(
        {},
        pd.DataFrame(),
        str(tmp_path),
        facts={},
        anello=evidence,
        fallback_denominators=fallback,
    )

    rows = _summary_rows(tmp_path)
    assert list(rows) == ["Alphatorquevirus"]
    alpha = rows["Alphatorquevirus"]
    assert alpha["detection_source"] == "alignment_only"
    assert alpha["n_called_cells"] == "500"
    assert alpha["n_comparable_cells"] == "420"
    assert alpha["n_barcodes"] == "120"
    assert alpha["pct_infected_called"] == "0"
    assert alpha["infected_comparable"] == "0"
    assert alpha["pct_infected_comparable"] == "0"
    # Two-step denominator_note keeps all-barcode rates blank (matching kallisto rows).
    assert alpha["denominator_note"] == detection.TWO_STEP_DENOMINATOR_NOTE
    assert alpha["pct_infected_barcodes"] == ""
    assert alpha["viral_molecules_per_10k_est"] == ""
    assert alpha["alignment_molecules_unique"] == "7"

    # Also verify viral_summary_core.tsv carries n_called_cells cleanly.
    with open(tmp_path / "results" / "viral_summary_core.tsv", encoding="utf-8") as fh:
        core_rows = list(csv.DictReader(fh, delimiter="	"))
    assert len(core_rows) == 1
    assert core_rows[0]["n_called_cells"] == "500"

    # When host_cells["comparable"] is None, comparable fields stay blank.
    fallback_no_comp = detection._run_denominators(
        adata,
        np.zeros(120, dtype=bool),
        {"called": {f"H{i}" for i in range(500)}, "comparable": None},
    )
    tmpl = detection._alignment_only_template([], fallback_denominators=fallback_no_comp)
    assert tmpl["n_called_cells"] == 500
    assert tmpl["n_comparable_cells"] == ""
    assert tmpl["infected_comparable"] == ""
    assert tmpl["pct_infected_comparable"] == ""
