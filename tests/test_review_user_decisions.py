"""Regression tests for the 2026-12-25 maintainer-approved review fixes.

Covers:
- detection-8: ``pct_infected_called`` is ``None`` (TSV blank, text/HTML ``NA``)
  when ``n_called_cells == 0``.
- arms-4: unaligned anellovirus rows in ``merge_summary_rows`` get ``0`` for
  count columns and ``""`` for ratio, identity, coverage, and breadth columns.
- docs-2 / api-10: ``DEPRECATION_REMOVAL`` is ``"1.1.0"``.
"""

from __future__ import annotations

import csv
import re

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from viralscan._internal import anello_align
from viralscan._internal.runconfig import RunConfig
from viralscan._internal.scripts import detection as D
from viralscan._internal.utils import DEPRECATION_REMOVAL

COUNT_COLS = (
    "alignment_reads",
    "alignment_unique_reads",
    "alignment_molecules_unique",
    "alignment_cells_unique",
    "alignment_accessions",
    "alignment_start_sites",
    "alignment_splice_reads",
)
RATIO_COLS = (
    "alignment_median_identity",
    "alignment_median_query_coverage",
    "alignment_complex_body_fraction",
    "alignment_reagent_fraction",
    "alignment_r1_tso_fraction",
    "alignment_homopolymer_fraction",
    "alignment_breadth",
    "alignment_breadth_unique",
    "alignment_breadth_max",
    "alignment_breadth_unique_max",
)


def test_deprecation_removal_is_1_1_0() -> None:
    assert DEPRECATION_REMOVAL == "1.1.0"


def test_anello_unaligned_row_blanks_ratio_and_breadth_columns() -> None:
    merged = anello_align.merge_summary_rows(
        rows=[{"virus_name": "Betatorquevirus"}],
        evidence={},
        anello_viruses={"Betatorquevirus"},
        status=anello_align.STATUS_OK,
        row_template={},
    )
    assert len(merged) == 1
    row = merged[0]
    assert row["detection_source"] == "kallisto"
    assert row["alignment_status"] == anello_align.STATUS_OK
    for col in COUNT_COLS:
        assert row[col] == 0, f"{col} should be 0"
    for col in RATIO_COLS:
        assert row[col] == "", f"{col} should be blank"


def test_pct_infected_called_is_none_and_renders_na_when_zero_called_cells(tmp_path) -> None:
    adata = ad.AnnData(
        X=sp.csr_matrix(np.array([[10.0, 2.0]], dtype=np.float32)),
        obs=pd.DataFrame(index=["bc1"]),
        var=pd.DataFrame(index=["ENSG0001", "v_gene1"]),
    )
    gene_map = {"v_gene1": "TestVirus"}
    stats, _per_cell = D.compute_stats(
        adata,
        ["v_gene1"],
        {"TestVirus": ["v_gene1"]},
        gene_map,
        called_mask=np.array([False]),
        infected_min_molecules=1.0,
    )
    s = stats["TestVirus"]
    assert s["n_called_cells"] == 0
    assert s["pct_infected_called"] is None

    # Text summary formats None as NA rather than crashing on :.2f.
    line = D._virus_summary_line("TestVirus", s)
    assert "(NA)" in line

    # TSV serializes None as an empty cell.
    D.write_tsv_outputs(stats, pd.DataFrame(), str(tmp_path))
    with open(tmp_path / "results" / "viral_summary.tsv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == 1
    assert rows[0]["pct_infected_called"] == ""

    # HTML report renders NA rather than crashing.
    pytest.importorskip("jinja2")
    D.generate_html_report(stats, pd.DataFrame(), None, None, stats, [], str(tmp_path), RunConfig())
    html = (tmp_path / "report.html").read_text(encoding="utf-8")
    m = re.search(r"TestVirus.*?</tr>", html, re.S)
    assert m is not None
    assert ">NA" in m.group(0)
