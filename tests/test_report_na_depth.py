"""REPORT-NA-01: report.html renders a sensitivity row whose depth fields are ``"NA"``.

LOD95-DEPTH-01 writes ``"NA"`` into ``lod95_per_10k``, ``depth_sufficient`` and
``p_detect_at_1_per_10k`` for a virus-only or identity-unavailable run. The template
applied ``"%.5g"|format`` to them, so the report step raised
``TypeError: must be real number, not str`` (repro array 25989320, 11 of 11 tasks), and
``'✓' if row.depth_sufficient`` printed a tick for the truthy string ``"NA"``.
"""

import re

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from viralscan._internal.runconfig import RunConfig
from viralscan._internal.scripts import detection as D

pytest.importorskip("jinja2")


def _adata(index_kind):
    virus_only = index_kind == "virus_only"
    X = [[3.0]] if virus_only else [[3_000_000.0, 3.0]]
    adata = ad.AnnData(
        X=sp.csr_matrix(np.array(X, dtype=np.float32)),
        obs=pd.DataFrame(index=["c0"]),
        var=pd.DataFrame(index=["v1"] if virus_only else ["h1", "v1"]),
    )
    adata.uns["index_kind"] = index_kind
    return adata


def _row_cells(tmp_path, index_kind) -> list[str]:
    table = D.build_sensitivity_table(
        _adata(index_kind),
        {"V": {"viral_molecules_total_est": 3.0}},
        RunConfig(),
        index_viruses=["V"],
    )
    D.generate_html_report(
        {}, pd.DataFrame(), None, None, {}, [], str(tmp_path), RunConfig(), sensitivity_df=table
    )
    html = (tmp_path / "report.html").read_text(encoding="utf-8")
    row = re.search(r'<span class="badge [^"]*">V</span></td>(.*?)</tr>', html, re.S)
    assert row, "virus V has no row in the sensitivity table"
    return [c.strip() for c in re.findall(r"<td[^>]*>(.*?)</td>", row.group(1), re.S)]


# Cell order after the virus badge: observed, called, capture, LOD95/10k, required true,
# expected observed, depth OK, informative negative, why not, P(detect) at 1/10k.
LOD, REQUIRED, DEPTH_OK, P_DETECT = 3, 4, 6, 9


def test_virus_only_row_renders_na_instead_of_crashing(tmp_path):
    cells = _row_cells(tmp_path, "virus_only")
    assert cells[LOD] == "NA"
    assert cells[DEPTH_OK] == "NA"  # was a tick: "NA" is a truthy string
    assert cells[P_DETECT] == "NA"
    float(cells[REQUIRED])  # lod95_molecules does not use depth and stays numeric


def test_combined_row_keeps_its_numbers(tmp_path):
    cells = _row_cells(tmp_path, "combined")
    float(cells[LOD])
    float(cells[P_DETECT])
    assert cells[DEPTH_OK] in {"✓", "✗"}


@pytest.mark.parametrize(
    "value, expected",
    [
        (1.23456, "1.235"),
        (np.float32(2.0), "2"),
        (3, "3"),
        ("NA", "NA"),
        (None, "NA"),
        (True, "NA"),
        (float("nan"), "NA"),
        (np.float64("nan"), "NA"),
        (float("inf"), "inf"),
    ],
)
def test_format_number_or_na(value, expected):
    assert D._format_number_or_na(value, "%.4g") == expected


@pytest.mark.parametrize(
    "value, expected", [(True, "✓"), (np.bool_(False), "✗"), ("NA", "NA"), (None, "NA")]
)
def test_tristate_mark(value, expected):
    assert D._tristate_mark(value) == expected


def test_no_table_cell_formats_a_field_as_a_raw_number():
    """Every row or stat field in report.html.j2 goes through fmtnum (LANE1-FIXUP-01).

    A raw ``"%.3g"|format(row.x)`` crashes the whole report when ``x`` is ``"NA"``.
    The two headline percentages divide integers the template has already checked.
    """
    from pathlib import Path

    import viralscan

    template = (Path(viralscan.__file__).parent / "templates" / "report.html.j2").read_text()
    raw = re.findall(r'"%[^"]*"\|format\(([^)]*)\)', template)
    assert sorted(raw) == sorted(
        [
            "per_cell_count_called / n_called_cells * 100",
            "per_cell_count / n_barcodes * 100",
        ]
    )
