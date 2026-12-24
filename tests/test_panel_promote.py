"""PANEL-01 WP2: scripts/panel_promote.py edits only the overlay columns and refuses unknown accessions."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

SPEC = importlib.util.spec_from_file_location(
    "panel_promote", Path(__file__).resolve().parents[1] / "scripts" / "panel_promote.py"
)
pp = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(pp)


def _rows():
    return [
        {"accession": "A1", "species": "x", "panel": "max", "sibling_group": ""},
        {"accession": "B2", "species": "y", "panel": "broad", "sibling_group": "G"},
    ]


def test_apply_changes_only_overlays_and_keeps_blank_sibling_group() -> None:
    rows = _rows()
    changes = pp.apply(
        rows,
        [
            {"accession": "A1", "panel": "shipped", "sibling_group": ""},
            {"accession": "B2", "panel": "shipped", "sibling_group": ""},
        ],
    )
    assert [r["panel"] for r in rows] == ["shipped", "shipped"]
    assert rows[1]["sibling_group"] == "G" and rows[0]["species"] == "x"
    assert changes == [("A1", "panel", "max", "shipped"), ("B2", "panel", "broad", "shipped")]
    assert pp.apply(rows, [{"accession": "A1", "panel": "shipped"}]) == []  # idempotent


def test_unknown_accession_is_an_error() -> None:
    with pytest.raises(SystemExit):
        pp.apply(_rows(), [{"accession": "Z9", "panel": "shipped"}])


def test_role_overlay_is_idempotent_and_invalid_roles_do_not_mutate() -> None:
    rows = _rows()
    for row in rows:
        row["role"] = ""
    decisions = [{"accession": "A1", "role": "contaminant"}]
    assert pp.apply(rows, decisions) == [("A1", "role", "", "contaminant")]
    assert rows[0]["panel"] == "max"
    assert pp.apply(rows, decisions) == []
    assert pp.apply(rows, [{"accession": "A1", "role": ""}]) == []
    with pytest.raises(SystemExit, match="unknown catalogue roles"):
        pp.apply(rows, [{"accession": "B2", "panel": "shipped", "role": "typo"}])
    assert rows[1]["panel"] == "broad"


def _write_tsv(path: Path, header: list[str], rows: list[list[str]]) -> None:
    path.write_text("\n".join("\t".join(r) for r in [header, *rows]) + "\n", encoding="utf-8")


def _catalogue(tmp_path: Path) -> Path:
    path = tmp_path / "cat.tsv"
    _write_tsv(
        path,
        ["accession", "panel", "sibling_group", "role"],
        [["A1", "max", "", ""], ["B2", "broad", "G", ""]],
    )
    return path


def test_misspelled_promotions_header_is_an_error_and_keeps_catalogue(tmp_path) -> None:
    cat = _catalogue(tmp_path)
    before = cat.read_bytes()
    prom = tmp_path / "p.tsv"
    _write_tsv(
        prom,
        ["accession", "pannel", "curation_id", "decided_by"],
        [["A1", "shipped", "c1", "me"]],
    )
    with pytest.raises(SystemExit, match="missing required columns"):
        pp.main([str(prom), "--catalogue", str(cat)])
    assert cat.read_bytes() == before


def test_unknown_panel_value_is_an_error(tmp_path) -> None:
    cat = _catalogue(tmp_path)
    prom = tmp_path / "p.tsv"
    _write_tsv(
        prom,
        ["accession", "curation_id", "panel", "sibling_group", "decided_by"],
        [["A1", "c1", "Shipped", "", "me"]],
    )
    with pytest.raises(SystemExit, match="unknown panel"):
        pp.main([str(prom), "--catalogue", str(cat)])


def test_duplicate_promotion_accession_is_an_error(tmp_path) -> None:
    cat = _catalogue(tmp_path)
    prom = tmp_path / "p.tsv"
    _write_tsv(
        prom,
        ["accession", "curation_id", "panel", "sibling_group", "decided_by"],
        [["A1", "c1", "shipped", "", "me"], ["A1", "c2", "max", "", "me"]],
    )
    with pytest.raises(SystemExit, match="duplicate"):
        pp.main([str(prom), "--catalogue", str(cat)])


def test_catalogue_write_is_atomic_and_applies(tmp_path) -> None:
    cat = _catalogue(tmp_path)
    prom = tmp_path / "p.tsv"
    _write_tsv(
        prom,
        ["accession", "curation_id", "panel", "sibling_group", "decided_by"],
        [["A1", "c1", "shipped", "", "me"]],
    )
    assert pp.main([str(prom), "--catalogue", str(cat)]) == 0
    assert "A1\tshipped" in cat.read_text(encoding="utf-8")
    assert [p.name for p in tmp_path.iterdir() if p.suffix == ".tmp"] == []
