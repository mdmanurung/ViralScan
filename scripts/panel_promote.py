#!/usr/bin/env python3
"""PANEL-01 (WP2): apply an accepted promotions table to the virus catalogue's overlay columns.

    python scripts/panel_promote.py curation/panel/promotions_round1.tsv
        [--catalogue src/viralscan/data/virus_catalog.tsv] [--check]

`promotions_round1.tsv` has one row per accession: `accession`, `curation_id` (the row of the curation sheet that
accepted it), `panel`, `sibling_group`, optional `role` (blank leaves the catalogue value), `decided_by`. Only
these overlay columns are written; every other column and the row order stay as they are. An accession that is not in the
catalogue is an error: add it first with `extras/build_virus_catalog.py`. The table is the record of who accepted which
accession (as `index_exclusions.tsv` is for omissions). `--check` reports what would change and writes nothing.
"""

from __future__ import annotations

import argparse
import csv
import os
import sys
from pathlib import Path

DEFAULT_CATALOGUE = (
    Path(__file__).resolve().parents[1] / "src" / "viralscan" / "data" / "virus_catalog.tsv"
)
OVERLAYS = ("panel", "sibling_group", "role")
REQUIRED_COLUMNS = ("accession", "curation_id", "panel", "decided_by")
PANELS = {"shipped", "max", "broad", "legacy"}


def check_promotions(fieldnames: list[str] | None, promotions: list[dict[str, str]]) -> None:
    """Exit unless the table has the required columns, known panels and unique accessions."""
    absent = [c for c in REQUIRED_COLUMNS if c not in (fieldnames or [])]
    if absent:
        sys.exit(f"promotions table is missing required columns: {', '.join(absent)}")
    unknown = sorted({p["panel"] for p in promotions if p["panel"]} - PANELS)
    if unknown:
        sys.exit(f"unknown panel values: {', '.join(unknown)}")
    seen: set[str] = set()
    for p in promotions:
        if p["accession"] in seen:
            sys.exit(f"duplicate accession in promotions table: {p['accession']}")
        seen.add(p["accession"])


def apply(
    rows: list[dict[str, str]], promotions: list[dict[str, str]]
) -> list[tuple[str, str, str, str]]:
    """Edit `rows` in place; return (accession, column, old, new) for every change."""
    by_acc = {r["accession"]: r for r in rows}
    missing = sorted({p["accession"] for p in promotions} - by_acc.keys())
    if missing:
        sys.exit(
            f"not in the catalogue (add with extras/build_virus_catalog.py): {', '.join(missing)}"
        )
    changes = []
    invalid = sorted(
        {
            p["role"]
            for p in promotions
            if p.get("role") and p["role"] not in {"target", "decoy", "contaminant", "endogenous"}
        }
    )
    if invalid:
        sys.exit(f"unknown catalogue roles: {', '.join(invalid)}")
    for p in promotions:
        row = by_acc[p["accession"]]
        for col in OVERLAYS:
            if p.get(col) and row[col] != p[col]:
                changes.append((p["accession"], col, row[col], p[col]))
                row[col] = p[col]
    return changes


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("promotions", type=Path)
    ap.add_argument("--catalogue", type=Path, default=DEFAULT_CATALOGUE)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args(argv)

    with args.catalogue.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields, rows = reader.fieldnames, list(reader)
    with args.promotions.open(newline="") as handle:
        promotion_reader = csv.DictReader(handle, delimiter="\t")
        promotions = list(promotion_reader)
    check_promotions(promotion_reader.fieldnames, promotions)
    if len({r["accession"] for r in rows}) != len(rows):
        sys.exit("duplicate accessions in the catalogue")
    changes = apply(rows, promotions)
    print(f"{len(changes)} changes in {len({c[0] for c in changes})} accessions", file=sys.stderr)
    if not args.check:
        tmp = args.catalogue.with_name(args.catalogue.name + ".tmp")
        with tmp.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        os.replace(tmp, args.catalogue)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
