"""Single-cell viral coinfection analysis utilities.

Pure helpers backing :meth:`viralscan.Run.coinfection`. Computes per-cell multi-virus
summaries and pairwise Fisher exact co-occurrence / mutual-exclusion statistics from
``results/per_cell_viral.tsv`` and ``results/viral_summary.tsv`` without touching
``results/``.
"""

from __future__ import annotations

import itertools
import logging
import os
from collections.abc import Iterable
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, fisher_exact

from viralscan._internal.constants import SIBLING_VIRUS_PAIRS

log = logging.getLogger("viralscan")

PAIR_COLUMNS = [
    "virus_a",
    "virus_b",
    "n_coinfected",
    "n_a",
    "n_b",
    "n_total",
    "pct_a_with_b",
    "pct_b_with_a",
    "jaccard",
    "expected_coinfected",
    "OR",
    "pvalue",
    "padj",
    "sibling_bleed_warning",
    "same_genus",
    "same_family",
]

CELL_COLUMNS = [
    "barcode",
    "n_viruses",
    "viruses",
    "total_viral_molecules",
    "is_called_cell",
]


def _is_truthy_detected(df: pd.DataFrame) -> pd.Series:
    """Match :meth:`viralscan.Run.detected` boolean + alignment-only semantics."""
    if "detected" not in df.columns:
        return pd.Series(False, index=df.index, dtype=bool)
    value = df["detected"].fillna("").astype(str).str.strip().str.lower()
    blank = value == ""
    if "detection_source" in df.columns:
        blank &= df["detection_source"].fillna("").astype(str).str.strip() == "alignment_only"
    return (value == "true") | blank


def _bleed_flagged_viruses(summary_df: pd.DataFrame) -> set[str]:
    """Return virus names carrying a ``possible_em_bleed`` sibling cross-map note."""
    if (
        summary_df.empty
        or "virus_name" not in summary_df.columns
        or "sibling_crossmap_note" not in summary_df.columns
    ):
        return set()
    notes = summary_df["sibling_crossmap_note"].fillna("").astype(str).str.lower()
    flagged = summary_df.loc[notes.str.contains("possible_em_bleed", regex=False), "virus_name"]
    return {str(v) for v in flagged.dropna() if str(v).strip()}


def select_coinfection_viruses(
    summary_df: pd.DataFrame,
    *,
    detected_only: bool = True,
    exclude_contaminants: bool = True,
    exclude_bleed: bool = True,
    viruses: str | Iterable[str] | None = None,
) -> tuple[list[str], set[str]]:
    """Select viruses eligible for coinfection analysis and return bleed-flagged names.

    When ``viruses`` is supplied explicitly, it overrides ``detected_only``,
    ``exclude_contaminants``, and ``exclude_bleed`` so callers can inspect any named
    panel subset while still receiving accurate ``sibling_bleed_warning`` annotations.
    """
    bleed_flagged = _bleed_flagged_viruses(summary_df)

    if viruses is not None:
        raw = [viruses] if isinstance(viruses, str) else list(viruses)
        selected = sorted({str(v) for v in raw if str(v).strip()})
        return selected, bleed_flagged

    if summary_df.empty or "virus_name" not in summary_df.columns:
        return [], bleed_flagged

    mask = pd.Series(True, index=summary_df.index, dtype=bool)
    if detected_only:
        mask &= _is_truthy_detected(summary_df)
    if exclude_contaminants and "role" in summary_df.columns:
        role = summary_df["role"].fillna("").astype(str).str.strip().str.lower()
        mask &= role != "contaminant"
    if exclude_bleed and bleed_flagged:
        mask &= ~summary_df["virus_name"].astype(str).isin(bleed_flagged)

    selected = sorted(
        {str(v) for v in summary_df.loc[mask, "virus_name"].dropna() if str(v).strip()}
    )
    return selected, bleed_flagged


def _bh_adjust_with_nan(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR over finite p-values, preserving NaN entries."""
    out = np.full(len(pvals), np.nan, dtype=float)
    finite = np.isfinite(pvals)
    if np.any(finite):
        out[finite] = false_discovery_control(pvals[finite], method="bh")
    return out


def _packaged_taxonomy() -> dict[str, tuple[str, str]]:
    """Map virus display/species names to ``(genus, family)`` from packaged reference tables."""
    from viralscan._internal.virus_catalog import load_catalogue

    data_dir = Path(__file__).resolve().parents[1] / "data"
    tax_by_taxid: dict[str, tuple[str, str]] = {}
    out: dict[str, tuple[str, str]] = {}

    tax_path = data_dir / "virus_taxonomy.tsv"
    if tax_path.is_file():
        df = pd.read_csv(tax_path, sep="\t", dtype=str).fillna("")
        for _, r in df.iterrows():
            pair = (r.get("genus", "").strip(), r.get("family", "").strip())
            if not any(pair):
                continue
            tid = r.get("taxid", "").strip()
            if tid:
                tax_by_taxid[tid] = pair
            for col in ("name", "species"):
                nm = r.get(col, "").strip()
                if nm:
                    out[nm] = pair

    for row in load_catalogue():
        tid = str(row.get("taxid", "")).strip()
        raw_pair = (str(row.get("genus", "")).strip(), str(row.get("family", "")).strip())
        # Prefer standardized NCBI ICTV taxonomy by taxid over legacy catalogue family names.
        tax_g, tax_f = tax_by_taxid.get(tid, ("", ""))
        pair = (tax_g or raw_pair[0], tax_f or raw_pair[1])
        if not any(pair):
            continue
        for col in ("species", "common_name", "organism"):
            nm = str(row.get(col, "")).strip()
            if nm:
                out.setdefault(nm, pair)
    return out


def taxonomy_by_virus(identity_df: pd.DataFrame | None = None) -> dict[str, tuple[str, str]]:
    """Build ``virus_name -> (genus, family)`` from packaged tables plus ``virus_identity.tsv``.

    Prefers standardized NCBI Taxonomy columns (``genus_ncbi``, ``family_ncbi``) when
    present so legacy ICTV aliases (e.g. ``Herpesviridae`` vs ``Orthoherpesviridae``)
    compare consistently across viruses.
    """
    out = _packaged_taxonomy()
    if identity_df is None or identity_df.empty or "virus_name" not in identity_df.columns:
        return out
    df = identity_df.fillna("")
    if "viral" in df.columns:
        df = df[df["viral"].astype(str).str.strip().str.lower() == "true"]
    # Only need one representative row per virus_name.
    for _, r in df.drop_duplicates(subset=["virus_name"]).iterrows():
        vname = str(r.get("virus_name", "")).strip()
        if not vname:
            continue
        family = str(r.get("family_ncbi", "")).strip() or str(r.get("family", "")).strip()
        raw_genus = str(r.get("genus", "")).strip()
        ncbi_genus = str(r.get("genus_ncbi", "")).strip()
        # For Anelloviridae, the curated accession-level ICTV genus takes precedence
        # over coarse NCBI taxid lineage genus where 18 catalog rows disagree.
        if family.lower() == "anelloviridae" and raw_genus:
            genus = raw_genus
        else:
            genus = ncbi_genus or raw_genus
        if genus or family:
            prev_g, prev_f = out.get(vname, ("", ""))
            out[vname] = (genus or prev_g, family or prev_f)
    return out


def sibling_groups_by_virus(identity_df: pd.DataFrame | None = None) -> dict[str, str]:
    """Map virus display names to canonical ``sibling_group`` from identity/catalogue tables."""
    from viralscan._internal.virus_catalog import load_catalogue

    groups: dict[str, str] = {}
    for row in load_catalogue():
        sg = str(row.get("sibling_group", "")).strip()
        if not sg:
            continue
        for col in ("species", "common_name", "organism"):
            nm = str(row.get(col, "")).strip()
            if nm:
                groups.setdefault(nm, sg)
    if (
        identity_df is not None
        and not identity_df.empty
        and "virus_name" in identity_df.columns
        and "sibling_group" in identity_df.columns
    ):
        df = identity_df.fillna("")
        for _, r in df.drop_duplicates(subset=["virus_name"]).iterrows():
            vname = str(r.get("virus_name", "")).strip()
            sg = str(r.get("sibling_group", "")).strip()
            if vname and sg:
                groups[vname] = sg
    return groups


def coinfection_pairs(
    cells_df: pd.DataFrame,
    *,
    n_total_cells: int | None = None,
    selected_viruses: Iterable[str] | None = None,
    bleed_viruses: Iterable[str] | None = None,
    taxonomy: dict[str, tuple[str, str]] | None = None,
    sibling_groups: dict[str, str] | None = None,
) -> pd.DataFrame:
    """Compute pairwise viral co-occurrence and two-sided Fisher exact tests.

    Tests both co-occurrence (``OR > 1``) and mutual exclusion (``OR < 1``) over the
    ``2x2`` contingency table ``[[a, b], [c, d]]`` against ``n_total_cells``. When
    ``n_total_cells`` is ``None``, overlap counts and Jaccard similarity are returned
    with ``NaN`` statistical fields rather than fabricating an uninfected denominator.
    """
    if n_total_cells is not None and n_total_cells < 0:
        raise ValueError(f"n_total_cells must be non-negative, got {n_total_cells}")

    bleed = set(bleed_viruses or ())
    tax = _packaged_taxonomy() if taxonomy is None else taxonomy
    sibs = sibling_groups_by_virus() if sibling_groups is None else sibling_groups
    if cells_df.empty or "barcode" not in cells_df.columns or "virus_name" not in cells_df.columns:
        work = pd.DataFrame(columns=["barcode", "virus_name"])
    else:
        work = (
            cells_df[["barcode", "virus_name"]]
            .dropna()
            .assign(
                barcode=lambda d: d["barcode"].astype(str),
                virus_name=lambda d: d["virus_name"].astype(str),
            )
            .drop_duplicates()
        )

    if selected_viruses is not None:
        virus_list = sorted({str(v) for v in selected_viruses if str(v).strip()})
        work = work[work["virus_name"].isin(virus_list)]
    else:
        virus_list = sorted(work["virus_name"].unique().tolist())

    if len(virus_list) < 2:
        return pd.DataFrame(columns=PAIR_COLUMNS)

    barcodes_by_virus: dict[str, set[str]] = {v: set() for v in virus_list}
    for virus, grp in work.groupby("virus_name", sort=False):
        barcodes_by_virus[str(virus)] = set(grp["barcode"].tolist())

    rows: list[dict[str, Any]] = []
    for virus_a, virus_b in itertools.combinations(virus_list, 2):
        set_a = barcodes_by_virus[virus_a]
        set_b = barcodes_by_virus[virus_b]
        a = len(set_a & set_b)
        b = len(set_a - set_b)
        c = len(set_b - set_a)
        n_a = a + b
        n_b = a + c
        union = a + b + c
        jaccard = round(a / union, 6) if union > 0 else 0.0
        pct_a_with_b = round((a / n_a) * 100.0, 4) if n_a > 0 else 0.0
        pct_b_with_a = round((a / n_b) * 100.0, 4) if n_b > 0 else 0.0

        if n_total_cells is not None:
            d = n_total_cells - union
            if d < 0:
                raise ValueError(
                    f"n_total_cells ({n_total_cells}) is smaller than union of infected "
                    f"barcodes ({union}) for pair ({virus_a!r}, {virus_b!r})."
                )
            expected = round((n_a * n_b) / n_total_cells, 4) if n_total_cells > 0 else float("nan")
            n_total_out: int | Any = int(n_total_cells)
            # Zero-margin pairs (e.g. alignment_only rows with 0 kallisto cells or
            # ubiquitous 100% presence) have degenerate 2x2 tables; mark NaN so they
            # do not emit p=1.0 and inflate the Benjamini-Hochberg denominator.
            if (
                n_total_cells == 0
                or n_a == 0
                or n_b == 0
                or n_a == n_total_cells
                or n_b == n_total_cells
            ):
                or_val = float("nan")
                p_val = float("nan")
            else:
                odds_ratio, pvalue = fisher_exact([[a, b], [c, d]], alternative="two-sided")
                or_val = float(odds_ratio)
                p_val = float(pvalue)
        else:
            n_total_out = pd.NA
            expected = float("nan")
            or_val = float("nan")
            p_val = float("nan")

        sg_a = sibs.get(virus_a, "")
        sg_b = sibs.get(virus_b, "")
        is_sibling = (
            SIBLING_VIRUS_PAIRS.get(virus_a) == virus_b
            or SIBLING_VIRUS_PAIRS.get(virus_b) == virus_a
            or (bool(sg_a) and sg_a == sg_b)
        )
        bleed_warn = (virus_a in bleed) or (virus_b in bleed) or is_sibling
        genus_a, family_a = tax.get(virus_a, ("", ""))
        genus_b, family_b = tax.get(virus_b, ("", ""))
        same_genus = bool(genus_a and genus_b and genus_a.lower() == genus_b.lower())
        same_family = bool(family_a and family_b and family_a.lower() == family_b.lower())

        rows.append(
            {
                "virus_a": virus_a,
                "virus_b": virus_b,
                "n_coinfected": int(a),
                "n_a": int(n_a),
                "n_b": int(n_b),
                "n_total": n_total_out,
                "pct_a_with_b": pct_a_with_b,
                "pct_b_with_a": pct_b_with_a,
                "jaccard": jaccard,
                "expected_coinfected": expected,
                "OR": or_val,
                "pvalue": p_val,
                "sibling_bleed_warning": bool(bleed_warn),
                "same_genus": same_genus,
                "same_family": same_family,
            }
        )

    result = pd.DataFrame(rows)
    result["padj"] = _bh_adjust_with_nan(result["pvalue"].to_numpy(dtype=float))
    return (
        result[PAIR_COLUMNS]
        .sort_values(
            ["n_coinfected", "padj", "pvalue", "virus_a", "virus_b"],
            ascending=[False, True, True, True, True],
            na_position="last",
        )
        .reset_index(drop=True)
    )


def coinfection_cells(
    cells_df: pd.DataFrame,
    *,
    min_viruses: int = 2,
    selected_viruses: Iterable[str] | None = None,
) -> pd.DataFrame:
    """Return one row per barcode carrying at least ``min_viruses`` distinct viruses."""
    if min_viruses < 1:
        raise ValueError(f"min_viruses must be >= 1, got {min_viruses}")

    if cells_df.empty or "barcode" not in cells_df.columns or "virus_name" not in cells_df.columns:
        return pd.DataFrame(columns=CELL_COLUMNS)

    work = cells_df.dropna(subset=["barcode", "virus_name"]).copy()
    work["barcode"] = work["barcode"].astype(str)
    work["virus_name"] = work["virus_name"].astype(str)

    if selected_viruses is not None:
        allowed = {str(v) for v in selected_viruses if str(v).strip()}
        work = work[work["virus_name"].isin(allowed)]

    if work.empty:
        return pd.DataFrame(columns=CELL_COLUMNS)

    has_mol = "viral_molecules_total_est" in work.columns
    has_called = "is_called_cell" in work.columns
    if has_mol:
        work["_mol"] = pd.to_numeric(work["viral_molecules_total_est"], errors="coerce")
    else:
        work["_mol"] = np.nan
    if has_called:
        work["_called"] = work["is_called_cell"].astype(str).str.strip().str.lower() == "true"
    else:
        work["_called"] = False

    # Collapse any accidental duplicate (barcode, virus_name) rows safely.
    per_bv = work.groupby(["barcode", "virus_name"], as_index=False, sort=False).agg(
        _mol=("_mol", "sum"),
        _called=("_called", "any"),
    )

    rows: list[dict[str, Any]] = []
    for barcode, grp in per_bv.groupby("barcode", sort=False):
        vlist = sorted(grp["virus_name"].tolist())
        if len(vlist) < min_viruses:
            continue
        mol_total = float(grp["_mol"].sum()) if has_mol else float("nan")
        rows.append(
            {
                "barcode": str(barcode),
                "n_viruses": len(vlist),
                "viruses": ";".join(vlist),
                "total_viral_molecules": mol_total,
                "is_called_cell": bool(grp["_called"].any()),
            }
        )

    if not rows:
        return pd.DataFrame(columns=CELL_COLUMNS)

    return (
        pd.DataFrame(rows)[CELL_COLUMNS]
        .sort_values(
            ["n_viruses", "total_viral_molecules", "barcode"],
            ascending=[False, False, True],
            na_position="last",
        )
        .reset_index(drop=True)
    )


def write_coinfection_table(df: pd.DataFrame, out_path: Path | str) -> Path:
    """Write a coinfection summary table to ``out_path`` (always under ``posthoc/``)."""
    path = Path(out_path)
    os.makedirs(path.parent, exist_ok=True)
    df.to_csv(path, sep="\t", index=False)
    log.info("Wrote %s", path)
    return path
