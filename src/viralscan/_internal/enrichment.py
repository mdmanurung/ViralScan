"""Cell-type enrichment utilities.

Extracted from ``scripts/detection.py`` so these functions can be imported and
tested independently without triggering the Snakemake magic-globals that are
evaluated at ``detection.py`` module level.
"""

from __future__ import annotations

import logging
import os
from collections.abc import Iterable
from typing import Any

import numpy as np
import numpy.typing as npt
import pandas as pd
from scipy.stats import false_discovery_control, fisher_exact

from viralscan._internal.runconfig import RunConfig
from viralscan._internal.utils import (
    infected_masks,
    resolve_count_matrix,
    strip_gem_group,
    virus_molecules_per_cell,
)

log = logging.getLogger("viralscan")


def _bh_adjust(pvals: list[float] | npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """Benjamini-Hochberg correction over finite p-values, preserving NaN entries."""
    arr = np.asarray(pvals, dtype=float)
    out = np.full(arr.shape, np.nan, dtype=float)
    finite = np.isfinite(arr)
    if np.any(finite):
        out[finite] = false_discovery_control(arr[finite], method="bh")
    return out


def cell_type_enrichment(
    adata: Any,
    group_by_virus: dict[str, list[str]],
    cfg: RunConfig,
    viral_count_matrix: Any | None = None,
    host_called_barcodes: Iterable[str] | None = None,
) -> pd.DataFrame:
    """Compute per-virus enrichment by cell type using Fisher exact tests.

    ``viral_count_matrix`` lets callers use the same primary-call matrix that
    drove Detection while preserving AnnData metadata and cell-type labels.
    """
    cell_types_path = cfg.cell_types
    if not cell_types_path:
        return pd.DataFrame()

    if not os.path.exists(cell_types_path):
        log.warning("cell_types CSV not found at %s; skipping enrichment.", cell_types_path)
        return pd.DataFrame()

    try:
        labels = pd.read_csv(cell_types_path)
    except (OSError, pd.errors.ParserError) as exc:
        log.warning("Failed to read cell_types CSV (%s); skipping enrichment.", exc)
        return pd.DataFrame()

    if labels.empty:
        return pd.DataFrame()

    if "barcode" not in labels.columns or "cell_type" not in labels.columns:
        # Fallback for files with unnamed first two columns.
        if len(labels.columns) >= 2:
            labels = labels.rename(
                columns={labels.columns[0]: "barcode", labels.columns[1]: "cell_type"}
            )
        else:
            log.warning("cell_types CSV must contain barcode and cell_type columns; skipping.")
            return pd.DataFrame()

    labels = labels[["barcode", "cell_type"]].dropna()
    if labels.empty:
        return pd.DataFrame()

    # A 10x "-1" suffix on only one side must not drop cells (RUN-CORRECT-01).
    labels["barcode"] = labels["barcode"].astype(str).map(strip_gem_group)
    labels["cell_type"] = labels["cell_type"].astype(str)
    labels = labels.drop_duplicates()
    conflicts = labels.loc[labels["barcode"].duplicated(keep=False), "barcode"].unique()
    if len(conflicts):
        raise ValueError(f"Conflicting cell_type labels for barcode(s): {conflicts[:5].tolist()}")

    obs_labels = pd.DataFrame(
        {"barcode": adata.obs_names.astype(str).map(strip_gem_group), "idx": range(adata.n_obs)}
    )
    # "AAAC-1" and "AAAC" in obs would merge into one cell here and inflate n_total.
    distinct = obs_labels.assign(raw=adata.obs_names.astype(str)).drop_duplicates("raw")
    collide = distinct.loc[distinct["barcode"].duplicated(keep=False), "barcode"].unique()
    if len(collide):
        raise ValueError(
            f"obs barcodes collide after stripping the 10x '-1' suffix: {collide[:5].tolist()}"
        )
    if host_called_barcodes is not None:
        # Two-step runs omit uninfected host cells from the viral matrix `adata.obs_names`:
        # retain labeled host-called cells as uninfected (idx=-1) so n_total/pct/OR/p use
        # the true host cell universe.
        host_set = {strip_gem_group(str(b)) for b in host_called_barcodes}
        merged = labels.merge(obs_labels, on="barcode", how="left")
        in_universe = merged["idx"].notna() | merged["barcode"].isin(host_set)
        merged = merged[in_universe].copy()
        merged["idx"] = merged["idx"].fillna(-1).astype(int)
    else:
        merged = obs_labels.merge(labels, on="barcode", how="left")
        merged = merged[merged["cell_type"].notna()].copy()
    if merged.empty:
        log.warning("No barcodes overlap between AnnData and cell_types CSV; skipping.")
        return pd.DataFrame()

    idx = merged["idx"].to_numpy(dtype=int)
    cell_types = merged["cell_type"].to_numpy()
    unique_cell_types = sorted(pd.unique(cell_types))
    type_masks = {ct: (cell_types == ct) for ct in unique_cell_types}

    rows = []
    count_matrix = resolve_count_matrix(viral_count_matrix, adata)
    for virus, gene_list in group_by_virus.items():
        valid_genes = [g for g in gene_list if g in adata.var_names]
        if not valid_genes:
            continue

        # The same infected rule as detection and the UMAP (AUD-06).
        infected_mask, _ = infected_masks(
            virus_molecules_per_cell(adata, count_matrix, valid_genes),
            cfg.infected_min_molecules,
        )
        infected_in_labeled = np.where(idx >= 0, infected_mask[np.maximum(idx, 0)], False)
        total_infected = int(np.sum(infected_in_labeled))
        degenerate = total_infected == 0 or len(unique_cell_types) < 2

        for ct in unique_cell_types:
            ct_mask = type_masks[ct]
            n_total = int(ct_mask.sum())
            if n_total == 0:
                continue

            a = int(np.sum(infected_in_labeled[ct_mask]))
            b = int(n_total - a)
            c = int(np.sum(infected_in_labeled[~ct_mask]))
            d = int(np.sum((~infected_in_labeled)[~ct_mask]))

            if degenerate or (b + d) == 0:
                or_val = float("nan")
                p_val = float("nan")
            else:
                odds_ratio, pvalue = fisher_exact([[a, b], [c, d]], alternative="greater")
                or_val = float(odds_ratio)
                p_val = float(pvalue)
            rows.append(
                {
                    "virus": virus,
                    "cell_type": ct,
                    "n_infected": a,
                    "n_total": n_total,
                    "pct": round((a / n_total) * 100, 4),
                    "OR": or_val,
                    "pvalue": p_val,
                }
            )

    if not rows:
        return pd.DataFrame()

    result = pd.DataFrame(rows)
    result["padj"] = _bh_adjust(result["pvalue"].to_numpy())
    return (
        result[["virus", "cell_type", "n_infected", "n_total", "pct", "OR", "pvalue", "padj"]]
        .sort_values(["virus", "padj", "pvalue", "cell_type"])
        .reset_index(drop=True)
    )


def write_cell_type_enrichment(
    cell_type_df: pd.DataFrame, outputpath: str, results_dir: str | None = None
) -> str | None:
    """Write cell-type enrichment table when data are available.

    The table goes to ``<outputpath>/results`` unless ``results_dir`` names another folder.
    """
    results_dir = results_dir or os.path.join(outputpath, "results")
    out_path = os.path.join(results_dir, "cell_type_enrichment.tsv")
    if cell_type_df is None or cell_type_df.empty:
        # A rerun that finds nothing must not leave the previous run's table behind.
        if os.path.exists(out_path):
            os.remove(out_path)
        return None

    os.makedirs(results_dir, exist_ok=True)
    cell_type_df.to_csv(out_path, sep="\t", index=False)
    log.info("Wrote %s", out_path)
    return out_path
