"""
The detection scripts uses the gene IDs found in the analysis script and checks
for presence of the gene IDs in the sample (according to kb count). It also
Creates visualizations (except for the umap), e.g. a barplot and a plot showing
super expressors.
"""

# Importing packages
import base64
import csv
import datetime
import functools
import hashlib
import json
import os
import re
from collections import Counter
from collections.abc import Mapping
from pathlib import Path
from typing import Any, NamedTuple, Optional

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

from viralscan._internal import anello_align
from viralscan._internal.constants import SIBLING_CROSSMAP_RATIO_THRESHOLD
from viralscan._internal.contract import COUNT_SCHEMA_VERSION, SCHEMA_VERSION
from viralscan._internal.defaults import DEFAULTS
from viralscan._internal.enrichment import cell_type_enrichment, write_cell_type_enrichment
from viralscan._internal.multimapping import (
    em_nonconvergence_note,
    select_detection_matrix,
    should_write_multimap_evidence,
    summarize_multimap_evidence,
    write_multimap_evidence,
)
from viralscan._internal.outputs import V3Outputs, result_files
from viralscan._internal.run_context import RunContext
from viralscan._internal.scripts.cellcalling import COMPARABLE_CELL_MIN_UMI, CellCallingError
from viralscan._internal.sensitivity import (
    SENSITIVITY_COLUMNS,
    CaptureScope,
    PositiveControl,
    SensitivityRecord,
    capture_interval,
    scoped_capture,
    sensitivity_record,
    sensitivity_statement,
    verify_exact_control,
)
from viralscan._internal.star_hostvirus import STAR_SUMMARY_COLUMNS
from viralscan._internal.super_expressor import call_super_expressors
from viralscan._internal.tier_measures import features_supported
from viralscan._internal.utils import (
    INFECTED_RELATIVE_TOLERANCE,
    get_layer,
    infected_masks,
    matrix_for_genes,
    resolve_count_matrix,
    setup_script_logging,
    strip_gem_group,
    virus_molecules_per_cell,
)
from viralscan._internal.utils import (
    host_gene_mask as roles_host_mask,
)
from viralscan._internal.viral_loci import read_loci
from viralscan._internal.virus_catalog import merged_name_map
from viralscan._internal.virus_grouping import (
    HOST_HOMOLOGY_LOCUS_COLUMNS,
    HOST_HOMOLOGY_NOT_MEASURED,
    group_genes_by_identity,
    group_genes_by_virus,
    host_homology_by_virus,
    host_homology_loci,
    legacy_artifact_risk,
    legacy_claim_scope,
    legacy_eve_risk,
    legacy_sibling_groups,
    load_run_identity,
    reconcile_identity_to_matrix,
    virus_facts,
)
from viralscan._internal.virus_rollup import (
    assignment_columns,
    group_summaries,
    write_group_summaries,
)

log = setup_script_logging()


def group_genes(gene_ids, table=None):
    """Group viral gene IDs by virus: by ``virus_key`` from the table, else legacy prefix."""
    if table is not None:
        return group_genes_by_identity(gene_ids, table)
    return group_genes_by_virus(gene_ids, merged_name_map())


def _in_barcode_set(obs_names, barcodes) -> np.ndarray:
    """Membership of ``obs_names`` in a host barcode set, ignoring a ``-1`` gem-group suffix.

    The host sets are suffix-stripped (cellcalling), so the raw obs_names must be too (B-10).
    """
    wanted = {strip_gem_group(str(b)) for b in barcodes}
    mask = np.array([strip_gem_group(str(b)) in wanted for b in obs_names], dtype=bool)
    if not mask.any():
        # B-10 (user decision 2026-11-04): zero overlap is a valid outcome for an external host list.
        # Warn with the counts and continue; the caller's empty mask gives NA rates, never a raise.
        log.warning(
            "No barcode of the count matrix (%d) is in the host barcode set (%d); "
            "the host-based cell sets are empty for this run.",
            len(obs_names),
            len(wanted),
        )
    return mask


def _gene_counts_from_matrix(matrix, gene_idx):
    gene_counts = matrix[:, gene_idx]
    if hasattr(gene_counts, "toarray"):
        gene_counts = gene_counts.toarray()
    return gene_counts


def _sum_axis(matrix, axis):
    values = matrix.sum(axis=axis)
    if hasattr(values, "A1"):
        return values.A1
    return np.asarray(values).reshape(-1)


def _count_value(value, ndigits=6):
    """Preserve fractional multimapper counts while keeping whole counts tidy."""
    value = float(value)
    rounded = round(value)
    # Match NumPy's default inequality only while the integer is exactly float64.
    close = (
        abs(value - rounded) <= 1e-8 + 1e-5 * abs(rounded)
        if abs(rounded) <= 2**53
        else np.isclose(value, rounded)
    )
    if close:
        return int(rounded)
    return round(value, ndigits)


def _requested_column_view(matrix, names, viral_accessions, pos):
    """Return ``(matrix, index_map)`` for per-column totals.

    For a reusable accession sequence and a plain 2-D CSR matrix whose width matches
    ``names``, a local CSR copy holding only the requested columns (first-seen order)
    is returned, so each column total scans fewer stored entries. Every other case
    (generators, CSC/dense/other layouts, mismatched width, no or all columns
    requested) returns the original matrix and the identity map. The caller's matrix
    is never modified and the per-column ``toarray().sum()`` reduction is unchanged.
    """
    if (
        isinstance(viral_accessions, (list, tuple))
        and type(matrix) in (sparse.csr_matrix, sparse.csr_array)
        and matrix.ndim == 2
        and matrix.shape[1] == len(names)
    ):
        try:
            wanted = list(dict.fromkeys(pos[g] for g in viral_accessions if g in pos))
        except TypeError:  # unhashable accession: let the original path raise
            wanted = []
        if 0 < len(wanted) < matrix.shape[1]:
            local = {col: k for k, col in enumerate(wanted)}
            return matrix[:, wanted], local.__getitem__
    return matrix, lambda i: i


def detect_genes(var_names, matrix, viral_accessions, threshold=1, groups=None):
    """Return {gene_id: total_count} for viral genes meeting the threshold.

    Pure and importable. ``var_names`` may be a list or a pandas Index; counts
    are summed across all cells and compared with an inclusive ``>=`` threshold carrying
    the same relative slack as :func:`viralscan._internal.utils.infected_masks`
    (``INFECTED_RELATIVE_TOLERANCE``), so a molecule split k ways whose float parts sum to
    just under 1 is not dropped (audit P9-03).

    With ``groups`` ({virus: [gene_id]}), the threshold applies to each virus's
    summed count (MECH-B) and every nonzero gene of a passing virus is reported,
    so a virus spread thinly over many genes is neither missed nor undercounted.
    Without it, each gene is its own group (the pre-v3 per-gene rule).
    """
    names = list(var_names)
    if len(set(names)) != len(names):
        dupes = sorted(n for n, k in Counter(names).items() if k > 1)
        raise ValueError(f"detect_genes: duplicate var_names {dupes[:5]!r}; make them unique first")
    pos = {gene_id: i for i, gene_id in enumerate(names)}
    column_matrix, column_of = _requested_column_view(matrix, names, viral_accessions, pos)
    totals = {
        g: _gene_counts_from_matrix(column_matrix, column_of(pos[g])).sum()
        for g in viral_accessions
        if g in pos
    }
    bad = sorted(g for g, t in totals.items() if not np.isfinite(t))
    if bad:
        raise ValueError(f"detect_genes: non-finite counts (NaN/inf) in viral gene(s) {bad[:5]!r}")
    if groups is None:
        groups = {g: [g] for g in totals}
    found = {}
    for genes in groups.values():
        member = {g: totals[g] for g in genes if g in totals}
        if sum(member.values()) >= threshold * (1.0 - INFECTED_RELATIVE_TOLERANCE):
            found.update({g: c for g, c in member.items() if c > 0})
    return found


def preprocessing(config, kb, file):
    """
    This function checks which viral gene IDs have been found in the
    sample according to the accession list from analysis.py.
    ---------------------------------------------------------------------
    Returns:
        adata (anndata.AnnData): h5ad file of kb-python used for further
            analysis
        found_genes (dict): dictionary containing information of the gene
            IDs found and the gene counts
        output (str): the path to the output directory defined by the user
        viral_accessions (list[str]): viral accessions read from analysis.py output
        detection_matrix: count matrix used for primary viral calls
        index_groups (dict): {virus: [gene_id]} over every indexed viral gene
    """
    output = config.output
    identity = load_run_identity(output)
    if identity is not None:
        # The table is the viral/host partition (and what multimap.py used).
        # Sorted so group order matches the analysis.txt order of older runs.
        viral_accessions = sorted(identity.viral_gene_ids())
    else:
        log.warning(
            "No results/virus_identity.tsv in %s: using log/analysis.txt and the "
            "legacy prefix naming rules.",
            output,
        )
        viral_accessions = list()
        with open(file) as viral_file:
            for f in viral_file:
                viral_accessions.append(f.strip())

    adata = sc.read_h5ad(str(kb.current_adata(multimapping=config.multimapping)))
    # Duplicate accessions in the reference make gene-name -> column lookup
    # ambiguous. Renaming (var_names_make_unique) would silently drop the renamed
    # copy's counts, since the viral accession list still carries the original name.
    # Fail loud with an actionable message instead.
    if not adata.var_names.is_unique:
        dups = adata.var_names[adata.var_names.duplicated()].unique().tolist()
        raise ValueError(
            f"Reference has {len(dups)} duplicate gene IDs (e.g. {dups[:5]}); counts for "
            "duplicates cannot be attributed unambiguously. Rebuild the reference with "
            "unique gene_ids (kb ref collapses one var_name per gene_id)."
        )
    if config.multimapping:
        if adata.uns.get("count_schema_version") != COUNT_SCHEMA_VERSION:
            raise ValueError("Multimapping output is not a ViralScan v3 count schema; rebuild it.")

    if identity is not None:
        reconcile_identity_to_matrix(
            identity, adata.var_names, Path(output) / "results" / "virus_identity.tsv"
        )
    detection_matrix = select_detection_matrix(adata, config)
    index_groups = group_genes([g for g in viral_accessions if g in adata.var_names], identity)[0]
    found_genes = detect_genes(
        adata.var_names,
        detection_matrix,
        viral_accessions,
        config.detection_threshold,
        groups=index_groups,
    )
    return adata, found_genes, output, viral_accessions, detection_matrix, index_groups, identity


def _file_safe(name):
    """``name`` with path separators and reserved characters replaced by ``_``."""
    return re.sub(r'[\\/:*?"<>|\x00-\x1f]', "_", str(name))


def histogram(adata, found_genes, identity_table, outputpath, config, viral_count_matrix=None):
    """
    This function creates a histogram showing the gene IDs found sorted
    on the UMI counts.
    ---------------------------------------------------------------------
    Returns:
        adata (anndata.AnnData): h5ad file of kb-python used for further
            analysis
        found_genes (dict): dictionary containing information of the gene
            IDs found and the gene counts
        output (str): the path to the output directory defined by the user

    """
    count_matrix = resolve_count_matrix(viral_count_matrix, adata)
    gene_counts = _sum_axis(count_matrix, 0)

    # Create dataframe with gene IDs and UMI counts
    df = pd.DataFrame({"gene_id": adata.var_names, "UMI_count": gene_counts})

    # Group found genes by virus (virus_key from the identity table).
    group_by_virus, detected_viral_genes = group_genes(found_genes, identity_table)

    # Check if user wants visualizations
    if config.visual:
        from viralscan._internal.figure_style import (
            FONT_PT,
            PAGE_MM,
            TOL_BRIGHT,
            figsize_mm,
            house_rc_context,
            style_axes,
        )

        os.makedirs(f"{outputpath}/plots/", exist_ok=True)
        for virus in group_by_virus:
            virus_list = group_by_virus[virus]
            if len(virus_list) > 20:
                virus_list = virus_list[:20]
            df_virus = df[df["gene_id"].isin(virus_list)]
            # Sort ascending so the highest-abundance feature sits at the top of barh().
            df_virus_sorted = df_virus.sort_values(by="UMI_count", ascending=True).reset_index(
                drop=True
            )
            height_mm = max(55.0, 22.0 + 5.5 * len(df_virus_sorted))
            with house_rc_context():
                fig, ax = plt.subplots(
                    figsize=figsize_mm(PAGE_MM["double"], height_mm), layout="constrained"
                )
                ax.barh(
                    df_virus_sorted["gene_id"].astype(str),
                    df_virus_sorted["UMI_count"],
                    color=TOL_BRIGHT[0],
                    height=0.65,
                )
                max_count = (
                    float(df_virus_sorted["UMI_count"].max()) if len(df_virus_sorted) else 0.0
                )
                ax.set_xlim(0.0, max_count * 1.18 if max_count > 0.0 else 1.0)
                if len(df_virus_sorted) <= 12:
                    for patch in ax.patches:
                        val = patch.get_width()
                        ax.annotate(
                            f"{val:,.0f}",
                            (val, patch.get_y() + patch.get_height() / 2.0),
                            ha="left",
                            va="center",
                            fontsize=FONT_PT["small"],
                            color="black",
                            xytext=(3, 0),
                            textcoords="offset points",
                        )
                style_axes(ax)
                ax.set_xlabel("Allocated viral molecules")
                ax.set_ylabel("Viral feature")
                ax.set_title(f"{virus}", loc="left")
                fig.savefig(f"{outputpath}/plots/{_file_safe(virus)}_histogram.png", dpi=300)
                plt.close(fig)
    return group_by_virus, detected_viral_genes


def super_expressor(
    adata,
    virus,
    viral_gene_ids,
    outputpath,
    config,
    viral_count_matrix=None,
    *,
    identity=None,
    host_gene_mask=None,
    called_mask=None,
    ambient_viral_fraction_ub95=None,
    unique_count_matrix=None,
):
    """Identify and plot super-expressor cells using principled ambient/depth calling.

    Combines empty-droplet ambient (or host-depth proportional) Poisson BH-FDR excess,
    viral-fraction and fold-enrichment floors, adaptive 1- vs 2-component bimodal BIC
    splitting on positive cells, and multi-gene unique-molecule breadth, alongside
    threshold-free Gini/top-1% concentration metrics. Falls back to
    ``config.se_threshold`` when host depth is unavailable; legacy ``n_high_burden``
    (count >= ``config.se_threshold``) is always retained in the JSON.

    The caller's AnnData is not modified. Missing host depth is not estimable.
    """
    from viralscan._internal.run_safety import sha256_file, software_identity

    if adata.n_obs == 0:
        raise ValueError("super_expressor: the dataset has no cells, nothing to plot.")
    universe = np.ones(adata.n_obs, dtype=bool) if called_mask is None else np.asarray(called_mask)
    if universe.dtype != bool or universe.shape != (adata.n_obs,):
        raise ValueError("called_mask must be boolean with one value per barcode")
    host = None if host_gene_mask is None else np.asarray(host_gene_mask)
    if host is not None and (host.dtype != bool or host.shape != (adata.n_vars,)):
        raise ValueError("host_gene_mask must be boolean with one value per feature")
    matched_genes = adata.var_names[adata.var_names.isin(viral_gene_ids)]
    if matched_genes.empty:
        raise ValueError("None of the provided viral gene IDs were found in the dataset.")
    count_matrix = resolve_count_matrix(viral_count_matrix, adata)
    full_viral_umi = pd.Series(
        _sum_axis(matrix_for_genes(adata, count_matrix, list(matched_genes)), 1),
        index=adata.obs_names,
    )
    viral_umi = full_viral_umi.iloc[universe]
    host_depth = (
        None
        if host is None
        else pd.Series(_sum_axis(adata.X[:, host], 1), index=adata.obs_names).iloc[universe]
    )
    total_host = 0.0 if host_depth is None else float(host_depth.sum())
    null = None if total_host == 0 else viral_umi.sum() * host_depth / total_host
    null_status = "not_estimable" if null is None else "ok"

    u_mat = (
        unique_count_matrix
        if unique_count_matrix is not None
        else get_layer(adata, "counts_unique")
    )
    if u_mat is not None:
        u_sub = matrix_for_genes(adata, u_mat, list(matched_genes))
        n_unique_genes_all = np.asarray((u_sub >= 1.0 - 1e-9).sum(axis=1)).ravel()
        n_unique_genes = n_unique_genes_all[universe]
    else:
        n_unique_genes = None

    se_threshold = config.se_threshold
    se_res = call_super_expressors(
        viral_umi.values,
        None if host_depth is None else host_depth.values,
        ambient_viral_fraction_ub95=ambient_viral_fraction_ub95,
        n_unique_genes=n_unique_genes,
        n_indexed_genes=len(matched_genes),
        se_threshold=float(se_threshold),
    )

    if called_mask is not None and (~universe).any():
        uncalled_vals = full_viral_umi.iloc[~universe].values
        n_uncalled_high_burden = int((uncalled_vals >= se_threshold).sum())
        max_uncalled_viral = round(float(uncalled_vals.max()), 4)
    else:
        n_uncalled_high_burden = None
        max_uncalled_viral = None

    table = pd.DataFrame(
        {
            "barcode": viral_umi.index,
            "viral_molecules": viral_umi.values,
            "host_molecules": np.nan if host_depth is None else host_depth.values,
            "is_called": universe[universe] if called_mask is not None else None,
            "null_expected": np.nan if null is None else null.values,
            "rank_observed": viral_umi.rank(method="first", ascending=False).values.astype(int),
            "rank_null": np.nan
            if null is None
            else null.rank(method="first", ascending=False).values.astype(int),
            "viral_fraction": se_res.viral_fraction,
            "se_null_expected": se_res.se_null_expected,
            "se_fold_enrichment": se_res.se_fold_enrichment,
            "se_pvalue": se_res.se_pvalue,
            "se_qvalue": se_res.se_qvalue,
            "se_high_mode_prob": se_res.se_high_mode_prob,
            "n_unique_viral_genes": se_res.n_unique_viral_genes,
            "is_super_expressor": se_res.is_super_expressor,
        }
    )
    folder = Path(outputpath) / "plots"
    folder.mkdir(parents=True, exist_ok=True)
    stem = folder / f"SuperExpressor_{_file_safe(virus)}"
    # Layout v3: the data files live in results/superexpressor/, only the PNG stays in plots/.
    data_stem = Path(outputpath) / "results" / "superexpressor" / stem.name
    data_stem.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(str(data_stem) + ".tsv", sep="\t", index=False)
    n = len(viral_umi)
    cap = 50_000 if n > 50_000 else None
    called_file = Path(outputpath) / "results" / "called_cells.tsv"
    software = software_identity()
    metadata = {
        "sample": getattr(config, "sample", "") or Path(outputpath).name,
        "virus": virus,
        "count_layer": "X" if count_matrix is adata.X else "provided_matrix",
        "allocation_method": getattr(config, "multimap_method", "unknown"),
        "se_threshold": se_threshold,
        "null_status": null_status,
        "denominator_kind": "all_barcodes" if called_mask is None else "called_cells",
        "n_universe": n,
        "n_plotted": min(n, 50_000),
        "n_zero": int((viral_umi == 0).sum()),
        "n_high_burden": int((viral_umi >= se_threshold).sum()),
        **se_res.summary,
        "n_uncalled_high_burden": n_uncalled_high_burden,
        "max_uncalled_viral_molecules": max_uncalled_viral,
        "display_floor": 0.5,
        "max_rank_display": cap,
        "git_sha": software.get("git_commit"),
        "software": software,
        "host_gene_source": "unavailable"
        if host is None
        else ("identity" if identity is not None else "index_groups"),
        "called_cells_source": "all_barcodes" if called_mask is None else "in_memory_called_mask",
        "called_cells_sha256": sha256_file(called_file)
        if called_file.is_file() and called_mask is not None
        else None,
    }
    Path(str(data_stem) + ".json").write_text(json.dumps(metadata, indent=2) + "\n")
    from viralscan._internal.figure_style import (
        FONT_PT,
        NEUTRAL_GREY,
        OKABE_ITO,
        REF_GREY,
        THRESHOLD_DARK,
        TOL_BRIGHT,
        figsize_mm,
        house_rc_context,
        palette_for,
        style_axes,
    )

    order = np.argsort(-viral_umi.values, kind="mergesort")[:50_000]
    observed = viral_umi.values[order]
    ranks = np.arange(1, len(observed) + 1)
    if se_res.se_method == "statistical":
        high = se_res.is_super_expressor[order]
        low_label = f"Other cells (n = {int((~se_res.is_super_expressor).sum()):,})"
        high_label = f"Super-expressors ({se_res.regime}; n = {se_res.n_super_expressors:,})"
    else:
        high = observed >= se_threshold
        low_label = f"< {se_threshold:g} molecules (n = {int((viral_umi < se_threshold).sum()):,})"
        high_label = f"≥ {se_threshold:g} molecules (n = {metadata['n_high_burden']:,})"
    se_pal = {
        "null": REF_GREY,
        "below": TOL_BRIGHT[0],
        "high": OKABE_ITO[5],
    }
    denom_label = metadata["denominator_kind"].replace("_", " ")
    with house_rc_context():
        figure, axis = plt.subplots(figsize=figsize_mm(125, 95), layout="constrained")
        if null is not None:
            smooth = (
                pd.Series(np.sort(null.values)[::-1])
                .rolling(window=max(20, n // 300), center=True, min_periods=1)
                .mean()
                .iloc[:50_000]
            )
            axis.plot(
                ranks,
                smooth.clip(lower=0.5),
                color=palette_for(["null"], se_pal)[0],
                linewidth=1.1,
                zorder=1,
                label="Host-depth null (smoothed)",
            )
        axis.axhline(
            se_threshold,
            linestyle="--",
            color=THRESHOLD_DARK,
            linewidth=0.75 if se_res.se_method == "statistical" else 0.9,
            alpha=0.55 if se_res.se_method == "statistical" else 1.0,
            zorder=2,
        )
        axis.axhline(0.5, linestyle=":", color=NEUTRAL_GREY, linewidth=0.7, zorder=2)
        axis.scatter(
            ranks[~high],
            np.maximum(observed[~high], 0.5),
            color=palette_for(["below"], se_pal)[0],
            marker="o",
            s=12,
            alpha=0.8,
            linewidths=0,
            zorder=3,
            label=low_label,
        )
        axis.scatter(
            ranks[high],
            np.maximum(observed[high], 0.5),
            color=palette_for(["high"], se_pal)[0],
            marker="^",
            s=26,
            linewidths=0,
            zorder=4,
            label=high_label,
        )
        axis.set_yscale("log")
        axis.set(
            ylim=(0.4, max(1, float(observed.max()) * 1.2) if n else 1),
            xlabel="Barcode rank (by viral load)",
            ylabel="Allocated viral molecules",
            title=f"{virus} across {denom_label} (n = {n:,})",
        )
        note = "values ≤ 0.5 drawn at 0.5 (log scale); exact values in the TSV"
        if se_res.viral_gini is not None:
            note += f" | Gini = {se_res.viral_gini:.3f}"
        if cap:
            note += f"\nshowing ranks 1–50000 of {n}"
        axis.text(
            0.0,
            -0.18,
            note,
            transform=axis.transAxes,
            ha="left",
            va="top",
            fontsize=FONT_PT["small"],
            color=REF_GREY,
        )
        style_axes(axis)
        axis.legend(frameon=False, fontsize=FONT_PT["small"], loc="upper right")
        figure.savefig(str(stem) + ".png", dpi=300)
        plt.close(figure)


#: Filename patterns detection owns inside ``plots/``. The directory is shared
#: with umap.py, so only these are cleared — never the whole directory. The TSV/JSON
#: patterns match only layout v1/v2 runs (v3 writes them to ``results/superexpressor/``).
_OWNED_PLOT_PATTERNS = (
    "*_histogram.png",
    "SuperExpressor_*.png",
    "SuperExpressor_*.tsv",
    "SuperExpressor_*.json",
)


def clear_stale_virus_plots(outputpath) -> list[str]:
    """Drop last run's per-virus plots before regenerating this run's.

    One plot is written per virus that clears ``detection_threshold``. Which
    viruses clear it depends on the multimap method, so ``rerun-multimap`` can
    legitimately shrink that set — and because the directory was only ever
    created with ``exist_ok=True``, the demoted virus's plot survived.
    ``generate_html_report`` globs this directory, so the regenerated report
    embedded a figure for a virus its own summary table no longer listed.

    Returns the removed paths. umap.py also writes here; its files do not match
    the owned patterns and are left alone.
    """
    plots_dir = Path(outputpath) / "plots"
    se_dir = Path(outputpath) / "results" / "superexpressor"
    removed = []
    for folder, patterns in ((plots_dir, _OWNED_PLOT_PATTERNS), (se_dir, ("SuperExpressor_*",))):
        if not folder.is_dir():
            continue
        for pattern in patterns:
            for path in sorted(folder.glob(pattern)):
                path.unlink()
                removed.append(str(path))
    if removed:
        log.info("cleared %d stale per-virus plot(s) before regenerating", len(removed))
    return removed


def _headline_totals(
    adata,
    detected_groups,
    viral_count_matrix=None,
    infected_min_molecules=DEFAULTS["infected_min_molecules"],
    called_mask=None,
) -> dict:
    """Totals that head summary.txt, for the viruses that passed the gate only.

    *detected_groups* is ``{virus name: [gene IDs]}`` of the viruses whose ``detected``
    flag is true (AUD-07). A candidate-only virus is not headlined: its molecules and
    cells stay in its own ``viral_summary.tsv`` row and per-virus line. "Cells with
    virus" follows the one infected rule (AUD-06, :func:`viralscan._internal.utils.infected_masks`,
    ``--infected-min-molecules``) per virus and takes the union, so it agrees with the
    ``infected_barcodes`` / ``infected_called_cells`` columns instead of counting any weight > 0.
    ``called_mask=None`` means every barcode is a called cell.

    Deriving these here rather than carrying them forward from multimap keeps
    them consistent with whichever allocation layer the H5AD holds, including
    after ``rerun-multimap`` swaps that layer in place.

    The gene lists are gene IDs (``var_names``), not virus names. The caller
    used to pass the detected virus *names*, none of which is a ``var_name``, so
    every summary.txt read "Viral molecules ... 0" beside a non-zero
    viral_summary.tsv (SW-16). IDs that match nothing now raise instead.
    """
    requested = [gene for genes in detected_groups.values() for gene in genes]
    genes = [gene for gene in dict.fromkeys(requested) if gene in adata.var_names]
    n_cells = int(adata.n_obs)
    empty = {
        "unique": 0,
        "selected": 0,
        "cells_with_virus": 0,
        "cells_with_virus_called": 0,
        "n_cells": n_cells,
    }
    if requested and not genes:
        raise ValueError(
            "_headline_totals expects gene IDs from adata.var_names; none of "
            f"{requested[:3]!r} is one (were virus names passed?)"
        )
    if not genes:
        return empty

    selected_matrix = resolve_count_matrix(viral_count_matrix, adata)
    selected = matrix_for_genes(adata, selected_matrix, genes)
    unique_layer = get_layer(adata, "counts_unique")
    unique = matrix_for_genes(adata, unique_layer, genes) if unique_layer is not None else None

    infected_any = np.zeros(n_cells, dtype=bool)
    for virus_genes in detected_groups.values():
        in_matrix = [g for g in virus_genes if g in adata.var_names]
        if in_matrix:
            per_cell = virus_molecules_per_cell(adata, selected_matrix, in_matrix)
            infected_any |= infected_masks(per_cell, infected_min_molecules)[0]
    called = np.ones(n_cells, dtype=bool) if called_mask is None else np.asarray(called_mask, bool)
    return {
        "unique": _count_value(np.asarray(_sum_axis(unique, 1)).sum()) if unique is not None else 0,
        "selected": _count_value(np.asarray(_sum_axis(selected, 1)).sum()),
        "cells_with_virus": int(infected_any.sum()),
        "cells_with_virus_called": int((infected_any & called).sum()),
        "n_cells": n_cells,
    }


#: Why ``pct_infected_barcodes`` / ``viral_molecules_per_10k_est`` are NA in a two-step run (AUD3-03).
#: No semicolon: it is appended to a summary.txt line (see _virus_summary_line).
TWO_STEP_DENOMINATOR_NOTE = (
    "two-step (host-filtered) run: the viral matrix holds only barcodes with a non-host read, "
    "so the all-barcode rate and molecules per 10k have no usable denominator and are NA, "
    "use pct_infected_called or pct_infected_comparable"
)


#: Why ``viral_molecules_per_10k_est`` is NA when the index has no host genes (MECH-F, user decision
#: 2026-11-04). Dividing by a virus-only total would read 10,000 whatever the load. No semicolon (see above).
NO_HOST_DENOMINATOR_NOTE = (
    "the index has no host genes (virus-only index or gene identity unavailable), so molecules "
    "per 10k has no host-based denominator and is NA"
)


def _na(value, suffix="") -> str:
    """Two decimals plus *suffix*, or ``NA`` for None/NaN (the NA convention of the tables)."""
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return "NA"
    return f"{value:.2f}{suffix}"


def primary_rate(stats) -> dict:
    """The headline infection rate of one virus row: the called-cell rate (AUD3-03, P3-03).

    Falls back to the comparable rate when there are no called cells to divide by, and to
    the all-barcode figures for a stats row that predates the called columns. ``pct`` is
    None when no usable rate exists.
    """
    n_called = stats.get("n_called_cells", stats.get("n_barcodes"))
    if n_called or stats.get("n_comparable_cells") in (None, "", 0):
        return {
            "basis": "called cells",
            "num": stats.get("infected_called_cells", stats.get("infected_barcodes")),
            "den": n_called,
            "pct": stats.get("pct_infected_called", stats.get("pct_infected_barcodes")),
        }
    return {
        "basis": "comparable cells",
        "num": stats.get("infected_comparable"),
        "den": stats.get("n_comparable_cells"),
        "pct": stats.get("pct_infected_comparable"),
    }


def _virus_summary_line(virus_name, stats) -> str:
    """One per-virus line of summary.txt, led by the called-cell numbers (B-05).

    ``pct_infected_called`` is the primary denominator; the all-barcode figure is
    diluted by empty droplets (millions on a raw matrix), so it is labelled as such
    and comes second. No semicolon: compare_legacy_v2_v3 parses any ``x;number``
    line as a gene total.
    """
    # Two-step runs carry a denominator_note: their barcode count is the host-filtered set, not
    # every barcode of the raw matrix, so name it as such (AUD3-03 follow-up).
    two_step = stats.get("denominator_note") == TWO_STEP_DENOMINATOR_NOTE
    barcodes = "host-filtered barcodes" if two_step else "all barcodes"
    line = (
        f"{virus_name}: {stats['viral_molecules_total_est']} viral molecules estimated, "
        f"{stats['infected_called_cells']}/{stats['n_called_cells']} called cells with viral reads "
        f"({_na(stats['pct_infected_called'], '%')}), "
        f"{stats['infected_barcodes']}/{stats['n_barcodes']} {barcodes} "
        f"({_na(stats['pct_infected_barcodes'], '%')}), "
        f"{_na(stats['viral_molecules_per_10k_est'])} viral molecules/10k estimated."
    )
    if stats.get("denominator_note"):
        line += f" NA: {stats['denominator_note']}."
    # AUD-06/AUD-07: fractional evidence and empty-droplet molecules stay visible.
    if stats.get("infected_subthreshold_cells"):
        line += (
            f" {stats['infected_subthreshold_cells']} cells hold less than the infected-cell "
            "minimum (sub-threshold)."
        )
    if stats.get("background_molecules"):
        line += (
            f" {stats['background_molecules']} molecules sit in non-called barcodes (background)."
        )
    if stats.get("ambient_assessment") in ("soup_sufficient", "soup_rejected_rho1"):
        line += (
            f" Ambient screen (rho = 1 bound, descriptive): {stats['ambient_assessment']}"
            f", upper tail p = {stats['soup_tail_p_cells']:g}."
        )
    if not stats.get("detected", True):
        line += " CANDIDATE ONLY, the called-cell gate is not met" + (
            " (no infected called cell)." if not stats["infected_called_cells"] else "."
        )
    return line


def _gate_note(config, method, candidate_only) -> str:
    """The summary.txt paragraph that says what "detected" means and what is only a candidate."""
    note = (
        "Detection gate: a virus is detected when at least "
        f"{config.detection_min_cells} called cell(s) each hold at least "
        f"{config.infected_min_molecules:g} of its molecules and the called cells hold at least "
        f"{config.detection_threshold} in total. The gene table above is the all-barcode "
        "candidate screen. Molecules in non-called barcodes are background. A passed gate is "
        "candidate evidence, it does not rule out ambient RNA or barcode swapping."
    )
    if method == "none":
        note += (
            " Cell calling is off, so every barcode counts as a called cell and empty droplets "
            "cannot be told apart from cells."
        )
    if candidate_only:
        note += (
            f"\nCandidate only, not detected (the called-cell gate is not met): "
            f"{', '.join(candidate_only)}"
        )
    return note


def detect_cells(adata, found_genes, summary, viral_count_matrix=None):
    """
    This function detects in which cells (barcodes) the viral genes
    have been found and writes this to the summary in the output
    directory
    ---------------------------------------------------------------------
    Parameters:
        adata (anndata.AnnData): h5ad file of kb-python used for further
            analysis
        found_genes (dict): dictionary containing information of the gene
            IDs found and the gene counts
        summary (IO[str]): open text file to write the summary to
        viral_count_matrix: count layer to read barcode occupancy from. When
            None, resolve_count_matrix falls back to adata.X; pass the
            multimap-corrected viral matrix to count cells on the same layer
            the reported viral loads come from.
    """
    # Detect cells and find barcodes for gene IDs
    count_matrix = resolve_count_matrix(viral_count_matrix, adata)
    cells_per_gene = {}
    for viral_gene_name in found_genes:
        gene_counts = matrix_for_genes(adata, count_matrix, [viral_gene_name])
        if hasattr(gene_counts, "toarray"):
            gene_counts = gene_counts.toarray()
        expressed_mask = gene_counts.flatten() > 0
        cells_with_gene = adata.obs_names[expressed_mask].tolist()
        cells_per_gene[viral_gene_name] = cells_with_gene

    for gene, barcodes in cells_per_gene.items():
        summary.write(f"{gene} detected in {len(barcodes)} cells. ")
        summary.write(f"Barcodes: {barcodes}\n")


#: Confidence level of the upper bound on the empty-droplet viral fraction, and the one-sided
#: tail level of the soup screen. Conventional values, not tuned: the screen is descriptive
#: and gates nothing (M-03, docs/plans/ambient-and-barcode-swapping-controls.md section 6).
AMBIENT_UB_LEVEL = 0.95
AMBIENT_TAIL_ALPHA = 0.05

#: TAXO-01 molecule-sharing columns of ``viral_summary.tsv`` (:func:`viralscan._internal.virus_rollup.assignment_columns`).
ASSIGNMENT_COLUMNS = (
    "molecules_unique",
    "molecules_compatible",
    "unique_fraction",
    "aggregate_note",
)

#: COLNAMES-01: the short view ``viral_summary_core.tsv`` (same values as ``viral_summary.tsv``).
CORE_SUMMARY_COLUMNS = (
    "virus_name",
    "role",
    "detected",
    "viral_molecules_total_est",
    "infected_called_cells",
    "n_called_cells",
    "pct_infected_called",
    "viral_molecules_per_10k_est",
    "claim_scope",
    "host_homology_status",
    "ambient_assessment",
    "denominator_note",
)

#: The per-virus columns of the ambient screen, in ``viral_summary.tsv`` order.
AMBIENT_COLUMNS = (
    "ambient_viral_fraction",
    "ambient_viral_fraction_ub95",
    "n_ambient_barcodes_with_virus",
    "soup_expected_cells_max",
    "soup_expected_cells_ge2_max",
    "soup_tail_p_cells",
    "viral_depth_spearman",
    "ambient_assessment",
    "ambient_basis",
)

_SWAP_NOT_ASSESSED = (
    "Swapping between libraries is not assessed (scripts/swap_check.py needs a pool manifest)."
)


def _ambient_not_assessed(reason: str) -> dict[str, Any]:
    """The ambient columns of a virus (or run) that cannot be assessed: blank, never 0."""
    row: dict[str, Any] = {c: None for c in AMBIENT_COLUMNS}
    row["ambient_assessment"] = "not_assessed"
    row["ambient_basis"] = f"{reason}. {_SWAP_NOT_ASSESSED}"
    return row


def _poisson_ub(count: float, level: float = AMBIENT_UB_LEVEL) -> float:
    """One-sided exact upper bound on a Poisson mean given *count* events (gamma form).

    ``count = 0`` gives ``-ln(1 - level) = 2.996``, the constant ``sensitivity.py`` uses for LOD95.
    The gamma form also takes a fractional *count* (EM or multimap weight).
    """
    from scipy.stats import gamma

    return float(gamma.ppf(level, count + 1.0))


def soup_screen(
    viral_ambient: float,
    total_ambient: float,
    called_totals,
    infected_called: int,
    infected_min_molecules: float,
    ambient_max_molecules: float,
) -> dict[str, Any]:
    """The calibration-free ``rho = 1`` soup bound for one virus (M-03 design section 3.1).

    ``viral_ambient`` and ``total_ambient`` are the viral and total molecules in the ambient
    barcodes (not called, total at or below ``ambient_max_molecules``). With ``f_U`` the 95 %
    Poisson upper bound on ``viral_ambient / total_ambient``, a called cell of ``N`` molecules
    receives at most ``Poisson(f_U * N)`` soup molecules at any contamination fraction
    ``rho <= 1``. ``soup_expected_cells_max`` (``E1``) sums the chance each called cell reaches
    the infected rule from soup alone and ``soup_expected_cells_ge2_max`` (``E2``) the chance
    of two or more. ``soup_tail_p_cells`` is the upper Poisson tail of the observed
    ``infected_called`` given ``E1``. Descriptive only: ``detected`` never reads it.
    """
    from scipy.stats import poisson

    f_hat = viral_ambient / total_ambient
    f_upper = min(1.0, _poisson_ub(viral_ambient) / total_ambient)
    totals = np.asarray(called_totals, dtype=float)
    # Molecules are whole: a cell reaches a fractional infected rule at ceil(rule) molecules.
    k = max(1, int(np.ceil(infected_min_molecules - 1e-9)))
    lam = f_upper * totals
    e1 = float(poisson.sf(k - 1, lam).sum())
    e2 = float(poisson.sf(max(2, k) - 1, lam).sum())
    tail = float(poisson.sf(infected_called - 1, e1)) if infected_called >= 1 else 1.0
    return {
        "ambient_viral_fraction": float(f"{f_hat:.6g}"),
        "ambient_viral_fraction_ub95": float(f"{f_upper:.6g}"),
        "soup_expected_cells_max": float(f"{e1:.6g}"),
        "soup_expected_cells_ge2_max": float(f"{e2:.6g}"),
        "soup_tail_p_cells": float(f"{tail:.6g}"),
        "ambient_assessment": (
            "soup_rejected_rho1" if tail < AMBIENT_TAIL_ALPHA else "soup_sufficient"
        ),
        "ambient_basis": (
            f"rho = 1 soup bound: {AMBIENT_UB_LEVEL:.0%} Poisson upper bound on the viral fraction "
            f"of non-called barcodes with at most {ambient_max_molecules:g} molecules, upper "
            f"tail level {AMBIENT_TAIL_ALPHA:g}. Descriptive: it does not show infection and "
            f"a pass is not a clean result. {_SWAP_NOT_ASSESSED}"
        ),
    }


def _depth_spearman(viral, totals, n_infected_called: int) -> Optional[float]:
    """Spearman correlation of viral with total molecules over the called cells, else None."""
    if n_infected_called < 3:
        return None
    from scipy.stats import spearmanr

    rho = spearmanr(totals, viral)[0]
    return None if not np.isfinite(rho) else round(float(rho), 4)


class _AmbientContext(NamedTuple):
    """Per-barcode totals behind the ambient screen, built once per run."""

    reason: Optional[str]  # why the run cannot be assessed; None when it can
    ambient: Optional[np.ndarray] = None  # mask over adata barcodes
    total_ambient: float = 0.0  # molecules in all ambient barcodes, incl. ones absent from adata
    called_extra: Optional[np.ndarray] = None  # totals of called barcodes absent from adata
    totals: Optional[np.ndarray] = None  # total molecules per adata barcode


def _host_gene_mask(adata, viral_gene_ids=None) -> Optional[np.ndarray]:
    """Host-gene column mask, or None when the matrix carries no host depth."""
    if (
        adata.uns.get("index_kind") == "virus_only"
        or adata.uns.get("gene_identity_source") == "unavailable"
    ):
        return None
    host = roles_host_mask(adata.var)
    if host is None and viral_gene_ids is not None:
        viral_set = set(viral_gene_ids)
        host = ~np.asarray(adata.var_names.isin(viral_set), dtype=bool)
    if host is None:
        return None
    return host if host.any() else None


def _ambient_context(
    adata, called_mask, total_per_cell, host_cells, cell_calling_method, ambient_max_molecules
) -> _AmbientContext:
    """Which barcodes are ambient and how deep every barcode is, or why neither is known.

    A barcode's depth is its host molecules plus its row total in the viral matrix. A combined
    run has both in ``adata.X``. A two-step run takes the host part from STARsolo ``GeneFull/raw``
    (``host_cells["host_totals"]``), so barcodes the viral matrix lacks (every called cell, and
    the ambient droplets, with no non-host read) still count. Virus-only indexes, ``--cell-calling
    none``/``knee`` and runs with no host depth are not assessed.
    """
    if cell_calling_method == "none":
        return _AmbientContext("cell calling is off, so there are no empty droplets to measure")
    if cell_calling_method == "knee":
        return _AmbientContext(
            "knee cell calling is sensitivity-only and calls empty droplets as cells"
        )
    totals = np.asarray(total_per_cell, dtype=float)
    extra_called = np.zeros(0)
    extra_ambient = 0.0
    if host_cells:
        host_totals = host_cells.get("host_totals")
        if host_totals is None:
            return _AmbientContext(
                "no STARsolo GeneFull/raw host totals for this run, host depth is unknown"
            )
        names = [strip_gem_group(str(b)) for b in adata.obs_names]
        present = set(names)
        totals = totals + np.array([host_totals.get(b, 0.0) for b in names])
        extra_called = np.array(
            [host_totals[b] for b in host_cells["called"] if b in host_totals and b not in present]
        )
        extra_ambient = sum(
            t
            for b, t in host_totals.items()
            if b not in present and b not in host_cells["called"] and t <= ambient_max_molecules
        )
    elif _host_gene_mask(adata) is None:
        return _AmbientContext(
            "the index has no host genes, so there is no host depth to size empty droplets"
        )
    called = np.asarray(called_mask, dtype=bool)
    ambient = ~called & (totals <= ambient_max_molecules)
    total_ambient = float(totals[ambient].sum()) + float(extra_ambient)
    if total_ambient <= 0:
        return _AmbientContext(
            f"no non-called barcode holds at most {ambient_max_molecules:g} molecules"
        )
    if not (called.any() or len(extra_called)):
        return _AmbientContext("no called cell")
    return _AmbientContext(None, ambient, total_ambient, extra_called, totals)


def _pct(num: int, den: int, *, zero_default: Optional[float] = None) -> Optional[float]:
    """Rounded percentage ``num / den * 100``, or *zero_default* when ``den == 0``."""
    return round(num / den * 100, 4) if den else zero_default


def compute_stats(
    adata,
    found_genes,
    group_by_virus,
    detected_viral_genes,
    called_mask=None,
    viral_count_matrix=None,
    index_genes_by_virus=None,
    host_cells=None,
    infected_min_molecules=DEFAULTS["infected_min_molecules"],
    detection_threshold=DEFAULTS["detection_threshold"],
    detection_min_cells=DEFAULTS["detection_min_cells"],
    cell_calling_method=None,
    ambient_max_molecules=DEFAULTS["emptydrops_lower"],
):
    """
    Compute normalized viral detection statistics.

    Parameters
    ----------
    called_mask : np.ndarray[bool] | None
        Boolean mask over ``adata.obs_names`` marking real (non-empty-droplet)
        cells. When provided, per-virus stats are ALSO reported over this subset
        (``*_called`` keys) — the primary, biologically meaningful denominator —
        alongside the all-barcode numbers. ``None`` = all barcodes are cells
        (legacy behaviour; the ``*_called`` values then equal the all-barcode ones).
    viral_count_matrix : matrix | None
        Matrix to use for viral numerator counts and infected-cell masks. ``None``
        preserves legacy behaviour by using ``adata.X``. Total-UMI denominators
        always come from ``adata.X``.
    index_genes_by_virus : dict[str, list[str]] | None
        Every index gene of each virus (ANDET-01). ``accession_breadth`` is the
        fraction of these with >= 1 molecule. ``None`` falls back to the
        detected genes, where breadth is 1.0 by construction.

    host_cells : dict[str, set[str] | None] | None
        Two-step runs only: ``{"called", "comparable"}`` barcode sets from the host
        matrix. The viral matrix holds only barcodes with non-host reads, so its own
        rows cannot give the cell denominators; ``n_called_cells`` and
        ``n_comparable_cells`` come from these sets (the 263/263 = 100 % trap).
        A missing ``comparable`` set means host depth is unavailable, so the
        comparable statistics are unavailable rather than viral-depth estimates.

    cell_calling_method, ambient_max_molecules :
        The ambient screen (M-03, descriptive, never read by ``detected``): the resolved cell-calling
        method (``none`` and ``knee`` are not assessed) and the total-molecule ceiling of an
        ambient barcode (``--emptydrops-lower``). See :func:`soup_screen`.
        A two-step run needs ``host_cells["host_totals"]`` (per-barcode STARsolo host molecules)
        for it, else the ambient columns read ``not_assessed``.

    infected_min_molecules : float
        The one infected rule (AUD-06, :func:`viralscan._internal.utils.infected_masks`): a cell is
        infected for a virus when its summed allocated molecules reach this value. Cells
        with ``0 < weight < infected_min_molecules`` are counted in
        ``infected_subthreshold_cells`` and do not enter ``per_cell_df``.
    detection_threshold, detection_min_cells : int
        The called-cell gate (AUD-07). ``detected`` is True when at least
        ``detection_min_cells`` *called* cells are infected AND the called cells hold at
        least ``detection_threshold`` viral molecules. Molecules in barcodes that are not
        called cells (empty droplets) are ``background_molecules``; they never count toward
        the gate. With ``called_mask=None`` every barcode is a called cell.

    Returns
    -------
    virus_stats : dict[str, dict]
        Per-virus molecule-estimate statistics and explicit cell denominators.
    per_cell_df : pd.DataFrame
        One row per cell that carries any viral UMI (with an ``is_called_cell`` flag).
    """
    total_cells = adata.n_obs
    if called_mask is None:
        called_mask = np.ones(total_cells, dtype=bool)
    else:
        called_mask = np.asarray(called_mask, dtype=bool)
    n_called = len(host_cells["called"]) if host_cells else int(called_mask.sum())

    # Total UMI per cell (sum across all genes)
    total_umi_per_cell = _sum_axis(adata.X, 1)
    total_umi_all = total_umi_per_cell.sum()

    virus_stats = {}
    cell_rows = []
    count_matrix = resolve_count_matrix(viral_count_matrix, adata)
    ambient_ctx = _ambient_context(
        adata,
        called_mask,
        total_umi_per_cell,
        host_cells,
        cell_calling_method,
        ambient_max_molecules,
    )

    comparable_cache = None
    for virus, gene_list in group_by_virus.items():
        valid_genes = [g for g in gene_list if g in adata.var_names]
        if not valid_genes:
            continue

        # Per-cell viral UMI for this virus
        viral_umi_per_cell = virus_molecules_per_cell(adata, count_matrix, valid_genes)

        total_umi_raw = float(viral_umi_per_cell.sum())
        infected_mask, subthreshold_mask = infected_masks(
            viral_umi_per_cell, infected_min_molecules
        )
        infected_cells = int(infected_mask.sum())
        pct_infected = _pct(infected_cells, total_cells, zero_default=0.0)
        umi_per_10k = round(total_umi_raw / total_umi_all * 10_000, 4) if total_umi_all else 0.0
        denominator_note = ""
        if host_cells:
            # AUD3-03 (P4-02): the viral matrix holds only barcodes with a non-host read, so
            # both all-barcode figures would divide by host-filtered barcodes (100.0 / 10000.0).
            pct_infected = umi_per_10k = None
            denominator_note = TWO_STEP_DENOMINATOR_NOTE
        elif _host_gene_mask(adata) is None:
            # MECH-F: no host genes in the index, so the host-based denominator is absent. NA with a
            # reason, never the virus-only total (which reads 10,000 whatever the load).
            umi_per_10k = None
            denominator_note = NO_HOST_DENOMINATOR_NOTE

        # Same stats restricted to called cells (real, non-empty droplets) — the
        # primary denominator. Empty droplets otherwise dilute pct_infected_barcodes.
        infected_called = int((infected_mask & called_mask).sum())
        # no called cell: the percentage is undefined, not 0 (a 0 reads as "none infected")
        pct_infected_called = _pct(infected_called, n_called)
        # Called-cell gate (AUD-07): empty-droplet molecules are background, not evidence.
        called_umi = float(viral_umi_per_cell[called_mask].sum())
        background_umi = max(total_umi_raw - called_umi, 0.0)
        detected = bool(
            infected_called >= detection_min_cells
            and called_umi >= detection_threshold * (1.0 - INFECTED_RELATIVE_TOLERANCE)
        )

        # A fixed, strategy-independent denominator. See comparable_called_cells.
        if host_cells and host_cells["comparable"] is not None:
            comparable = _in_barcode_set(adata.obs_names, host_cells["comparable"])
            n_comparable = len(host_cells["comparable"])
        elif host_cells:
            comparable = None
            n_comparable = None
        else:
            if comparable_cache is None:
                # virus-independent: computed once, not per virus
                comparable_cache = (_comparable_called_cells(adata, called_mask),)
            comparable = comparable_cache[0]
            n_comparable = int(comparable.sum()) if comparable is not None else None
        infected_comparable = (
            int((infected_mask & comparable).sum()) if comparable is not None else None
        )
        # no comparable cell: the percentage is undefined, not 0 (a 0 reads as "none infected")
        pct_infected_comparable = (
            None
            if n_comparable is None or infected_comparable is None
            else _pct(infected_comparable, n_comparable)
        )

        # Accession breadth: fraction of the virus's *index* genes with >= 1
        # molecule in any cell. EVE artefacts concentrate on 1-2 loci; a genuine
        # infection spreads across ORF1/ORF2/ORF3. Over the detected genes alone
        # it was 1.0 by construction (ANDET-01).
        index_genes = (index_genes_by_virus or {}).get(virus) or valid_genes
        in_matrix = [g for g in index_genes if g in adata.var_names]
        n_acc_detected = 0
        if in_matrix:
            index_counts = matrix_for_genes(adata, count_matrix, in_matrix)
            # Keep sparse (avoids multi-GB .toarray() densification on large matrices x anelloviruses).
            n_acc_detected = int(
                np.asarray((index_counts > 0).sum(axis=0)).ravel().astype(bool).sum()
            )
        n_acc_total = len(set(index_genes))
        accession_breadth = round(n_acc_detected / n_acc_total, 4) if n_acc_total else 0.0
        # Tier measure F (calibration.freeze_scope, Q135): index genes with >= 1 molecule over the
        # called cells, on adata.X; unlike accession_breadth it excludes empty droplets and dust.
        features = features_supported(adata, index_genes, called_mask)

        # Host–viral ambiguity fraction: proportion of viral UMI that mapped
        # ambiguously to both host and viral index (written by multimap.py).
        # Evaluated over all indexed genes of the virus (`in_matrix`) so genes
        # zero-allocated by host-conservative still contribute to mixed mass.
        host_viral_ambig_fraction = None
        unique_layer = get_layer(adata, "counts_unique")
        ambig_genes = in_matrix or valid_genes
        if "counts_host_viral_ambiguous" in adata.layers and ambig_genes:
            ambig_matrix = matrix_for_genes(
                adata, adata.layers["counts_host_viral_ambiguous"], ambig_genes
            )
            mixed = float(ambig_matrix.sum())
            # mixed / (unique viral + mixed): both terms are method-independent. The selected
            # matrix X drops mixed mass under host-conservative, so it cannot be the denominator.
            unique_viral = (
                float(matrix_for_genes(adata, unique_layer, ambig_genes).sum())
                if unique_layer is not None
                else float(matrix_for_genes(adata, adata.X, ambig_genes).sum())
            )
            ambiguity_denominator = unique_viral + mixed
            host_viral_ambig_fraction = (
                round(mixed / ambiguity_denominator, 4) if ambiguity_denominator > 0 else None
            )

        if ambient_ctx.reason is not None:
            ambient = _ambient_not_assessed(ambient_ctx.reason)
        else:
            assert ambient_ctx.ambient is not None and ambient_ctx.totals is not None
            assert ambient_ctx.called_extra is not None
            in_a = ambient_ctx.ambient
            called_totals = np.concatenate(
                [ambient_ctx.totals[called_mask], ambient_ctx.called_extra]
            )
            ambient = soup_screen(
                float(viral_umi_per_cell[in_a].sum()),
                ambient_ctx.total_ambient,
                called_totals,
                infected_called,
                infected_min_molecules,
                ambient_max_molecules,
            )
            ambient["n_ambient_barcodes_with_virus"] = int((viral_umi_per_cell[in_a] > 0).sum())
            ambient["viral_depth_spearman"] = _depth_spearman(
                np.concatenate(
                    [viral_umi_per_cell[called_mask], np.zeros(len(ambient_ctx.called_extra))]
                ),
                called_totals,
                infected_called,
            )

        virus_stats[virus] = {
            **ambient,
            "viral_molecules_total_est": _count_value(total_umi_raw),
            "infected_barcodes": infected_cells,
            "n_barcodes": total_cells,
            "pct_infected_barcodes": pct_infected,
            "viral_molecules_per_10k_est": umi_per_10k,
            "denominator_note": denominator_note,
            "n_called_cells": n_called,
            "infected_called_cells": infected_called,
            "pct_infected_called": pct_infected_called,
            "infected_subthreshold_cells": int(subthreshold_mask.sum()),
            "infected_subthreshold_called": int((subthreshold_mask & called_mask).sum()),
            "background_molecules": _count_value(background_umi),
            "detected": detected,
            "n_comparable_cells": n_comparable,
            "infected_comparable": infected_comparable,
            "pct_infected_comparable": pct_infected_comparable,
            "accession_breadth": accession_breadth,
            "n_features_supported": features.n_supported,
            "n_index_genes": features.n_index_genes,
            "host_viral_ambig_fraction": host_viral_ambig_fraction,
        }

        # Per-cell rows (only infected cells)
        barcodes = adata.obs_names[infected_mask]
        infected_indices = np.where(infected_mask)[0]
        for i, bc in enumerate(barcodes):
            idx = infected_indices[i]
            cell_total = float(total_umi_per_cell[idx])
            v_umi = float(viral_umi_per_cell[idx])
            cell_rows.append(
                {
                    "barcode": bc,
                    "virus_name": virus,
                    "viral_molecules_total_est": _count_value(v_umi),
                    "molecules_total_est": _count_value(cell_total),
                    "viral_fraction": round(v_umi / cell_total, 6) if cell_total else 0.0,
                    "is_called_cell": bool(called_mask[idx]),
                }
            )

    per_cell_df = pd.DataFrame(
        cell_rows,
        columns=[
            "barcode",
            "virus_name",
            "viral_molecules_total_est",
            "molecules_total_est",
            "viral_fraction",
            "is_called_cell",
        ],
    )
    return virus_stats, per_cell_df


def measure_positive_control(adata, config, count_matrix=None, depth=None):
    """Recover the k-mer capture term from a spike-in at known abundance.

    A positive control is the only thing in a run that can measure the term
    depth cannot: the fraction of true viral molecules that survive exact
    k-mer matching against this reference. Capture is what decides whether a
    negative is informative — under the substitution-only heuristic it falls to
    0.063 at 15 % divergence and 0.013 at 20 % (90 bp, k=31) — and it is
    invisible in a count matrix.

    Returns ``(capture, detail_dict)``. ``capture`` is ``None`` when no control
    was configured, in which case the caller must treat every negative as
    uncertifiable. A measured ratio only speaks for the control's declared scope
    (:func:`control_claim`); use :func:`positive_control_from` and
    :func:`certified_viruses` to learn which rows it covers.
    """
    gene = config.positive_control_gene
    expected = config.positive_control_expected_molecules
    if not gene or expected is None:
        return None, {"status": "not-configured"}
    if not float(expected) > 0:
        raise ValueError(
            f"positive_control_expected_molecules must be > 0, got {expected!r}: the capture "
            "is observed / expected, so a non-positive plant has no meaning."
        )
    if gene not in adata.var_names:
        # A control gene absent from the index cannot have been measured, and a
        # zero here is the harshest possible signal — but it is a configuration
        # error, not a biological result, so it is reported as such.
        return None, {
            "status": "gene-not-in-reference",
            "gene": gene,
            "detail": (
                f"positive_control_gene {gene!r} is not a column of the count "
                "matrix, so no capture term could be measured. Rebuild the "
                "reference so the control is included."
            ),
        }
    matrix = resolve_count_matrix(count_matrix, adata)
    observed = float(matrix_for_genes(adata, matrix, [gene]).sum())
    capture = observed / float(expected)
    detail = {
        "status": "measured",
        "gene": gene,
        "expected_molecules": float(expected),
        "observed_molecules": observed,
        "capture": capture,
        "implied_divergence": substitution_model_implied_divergence(capture),
        "implied_divergence_note": IMPLIED_DIVERGENCE_NOTE,
    }
    if config.positive_control_scope == "exact_sequence":
        table = load_run_identity(config.output) if config.output else None
        layer = "X" if matrix is adata.X else "unverified_alternate_matrix"
        detail.update(verify_exact_control(config, table, layer))
        if "is_viral" in adata.var and not bool(adata.var.loc[gene, "is_viral"]):
            detail.update(
                verification_status="failed",
                verification_detail="matrix and VirusIdentityTable disagree on the control gene",
            )
    if capture <= 0:
        detail["status"] = "failed"
        detail["detail"] = (
            f"control gene {gene!r} was planted at {expected:g} molecules but "
            f"{observed:g} were recovered. The reference cannot see this "
            "sequence at this abundance, so every negative in this run is "
            "uninterpretable."
        )
        log.error("Positive control FAILED: %s", detail["detail"])
        return None, detail
    if capture > 1.0:
        # More than was planted. Either the count is not spike-in-specific (the
        # gene is endogenous, or reads leaked from another cell) or the planted
        # estimate was wrong. Either way the control does not cleanly bound
        # capture loss, so it is surfaced rather than quietly clamped.
        detail["status"] = "over-recovered"
        detail["detail"] = (
            f"control gene {gene!r} recovered {observed:g} molecules against "
            f"{expected:g} planted (ratio {capture:.3g}). The control is not "
            "spike-in-specific, or the planted estimate is wrong, so it cannot "
            "bound capture loss. Treated as no measurable loss, which is "
            "optimistic."
        )
        log.warning("Positive control OVER-RECOVERED: %s", detail["detail"])
        return 1.0, detail
    implied = detail["implied_divergence"]
    log.info(
        "Positive control %s: %g/%g molecules recovered -> capture=%.4f "
        "(substitution-only heuristic, not a measurement: %s)",
        gene,
        observed,
        expected,
        capture,
        "no divergence identifiable"
        if implied is None
        else f"i.i.d.-substitution model, 90 bp, k=31, would match ~{implied * 100:.1f}% divergence",
    )
    return capture, detail


#: Divergence beyond which the implied-divergence inversion is abandoned.
#: The exact substitution-only capture is ~1.4e-8 at 0.5 (90 bp, k=31) and keeps
#: falling smoothly, but a recovery ratio that small from a planted control is
#: indistinguishable from zero at any realistic spike-in size, so a control that
#: recovers less than ``fragment_capture_exact(0.5)`` has no identifiable implied
#: divergence and is reported as such rather than given a confident number.
MAX_IDENTIFIABLE_DIVERGENCE = 0.5

#: Wording attached to every reported implied divergence.
IMPLIED_DIVERGENCE_NOTE = (
    "substitution-only heuristic: the per-base divergence at which an i.i.d. "
    "substitution model (90 bp, k=31) would give this recovery ratio. This is not a measured "
    "genome divergence; indels, sequencing error and index competition also lower recovery."
)


def substitution_model_implied_divergence(capture: float, read_length: int = 90) -> Optional[float]:
    """Divergence at which the substitution-only model gives ``capture``, or None.

    A **substitution-only heuristic** (SENS-CORR-02), not a measurement of genome
    divergence: it inverts :func:`viralscan._internal.sensitivity.fragment_capture_exact` by
    bisection and attributes *all* observed loss to i.i.d. substitutions. It never
    sets ``capture_measured``. A capture of 1.0 means "no loss measurable", which is
    reported as None rather than 0 % so a reader does not over-read it as proof of
    zero divergence. A capture at or below the value reachable at
    :data:`MAX_IDENTIFIABLE_DIVERGENCE` is not identifiable and also returns None.
    """
    from viralscan._internal.sensitivity import DEFAULT_K, fragment_capture_exact

    if capture >= 0.999 or capture <= 0:
        return None
    lo, hi = 0.0, MAX_IDENTIFIABLE_DIVERGENCE
    if capture <= fragment_capture_exact(hi, read_length=read_length, k=DEFAULT_K):
        return None  # below anything the model can attribute to divergence
    for _ in range(60):
        mid = (lo + hi) / 2.0
        if fragment_capture_exact(mid, read_length=read_length, k=DEFAULT_K) > capture:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2.0


# ----------------------------------------------------------- capture scope
@functools.cache
def _warn_legacy_scope() -> None:
    """Log the legacy-control warning once per process (``functools.cache`` is the guard)."""
    log.warning(
        "positive_control_gene is set without positive_control_scope: treating it "
        "as panel_mechanics, which certifies NO virus. Pass --positive-control-scope "
        "exact_sequence with --positive-control-virus-key to let it certify one row."
    )


def control_claim(config):
    """``(scope, target)`` a configured positive control is entitled to speak for.

    A control configured without ``positive_control_scope`` (every run before
    SENS-CORR-01) maps to ``panel_mechanics``: it shows the pipeline recovers a
    planted molecule, not that it can see any other virus, so it certifies no
    row. That is logged once per process. No control means no claim and no
    warning.
    """
    scope = config.positive_control_scope
    if scope:
        return CaptureScope(scope), config.positive_control_virus_key
    if config.positive_control_gene:
        _warn_legacy_scope()
    return CaptureScope.PANEL_MECHANICS, None


def positive_control_from(config, control_detail):
    """The :class:`PositiveControl` a run measured, or None if there is no usable one.

    Built from the *raw* recovery ratio and only when ``status == "measured"``:
    ``measure_positive_control`` clamps an over-recovered control to 1.0, and that
    clamp must never be mistaken for a measured full recovery.
    """
    if not control_detail or control_detail.get("status") != "measured":
        return None
    scope, target = control_claim(config)
    if scope is CaptureScope.EXACT_SEQUENCE:
        if (
            control_detail.get("verification_status") != "verified"
            or control_detail.get("certification_status") != "single_accession_group"
        ):
            return None
        target = control_detail["resolved_target"]
    return PositiveControl(capture=control_detail.get("capture"), scope=scope, target=target)


def row_capture(control, virus):
    """Capture that applies to row ``virus`` (None outside the control's scope)."""
    if control is None:
        return None
    return scoped_capture(control, virus, control.scope)


def certified_viruses(control, viruses):
    """Sorted rows (of ``viruses``) whose capture was measured in scope."""
    return sorted({v for v in viruses if row_capture(control, v) is not None})


def _comparable_called_cells(adata, called_mask):
    """Barcode mask that means the same thing under every host-filter strategy.

    Why this exists
    ---------------
    ``pct_infected_called`` divides by the *called cells of this run*, and
    cell calling is applied after host subtraction, so the denominator changes
    with the strategy. Measured on the same covid PBMC sample:

    ==================  =========  ==================  ===============
    strategy             called      Alphatorquevirus    pct_called
    ==================  =========  ==================  ===============
    no host filter         143,243          1,167,103        56.64 %
    STAR host filter        28,921             57,715        62.89 %
    ==================  =========  ==================  ===============

    Viral molecules fell **20.2x** and the reported prevalence went **up**. The
    denominator collapsed 5.0x faster than the numerator, so the rate inverted.
    Anyone comparing those two runs would conclude host filtering barely changed
    prevalence, which is the opposite of what happened.

    The fix is a denominator that does not move: barcodes whose *host* molecule
    count clears an absolute floor, measured on whatever matrix is in hand. A
    barcode that clears it is a real cell under any strategy, because host
    filtering only ever removes host signal. ``pct_infected_called`` stays as the
    within-run primary; ``pct_infected_comparable`` is the cross-strategy number.
    """
    host = _host_gene_mask(adata)
    if host is None:
        return None
    total = _sum_axis(adata.X[:, host], 1)
    return (np.asarray(total) >= COMPARABLE_CELL_MIN_UMI) & np.asarray(called_mask, dtype=bool)


#: ``positive_control.json`` status -> the ``capture_status`` of a row that got no
#: capture from it. A ``measured`` control whose scope does not cover the row is
#: "control-out-of-scope" (unrelated virus or panel_mechanics), never a borrowed value.
_CAPTURE_STATUS_BY_CONTROL = {
    "failed": "control-failed",
    "over-recovered": "control-over-recovered",
    "gene-not-in-reference": "control-gene-missing",
    "measured": "control-out-of-scope",
}


def _sensitivity_host_depth(adata, called_mask=None, host_cells=None, viral_gene_ids=None) -> float:
    """Quantified host molecules inside called cells for LOD95 (excludes empty droplets & viral UMIs).

    On two-step STARsolo runs (*host_cells* carrying ``host_totals``), sums STARsolo
    ``GeneFull/raw`` host molecules across all called cells plus any residual host UMIs
    in ``adata.X`` (so two-step combined and virus-only runs both measure true host depth
    rather than the ~5% unmapped residue). On single-step runs without role columns
    (e.g. ``--no-multimapping``), uses *viral_gene_ids* to separate host columns.
    """
    host = _host_gene_mask(adata, viral_gene_ids=viral_gene_ids)
    if host_cells and host_cells.get("host_totals") is not None:
        host_totals = host_cells["host_totals"]
        called_set = {strip_gem_group(str(b)) for b in host_cells["called"]}
        star_host = sum(float(host_totals.get(b, 0.0)) for b in called_set)
        if host is None or adata.n_obs == 0:
            return star_host
        mask = (
            np.asarray(called_mask, dtype=bool)
            if called_mask is not None
            else np.array(
                [strip_gem_group(str(b)) in called_set for b in adata.obs_names],
                dtype=bool,
            )
        )
        residual_host = float(_sum_axis(adata.X[mask][:, host], 1).sum()) if mask.any() else 0.0
        return star_host + residual_host

    matrix = adata.X
    if called_mask is not None:
        mask = np.asarray(called_mask, dtype=bool)
        if not mask.any():
            return 0.0
        matrix = matrix[mask]
    if host is not None:
        matrix = matrix[:, host]
    return float(_sum_axis(matrix, 1).sum())


def _depth_na_reason(adata, host_cells=None) -> Optional[str]:
    """Why the LOD95 depth term cannot be certified for this matrix, or None (LOD95-DEPTH-01)."""
    if host_cells and host_cells.get("host_totals") is not None:
        return None
    if adata.uns.get("index_kind") == "virus_only":
        return (
            "index_kind is virus_only, so the quantified total counts viral molecules, "
            "not host molecules"
        )
    if adata.uns.get("gene_identity_source") == "unavailable":
        return (
            "gene_identity_source is unavailable, so host and viral columns cannot be "
            "told apart and the quantified total may not be host depth"
        )
    return None


def build_sensitivity_records(
    adata,
    virus_stats,
    config,
    depth=None,
    control_detail=None,
    index_viruses=(),
    observed_below_gate=None,
    host_cells=None,
) -> list[SensitivityRecord]:
    """The canonical per-virus :class:`SensitivityRecord` list for this run.

    ``sensitivity.tsv``, ``summary.txt``, ``report.html`` and the
    ``positive_control.json`` target lists all read this one list (SENS-CORR-03).
    A virus in ``virus_stats`` cleared the detection gate (that membership *is* the
    detection decision); every other indexed virus is a negative, carrying
    ``observed_below_gate[virus]`` molecules when the caller measured a nonzero
    count below the gate.

    ``depth`` is total quantified molecules (sum of ``adata.X``), which is the
    only depth term a run can actually measure: only quantified molecules can
    be detected, so raw read counts would overstate sensitivity.

    ``control_detail`` is the dict from :func:`measure_positive_control` (measured
    here when omitted). Its capture is applied **only to rows inside the control's
    declared scope** (:func:`row_capture`); every other row gets no capture term,
    so ``capture_measured`` is False and the LOD is the labelled depth-only floor
    (effective capture 1.0, never a measured or borrowed value).
    """
    if depth is None:
        depth = float(_sum_axis(adata.X, 1).sum())
    if control_detail is None:
        _, control_detail = measure_positive_control(adata, config, depth=depth)
    control = positive_control_from(config, control_detail)
    below = observed_below_gate or {}
    out_of_scope = _CAPTURE_STATUS_BY_CONTROL.get(control_detail.get("status"))
    undetected = sorted(set(index_viruses) - set(virus_stats))
    rows = [(v, s, True) for v, s in virus_stats.items()] + [(v, {}, False) for v in undetected]
    depth_na_reason = _depth_na_reason(adata, host_cells=host_cells)
    records = []
    for virus, stats, detected in rows:
        observed = float(stats.get("viral_molecules_total_est", 0) or 0)
        if not detected:
            observed = float(below.get(virus, 0) or 0)
        capture = row_capture(control, virus)
        notes: tuple[str, ...] = ()
        if capture is not None and control is not None:
            notes = (
                f"capture measured on the {control.scope.value} positive control for "
                f"{control.target!r} only, accession {control_detail['accession_version']} "
                f"with pinned sequence SHA-256 {control_detail['sequence_sha256']}; "
                "it does not cover any other virus or untested genome in this group",
            )
        interval = (
            capture_interval(
                control_detail.get("observed_molecules", np.nan),
                control_detail.get("expected_molecules", np.nan),
            )
            if capture is not None
            else None
        )
        capture_lo, capture_hi = interval if interval else (None, None)
        records.append(
            sensitivity_record(
                virus,
                observed_molecules=observed,
                depth=depth,
                detection_threshold=int(config.detection_threshold),
                capture=capture if capture is not None else 1.0,
                capture_measured=capture is not None,
                notes=notes,
                detected=detected,
                capture_status=None if capture is not None else out_of_scope,
                depth_na_reason=depth_na_reason,
                infected_min_molecules=float(config.infected_min_molecules),
                detection_min_cells=int(config.detection_min_cells),
                capture_lo=capture_lo,
                capture_hi=capture_hi,
            )
        )
    return records


def build_sensitivity_table(
    adata,
    virus_stats,
    config,
    depth=None,
    control_detail=None,
    index_viruses=(),
    observed_below_gate=None,
):
    """The ``sensitivity.tsv`` frame: :func:`build_sensitivity_records`, flattened.

    Every virus that cleared the detection threshold gets a row, and so does every
    virus in the index that did not (``index_viruses``): a virus absent from the
    table is a virus nobody asked about, and a zero in ``observed_molecules`` is a
    negative whose meaning depends on the LOD columns beside it.
    """
    records = build_sensitivity_records(
        adata,
        virus_stats,
        config,
        depth=depth,
        control_detail=control_detail,
        index_viruses=index_viruses,
        observed_below_gate=observed_below_gate,
    )
    return pd.DataFrame([r.as_row() for r in records], columns=list(SENSITIVITY_COLUMNS))


class SensitivityOutputs(NamedTuple):
    """Everything every sensitivity renderer reads, computed once from the records.

    ``table`` is the ``sensitivity.tsv`` frame, ``interpretation`` and ``control_line``
    are the text for ``summary.txt`` and ``report.html``, and the two target tuples
    feed ``positive_control.json``. Nothing downstream re-derives any of them.
    """

    records: list[SensitivityRecord]
    table: pd.DataFrame
    interpretation: str
    control_line: str
    control: Optional[PositiveControl]
    certified_targets: tuple[str, ...]
    informative_targets: tuple[str, ...]


def build_sensitivity_outputs(
    adata,
    virus_stats,
    config,
    depth,
    control_detail,
    index_viruses=(),
    count_matrix=None,
    host_cells=None,
) -> SensitivityOutputs:
    """Build the records and every rendering input derived from them (SENS-CORR-03)."""
    records = build_sensitivity_records(
        adata,
        virus_stats,
        config,
        depth=depth,
        control_detail=control_detail,
        index_viruses=index_viruses,
        observed_below_gate=below_gate_counts(adata, count_matrix, index_viruses, virus_stats),
        host_cells=host_cells,
    )
    control = positive_control_from(config, control_detail)
    certified = tuple(sorted(r.virus_name for r in records if r.capture_measured))
    return SensitivityOutputs(
        records=records,
        table=pd.DataFrame([r.as_row() for r in records], columns=list(SENSITIVITY_COLUMNS)),
        interpretation=sensitivity_statement(
            records, depth, detection_threshold=int(config.detection_threshold)
        ),
        control_line=control_summary_line(control_detail, control, certified),
        control=control,
        certified_targets=certified,
        informative_targets=tuple(sorted(r.virus_name for r in records if r.informative)),
    )


def control_summary_line(control_detail, control, certified_targets):
    """One factual line about the positive control, shared by summary.txt and report.html.

    States what was recovered and which rows the capture was applied to. It makes no
    certifiability claim: whether a row is an informative negative is in the records
    (and in the interpretation text built from them), not here.
    """
    status = control_detail.get("status")
    if status == "not-configured":
        return (
            "No positive control was supplied, so no k-mer capture term could be "
            "measured. See results/positive_control.json."
        )
    scope = control.scope.value if control is not None else "no usable scope"
    line = (
        f"Positive control {control_detail.get('gene')}: "
        f"{control_detail.get('observed_molecules')} of "
        f"{control_detail.get('expected_molecules')} planted molecules recovered "
        f"(status: {status}, scope: {scope})."
    )
    if certified_targets:
        line += (
            f" Its capture ({control.capture:.4f}) was applied to {', '.join(certified_targets)} "
            "only; no other virus is covered."
        )
    else:
        line += " It supplied a capture term to no row of this run's table."
    return line + " See results/positive_control.json."


def below_gate_counts(adata, count_matrix, index_groups, detected):
    """Nonzero molecules per *undetected* indexed virus, in the detection count layer.

    Read-only over the existing count matrix (no allocation logic): it lets an
    undetected row carry the honest "N molecules, below the gate" instead of an
    inferred zero.

    ``index_groups`` is ``{virus: [gene_id]}``. A bare name list (accepted by
    :func:`build_sensitivity_records`) names no genes, so it yields ``{}`` (B-06).
    """
    if not isinstance(index_groups, Mapping):
        return {}
    totals = pd.Series(
        _sum_axis(resolve_count_matrix(count_matrix, adata), 0), index=adata.var_names
    )
    counts = {
        v: float(totals.reindex(genes).sum())
        for v, genes in index_groups.items()
        if v not in detected
    }
    return {v: n for v, n in counts.items() if n > 0}


def write_sensitivity_table(sensitivity_df, outputpath):
    """Write results/sensitivity.tsv. Returns its path."""
    results_dir = os.path.join(outputpath, "results")
    os.makedirs(results_dir, exist_ok=True)
    path = os.path.join(results_dir, "sensitivity.tsv")
    sensitivity_df.to_csv(path, sep="\t", index=False)
    log.info("Wrote results/sensitivity.tsv (%d virus row(s))", len(sensitivity_df))
    return path


def write_control_report(
    control_detail,
    outputpath,
    control=None,
    certified_targets=(),
    informative_negative_targets=None,
):
    """Write results/positive_control.json. Returns its path.

    ``certified_targets`` lists the rows whose capture was measured in the control's
    scope (``capture_measured`` in the sensitivity records); it is never panel-wide.
    ``informative_negative_targets`` lists the subset that is also an informative
    *negative* (undetected, with adequate adjusted depth), straight from the
    records. ``certifies_negatives`` is true only when that list is non-empty; a
    caller with no records omits it and gets the older "any certified row" meaning.
    ``capture_used_for_sensitivity`` is the control's raw ratio, and only when a
    row actually used it.
    """
    results_dir = os.path.join(outputpath, "results")
    os.makedirs(results_dir, exist_ok=True)
    payload = dict(control_detail)
    payload["schema_version"] = SCHEMA_VERSION
    certified = sorted(certified_targets)
    informative = sorted(
        certified if informative_negative_targets is None else informative_negative_targets
    )
    payload["scope"] = control.scope.value if control else None
    payload["target"] = control.target if control else None
    payload["certified_targets"] = certified
    payload["informative_negative_targets"] = informative
    payload["certifies_negatives"] = bool(informative)
    payload["capture_used_for_sensitivity"] = control.capture if certified else None
    if control is not None and control.scope is CaptureScope.PANEL_MECHANICS:
        payload["scope_note"] = (
            "legacy or panel_mechanics control: shows the pipeline recovers a planted "
            "molecule; certifies no virus"
        )
    elif control is not None and control.scope is CaptureScope.EXACT_SEQUENCE:
        payload["scope_note"] = (
            "exact_sequence control: checksum-bound accession in a single-accession "
            "indexed group; no other genome or virus is certified"
        )
    path = os.path.join(results_dir, "positive_control.json")
    from viralscan._internal.validation import require_schema_valid

    require_schema_valid(payload, "positive_control_report.schema.json", path)
    archived_bytes = (json.dumps(payload, indent=2, sort_keys=True) + "\n").encode()
    digest = hashlib.sha256(archived_bytes).hexdigest()
    archive = Path(results_dir) / "control_receipts" / f"{digest}.json"
    archive.parent.mkdir(parents=True, exist_ok=True)
    archive_error = None
    try:
        with archive.open("xb") as handle:
            handle.write(archived_bytes)
    except FileExistsError:
        if archive.read_bytes() != archived_bytes:
            archive_error = f"immutable control measurement differs at {archive}"
    except OSError as exc:
        archive_error = f"cannot preserve control measurement at {archive}: {exc}"
    payload["measurement_archive"] = {
        "path": str(archive.relative_to(outputpath)),
        "sha256": digest,
    }
    if archive_error:
        payload["archive_error"] = archive_error
    require_schema_valid(payload, "positive_control_report.schema.json", path)
    with open(path, "w") as fh:
        json.dump(payload, fh, indent=2, sort_keys=True)
    if archive_error:
        raise RuntimeError(archive_error)
    log.info(
        "Wrote results/positive_control.json (status=%s, certified targets=%d)",
        payload.get("status"),
        len(certified),
    )
    return path


def _mol_text(value: float) -> str:
    """A molecule count without a trailing ``.0`` (unique counts are floats)."""
    return f"{value:.0f}" if float(value).is_integer() else f"{value:.1f}"


def check_sibling_crossmapping(virus_stats, sibling_groups=None, unique_molecules=None):
    """Return {virus_name: note_str} for viruses flagged as likely allocation bleed.

    ``sibling_groups`` maps virus name -> sibling group (the identity table's
    ``sibling_group``: HHV-6A/6B, HSV-1/2, EBV-1/2). ``None`` uses the retired
    name pairs, for runs with no identity table. Viruses of one group are compared
    with the group's dominant member.

    The ratio is on **unique molecules**: ``unique_molecules`` maps virus name to
    its ``molecules_unique`` (the ``viral_summary.tsv`` column, molecules
    compatible with that virus alone). Allocated totals (``viral_molecules_total_est``)
    cannot be used for the ratio because the multimap method moves shared-region
    molecules between siblings, which flattens it (EBV-1 vs EBV-2 on EBV
    SRR12682296: about 5:1 allocated, about 396:1 unique). The dominant member is
    the one with the most unique molecules. Cases, per weaker sibling:

    - unique ratio at or above SIBLING_CROSSMAP_RATIO_THRESHOLD: flagged;
    - weaker sibling with zero unique molecules but allocated molecules above zero:
      flagged (infinite ratio); the note says it has no unique support;
    - both siblings with zero unique molecules, or a weaker sibling with zero
      allocated molecules: no note.

    The allocated totals are still named in the note. A group with a member
    missing from ``unique_molecules`` (no multimap step, no identity table) falls
    back to the allocated totals, and the note says so. Counts and the detected
    call are not changed; this is a label only. A log warning is emitted for
    each flagged pair.
    """
    if sibling_groups is None:
        sibling_groups = legacy_sibling_groups()
    unique_molecules = unique_molecules or {}
    members: dict[str, list[str]] = {}
    for virus in virus_stats:
        group = sibling_groups.get(virus)
        if group:
            members.setdefault(group, []).append(virus)
    notes = {}
    for viruses in members.values():
        if len(viruses) < 2:
            continue
        total = {v: float(virus_stats[v]["viral_molecules_total_est"]) for v in viruses}
        on_unique = all(v in unique_molecules for v in viruses)
        counts = {v: float(unique_molecules[v]) for v in viruses} if on_unique else total
        dominant = max(viruses, key=lambda v: counts[v])
        dom_n = counts[dominant]
        if dom_n <= 0:
            continue
        basis = "unique molecules" if on_unique else "allocated molecules (no unique count)"
        for weaker in viruses:
            wk_n = counts[weaker]
            if weaker == dominant or total[weaker] <= 0:
                continue
            allocated = f"allocated totals {total[dominant]:g} vs {total[weaker]:g}"
            if wk_n <= 0:
                ratio = float("inf")
                head = (
                    f"possible_em_bleed: no unique support (0 vs {_mol_text(dom_n)} "
                    f"{basis} for {dominant})"
                )
            else:
                ratio = dom_n / wk_n
                if ratio < SIBLING_CROSSMAP_RATIO_THRESHOLD:
                    continue
                head = (
                    f"possible_em_bleed: {ratio:.0f}:1 ratio of {basis} vs {dominant} "
                    f"({_mol_text(dom_n)} vs {_mol_text(wk_n)})"
                )
            notes[weaker] = (
                f"{head}; {allocated}; closely related siblings share high k-mer "
                f"identity, so the multimap method allocates part of the dominant "
                f"sibling's shared-region molecules to the weaker one; see "
                f"unique_fraction and viral_summary_by_species.tsv"
            )
            log.warning(
                "Sibling cross-mapping: %s (%s %s) vs %s (%s), ratio %s (threshold %.0f); "
                "%s. Weaker signal may be allocation bleed; see sibling_crossmap_note "
                "in viral_summary.tsv.",
                dominant,
                _mol_text(dom_n),
                basis,
                weaker,
                _mol_text(wk_n),
                "inf" if ratio == float("inf") else f"{ratio:.0f}:1",
                SIBLING_CROSSMAP_RATIO_THRESHOLD,
                allocated,
            )
    return notes


def reference_provenance(config, viral_accessions, detected_viruses):
    """Provenance of the viral reference used for a run.

    Viral annotation choices materially change per-virus results (the paper's
    EBV LMP-1/EBNA attribution divergence is annotation-driven), so record the
    exact reference and its viral accessions alongside the results.
    """
    from viralscan import __version__
    from viralscan._internal.run_safety import software_identity

    return {
        "viralscan_version": __version__,
        "software_identity": software_identity(),
        "index": config.index or None,
        "transcripts_t2g": config.transcripts or None,
        "gtf": config.gtf,
        "fasta": config.fasta,
        "technology": config.technology,
        "multimapping": bool(config.multimapping),
        "multimap_method": config.multimap_method,
        "multimap_primary_call": config.multimap_primary_call,
        "n_viral_accessions_in_reference": len(viral_accessions),
        "viral_accessions": sorted(viral_accessions),
        "n_viruses_detected": len(detected_viruses),
        "viruses_detected": sorted(detected_viruses),
    }


def write_reference_provenance(config, viral_accessions, detected_viruses, outputpath):
    """Write results/reference_provenance.json; returns its path."""
    prov = reference_provenance(config, viral_accessions, detected_viruses)
    results_dir = os.path.join(outputpath, "results")
    os.makedirs(results_dir, exist_ok=True)
    path = os.path.join(results_dir, "reference_provenance.json")
    with open(path, "w") as fh:
        json.dump(prov, fh, indent=2, sort_keys=True)
    return path


#: Kallisto count fields an alignment-only row carries as 0 (ANDET-09).
_KALLISTO_COUNT_FIELDS = (
    "viral_molecules_total_est",
    "infected_called_cells",
    "pct_infected_called",
    "infected_comparable",
    "pct_infected_comparable",
    "infected_barcodes",
    "pct_infected_barcodes",
    "infected_subthreshold_cells",
    "infected_subthreshold_called",
    "background_molecules",
    "viral_molecules_per_10k_est",
)


def _run_denominators(adata, called_mask, host_cells) -> dict[str, Any]:
    """Run-level host denominators for alignment-only rows when kallisto saw 0 viruses."""
    n_barcodes = int(adata.n_obs)
    if called_mask is None:
        mask = np.ones(n_barcodes, dtype=bool)
    else:
        mask = np.asarray(called_mask, dtype=bool)
    n_called = len(host_cells["called"]) if host_cells else int(mask.sum())
    if host_cells and host_cells["comparable"] is not None:
        n_comparable: int | str = len(host_cells["comparable"])
    elif host_cells:
        n_comparable = ""
    else:
        comp = _comparable_called_cells(adata, mask)
        n_comparable = int(comp.sum()) if comp is not None else ""
    if host_cells:
        denominator_note = TWO_STEP_DENOMINATOR_NOTE
    elif _host_gene_mask(adata) is None:
        denominator_note = NO_HOST_DENOMINATOR_NOTE
    else:
        denominator_note = ""
    return {
        "n_called_cells": n_called,
        "n_comparable_cells": n_comparable,
        "n_barcodes": n_barcodes,
        "denominator_note": denominator_note,
    }


def _alignment_only_template(summary_rows, fallback_denominators=None):
    """Run-level fields for an alignment-only row: denominators kept, counts 0."""
    if not summary_rows:
        if not fallback_denominators:
            return {}
        template = dict(fallback_denominators)
        if template.get("n_comparable_cells") is None:
            template["n_comparable_cells"] = ""
        template.setdefault("denominator_note", "")
    else:
        template = {k: "" for k in summary_rows[0]}
        for k in ("n_called_cells", "n_comparable_cells", "n_barcodes"):
            template[k] = summary_rows[0][k]
        if summary_rows[0].get("denominator_note"):
            template["denominator_note"] = summary_rows[0]["denominator_note"]
    template.update({k: 0 for k in _KALLISTO_COUNT_FIELDS})
    if template.get("denominator_note"):  # two-step or no host genes: the figures stay NA
        template["pct_infected_barcodes"] = template["viral_molecules_per_10k_est"] = ""
    if template.get("n_called_cells") in (0, "0", "", None):
        template["pct_infected_called"] = ""
    # Same rule as the kallisto rows: the comparable-cell figures are unavailable when
    # host depth is (blank denominator) and the percentage is undefined at zero cells.
    n_comparable = template.get("n_comparable_cells", "")
    if n_comparable in ("", None):
        template["infected_comparable"] = template["pct_infected_comparable"] = ""
    elif not float(n_comparable):
        template["pct_infected_comparable"] = ""
    template.update(_ambient_not_assessed("alignment-only row: no kallisto counts to screen"))
    return template


def anello_evidence(config, outputpath, identity_table):
    """``(evidence_by_virus, anellovirus_names, status)`` for write_tsv_outputs.

    ``None`` when the identity table is missing (legacy runs keep the old schema).
    """
    if identity_table is None:
        return None
    names = {g.virus_name for g in identity_table.genes if g.viral and g.family == "Anelloviridae"}
    status = anello_align.status_for(
        config.anello_align,
        config.host_index,
        config.anello_index,
    )
    evidence = {}
    path = os.path.join(outputpath, "results", "anello_alignment_by_virus.tsv")
    if status == anello_align.STATUS_OK:
        # The Snakefile makes detection wait for this file, so a missing one is
        # not an empty result: it is a run whose config says the branch was on
        # while the rule never wrote anything -- a resumed pre-ANDET-09 run
        # directory, or a deleted artifact. Say which, rather than reporting
        # zero alignment evidence for every anellovirus.
        if not os.path.isfile(path):
            raise FileNotFoundError(
                f"anello_align is enabled but {path} is missing. Rerun the "
                "sample so the anello_align rule writes it, or rerun with "
                "--no-anello-align to report kallisto evidence only."
            )
        with open(path, encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                evidence[row.pop("virus_name")] = row
    log.info("Anellovirus alignment branch: %s (%d viruses with evidence)", status, len(evidence))
    return evidence, names, status


# Columns of results/star_support_by_virus.tsv after virus_name (PLAN STAR-04).
STAR_COLUMNS = STAR_SUMMARY_COLUMNS[1:]
STAR_TSV = "star_support_by_virus.tsv"


def star_evidence(config, outputpath):
    """``{virus_name: {star_* column: value}}`` from the star_confirm rule, or ``None`` when off."""
    if str(config.star_confirm).lower() != "true":
        return None
    path = os.path.join(outputpath, "results", STAR_TSV)
    if not os.path.isfile(path):
        raise FileNotFoundError(
            f"star_confirm is enabled but {path} is missing. Rerun the sample so the "
            "star_confirm rule writes it, or rerun without --star-confirm."
        )
    with open(path, encoding="utf-8") as fh:
        return {r.pop("virus_name"): r for r in csv.DictReader(fh, delimiter="\t")}


def _virus_fact_fields(
    virus: str, facts: Mapping[str, Any], homology: Mapping[str, Mapping[str, Any]]
) -> dict[str, Any]:
    """Shared identity-fact and host-homology fields for a ``viral_summary.tsv`` row."""
    fact = facts.get(virus)
    return {
        "role": fact.role if fact is not None else "",
        "reference_risk_flags": "|".join(fact.reference_risk_flags) if fact is not None else "",
        # From the identity table's risk_class; a virus the table does not
        # describe falls back to the retired genus test (fails closed).
        "eve_risk": fact.eve_risk if fact is not None else legacy_eve_risk(virus),
        # Known low-complexity read-artefact risk (F-019/F-021); a label, not a filter.
        "artifact_risk": fact.artifact_risk if fact is not None else legacy_artifact_risk(virus),
        # REF-10: what the call may claim; screening_only for Anelloviridae.
        "claim_scope": fact.claim_scope if fact is not None else legacy_claim_scope(virus),
        # ANDET-02: genome-level host homology, measured at build time; no threshold.
        **homology.get(virus, HOST_HOMOLOGY_NOT_MEASURED),
    }


def write_tsv_outputs(
    virus_stats,
    per_cell_df,
    outputpath,
    crossmap_notes=None,
    facts=None,
    anello=None,
    homology=None,
    homology_loci=None,
    assignment=None,
    star=None,
    fallback_denominators=None,
):
    """Write viral_summary.tsv, viral_summary_core.tsv and per_cell_viral.tsv to results/.

    *assignment* is :func:`viralscan._internal.virus_rollup.assignment_columns` (TAXO-01); a virus it omits
    gets blank molecule-sharing columns.

    *anello* is ``(evidence_by_virus, anellovirus_names, status)`` from
    :func:`anello_evidence`; it adds the ANDET-09 alignment columns and rows.
    *homology* is :func:`host_homology_by_virus` (ANDET-02); a virus it omits is ``not_measured``.
    """
    results_dir = os.path.join(outputpath, "results")
    os.makedirs(results_dir, exist_ok=True)
    crossmap_notes = crossmap_notes or {}
    facts = facts or {}
    homology = homology or {}
    assignment = assignment or {}

    # Per-virus summary
    summary_rows = []
    for virus, s in virus_stats.items():
        summary_rows.append(
            {
                "virus_name": virus,
                "viral_molecules_total_est": s["viral_molecules_total_est"],
                # Primary (called-cell) denominator — real, non-empty droplets.
                "infected_called_cells": s.get("infected_called_cells", s["infected_barcodes"]),
                "n_called_cells": s.get("n_called_cells", s["n_barcodes"]),
                "pct_infected_called": s.get("pct_infected_called", s["pct_infected_barcodes"]),
                # Cross-strategy denominator: an absolute host-UMI floor, so the
                # rate does not move when host filtering changes how many
                # barcodes clear cell calling. See _comparable_called_cells.
                "infected_comparable": s.get("infected_comparable", ""),
                "n_comparable_cells": s.get("n_comparable_cells", ""),
                "pct_infected_comparable": s.get("pct_infected_comparable", ""),
                # Secondary (all-barcode) denominator — kept so the choice is explicit.
                "infected_barcodes": s["infected_barcodes"],
                "n_barcodes": s["n_barcodes"],
                "pct_infected_barcodes": s["pct_infected_barcodes"],
                # AUD-06/AUD-07: fractional evidence stays visible, and the called-cell
                # gate is a column, so no candidate row is dropped to apply it.
                "infected_subthreshold_cells": s.get("infected_subthreshold_cells", 0),
                "infected_subthreshold_called": s.get("infected_subthreshold_called", 0),
                "background_molecules": s.get("background_molecules", 0),
                "detected": s.get("detected", True),
                "viral_molecules_per_10k_est": s["viral_molecules_per_10k_est"],
                # AUD3-03: why the two all-barcode figures are blank (two-step runs).
                "denominator_note": s.get("denominator_note", ""),
                "sibling_crossmap_note": crossmap_notes.get(virus, ""),
                # TAXO-01: how much of the virus is its own; low = sum up (viral_summary_by_species.tsv).
                **{c: assignment.get(virus, {}).get(c, "") for c in ASSIGNMENT_COLUMNS},
                # EVE artifact flags
                "accession_breadth": s.get("accession_breadth", 0.0),
                "n_features_supported": s.get("n_features_supported", 0),
                "n_index_genes": s.get("n_index_genes", 0),
                "host_viral_ambig_fraction": s.get("host_viral_ambig_fraction"),
                **_virus_fact_fields(virus, facts, homology),
                **{c: s.get(c) for c in AMBIENT_COLUMNS},
            }
        )
    columns = [
        "virus_name",
        "role",
        "reference_risk_flags",
        "viral_molecules_total_est",
        "infected_called_cells",
        "n_called_cells",
        "pct_infected_called",
        "infected_comparable",
        "n_comparable_cells",
        "pct_infected_comparable",
        "infected_barcodes",
        "n_barcodes",
        "pct_infected_barcodes",
        "infected_subthreshold_cells",
        "infected_subthreshold_called",
        "background_molecules",
        "detected",
        "viral_molecules_per_10k_est",
        "denominator_note",
        "sibling_crossmap_note",
        *ASSIGNMENT_COLUMNS,
        "accession_breadth",
        "n_features_supported",
        "n_index_genes",
        "host_viral_ambig_fraction",
        "eve_risk",
        "artifact_risk",
        "claim_scope",
        *HOST_HOMOLOGY_NOT_MEASURED,
        # M-03: descriptive ambient screen; never read by `detected` (AMBIENT_COLUMNS).
        *AMBIENT_COLUMNS,
    ]
    if anello is not None:
        evidence, anello_names, status = anello
        summary_rows = anello_align.merge_summary_rows(
            summary_rows,
            evidence,
            anello_names,
            status,
            _alignment_only_template(summary_rows, fallback_denominators=fallback_denominators),
        )
        for row in summary_rows:
            if row["detection_source"] == "alignment_only":
                row.update(_virus_fact_fields(str(row["virus_name"]), facts, homology))
        columns += list(anello_align.SUMMARY_COLUMNS)
    if star is not None:
        # Labels only (PLAN STAR-04): viruses STAR saw nothing for get 0; alignment-only rows stay blank.
        for row in summary_rows:
            ev = star.get(str(row["virus_name"]))
            zero = row.get("detection_source") != "alignment_only"
            for c in STAR_COLUMNS:
                row[c] = ev[c] if ev else (0 if zero else "")
        columns += list(STAR_COLUMNS)
    virus_df = pd.DataFrame(summary_rows, columns=columns)
    outputs = V3Outputs.from_config_output(outputpath)
    virus_df.to_csv(outputs.viral_summary, sep="\t", index=False)
    virus_df[list(CORE_SUMMARY_COLUMNS)].to_csv(outputs.viral_summary_core, sep="\t", index=False)
    locus_rows = []
    for locus in homology_loci or []:
        virus = locus["virus_name"]
        locus_rows.append(
            {
                **locus,
                "eve_risk": facts[virus].eve_risk if virus in facts else legacy_eve_risk(virus),
            }
        )
    pd.DataFrame(locus_rows, columns=HOST_HOMOLOGY_LOCUS_COLUMNS).to_csv(
        os.path.join(results_dir, "host_homology_loci.tsv"), sep="\t", index=False
    )

    # Per-cell viral annotation
    per_cell_df.to_csv(os.path.join(results_dir, "per_cell_viral.tsv"), sep="\t", index=False)
    log.info(
        "Wrote results/viral_summary.tsv, results/viral_summary_core.tsv and "
        "results/per_cell_viral.tsv"
    )


def infected_cell_count(per_cell_df, detected_names=None, called_only=False):
    """Return unique virus-positive barcodes represented in per-cell outputs.

    *detected_names* limits the count to viruses that passed the called-cell gate
    (a candidate-only virus's cells are not "infected cells" in the report headline).
    *called_only* keeps the called-cell rows (the ``is_called_cell`` flag).
    """
    if per_cell_df is None or per_cell_df.empty or "barcode" not in per_cell_df.columns:
        return 0
    if called_only and "is_called_cell" in per_cell_df.columns:
        per_cell_df = per_cell_df[per_cell_df["is_called_cell"].astype(bool)]
    if detected_names is not None:
        per_cell_df = per_cell_df[per_cell_df["virus_name"].isin(list(detected_names))]
    return int(per_cell_df["barcode"].nunique())


def _format_number_or_na(value, fmt: str) -> str:
    """Format a real number with ``fmt``; anything else (``"NA"``, None) prints as ``NA``.

    LOD95-DEPTH-01 writes ``"NA"`` into the depth fields of a virus-only or
    identity-unavailable run, so the report must not apply a numeric format to them
    (REPORT-NA-01).
    """
    if isinstance(value, bool) or not isinstance(value, (int, float, np.integer, np.floating)):
        return "NA"
    if isinstance(value, (float, np.floating)) and np.isnan(value):
        return "NA"
    return fmt % value


def _tristate_mark(value) -> str:
    """``✓`` for true, ``✗`` for false, ``NA`` otherwise (``"NA"`` is a truthy string)."""
    if isinstance(value, (bool, np.bool_)):
        return "✓" if value else "✗"
    return "NA"


def install_report_filters(env) -> None:
    """Register the filters ``report.html.j2`` needs on a Jinja2 ``Environment``."""
    env.filters["fmtnum"] = _format_number_or_na
    env.filters["tristate"] = _tristate_mark


def generate_html_report(
    virus_stats,
    per_cell_df,
    cell_type_enrichment_df,
    multimap_evidence_df,
    group_by_virus,
    detected_viral_genes,
    outputpath,
    config,
    run_date=None,
    sensitivity_df=None,
    sensitivity_statement=None,
    facts=None,
    control_line=None,
    detected_names=None,
):
    """Render the Jinja2 HTML report and write it to <outputpath>/report.html.

    ``virus_stats`` lists every candidate; ``detected_names`` (default: the rows whose
    ``detected`` is not False) are those passing the called-cell gate.
    """
    try:
        from jinja2 import Environment, FileSystemLoader, TemplateNotFound
    except ImportError:
        log.warning("jinja2 not installed — skipping HTML report. pip install jinja2 to enable.")
        return

    template_path = str(Path(__file__).resolve().parents[2] / "templates")
    env = Environment(loader=FileSystemLoader(template_path), autoescape=True)
    install_report_filters(env)
    if detected_names is None:
        detected_names = [v for v, s in virus_stats.items() if s.get("detected", True)]

    try:
        template = env.get_template("report.html.j2")
    except TemplateNotFound as exc:
        log.warning("Could not load HTML report template: %s", exc)
        return

    # Collect embedded plot images
    plots_dir = os.path.join(outputpath, "plots")
    embedded_plots = {}
    if os.path.isdir(plots_dir):
        for fname in os.listdir(plots_dir):
            if fname.endswith(".png"):
                fpath = os.path.join(plots_dir, fname)
                try:
                    with open(fpath, "rb") as f:
                        embedded_plots[fname] = base64.b64encode(f.read()).decode("utf-8")
                except OSError:
                    pass

    ctx = {
        "run_date": run_date or datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),
        "output_dir": outputpath,
        "virus_stats": virus_stats,
        "virus_facts": facts or {},
        "detected_viruses": sorted(detected_names),
        "total_viruses": len(detected_names),
        "se_threshold": config.se_threshold,
        "detection_threshold": config.detection_threshold,
        "embedded_plots": embedded_plots,
        "any_infected": any(
            s["infected_barcodes"] > 0 for v, s in virus_stats.items() if v in detected_names
        ),
        "per_cell_count": infected_cell_count(per_cell_df, detected_names),
        # AUD3-03 (P3-03): the headline is the called-cell figure; all-barcode is secondary.
        "per_cell_count_called": infected_cell_count(per_cell_df, detected_names, called_only=True),
        "n_called_cells": next(
            (s["n_called_cells"] for s in virus_stats.values() if s.get("n_called_cells")), None
        ),
        "n_barcodes": next((s["n_barcodes"] for s in virus_stats.values()), None),
        "denominator_note": next(
            (s["denominator_note"] for s in virus_stats.values() if s.get("denominator_note")), ""
        ),
        "all_barcode_rate_na": any(
            s["pct_infected_barcodes"] is None for s in virus_stats.values()
        ),
        "rates": {v: primary_rate(s) for v, s in virus_stats.items()},
        "cell_type_enrichment": cell_type_enrichment_df.to_dict("records")
        if cell_type_enrichment_df is not None and not cell_type_enrichment_df.empty
        else [],
        "multimap_evidence": multimap_evidence_df.to_dict("records")
        if multimap_evidence_df is not None and not multimap_evidence_df.empty
        else [],
        "multimap_method": config.multimap_method,
        "multimap_primary_call": config.multimap_primary_call,
        # Detection sensitivity. `sensitivity_rows` drives the per-virus LOD
        # table; `sensitivity_statement` is the run-level caveat, shown
        # whenever nothing was detected so a zero is never read as an absence.
        "sensitivity_rows": sensitivity_df.to_dict("records")
        if sensitivity_df is not None and not sensitivity_df.empty
        else [],
        "sensitivity_statement": sensitivity_statement or "",
        "control_line": control_line or "",
        "output_files": result_files(lambda option: bool(getattr(config, option))),
    }

    html = template.render(**ctx)
    report_path = os.path.join(outputpath, "report.html")
    with open(report_path, "w", encoding="utf-8") as f:
        f.write(html)
    log.info("HTML report written to %s", report_path)


def _run_cell_calling(adata, config, outputpath):
    """Label real cells (non-empty droplets) and write ``results/called_cells.tsv``.

    Fail closed: cell calling sets the denominator for every reported viral rate, so a
    failure must not silently fall back to all barcodes. Reporting over all barcodes is
    available only by passing ``--cell-calling none``.
    """
    from viralscan._internal.outputs import intermediate_dir
    from viralscan._internal.scripts.cellcalling import (
        HostCellSets,
        call_cells,
        external_host_cells,
        host_called_cells,
        resolve_method,
        solo_raw_dir,
        write_called_cells,
    )

    counts_dir = str(intermediate_dir(config.output, "kb-python") / "counts_unfiltered")
    # Two-step runs: the kb matrix has no host UMIs, so cells are called on the
    # STARsolo host matrix and the denominators come from that set.
    host_cells: Optional[HostCellSets] = None
    try:
        solo_dir = solo_raw_dir(config)
        method = resolve_method(config)
        if solo_dir is not None and method == "emptydrops":
            host_cells = host_called_cells(config, solo_dir, COMPARABLE_CELL_MIN_UMI)
            called_mask = _in_barcode_set(adata.obs_names, host_cells["called"])
            if host_cells["called"] and not called_mask.any():
                log.warning(
                    "No barcode of the viral matrix is among the host called cells; every "
                    "candidate will be reported as not detected. Check the barcode suffixes "
                    "of the two matrices."
                )
        else:
            called_mask = call_cells(adata, config, matrix_dir=counts_dir)
            if config.host_index and method == "external":
                host_cells = external_host_cells(config, COMPARABLE_CELL_MIN_UMI)
        if host_cells:
            os.makedirs(os.path.join(outputpath, "results"), exist_ok=True)
            with open(os.path.join(outputpath, "results", "host_called_cells.tsv"), "w") as fh:
                fh.write("barcode\n")
                fh.writelines(f"{b}\n" for b in sorted(host_cells["called"]))
    except CellCallingError:
        raise
    except Exception as exc:
        raise CellCallingError(
            f"cell calling failed: {exc}. Rerun with --cell-calling none to report "
            "over all barcodes deliberately, or fix the caller inputs."
        ) from exc
    # Layer 2 scores this same set, so it is written out rather than re-derived
    # (PLAN PROG-17).
    write_called_cells(adata.obs_names, called_mask, outputpath)
    return called_mask, host_cells, method


def _write_summary_txt(
    adata,
    config,
    found_genes,
    group_by_virus,
    virus_stats,
    detected_names,
    candidate_only,
    detection_matrix,
    called_mask,
    host_cells,
    cell_calling_method,
    sens,
) -> None:
    """Write legacy-compatible + v3 ``summary.txt`` and ``results/found_genes.txt``.

    detection is the sole writer of summary.txt. Headline totals are recomputed here
    rather than passed forward from multimap, keeping them consistent after
    ``rerun-multimap`` swaps the selected layer without re-running multimap (SW-04).
    """
    headline = _headline_totals(
        adata,
        {v: group_by_virus[v] for v in detected_names if v in group_by_virus},
        detection_matrix,
        infected_min_molecules=config.infected_min_molecules,
        called_mask=called_mask,
    )
    n_called_cells = len(host_cells["called"]) if host_cells else int(called_mask.sum())
    found_genes_sorted = dict(sorted(found_genes.items()))
    gene_to_virus: dict[str, str] = {}
    for virus_key, genes in group_by_virus.items():
        for gene_id in genes:
            gene_to_virus.setdefault(gene_id, virus_key)
    total_viral_genes = 0
    counts_per_virus: dict[Optional[str], Any] = {}
    found_genes_out = Path(config.output) / "results" / "found_genes.txt"
    found_genes_out.parent.mkdir(parents=True, exist_ok=True)
    with (
        open(Path(config.output) / "summary.txt", "w") as summary,
        open(found_genes_out, "w") as found_genes_file,
    ):
        # First block: evonk's ViralScan 2.2.0 summary.txt, same wording and order, so
        # parsers written for the original keep working. The v3 block follows it.
        if len(found_genes_sorted) > 0:
            summary.write("Found viral Gene IDs including the count:\n")
            summary.write("Gene ID; Gene Count\n")
            for g in found_genes_sorted:
                key = gene_to_virus.get(g)
                counts_per_virus[key] = counts_per_virus.get(key, 0) + found_genes_sorted[g]
                write_to_file = f"{g};{found_genes_sorted[g]}\n"
                total_viral_genes += found_genes_sorted[g]
                summary.write(write_to_file)
                found_genes_file.write(write_to_file)
            # Detected viruses only: a candidate-only virus has not met the called-cell
            # gate, so "has a viral load" would overstate it (listed in the v3 block).
            for virus_name in detected_names:
                summary.write(
                    f"\n{virus_name} has a viral load of: {counts_per_virus.get(virus_name, 0)} UMIs."
                )
            summary.write(f"\n\nTotal amount of viral load found: {total_viral_genes}")
            summary.write(f"\n\nOfficial name of viral load detected: {','.join(detected_names)}")
        else:
            summary.write("No viral gene IDs found in this sample for the viruses in the index.\n")
        summary.write(
            "\nIf you want to see the cell gene matrix, go to the kb-python/counts_unfiltered/ folder and look for the cells_x_genes.mtx file.\n"
        )
        detect_cells(adata, found_genes, summary, viral_count_matrix=detection_matrix)
        # v3 block: what the original format cannot say without overstating.
        summary.write(
            "\n--- ViralScan v3 ---\n"
            "Headline totals cover detected viruses only (called-cell gate met); candidate-only "
            "viruses are listed below.\n"
            f"Viral molecules in unique-count matrix: {headline['unique']}\n"
            f"Total viral molecules (selected method): {headline['selected']}\n"
            f"Cells with viral reads: {headline['cells_with_virus_called']}/{n_called_cells} "
            f"called cells ({headline['cells_with_virus']}/{headline['n_cells']} "
            + ("host-filtered barcodes" if host_cells else "all barcodes, empty droplets included")
            + "), cells holding at least "
            f"{config.infected_min_molecules:g} molecules of a detected virus\n"
        )
        em_note = em_nonconvergence_note(adata.uns.get("multimap_diagnostics"))
        if em_note:
            summary.write(f"Warning: {em_note}\n")
        if len(found_genes_sorted) > 0:
            summary.write(
                "Gene counts above cover all barcodes, empty droplets included, and list "
                "candidate viral genes as well as detected ones.\n"
            )
            for virus_name, stats in virus_stats.items():
                summary.write("\n" + _virus_summary_line(virus_name, stats))
            summary.write("\n\n" + _gate_note(config, cell_calling_method, candidate_only))
            if not detected_names:
                # Candidates only: the negative is a sampling statement, as when nothing is found.
                summary.write("\n" + sens.interpretation + "\n" + sens.control_line)
        else:
            # A zero is only interpretable next to the limit that produced it.
            # Without this line "no virus found" reads as an absence, which is
            # exactly the inference the depth and capture terms do not support.
            # Same text as report.html: both come from the records.
            summary.write(sens.interpretation + "\n")
            summary.write(sens.control_line + "\n")


def main(config, kb, viral_accessions_file):
    (
        adata,
        found_genes,
        outputpath,
        viral_accessions,
        detection_matrix,
        index_groups,
        identity,
    ) = preprocessing(config, kb, viral_accessions_file)

    # Clear last run's per-virus plots first: which viruses clear the detection
    # threshold is method-dependent, so a rerun can demote one, and a surviving
    # stale plot would be re-embedded by generate_html_report (SW-04).
    clear_stale_virus_plots(outputpath)

    # check if user wants visuals in output directory
    group_by_virus, detected_viral_genes = histogram(
        adata, found_genes, identity, outputpath, config, viral_count_matrix=detection_matrix
    )
    called_mask, host_cells, cell_calling_method = _run_cell_calling(adata, config, outputpath)

    # Compute normalized statistics (PR 11 A1/A3) over both denominators before
    # super-expressor calling so empty-droplet ambient bounds flow into super_expressor().
    virus_stats, per_cell_df = compute_stats(
        adata,
        found_genes,
        group_by_virus,
        detected_viral_genes,
        called_mask=called_mask,
        viral_count_matrix=detection_matrix,
        index_genes_by_virus=index_groups,
        host_cells=host_cells,
        infected_min_molecules=config.infected_min_molecules,
        detection_threshold=config.detection_threshold,
        detection_min_cells=config.detection_min_cells,
        cell_calling_method=cell_calling_method,
        ambient_max_molecules=float(config.emptydrops_lower),
    )

    all_viral = (
        set(identity.viral_gene_ids())
        if identity is not None
        else {g for genes in index_groups.values() for g in genes}
    )
    if config.visual:
        host_mask = ~adata.var_names.isin(all_viral)
        unique_mat = get_layer(adata, "counts_unique")
        for virus, genes in group_by_virus.items():
            raw_amb = virus_stats.get(virus, {}).get("ambient_viral_fraction_ub95")
            amb_ub95 = (
                float(raw_amb)
                if isinstance(raw_amb, (int, float)) and np.isfinite(raw_amb)
                else None
            )
            super_expressor(
                adata,
                virus,
                genes,
                outputpath,
                config,
                viral_count_matrix=detection_matrix,
                identity=identity,
                host_gene_mask=host_mask,
                called_mask=called_mask,
                ambient_viral_fraction_ub95=amb_ub95,
                unique_count_matrix=unique_mat,
            )
    # virus_stats holds every candidate of the all-barcode screen (nothing disappears
    # silently); only those passing the called-cell gate are "detected" (AUD-07).
    detected_stats = {v: s for v, s in virus_stats.items() if s["detected"]}
    detected_names = sorted(detected_stats)
    candidate_only = sorted(set(virus_stats) - set(detected_stats))
    if candidate_only:
        log.warning(
            "%d candidate virus(es) fail the called-cell gate (>= %d infected called cell(s) "
            "and >= %d molecules in called cells): %s",
            len(candidate_only),
            config.detection_min_cells,
            config.detection_threshold,
            ", ".join(candidate_only),
        )

    # Optional enrichment by cell type labels (PR 11 A5) — restricted to detected viruses.
    detected_groups = {v: genes for v, genes in group_by_virus.items() if v in detected_stats}
    cell_type_df = cell_type_enrichment(
        adata,
        detected_groups,
        config,
        viral_count_matrix=detection_matrix,
        host_called_barcodes=host_cells["called"] if host_cells else None,
    )

    # Ambiguity-aware multimapper evidence is additive and does not alter
    # legacy viral_summary.tsv/per_cell_viral.tsv schemas.
    if should_write_multimap_evidence(config):
        evidence_gene_ids = [g for g in viral_accessions if g in adata.var_names]
        evidence_groups, _ = group_genes(evidence_gene_ids, identity)
        multimap_evidence_df = summarize_multimap_evidence(
            adata,
            evidence_groups,
            config,
            called_mask=called_mask,
            locus_by_gene=read_loci(os.path.join(outputpath, "results")),
        )
    else:
        multimap_evidence_df = summarize_multimap_evidence(None, {}, config)
    # TAXO-01: virus / species / genus sums of the multimap step's per-cell group molecules.
    rollup = group_summaries(adata, identity, called_mask) if config.multimapping else {}

    assignment = assignment_columns(rollup, identity)

    # Flag sibling pairs with high unique-molecule asymmetry (HHV-6A/6B, HSV-1/2, EBV-1/2).
    # Only compare detected viruses so an empty-droplet (detected=False) sibling cannot
    # flag a called-cell detected virus as bleed.
    facts = virus_facts(identity) if identity is not None else {}
    crossmap_notes = check_sibling_crossmapping(
        detected_stats,
        {name: f.sibling_group for name, f in facts.items()} if identity is not None else None,
        {v: c["molecules_unique"] for v, c in assignment.items()},
    )

    # Per-virus detection sensitivity (LOD95). Written for every run, not only
    # negatives: a reader who sees Betatorquevirus 1,142 UMI needs the same
    # yardstick as one who sees nothing, and the LOD columns state which of the
    # two limits (depth or reference capture) is actually binding.
    # Depth counts called-cell host molecules only (excludes empty droplets and viral UMIs).
    quantified_depth = _sensitivity_host_depth(
        adata,
        called_mask=called_mask,
        host_cells=host_cells,
        viral_gene_ids=all_viral,
    )
    measured_capture, control_detail = measure_positive_control(
        adata, config, count_matrix=detection_matrix, depth=quantified_depth
    )
    # One record list drives the TSV, positive_control.json, summary.txt, the HTML
    # report and the failure message, so no renderer can certify what the others
    # do not (SENS-CORR-03).
    sens = build_sensitivity_outputs(
        adata,
        detected_stats,
        config,
        quantified_depth,
        control_detail,
        index_viruses=index_groups,
        count_matrix=detection_matrix,
        host_cells=host_cells,
    )
    sensitivity_df = sens.table
    control = sens.control
    certified_targets = sens.certified_targets
    # Written before any fail-closed raise below, so a withheld run still leaves
    # its control diagnostics behind.
    write_control_report(
        control_detail,
        outputpath,
        control=control,
        certified_targets=certified_targets,
        informative_negative_targets=sens.informative_targets,
    )

    # Fail closed when the run was told to require a control and none could be
    # measured. This is a mechanics/recovery gate only: passing it does not certify
    # any virus outside the control's scope (see certified_targets). RunConfig already rejects `require_positive_control` with no
    # control, so reaching here with a missing capture means the control was
    # configured and then failed to yield a number (absent gene, or zero
    # recovery). Either way the run cannot certify a negative, and saying so is
    # the whole point of requiring the control.
    nothing_detected = not detected_stats
    if nothing_detected and config.require_positive_control:
        exact_unverified = (
            config.positive_control_scope == "exact_sequence"
            and control_detail.get("verification_status") != "verified"
        )
        if measured_capture is None or exact_unverified:
            raise CellCallingError(
                "require_positive_control is set, this run detected no viral "
                "signal, and no capture term could be measured from the control "
                f"({control_detail.get('status')}; {control_detail.get('verification_detail', '')}). A negative with no "
                "demonstrated ability to see the target is not evidence of "
                f"absence. Control detail: {control_detail.get('detail', control_detail)}"
            )
    if nothing_detected and not certified_targets:
        log.warning(
            "No viral signal and no positive control covering any virus in this run: "
            "every negative is a sampling statement, not an absence. The depth limit "
            "is reported in summary.txt and results/sensitivity.tsv."
        )

    # Write structured TSV outputs (PR 11 A1)
    write_tsv_outputs(
        virus_stats,
        per_cell_df,
        outputpath,
        crossmap_notes=crossmap_notes,
        facts=facts,
        anello=anello_evidence(config, outputpath, identity),
        homology=host_homology_by_virus(identity, config.index) if identity is not None else {},
        homology_loci=host_homology_loci(identity, config.index) if identity is not None else [],
        assignment=assignment,
        star=star_evidence(config, outputpath),
        fallback_denominators=_run_denominators(adata, called_mask, host_cells),
    )
    write_group_summaries(rollup, outputpath)
    write_sensitivity_table(sensitivity_df, outputpath)
    write_cell_type_enrichment(cell_type_df, outputpath)
    write_reference_provenance(config, viral_accessions, detected_names, outputpath)
    if should_write_multimap_evidence(config):
        write_multimap_evidence(multimap_evidence_df, outputpath)

    _write_summary_txt(
        adata,
        config,
        found_genes,
        group_by_virus,
        virus_stats,
        detected_names,
        candidate_only,
        detection_matrix,
        called_mask,
        host_cells,
        cell_calling_method,
        sens,
    )

    # Generate HTML report (PR 11 A2)
    generate_html_report(
        virus_stats,
        per_cell_df,
        cell_type_df,
        multimap_evidence_df,
        group_by_virus,
        detected_viral_genes,
        outputpath,
        config,
        sensitivity_df=sensitivity_df,
        facts=facts,
        sensitivity_statement=sens.interpretation,
        control_line=sens.control_line,
        detected_names=detected_names,
    )


def run(ctx, viral_accessions_file, done_file):
    """Entry point: detect viruses, write outputs/report for one Run."""
    main(ctx.config, ctx.outputs, viral_accessions_file)

    with open(done_file, "w") as f:
        f.write("done\n")
    log.info("The detection and visualizations are done!")


if "snakemake" in globals():
    run(
        RunContext.from_yaml(snakemake.params.configfile),  # noqa: F821 (snakemake magic global)
        snakemake.input.file_viral_accessions,  # noqa: F821
        snakemake.output[0],  # noqa: F821
    )
