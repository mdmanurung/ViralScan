"""
The umap script creates a umap based on the single cell data provided where
each data point represents a single cell. Based on the colour it shows whether
the viral load has been detected in that single cell.
"""

# Importing packages
import csv
import logging
import os
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

try:
    import plotly.express as px
except ModuleNotFoundError:  # plotly is only needed to render the UMAP HTML plots
    px = None
import matplotlib.pyplot as plt
from sklearn.neighbors import NearestNeighbors

from viralscan._internal.contract import COUNT_SCHEMA_VERSION
from viralscan._internal.figure_style import (
    CONTEXT_GREY,
    FONT_PT,
    PAGE_MM,
    PLOTLY_SYMBOLS,
    THRESHOLD_DARK,
    TOL_BRIGHT,
    categorical_palette,
    figsize_mm,
    house_rc_context,
    style_axes,
)
from viralscan._internal.kb_outputs import KbCountOutputs
from viralscan._internal.multimapping import select_detection_matrix
from viralscan._internal.outputs import V3Outputs, found_genes_path
from viralscan._internal.run_context import RunContext
from viralscan._internal.runconfig import RunConfig
from viralscan._internal.scautoqc import add_scautoqc
from viralscan._internal.utils import infected_masks, setup_script_logging, virus_molecules_per_cell
from viralscan._internal.virus_catalog import merged_name_map
from viralscan._internal.virus_grouping import (
    detected_summary_rows,
    load_run_identity,
    virus_name_for_gene,
)

log = setup_script_logging()

# Scanpy/AnnData emit noisy FutureWarnings on sparse normalization & old UMAP kwargs.
warnings.filterwarnings("ignore", category=FutureWarning, module=r"^(scanpy|anndata|umap)\b")
# Matplotlib/pyparsing emit deprecation warnings during font-config initialization.
warnings.filterwarnings("ignore", message=r".*(parseString|resetCache|enablePackrat).*")


def _apply_house_umap_layout(fig, df, *, bottom_margin=60):
    """Apply frameless equal-aspect embedding styling with bottom-left UMAP arrows."""
    x_min = float(df["UMAP1"].min()) if len(df) else 0.0
    x_max = float(df["UMAP1"].max()) if len(df) else 1.0
    y_min = float(df["UMAP2"].min()) if len(df) else 0.0
    y_max = float(df["UMAP2"].max()) if len(df) else 1.0
    dx = max(1e-6, 0.2 * (x_max - x_min))
    dy = max(1e-6, 0.2 * (y_max - y_min))
    fig.update_layout(
        xaxis=dict(showgrid=False, zeroline=False, showticklabels=False, title=""),
        yaxis=dict(
            showgrid=False,
            zeroline=False,
            showticklabels=False,
            title="",
            scaleanchor="x",
            scaleratio=1,
        ),
        plot_bgcolor="white",
        font=dict(size=FONT_PT["main"] + 3),
        margin=dict(b=bottom_margin),
    )
    fig.add_annotation(
        x=x_min + dx,
        y=y_min,
        ax=x_min,
        ay=y_min,
        xref="x",
        yref="y",
        axref="x",
        ayref="y",
        showarrow=True,
        arrowhead=2,
        arrowsize=1,
        arrowwidth=1.2,
        arrowcolor=THRESHOLD_DARK,
        text="",
    )
    fig.add_annotation(
        x=x_min,
        y=y_min + dy,
        ax=x_min,
        ay=y_min,
        xref="x",
        yref="y",
        axref="x",
        ayref="y",
        showarrow=True,
        arrowhead=2,
        arrowsize=1,
        arrowwidth=1.2,
        arrowcolor=THRESHOLD_DARK,
        text="",
    )
    fig.add_annotation(
        x=x_min + dx * 0.5,
        y=y_min - dy * 0.18,
        xref="x",
        yref="y",
        showarrow=False,
        text="UMAP 1",
        font=dict(size=FONT_PT["small"] + 3, color=THRESHOLD_DARK),
    )
    fig.add_annotation(
        x=x_min - dx * 0.18,
        y=y_min + dy * 0.5,
        xref="x",
        yref="y",
        showarrow=False,
        text="UMAP 2",
        textangle=-90,
        font=dict(size=FONT_PT["small"] + 3, color=THRESHOLD_DARK),
    )


def _gene_to_virus(gene_ids, table=None):
    """gene_id -> virus display name, from the identity table (legacy prefix if none)."""
    if table is not None:
        by_gene = table.by_gene()
        return {g: by_gene[g].virus_name if g in by_gene else g for g in gene_ids}
    name_map = merged_name_map()
    return {g: virus_name_for_gene(g, name_map) for g in gene_ids}


def detected_genes(found_genes, output, table=None):
    """Restrict candidate genes to the summary's detected viruses (AUD-21)."""
    summary = V3Outputs(Path(output)).viral_summary
    if not summary.is_file():
        if table is not None:
            raise FileNotFoundError(f"Viral summary not found: {summary}. Rerun detection first.")
        log.warning("Legacy run has no viral summary; using candidate genes for UMAP labels.")
        return found_genes
    with summary.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or "virus_name" not in reader.fieldnames:
            raise ValueError(f"Viral summary {summary} has no virus_name column.")
        names = {row["virus_name"] for row in detected_summary_rows(list(reader))}
    by_gene = _gene_to_virus(found_genes, table)
    return {gene: count for gene, count in found_genes.items() if by_gene[gene] in names}


def label_infected_cells(adata, matrix, viral_ids, table, min_molecules):
    """Per-cell virus labels and total viral molecules, by the one infected rule (AUD-06).

    *matrix* is the selected-method matrix detection used (``adata.X``), so the UMAP
    cannot disagree with ``viral_summary.tsv``. A cell is labelled with every virus whose
    summed molecules across its genes reach *min_molecules*.
    """
    gene_to_virus = _gene_to_virus(viral_ids, table)
    genes_by_virus: dict = {}
    for g in viral_ids:
        genes_by_virus.setdefault(gene_to_virus[g], []).append(g)
    positive = {
        virus: infected_masks(virus_molecules_per_cell(adata, matrix, genes), min_molecules)[0]
        for virus, genes in genes_by_virus.items()
    }
    labels = []
    for i in range(adata.n_obs):
        hit = sorted(virus for virus, mask in positive.items() if mask[i])
        if not hit:
            labels.append("No Virus")
        elif len(hit) == 1:
            labels.append(hit[0])
        else:
            labels.append("Multiple Viruses (" + ", ".join(hit) + ")")
    return labels, virus_molecules_per_cell(adata, matrix, list(viral_ids))


def _write_scautoqc_umaps(adata, config):
    """Write UMAPs colored by the in-place scAutoQC cell and cluster flags."""
    if px is None:
        raise RuntimeError("plotly is required to render scAutoQC UMAP HTML plots.")
    if "scautoqc_X_umap_qc" not in adata.obsm:
        log.info("Skipping scAutoQC QC-space UMAP: fewer than six cells were available.")
        return
    coords = adata.obsm["scautoqc_X_umap_qc"]
    df = pd.DataFrame({"UMAP1": coords[:, 0], "UMAP2": coords[:, 1], "barcode": adata.obs_names})
    scored = np.isfinite(coords).all(axis=1)  # non-called barcodes were not scored
    df = df[scored].copy()
    label_titles = {
        "scautoqc_cell_passed_qc": "Cell passed QC",
        "scautoqc_cluster_passed_qc": "Cluster passed QC",
        "scautoqc_qc_cluster": "QC cluster",
    }
    for key in ("scautoqc_cell_passed_qc", "scautoqc_cluster_passed_qc", "scautoqc_qc_cluster"):
        df[key] = adata.obs[key].astype("string").fillna("None").to_numpy()[scored]
        levels = sorted(df[key].unique().tolist())
        pal = categorical_palette(levels) if len(levels) <= 23 else None
        kwargs = {
            "x": "UMAP1",
            "y": "UMAP2",
            "color": key,
            "labels": {key: label_titles[key]},
            "hover_data": ["barcode"],
            "title": f"scAutoQC: {label_titles[key]} (n = {len(df):,})",
        }
        if pal is not None:
            kwargs["color_discrete_map"] = pal
        if len(levels) <= len(PLOTLY_SYMBOLS):
            kwargs["symbol"] = key
            kwargs["symbol_map"] = dict(zip(levels, PLOTLY_SYMBOLS, strict=False))
        fig = px.scatter(df, **kwargs)
        _apply_house_umap_layout(fig, df)
        fig.write_html(
            os.path.join(
                config.output, "plots", f"umap_scautoqc_{key.removeprefix('scautoqc_')}.html"
            )
        )


def calculate_k_neighbors(n_cells, min_k=10, max_k=200):
    """
    This function dynamically calculates the k-neighbors to determine
    whether or not there is a correlation between virus positive single
    cells.
    ---------------------------------------------------------------------
    Params:
        n_cells (int): total number of cells in data
        min_k (int): minimal k value
        max_k (int): maximal k value
    ---------------------------------------------------------------------
    Returns:
        k (int): k value to use for nearest-neighbor enrichment
    """
    # using square root scaling
    k = int(np.sqrt(n_cells))
    k = min(n_cells, max(min_k, min(k, max_k)))
    return k


def host_only_pca(adata, viral_gene_ids, hvg_min_mean, hvg_max_mean, hvg_min_disp, n_comps=50):
    """Viral-free PCA of *adata*'s raw counts (AUD3-02, P5-01/P5-07).

    Viral columns are dropped before anything else, so the size factors, the HVG set and
    the PCA are all host-only: viral load cannot move a cell in this space.
    Counts are scaled to median host depth and log1p-transformed (shifted log).
    Returns ``(coords, hvg_names)``; ``coords`` is ``None`` (with a warning) when fewer
    than two host genes are highly variable, where PCA is undefined (P8-01).
    """
    host = adata[:, ~adata.var_names.isin(list(viral_gene_ids))].copy()
    sc.pp.normalize_total(host, target_sum=None)
    sc.pp.log1p(host)
    sc.pp.highly_variable_genes(
        host, min_mean=hvg_min_mean, max_mean=hvg_max_mean, min_disp=hvg_min_disp
    )
    hvgs = list(host.var_names[host.var["highly_variable"].values])
    if host.n_obs < 2 or len(hvgs) < 2:
        log.warning(
            "Only %d cell(s) and %d host HVG(s) (need >= 2 each): no PCA, no UMAP / "
            "neighbour-enrichment test. Check the HVG thresholds or the matrix.",
            host.n_obs,
            len(hvgs),
        )
        return None, hvgs
    sc.pp.pca(
        host,
        n_comps=min(n_comps, len(hvgs) - 1, host.n_obs - 1),
        mask_var="highly_variable",
        random_state=0,
    )
    return host.obsm["X_pca"], hvgs


def viral_neighbor_enrichment(coords, labels, k, n_permutations=1000, random_state=0):
    """Permutation test: are positive cells over-represented among each other's kNN?

    *coords* is any cell-by-dimension space (umap() passes the viral-free host PCA).
    """
    rng = np.random.default_rng(random_state)

    labels_arr = np.asarray(labels)
    viral_cells = np.where(labels_arr == 1)[0]
    if len(viral_cells) == 0 or len(coords) < 2:
        # No viral-positive cells or no other cell to compare — skip enrichment.
        return 0.0, 0.0, 1.0

    k = min(len(coords), max(2, k))
    nbrs = NearestNeighbors(n_neighbors=k).fit(coords)
    _distances, indices = nbrs.kneighbors(coords)
    # Exclude self even when coordinate ties place self past position 0.
    n_obs = len(coords)
    k_eff = k - 1
    neighbors_all = np.empty((n_obs, k_eff), dtype=int)
    for i in range(n_obs):
        row = [int(j) for j in indices[i] if int(j) != i]
        neighbors_all[i] = row[:k_eff]

    observed = float(np.mean(np.mean(labels_arr[neighbors_all[viral_cells]], axis=1)))

    permuted: list[float] = []
    for _ in range(max(0, int(n_permutations))):
        shuffled = rng.permutation(labels_arr)
        perm_viral = np.where(shuffled == 1)[0]
        permuted.append(float(np.mean(np.mean(shuffled[neighbors_all[perm_viral]], axis=1))))

    expected = float(np.mean(permuted)) if permuted else float("nan")
    p_value = (
        float((np.sum(np.array(permuted) >= observed) + 1) / (len(permuted) + 1))
        if permuted
        else 1.0
    )
    return observed, expected, p_value


def _n_hvg(adata):
    """HVG count; warns when PCA would be undefined (P8-01: n_components=-1 crash)."""
    n = int(adata.var["highly_variable"].sum())
    if n < 2:
        log.warning(
            "Only %d genes are highly variable (need >= 2): skipping PCA/UMAP. "
            "Check the HVG thresholds or the matrix.",
            n,
        )
    return n


def umap(adata, found_genes, config, identity=None):
    """
    Creates a UMAP of all single cells.
    If viral load is discovered, it highlights and tests for clustering.
    If no viral load is found, it still produces a general UMAP.
    """
    # plots/ is otherwise only created by detection.histogram (visual + a detected
    # virus), so a negative sample or --no-visual run would crash on the QC histogram.
    os.makedirs(os.path.join(config.output, "plots"), exist_ok=True)

    # Violin plot and computing QC metrics
    adata.obs["n_counts"] = np.array(adata.X.sum(axis=1)).flatten()
    adata.obs["n_genes"] = np.array((adata.X > 0).sum(axis=1)).flatten()

    if config.scautoqc:
        if "scautoqc_cell_passed_qc" not in adata.obs:
            add_scautoqc(adata, identity)
        _write_scautoqc_umaps(adata, config)

    with house_rc_context():
        fig, ax = plt.subplots(figsize=figsize_mm(PAGE_MM["single"], 68), layout="constrained")
        ax.hist(
            adata.obs["n_counts"],
            bins=60,
            color=TOL_BRIGHT[0],
            edgecolor="white",
            linewidth=0.25,
        )
        ax.axvline(
            config.min_counts,
            color=THRESHOLD_DARK,
            linestyle="--",
            linewidth=0.9,
            label=f"Min cutoff ({config.min_counts:,})",
        )
        style_axes(ax)
        ax.set(
            title=f"Library depth (n = {adata.n_obs:,})",
            xlabel="Total molecules per barcode",
            ylabel="Barcodes (count)",
        )
        ax.legend(frameon=False, fontsize=FONT_PT["small"])
        fig.savefig(os.path.join(config.output, "plots", "qc_hist_total_counts.png"), dpi=300)
        plt.close(fig)

    # Filtering based on QC threshold (config-driven via PR 11 A4)
    min_counts_threshold = config.min_counts
    min_genes_threshold = config.min_genes
    hvg_min_mean = config.hvg_min_mean
    hvg_max_mean = config.hvg_max_mean
    hvg_min_disp = config.hvg_min_disp
    umap_n_neighbors = config.umap_n_neighbors

    adata = adata[
        (adata.obs["n_counts"] >= min_counts_threshold)
        & (adata.obs["n_genes"] >= min_genes_threshold)
    ].copy()

    if adata.n_obs == 0:
        msg = (
            f"No cells left after QC filtering! "
            f"min_counts={min_counts_threshold}, min_genes={min_genes_threshold}. "
            "Lower --min-counts/--min-genes, or check that the count matrix holds "
            "host genes (a viral-only matrix cannot pass min_counts)."
        )
        log.error(msg)
        raise ValueError(msg)  # fail the Snakemake rule loudly rather than exit 0 with no plots

    log.info("UMAP preprocessing: median-depth normalization followed by natural log1p.")

    # The matrix detection called on (B-23): not raw/counts, which can differ from it.
    # Taken before normalize_total below rewrites adata.X.
    X_counts = select_detection_matrix(adata, config)
    var_names = adata.var_names

    viral_ids = [g for g in found_genes if g in var_names]
    has_viral = len(viral_ids) > 0

    if not has_viral:
        print("No viral genes detected. Creating standard UMAP (no virus labeling).")

        # Downsample large datasets to avoid memory issues
        if adata.n_obs > 20000:
            print(f"Dataset has {adata.n_obs} cells — subsampling to 10,000 for efficiency.")
            sc.pp.subsample(adata, n_obs=10000, random_state=0)

        # Normalization
        sc.pp.normalize_total(adata, target_sum=None)
        sc.pp.log1p(adata)
        sc.pp.highly_variable_genes(
            adata,
            min_mean=hvg_min_mean,
            max_mean=hvg_max_mean,
            min_disp=hvg_min_disp,
        )
        n_hvg = _n_hvg(adata)
        n_comps = min(50, n_hvg - 1, adata.n_obs - 1)
        if n_hvg < 2 or n_comps < 1:
            return
        sc.tl.pca(
            adata,
            n_comps=n_comps,
            mask_var="highly_variable",
            svd_solver="arpack",
            random_state=0,
        )
        sc.pp.neighbors(adata, n_neighbors=min(umap_n_neighbors, adata.n_obs), random_state=0)
        sc.tl.umap(adata, random_state=0)

        df = pd.DataFrame(
            {
                "UMAP1": adata.obsm["X_umap"][:, 0],
                "UMAP2": adata.obsm["X_umap"][:, 1],
                "barcode": adata.obs_names,
            }
        )

        fig = px.scatter(
            df,
            x="UMAP1",
            y="UMAP2",
            color_discrete_sequence=[TOL_BRIGHT[0]],
            hover_data=["barcode"],
            title=f"All QC-passing cells (n = {len(df):,}; no virus detected)",
        )
        _apply_house_umap_layout(fig, df)

        outdir = os.path.join(config.output, "plots")
        os.makedirs(outdir, exist_ok=True)
        fig.write_html(f"{outdir}/umap_no_virus.html")
        return

    print("Viral genes detected. Computing viral load and annotated UMAP.")
    k_neighbors = calculate_k_neighbors(adata.n_obs)

    virus_labels, viral_counts = label_infected_cells(
        adata, X_counts, viral_ids, identity, config.infected_min_molecules
    )

    adata.obs["virus_detected"] = virus_labels

    adata.obs["viral_counts"] = viral_counts
    adata.obs["virus_positive"] = adata.obs["virus_detected"] != "No Virus"

    # Test graph: host genes only, host size factors, taken from the counts before the
    # viral-inclusive normalisation below rewrites adata.X (AUD3-02).
    viral_cols = set(found_genes) | (set(identity.viral_gene_ids()) if identity else set())
    test_coords, _ = host_only_pca(adata, viral_cols, hvg_min_mean, hvg_max_mean, hvg_min_disp)

    sc.pp.normalize_total(adata, target_sum=None)
    sc.pp.log1p(adata)

    if "X_umap" not in adata.obsm:
        sc.pp.highly_variable_genes(
            adata,
            min_mean=hvg_min_mean,
            max_mean=hvg_max_mean,
            min_disp=hvg_min_disp,
        )
        # Force-include viral genes so they survive HVG filtering
        adata.var["highly_variable"] |= adata.var_names.isin(list(found_genes))
        n_hvg = _n_hvg(adata)
        n_comps = min(50, n_hvg - 1, adata.n_obs - 1)
        if n_hvg < 2 or n_comps < 1:
            return
        sc.pp.pca(adata, n_comps=n_comps, mask_var="highly_variable", random_state=0)
        sc.pp.neighbors(adata, n_neighbors=min(umap_n_neighbors, adata.n_obs), random_state=0)
        sc.tl.umap(adata, random_state=0)

    df = pd.DataFrame(
        {
            "UMAP1": adata.obsm["X_umap"][:, 0],
            "UMAP2": adata.obsm["X_umap"][:, 1],
            "viral_counts": adata.obs["viral_counts"],
            "virus_positive": adata.obs["virus_positive"],
            "barcode": adata.obs_names,
        }
    )

    labels = adata.obs["virus_positive"].astype(int).values
    caveat = (
        "Does not distinguish infection from ambient RNA, uptake or doublets. "
        "The UMAP is viral-inclusive (viral genes are in the embedding)."
    )
    if test_coords is None:
        conclusion_text = "Neighbour-enrichment test not run (no viral-free host graph). " + caveat
    else:
        observed, expected, pval = viral_neighbor_enrichment(test_coords, labels, k=k_neighbors)
        verdict = "significant" if pval < 0.05 else "no significant"
        conclusion_text = (
            f"Test: host-transcriptome clustering of virus-positive cells (nearest-neighbour "
            f"enrichment, k={k_neighbors}); the test uses a viral-free graph (host genes "
            f"only): {verdict} clustering (observed={observed:.2f}, expected={expected:.2f}, "
            f"p={pval:.3f}). " + caveat
        )
    # plotly annotations wrap on <br>, not on long lines
    conclusion_text = conclusion_text.replace(". ", ".<br>").replace("): ", "):<br>")

    df["virus_detected"] = adata.obs["virus_detected"].values

    # Binary UMAP: draw background 'No Virus' first, positive cells on top, colour + symbol.
    df["point_size"] = np.where(df["virus_positive"], 7, 4)
    df_bin = df.sort_values("virus_positive", kind="mergesort")
    pos_levels = sorted(v for v in df_bin["virus_detected"].unique() if v != "No Virus")
    if len(pos_levels) > 23:
        top_levels = set(
            df_bin.loc[df_bin["virus_detected"] != "No Virus", "virus_detected"]
            .value_counts()
            .head(22)
            .index
        )
        other_label = "Other (>22 viruses)"
        df_bin = df_bin.copy()
        df_bin["virus_detected"] = df_bin["virus_detected"].where(
            df_bin["virus_detected"].isin(top_levels | {"No Virus"}), other_label
        )
        pos_levels = sorted(top_levels) + [other_label]
    bin_pal = {"No Virus": CONTEXT_GREY}
    if pos_levels:
        bin_pal.update(categorical_palette(pos_levels))
    bin_symbols = {"No Virus": "circle"}
    for i, lv in enumerate(pos_levels):
        bin_symbols[lv] = PLOTLY_SYMBOLS[1 + (i % (len(PLOTLY_SYMBOLS) - 1))]

    fig_binary = px.scatter(
        df_bin,
        x="UMAP1",
        y="UMAP2",
        color="virus_detected",
        symbol="virus_detected",
        color_discrete_map=bin_pal,
        symbol_map=bin_symbols,
        size="point_size",
        labels={"virus_detected": "Detected virus"},
        hover_data=["barcode", "viral_counts"],
        size_max=6,
        title=f"Detected virus per cell (n = {len(df_bin):,}; viral-inclusive UMAP)",
    )

    fig_binary.update_traces(marker=dict(opacity=1, line=dict(width=0)))
    _apply_house_umap_layout(fig_binary, df_bin, bottom_margin=170)

    # Add annotation to show the conclusion text
    fig_binary.add_annotation(
        text=conclusion_text,
        xref="paper",
        yref="paper",
        x=0.5,
        y=-0.25,
        showarrow=False,
        font=dict(size=11),
        align="center",
    )

    # Continuous UMAP: viridis scale, ascending order so highest viral load draws on top.
    df_cont = df.sort_values("viral_counts", kind="mergesort")
    fig_continuous = px.scatter(
        df_cont,
        x="UMAP1",
        y="UMAP2",
        color="viral_counts",
        color_continuous_scale="Viridis",
        labels={"viral_counts": "Allocated viral molecules"},
        hover_data=["barcode", "virus_positive"],
        title=f"Allocated viral molecules per cell (n = {len(df_cont):,}; viral-inclusive UMAP)",
    )
    _apply_house_umap_layout(fig_continuous, df_cont, bottom_margin=170)

    # Add annotation to show the conclusion text
    fig_continuous.add_annotation(
        text=conclusion_text,
        xref="paper",
        yref="paper",
        x=0.5,
        y=-0.25,
        showarrow=False,
        font=dict(size=11),
        align="center",
    )

    # Save plots to the users output directory
    outdir = os.path.join(config.output, "plots")
    os.makedirs(outdir, exist_ok=True)
    fig_binary.write_html(f"{outdir}/umap_binary.html")
    fig_continuous.write_html(f"{outdir}/umap_continuous.html")


def main(config, kb, identity):
    if config.umap and px is None:
        raise RuntimeError(
            "plotly is required for UMAP HTML plots but is not installed. "
            "Install it with: pip install plotly"
        )

    adata = sc.read_h5ad(str(kb.current_adata(multimapping=config.multimapping)))
    if config.multimapping:
        if adata.uns.get("count_schema_version") != COUNT_SCHEMA_VERSION:
            raise ValueError("Multimapping output is not a ViralScan v3 count schema; rebuild it.")

    # Load found genes
    found_genes = {}
    with open(found_genes_path(config.output)) as f:
        for line in f:
            parts = line.strip().split(";")
            if len(parts) == 2:
                gene_id, count = parts
                found_genes[gene_id] = float(count)

    # Check if user wants UMAP
    if config.umap:
        print(
            f"You have decided to create a umap. This can take a while before finishing the code. Please wait..."
        )
        umap(adata, detected_genes(found_genes, config.output, identity), config, identity)


def run(ctx, done_file):
    """Entry point: optional UMAP for one Run, then touch done_file."""
    config = ctx.config
    # The Run's Virus Identity table; None (a run directory without one) selects the
    # legacy prefix naming.
    identity = load_run_identity(config.output)

    main(config, ctx.outputs, identity)

    with open(done_file, "w") as f:
        f.write("done\n")
        if config.umap:
            log.info("Umap is done!")
    print(f"All (important) results of ViralScan can be found in {config.output}summary.txt")


if "snakemake" in globals():
    run(
        RunContext.from_yaml(snakemake.params.configfile),  # noqa: F821 (snakemake magic global)
        snakemake.output[0],  # noqa: F821
    )
