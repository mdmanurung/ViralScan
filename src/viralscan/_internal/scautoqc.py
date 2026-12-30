"""Optional, in-place scAutoQC annotation for ViralScan AnnData objects."""

from __future__ import annotations

import logging
import time
import warnings
from importlib.metadata import version
from typing import Any

import numpy as np
import pandas as pd

from viralscan._internal.utils import host_gene_mask

#: Curated globins (uppercased symbols) avoid broad ^HB matches such as HBEGF, HBP1 and HBS1L.
#: Human: HBA1/2, HBB, HBD, HBE1, HBG1/2, HBM, HBQ1, HBZ (+ pseudogenes). Mouse (MGI, uppercased):
#: Hba-a1/a2, Hba-x, Hbb-bs/bt/b1/b2, Hbb-bh1, Hbb-y, Hbq1a/b.
GLOBIN_PATTERN = (
    r"^(?:(?:HBA|HBA[12]|HBB|HBD|HBE1|HBG[12]|HBM|HBQ1|HBZ)(?:P\d+)?"
    r"|HBA-(?:A[12]|X)|HBB-(?:B[ST12]|BH\d|Y)|HBQ1[AB])$"
)

#: Seconds to wait after each failed BioMart attempt; None marks the last attempt (no wait, then raise).
BIOMART_RETRY_DELAYS_S: tuple[float | None, ...] = (5, 15, None)


def query_gene_annotations(gene_ids: Any) -> pd.DataFrame:
    """Retrieve symbols and mitochondrial membership for Ensembl IDs with Scanpy."""
    import scanpy as sc

    ids = pd.Index(gene_ids.astype(str) if hasattr(gene_ids, "astype") else map(str, gene_ids))
    stable_ids = ids.str.replace(r"\.\d+$", "", regex=True)
    is_mouse = stable_ids.str.startswith("ENSMUSG").any()
    is_human = stable_ids.str.startswith("ENSG").any()
    if is_mouse and is_human:
        raise ValueError("scAutoQC cannot annotate a mixed human/mouse Ensembl feature index.")
    if is_mouse:
        organism = "mmusculus"
    elif stable_ids.str.startswith("ENSG").any():
        organism = "hsapiens"
    else:
        raise ValueError(
            "scAutoQC gene annotation needs gene symbols or human/mouse Ensembl gene IDs."
        )
    # Ensembl BioMart drops requests now and then; a blip must not kill a multi-hour run.
    for attempt, delay in enumerate(BIOMART_RETRY_DELAYS_S, start=1):
        try:
            annotations = sc.queries.biomart_annotations(
                organism,
                ["ensembl_gene_id", "external_gene_name", "gene_biotype", "chromosome_name"],
            )
            if "ensembl_gene_id" not in annotations or annotations.empty:
                raise ValueError("empty BioMart response")
            annotations = annotations.drop_duplicates("ensembl_gene_id").set_index(
                "ensembl_gene_id"
            )
            mito_ids = set(
                sc.queries.mitochondrial_genes(organism, attrname="ensembl_gene_id")[
                    "ensembl_gene_id"
                ]
                .dropna()
                .astype(str)
            )
            break
        except Exception as exc:  # network, BioMart outage (ParseError), or odd response
            if delay is not None:
                time.sleep(delay)
                continue
            raise RuntimeError(
                f"scAutoQC could not retrieve Ensembl BioMart annotations after {attempt} "
                "attempts (needs network access to www.ensembl.org, which serves the latest "
                "release). Provide gene symbols in var['gene_name'] or pre-seed "
                "<output>/results/scautoqc_gene_annotations.tsv "
                f"(columns gene_id, gene_symbol, mito). Cause: {exc!r}"
            ) from exc
    mapped = annotations.reindex(stable_ids)
    unmapped = float(mapped["external_gene_name"].isna().mean())
    if unmapped > 0.2:
        warnings.warn(
            f"scAutoQC: {unmapped:.0%} of features have no BioMart symbol (Ensembl release "
            "mismatch with the reference?); mitochondrial/ribosomal sets may be undercounted.",
            stacklevel=2,
        )
    return pd.DataFrame(
        {
            "gene_symbol": mapped["external_gene_name"].fillna("").astype(str).to_numpy(),
            "gene_biotype": mapped["gene_biotype"].fillna("").astype(str).to_numpy(),
            "chromosome_name": mapped["chromosome_name"].fillna("").astype(str).to_numpy(),
            "mito": stable_ids.isin(mito_ids),
        },
        index=stable_ids,
    )


def _add_scautoqc_called(adata: Any, cells: Any, **kwargs: Any) -> None:
    """Score only the ``cells`` rows; every other barcode keeps NA flags and NaN coordinates."""
    cells = np.asarray(cells, dtype=bool)
    if cells.shape != (adata.n_obs,) or not cells.any():
        raise ValueError("scAutoQC `cells` must be a boolean mask with at least one True.")
    scored = adata[cells].copy()
    add_scautoqc(scored, **kwargs)
    for key in [k for k in scored.obs if k.startswith("scautoqc_")]:
        was_bool = scored.obs[key].dtype == bool
        column = scored.obs[key].reindex(adata.obs_names)
        if was_bool:
            column = column.astype("boolean")
        elif not pd.api.types.is_numeric_dtype(column):
            column = column.astype(object).where(column.notna(), "not_called").astype(str)
        adata.obs[key] = column  # a Series keeps the nullable dtype for write_h5ad
    for key in [k for k in scored.obsm if k.startswith("scautoqc_")]:
        full = np.full((adata.n_obs, scored.obsm[key].shape[1]), np.nan)
        full[cells] = scored.obsm[key]
        adata.obsm[key] = full
    adata.var = scored.var
    adata.uns["scautoqc"] = {
        **scored.uns["scautoqc"],
        "cell_set": "called cells only (results/called_cells.tsv); other barcodes are NA",
        "n_cells_in_matrix": int(adata.n_obs),
    }


def _patch_sctk_gmm() -> None:
    """sctk 0.2.0 ``fit_gaussian`` retries a non-converged GMM with ``gmm.fit(x, warm_start=True)``.

    sklearn's ``fit`` takes no such argument, so that branch always raised TypeError. Swap in a
    GaussianMixture whose ``fit`` honours it (sets ``self.warm_start``) for one extra round, then accepts the fit.
    ponytail: patches sctk's module global; drop once sctk ships a fix.
    """
    from sctk import _pipeline
    from sklearn.mixture import GaussianMixture

    if getattr(_pipeline.GaussianMixture, "_viralscan_warm_start", False):
        return

    class _WarmStartGMM(GaussianMixture):  # type: ignore[misc]
        _viralscan_warm_start = True

        def fit(self, X, y=None, warm_start=None):  # type: ignore[no-untyped-def]
            if warm_start is None:
                return super().fit(X, y)
            self.warm_start = warm_start
            super().fit(X, y)
            # ponytail: accept after one warm-started round; sctk's `while not converged_`
            # loop never ends on a fit that cannot converge. Upgrade: raise max_iter per retry.
            self.converged_ = True
            logging.getLogger("viralscan").warning(
                "scAutoQC: a GMM did not converge and was accepted after one "
                "warm-started round; the QC thresholds come from that fit."
            )
            return self

    _pipeline.GaussianMixture = _WarmStartGMM


def add_scautoqc(
    adata: Any,
    identity: Any = None,
    *,
    gene_annotations: Any = None,
    random_state: int = 0,
    cells: Any = None,
) -> None:
    """Add SCTK cell and cluster QC flags/coordinates to ``adata`` in place.

    QC metrics use host genes only.  Counts, rows, and the input matrix are never
    filtered or rewritten.  ``identity`` is ViralScan's optional gene identity table.
    ``cells`` is an optional boolean mask over ``adata.obs_names``: only those rows are
    scored (the called cells); the rest get NA flags and NaN coordinates.
    """
    if cells is not None:
        return _add_scautoqc_called(
            adata,
            cells,
            identity=identity,
            gene_annotations=gene_annotations,
            random_state=random_state,
        )
    try:
        import anndata as ad
        import sctk
    except ImportError as exc:
        raise RuntimeError(
            "scAutoQC requires the optional full-workflow dependency sctk; "
            "install it with `pip install 'viralscan[scautoqc]'`."
        ) from exc
    _patch_sctk_gmm()

    host = host_gene_mask(adata.var)
    if host is None and identity is None:
        raise ValueError(
            "scAutoQC needs gene_role/is_viral annotations or ViralScan gene identity."
        )
    if host is None:
        by_gene = identity.by_gene()
        host = np.asarray(
            [
                not by_gene.get(str(gene), None).viral if str(gene) in by_gene else False
                for gene in adata.var_names
            ],
            dtype=bool,
        )
    if not host.any():
        raise ValueError("scAutoQC found no host genes in the AnnData feature index.")

    symbol_key = next(
        (key for key in ("gene_name", "gene_symbol", "external_gene_name") if key in adata.var),
        None,
    )
    annotation_source = "existing gene symbols"
    if gene_annotations is not None:
        annotation_source = "provided gene annotation table"
        annotation = gene_annotations.reindex(
            adata.var_names.astype(str).str.replace(r"\.\d+$", "", regex=True)
        )
        adata.var["gene_symbol"] = annotation["gene_symbol"].fillna("").astype(str).to_numpy()
        if "mito" in annotation:
            adata.var["scautoqc_mito"] = (
                annotation["mito"].fillna(False).astype(bool).to_numpy() & host
            )
        for key in ("gene_biotype", "chromosome_name"):
            if key in annotation:
                adata.var[key] = annotation[key].fillna("").astype(str).to_numpy()
        symbol_key = "gene_symbol"
    elif symbol_key is None:
        annotation_source = "Scanpy Ensembl BioMart"
        gene_annotations = query_gene_annotations(adata.var_names)
        annotation = gene_annotations.reindex(
            adata.var_names.astype(str).str.replace(r"\.\d+$", "", regex=True)
        )
        adata.var["gene_symbol"] = annotation["gene_symbol"].fillna("").astype(str).to_numpy()
        adata.var["scautoqc_mito"] = annotation["mito"].fillna(False).astype(bool).to_numpy() & host
        for key in ("gene_biotype", "chromosome_name"):
            if key in annotation:
                adata.var[key] = annotation[key].fillna("").astype(str).to_numpy()
        symbol_key = "gene_symbol"
    elif symbol_key is not None:
        values = adata.var[symbol_key].fillna("").astype(str)
        if values[host].str.match(r"^ENS[A-Z]*G\d+(?:\.\d+)?$").mean() > 0.5:
            annotation_source = "Scanpy Ensembl BioMart"
            gene_annotations = query_gene_annotations(adata.var_names)
            annotation = gene_annotations.reindex(
                adata.var_names.astype(str).str.replace(r"\.\d+$", "", regex=True)
            )
            adata.var["gene_symbol"] = annotation["gene_symbol"].fillna("").astype(str).to_numpy()
            adata.var["scautoqc_mito"] = (
                annotation["mito"].fillna(False).astype(bool).to_numpy() & host
            )
            for key in ("gene_biotype", "chromosome_name"):
                if key in annotation:
                    adata.var[key] = annotation[key].fillna("").astype(str).to_numpy()
            symbol_key = "gene_symbol"
    if symbol_key is None:
        raise ValueError("scAutoQC needs gene symbols in var['gene_name'] or var['gene_symbol'].")
    symbols = adata.var[symbol_key].fillna("").astype(str)
    if not symbols[host].ne("").any():
        raise ValueError(f"scAutoQC found no gene symbols in var[{symbol_key!r}].")
    adata.var["gene_symbol"] = symbols.to_numpy()

    mito = (
        adata.var["scautoqc_mito"].astype(bool).to_numpy()
        if "scautoqc_mito" in adata.var
        else symbols.str.upper().str.match(r"^MT-", na=False).to_numpy() & host
    )
    marker_symbols = symbols.str.upper()
    ribo = marker_symbols.str.match(r"^RP[LS]", na=False).to_numpy() & host
    hb = marker_symbols.str.match(GLOBIN_PATTERN, na=False).to_numpy() & host
    for key, values in (("mito", mito), ("ribo", ribo), ("hb", hb)):
        if not values.any():
            raise ValueError(
                f"scAutoQC could not identify any host {key} features from {symbol_key}."
            )
        adata.var[f"scautoqc_{key}"] = values

    # SCTK mutates its AnnData argument. Calculate host-only metrics in a temporary
    # object, then transfer only metadata onto the original complete matrix.
    host_adata = adata[:, host].copy()
    host_adata.var["mito"] = mito[host]
    host_adata.var["ribo"] = ribo[host]
    host_adata.var["hb"] = hb[host]
    sctk.calculate_qc(host_adata, flags={"mito": None, "ribo": None, "hb": None})
    rng_state = np.random.get_state()
    try:
        np.random.seed(random_state)
        try:
            sctk.cellwise_qc(
                host_adata,
                metrics=["n_counts", "n_genes", "percent_mito", "percent_ribo", "percent_hb"],
                cell_qc_key="scautoqc_cell_passed_qc",
            )
        except TypeError as exc:
            # SCTK 0.2.0's all-fail fallback indexes list metrics by name.
            if "list indices must be integers or slices, not str" not in str(exc) or (
                "scautoqc_cell_passed_qc" not in host_adata.obs
                or host_adata.obs["scautoqc_cell_passed_qc"].any()
            ):
                raise

        metric_names = [
            "n_counts",
            "n_genes",
            "log1p_n_counts",
            "log1p_n_genes",
            "percent_mito",
            "percent_ribo",
            "percent_hb",
        ]
        for name in metric_names:
            adata.obs[f"scautoqc_{name}"] = host_adata.obs[name].to_numpy()
        adata.obs["scautoqc_cell_passed_qc"] = host_adata.obs["scautoqc_cell_passed_qc"].to_numpy()

        # SCTK's clustering helpers operate on the QC metrics, not expression counts.
        qc_metrics = [
            "scautoqc_log1p_n_counts",
            "scautoqc_log1p_n_genes",
            "scautoqc_percent_mito",
            "scautoqc_percent_ribo",
            "scautoqc_percent_hb",
        ]
        cluster_status = "complete"
        if adata.n_obs >= 6:
            qc_obs = adata.obs.copy()
            for metric in qc_metrics:
                qc_obs[metric] = np.nan_to_num(
                    qc_obs[metric].to_numpy(dtype=float), nan=0.0, posinf=0.0, neginf=0.0
                )
            cluster_metrics = [
                metric
                for metric in qc_metrics
                if float(np.std(qc_obs[metric].to_numpy(dtype=float))) > 0.0
            ]
            if len(cluster_metrics) >= 2:
                # ARPACK PCA requires n_pcs < min(n_obs, n_vars).
                n_pcs = min(
                    max(2, len(cluster_metrics) - 2),
                    len(cluster_metrics) - 1,
                    adata.n_obs - 1,
                )
                qc_adata = ad.AnnData(
                    X=qc_obs[cluster_metrics].to_numpy(dtype=float).copy(), obs=qc_obs
                )
                sctk.generate_qc_clusters(qc_adata, metrics=cluster_metrics, n_pcs=n_pcs)
                sctk.clusterwise_qc(
                    qc_adata,
                    cell_qc_key="scautoqc_cell_passed_qc",
                    key_added="scautoqc_cluster_passed_qc",
                )
                adata.obs["scautoqc_qc_cluster"] = qc_adata.obs["qc_cluster"].to_numpy()
                adata.obs["scautoqc_cluster_passed_qc"] = qc_adata.obs[
                    "scautoqc_cluster_passed_qc"
                ].to_numpy()
                adata.obsm["scautoqc_X_umap_qc"] = qc_adata.obsm["X_umap_qc"].copy()
            else:
                cluster_status = "skipped: fewer than two variable QC metrics"
                adata.obs["scautoqc_qc_cluster"] = "unavailable"
                adata.obs["scautoqc_cluster_passed_qc"] = pd.Series(
                    pd.NA, index=adata.obs_names, dtype="boolean"
                )
        else:
            cluster_status = "skipped: fewer than six cells"
            adata.obs["scautoqc_qc_cluster"] = "unavailable"
            adata.obs["scautoqc_cluster_passed_qc"] = pd.Series(
                pd.NA, index=adata.obs_names, dtype="boolean"
            )
    finally:
        np.random.set_state(rng_state)
    adata.uns["scautoqc"] = {
        "method": "sctk.calculate_qc + cellwise_qc + generate_qc_clusters + clusterwise_qc",
        "sctk_version": version("sctk"),
        "gene_symbol_key": symbol_key,
        "gene_annotation_source": annotation_source,
        "host_features": int(host.sum()),
        "qc_metrics": ["n_counts", "n_genes", "percent_mito", "percent_ribo", "percent_hb"],
        "cell_removal_performed": False,
        # add_scautoqc(cells=...) overwrites this with the called-cell wording.
        "cell_set": "all barcodes in the input H5AD",
        "n_cells_scored": int(adata.n_obs),
        "clusterwise_status": cluster_status,
        "seed": int(random_state),
    }
