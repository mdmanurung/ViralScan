"""Principled statistical super-expressor calling for single-cell viral quantification.

Replaces a raw hardcoded molecule cutoff (such as >= 10 UMIs, which under-calls shallow
real super-expressors and over-calls deep cells in high-ambient libraries) with a
depth- and ambient-aware statistical model built from quantities ViralScan already
computes:

1. **Gate 1 (Ambient / depth-proportional excess):** For each called cell *i* with
   host depth ``H_i`` and allocated viral molecules ``v_i``, compute the expected null
   viral load ``mu_i``:

   * When empty-droplet ``ambient_viral_fraction_ub95`` (``f_U``, the calibration-free
     ``rho = 1`` 95% Poisson upper bound from :func:`detection.soup_screen`) is available,
     ``mu_i = (f_U / (1 - f_U)) * H_i`` (capped at ``f_U <= 0.99`` so endogenous viral
     bursts never inflate a cell's own ambient expectation).
   * Otherwise, when host depth is available, ``mu_i`` equals the host-depth proportional
     expectation ``sum(v) * H_i / sum(H)``.

   Test ``H0: V_i ~ Poisson(mu_i)`` via the upper tail ``P(V >= ceil(v_i) | mu_i)``,
   Benjamini-Hochberg adjust across all called cells (``q_i < fdr_alpha``), and require
   ``v_i >= min_molecules``, viral fraction ``v_i / (H_i + v_i) >= min_viral_fraction``,
   and fold enrichment ``v_i / max(mu_i, 1e-9) >= min_fold_enrichment``.

2. **Gate 2 (Adaptive bimodal mixture split):** On positive called cells (``v_i >= 1``,
   requiring ``n_pos >= 20``), compare a 1-component Gaussian vs a deterministic
   2-component Gaussian mixture on ``log10((v_i + 0.5) / (H_i + v_i))`` by BIC. When
   ``delta_BIC > bimodal_delta_bic`` (default 10.0) and the two modes separate by at
   least ``bimodal_min_sep_dex`` (default 0.5 dex, ~3.16x), the population is classified
   as ``bimodal`` and super-expressors additionally require posterior probability
   ``>= bimodal_posterior_min`` (default 0.95) for the high-burden component. When
   unimodal (e.g. uniformly lytic cultures or uniform latent LCLs), Gate 1 alone applies
   without forcing an artificial split.

3. **Gate 3 (Multi-gene unique-molecule breadth):** When a unique-molecule matrix is
   provided and the virus has ``>= 2`` indexed genes, require
   ``n_unique_genes >= min(min_unique_genes, n_indexed_genes)`` so single-locus homology
   bleed or PCR jackpots are not called as super-expressors.

4. **Threshold-free concentration metrics:** Always compute the exact Lorenz/Gini
   coefficient across all called cells (``viral_gini``) and across positive called cells
   (``viral_gini_positive``) plus ``top_1pct_viral_share``, formalizing rare-burst
   concentration (e.g. 0.2% of cells holding 99.2% of viral RNA) with zero thresholds.
   When host depth is unavailable, fall back transparently to ``viral_umi >= se_threshold``
   with ``null_basis = "threshold_fallback"``.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.special import logsumexp
from scipy.stats import false_discovery_control, poisson

DEFAULT_SE_FDR_ALPHA = 0.01
DEFAULT_SE_MIN_VIRAL_FRACTION = 1e-3  # 10 viral molecules per 10k total molecules
DEFAULT_SE_MIN_FOLD_ENRICHMENT = 5.0
DEFAULT_SE_MIN_MOLECULES = 2.0
DEFAULT_SE_MIN_UNIQUE_GENES = 2
DEFAULT_BIMODAL_MIN_POSITIVE = 20
DEFAULT_BIMODAL_DELTA_BIC = 10.0
DEFAULT_BIMODAL_MIN_SEP_DEX = 0.5
DEFAULT_BIMODAL_POSTERIOR_MIN = 0.95
_GMM_SIGMA_FLOOR = 0.05
_GMM_MAX_ITER = 100
_GMM_TOL = 1e-6


@dataclass(frozen=True)
class BimodalFit:
    """Result of the 1D 1- vs 2-component Gaussian mixture check on positive cells."""

    regime: str  # "bimodal", "unimodal", or "insufficient_positive"
    delta_bic: float | None
    low_mean_dex: float | None
    high_mean_dex: float | None
    high_posterior: np.ndarray  # length == len(x), NaN when not bimodal


@dataclass(frozen=True)
class SuperExpressorResult:
    """Per-cell arrays and sample-level summary for principled super-expressor calling."""

    se_method: str  # "statistical" or "threshold_fallback"
    null_basis: (
        str  # "empty_droplet_ambient_ub95", "host_depth_proportional", or "threshold_fallback"
    )
    regime: str  # "bimodal", "unimodal", "insufficient_positive", or "not_applicable"
    delta_bic: float | None
    viral_fraction: np.ndarray
    se_null_expected: np.ndarray
    se_fold_enrichment: np.ndarray
    se_pvalue: np.ndarray
    se_qvalue: np.ndarray
    se_high_mode_prob: np.ndarray
    n_unique_viral_genes: np.ndarray
    is_super_expressor: np.ndarray
    n_super_expressors: int
    viral_gini: float | None
    viral_gini_positive: float | None
    top_1pct_viral_share: float | None
    effective_min_unique_genes: int | None
    summary: dict[str, Any]


def gini_coefficient(values: np.ndarray) -> float | None:
    """Exact Gini coefficient for non-negative values; ``None`` if n < 2 or sum == 0."""
    arr = np.asarray(values, dtype=float)
    arr = arr[np.isfinite(arr)]
    n = arr.size
    if n < 2:
        return None
    if np.any(arr < 0):
        arr = np.maximum(arr, 0.0)
    total = float(arr.sum())
    if total <= 0.0:
        return None
    order = np.sort(arr)
    idx = np.arange(1, n + 1, dtype=float)
    gini = float((2.0 * np.sum(idx * order)) / (n * total) - (n + 1.0) / n)
    return max(0.0, min(1.0, gini))


def top_fraction_viral_share(values: np.ndarray, top_fraction: float = 0.01) -> float | None:
    """Fraction of total viral molecules contributed by the top ``top_fraction`` cells."""
    arr = np.asarray(values, dtype=float)
    arr = arr[np.isfinite(arr)]
    n = arr.size
    if n == 0:
        return None
    total = float(np.maximum(arr, 0.0).sum())
    if total <= 0.0:
        return None
    k = max(1, int(math.ceil(top_fraction * n)))
    top_sum = float(np.sort(np.maximum(arr, 0.0))[::-1][:k].sum())
    return max(0.0, min(1.0, top_sum / total))


def _normal_logpdf(x: np.ndarray, mean: float, sd: float) -> np.ndarray:
    var = sd * sd
    return np.asarray(-0.5 * (math.log(2.0 * math.pi * var) + ((x - mean) ** 2) / var), dtype=float)


def fit_bimodal_log_fraction(
    log10_frac: np.ndarray,
    *,
    min_positive: int = DEFAULT_BIMODAL_MIN_POSITIVE,
    delta_bic_threshold: float = DEFAULT_BIMODAL_DELTA_BIC,
    min_sep_dex: float = DEFAULT_BIMODAL_MIN_SEP_DEX,
) -> BimodalFit:
    """Deterministic 1D 1- vs 2-component Gaussian mixture BIC test on positive cells."""
    x = np.asarray(log10_frac, dtype=float)
    m = x.size
    nan_post = np.full(m, np.nan, dtype=float)
    if m < min_positive or not np.all(np.isfinite(x)):
        return BimodalFit("insufficient_positive", None, None, None, nan_post)
    if float(np.ptp(x)) < min_sep_dex:
        return BimodalFit("unimodal", 0.0, None, None, nan_post)

    # 1-component Gaussian baseline
    mu1 = float(np.mean(x))
    sd1 = max(float(np.std(x, ddof=0)), _GMM_SIGMA_FLOOR)
    ll1 = float(np.sum(_normal_logpdf(x, mu1, sd1)))
    bic1 = -2.0 * ll1 + 2.0 * math.log(m)

    # Deterministic 2-component Gaussian EM initialized at 25th / 75th percentiles
    q25, q75 = np.percentile(x, [25.0, 75.0])
    if q75 - q25 < 1e-6:
        q25, q75 = float(np.min(x)), float(np.max(x))
    means = np.array([float(q25), float(q75)], dtype=float)
    init_sd = max(sd1 * 0.5, _GMM_SIGMA_FLOOR)
    sds = np.array([init_sd, init_sd], dtype=float)
    weights = np.array([0.5, 0.5], dtype=float)

    prev_ll = -math.inf
    resp = np.full((m, 2), 0.5, dtype=float)
    for _ in range(_GMM_MAX_ITER):
        log_comp = np.column_stack(
            [
                math.log(max(weights[0], 1e-12)) + _normal_logpdf(x, means[0], sds[0]),
                math.log(max(weights[1], 1e-12)) + _normal_logpdf(x, means[1], sds[1]),
            ]
        )
        log_norm = logsumexp(log_comp, axis=1)
        ll2 = float(np.sum(log_norm))
        resp = np.exp(log_comp - log_norm[:, None])

        nk = np.maximum(resp.sum(axis=0), 1e-9)
        weights = nk / float(m)
        means = (resp.T @ x) / nk
        variances = np.array(
            [float(np.sum(resp[:, k] * ((x - means[k]) ** 2)) / nk[k]) for k in range(2)],
            dtype=float,
        )
        sds = np.maximum(np.sqrt(np.maximum(variances, 0.0)), _GMM_SIGMA_FLOOR)

        if abs(ll2 - prev_ll) <= _GMM_TOL * (1.0 + abs(ll2)):
            break
        prev_ll = ll2

    # Ensure component 1 is always the higher-burden component
    if means[0] > means[1]:
        means = means[::-1]
        sds = sds[::-1]
        weights = weights[::-1]
        resp = resp[:, ::-1]

    log_comp = np.column_stack(
        [
            math.log(max(weights[0], 1e-12)) + _normal_logpdf(x, means[0], sds[0]),
            math.log(max(weights[1], 1e-12)) + _normal_logpdf(x, means[1], sds[1]),
        ]
    )
    log_norm = logsumexp(log_comp, axis=1)
    ll2 = float(np.sum(log_norm))
    resp = np.exp(log_comp - log_norm[:, None])
    bic2 = -2.0 * ll2 + 5.0 * math.log(m)
    delta_bic = float(bic1 - bic2)
    sep_dex = float(means[1] - means[0])

    # Require substantial mode separation and non-trivial high-mode weight
    is_bimodal = (
        delta_bic > delta_bic_threshold
        and sep_dex >= min_sep_dex
        and float(weights[1]) >= (1.0 / m)
        and float(weights[0]) >= (1.0 / m)
    )
    if not is_bimodal:
        return BimodalFit("unimodal", round(delta_bic, 4), None, None, nan_post)

    return BimodalFit(
        regime="bimodal",
        delta_bic=round(delta_bic, 4),
        low_mean_dex=round(float(means[0]), 4),
        high_mean_dex=round(float(means[1]), 4),
        high_posterior=resp[:, 1],
    )


def call_super_expressors(
    viral_umi: np.ndarray,
    host_depth: np.ndarray | None,
    *,
    ambient_viral_fraction_ub95: float | None = None,
    n_unique_genes: np.ndarray | None = None,
    n_indexed_genes: int = 1,
    se_threshold: float = 10.0,
    fdr_alpha: float = DEFAULT_SE_FDR_ALPHA,
    min_viral_fraction: float = DEFAULT_SE_MIN_VIRAL_FRACTION,
    min_fold_enrichment: float = DEFAULT_SE_MIN_FOLD_ENRICHMENT,
    min_molecules: float = DEFAULT_SE_MIN_MOLECULES,
    min_unique_genes: int = DEFAULT_SE_MIN_UNIQUE_GENES,
    bimodal_delta_bic: float = DEFAULT_BIMODAL_DELTA_BIC,
    bimodal_posterior_min: float = DEFAULT_BIMODAL_POSTERIOR_MIN,
) -> SuperExpressorResult:
    """Classify super-expressor cells in a called-cell universe without a hardcoded UMI cutoff."""
    v = np.asarray(viral_umi, dtype=float)
    n = v.size
    unique_genes_arr = (
        np.full(n, np.nan, dtype=float)
        if n_unique_genes is None
        else np.asarray(n_unique_genes, dtype=float)
    )
    effective_min_genes = (
        min(int(min_unique_genes), max(1, int(n_indexed_genes)))
        if n_unique_genes is not None and n_indexed_genes >= 2
        else None
    )

    gini_all = gini_coefficient(v)
    pos_mask = v > 0.0
    gini_pos = gini_coefficient(v[pos_mask]) if int(pos_mask.sum()) >= 2 else None
    top1_share = top_fraction_viral_share(v, 0.01)

    nan_vec = np.full(n, np.nan, dtype=float)
    host_arr = None if host_depth is None else np.asarray(host_depth, dtype=float)
    total_host = 0.0 if host_arr is None else float(np.maximum(host_arr, 0.0).sum())

    if n == 0 or host_arr is None or total_host <= 0.0:
        called = v >= float(se_threshold)
        if effective_min_genes is not None and n > 0:
            called = called & (unique_genes_arr >= effective_min_genes)
        summary = {
            "se_method": "threshold_fallback",
            "se_null_basis": "threshold_fallback",
            "se_regime": "not_applicable",
            "se_delta_bic": None,
            "se_fdr_alpha": fdr_alpha,
            "se_min_viral_fraction": min_viral_fraction,
            "se_min_fold_enrichment": min_fold_enrichment,
            "se_min_molecules": min_molecules,
            "se_min_unique_genes": effective_min_genes,
            "n_super_expressors": int(called.sum()),
            "viral_gini": None if gini_all is None else round(gini_all, 6),
            "viral_gini_positive": None if gini_pos is None else round(gini_pos, 6),
            "top_1pct_viral_share": None if top1_share is None else round(top1_share, 6),
        }
        return SuperExpressorResult(
            se_method="threshold_fallback",
            null_basis="threshold_fallback",
            regime="not_applicable",
            delta_bic=None,
            viral_fraction=nan_vec.copy(),
            se_null_expected=nan_vec.copy(),
            se_fold_enrichment=nan_vec.copy(),
            se_pvalue=nan_vec.copy(),
            se_qvalue=nan_vec.copy(),
            se_high_mode_prob=nan_vec.copy(),
            n_unique_viral_genes=unique_genes_arr,
            is_super_expressor=called,
            n_super_expressors=int(called.sum()),
            viral_gini=gini_all,
            viral_gini_positive=gini_pos,
            top_1pct_viral_share=top1_share,
            effective_min_unique_genes=effective_min_genes,
            summary=summary,
        )

    h = np.maximum(host_arr, 0.0)
    total_depth = h + np.maximum(v, 0.0)
    viral_fraction = np.divide(
        np.maximum(v, 0.0),
        total_depth,
        out=np.zeros(n, dtype=float),
        where=total_depth > 0.0,
    )

    if (
        ambient_viral_fraction_ub95 is not None
        and math.isfinite(float(ambient_viral_fraction_ub95))
        and float(ambient_viral_fraction_ub95) > 0.0
    ):
        f_u = min(float(ambient_viral_fraction_ub95), 0.99)
        null_rate = f_u / (1.0 - f_u)
        se_null = null_rate * h
        null_basis = "empty_droplet_ambient_ub95"
    else:
        total_viral = float(np.maximum(v, 0.0).sum())
        se_null = (total_viral * h / total_host) if total_viral > 0.0 else np.zeros(n, dtype=float)
        null_basis = "host_depth_proportional"

    # Upper-tail Poisson p-values: molecules are whole so fractional allocations test at ceil(v)
    k_obs = np.where(v > 0.0, np.maximum(1, np.ceil(v - 1e-9)).astype(int), 0)
    pvals = np.ones(n, dtype=float)
    pos_idx = np.where(k_obs >= 1)[0]
    if pos_idx.size > 0:
        lam = np.maximum(se_null[pos_idx], 1e-12)
        pvals[pos_idx] = poisson.sf(k_obs[pos_idx] - 1, lam)
        pvals[pos_idx] = np.clip(pvals[pos_idx], 0.0, 1.0)
    qvals = false_discovery_control(pvals, method="bh")

    fold = np.divide(
        np.maximum(v, 0.0),
        np.maximum(se_null, 1e-9),
        out=np.zeros(n, dtype=float),
        where=v > 0.0,
    )

    # Gate 1: Ambient/depth excess + minimum viral fraction + fold enrichment + >= 2 molecules
    gate1 = (
        (v >= float(min_molecules))
        & (qvals < float(fdr_alpha))
        & (viral_fraction >= float(min_viral_fraction))
        & (fold >= float(min_fold_enrichment))
    )

    # Gate 2: Adaptive bimodal mixture on positive cells with positive depth
    bimodal_mask = (v >= 1.0) & (total_depth > 0.0)
    high_mode_prob = np.full(n, np.nan, dtype=float)
    if int(bimodal_mask.sum()) >= DEFAULT_BIMODAL_MIN_POSITIVE:
        log10_frac = np.log10((v[bimodal_mask] + 0.5) / (total_depth[bimodal_mask] + 0.5))
        bfit = fit_bimodal_log_fraction(
            log10_frac,
            delta_bic_threshold=bimodal_delta_bic,
        )
        if bfit.regime == "bimodal":
            high_mode_prob[bimodal_mask] = bfit.high_posterior
            gate2 = np.isfinite(high_mode_prob) & (high_mode_prob >= float(bimodal_posterior_min))
        else:
            gate2 = np.ones(n, dtype=bool)
    else:
        bfit = BimodalFit("insufficient_positive", None, None, None, np.empty(0, dtype=float))
        gate2 = np.ones(n, dtype=bool)

    # Gate 3: Multi-gene unique-molecule breadth (when available and virus has >=2 indexed genes)
    if effective_min_genes is not None:
        gate3 = np.isfinite(unique_genes_arr) & (unique_genes_arr >= effective_min_genes)
    else:
        gate3 = np.ones(n, dtype=bool)

    is_se = gate1 & gate2 & gate3
    summary = {
        "se_method": "statistical",
        "se_null_basis": null_basis,
        "se_regime": bfit.regime,
        "se_delta_bic": bfit.delta_bic,
        "se_low_mode_log10_frac": bfit.low_mean_dex,
        "se_high_mode_log10_frac": bfit.high_mean_dex,
        "se_fdr_alpha": fdr_alpha,
        "se_min_viral_fraction": min_viral_fraction,
        "se_min_fold_enrichment": min_fold_enrichment,
        "se_min_molecules": min_molecules,
        "se_min_unique_genes": effective_min_genes,
        "n_super_expressors": int(is_se.sum()),
        "viral_gini": None if gini_all is None else round(gini_all, 6),
        "viral_gini_positive": None if gini_pos is None else round(gini_pos, 6),
        "top_1pct_viral_share": None if top1_share is None else round(top1_share, 6),
    }
    return SuperExpressorResult(
        se_method="statistical",
        null_basis=null_basis,
        regime=bfit.regime,
        delta_bic=bfit.delta_bic,
        viral_fraction=viral_fraction,
        se_null_expected=se_null,
        se_fold_enrichment=fold,
        se_pvalue=pvals,
        se_qvalue=qvals,
        se_high_mode_prob=high_mode_prob,
        n_unique_viral_genes=unique_genes_arr,
        is_super_expressor=is_se,
        n_super_expressors=int(is_se.sum()),
        viral_gini=gini_all,
        viral_gini_positive=gini_pos,
        top_1pct_viral_share=top1_share,
        effective_min_unique_genes=effective_min_genes,
        summary=summary,
    )
