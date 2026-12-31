# Principled super-expressor calling

Viral reactivation and productive bursts in single-cell RNA-seq are often
heavily concentrated in a tiny fraction of cells (for example, rare HHV-6B
reactivation in CAR-T products where $< 1\%$ of cells hold $> 95\%$ of viral
molecules). Hardcoded molecule cutoffs (such as $\ge 10$ UMIs) break across
sequencing depths and ambient-RNA levels: they under-call real bursts in
shallow cells and over-call deep cells in high-ambient libraries.

ViralScan replaces sole reliance on a fixed molecule cutoff with a **3-gate
ambient- and depth-aware statistical classifier** plus threshold-free
concentration metrics (`viralscan._internal.super_expressor`), written per
detected virus to `plots/SuperExpressor_<virus>.{tsv,json,png}`.

::::{grid} 1 2 2 2
:gutter: 2

:::{grid-item-card} Strengths
:class-card: vs-card-pro

- Anchors every cell's null expectation directly to empirical empty-droplet ambient RNA (`ambient_viral_fraction_ub95`) and cell host depth $H_i$.
- Automatically distinguishes bimodal burst populations (e.g. latent + lytic) from unimodal cultures via a deterministic 1D GMM BIC test.
- Audits high-burden uncalled barcodes (`n_uncalled_high_burden`) so apoptotic viral-burst cells dropped by host EmptyDrops remain visible.
:::

:::{grid-item-card} Limitations
:class-card: vs-card-con

- Diagnostic per-cell classification; does not modify `detected` or `viral_summary.tsv` call gates.
- When host depth is unavailable (e.g. virus-only indices without a host matrix), transparently falls back to `null_basis = "threshold_fallback"`.
- Requires $\ge 20$ positive called cells to test bimodality; smaller cohorts rely on Gate 1 + Gate 3.
:::
::::

```{topic} Related tutorials:

- {doc}`/vignettes/herpes_hhv6b_rare_cells_and_star` — rare HHV-6B super-expressor bursts in 10x 5′ CAR-T cells
- {doc}`/vignettes/herpes_kshv_gene_programs_veto` — high-burden lytic vs latent KSHV populations
```

## The three statistical gates

For each called cell $i$ with host molecule depth $H_i$ and allocated viral
molecules $v_i$, let the cellular viral fraction be
$\phi_i = v_i / (H_i + v_i)$.

### Gate 1 — Ambient / depth-proportional Poisson excess

ViralScan sets each cell's null expected viral load $\mu_i$ from the strongest
available background estimate:

$$
\mu_i =
\begin{cases}
\dfrac{f_U}{1 - f_U}\, H_i & \text{if empty-droplet } f_U = \texttt{ambient\_viral\_fraction\_ub95} \text{ is available (capped at } 0.99\text{),} \\[8pt]
\dfrac{\sum_j v_j}{\sum_j H_j}\, H_i & \text{otherwise (host-depth proportional null).}
\end{cases}
$$

Using $f_U / (1 - f_U) \cdot H_i$ rather than $f_U (H_i + v_i)$ prevents an
endogenous viral burst ($v_i \gg H_i$) from inflating its own null expectation.
Each called cell is tested against $H_0: V_i \sim \mathrm{Poisson}(\mu_i)$ via
the upper tail $p_i = P(V_i \ge \lceil v_i \rceil \mid \mu_i)$, adjusted across
all called cells by Benjamini–Hochberg ($q_i$). Gate 1 passes when:

1. $q_i < 0.01$ (`DEFAULT_SE_FDR_ALPHA`),
2. $v_i \ge 2.0$ (`DEFAULT_SE_MIN_MOLECULES`),
3. $\phi_i \ge 10^{-3}$ ($\ge 10$ viral molecules per $10{,}000$ total molecules), and
4. $v_i / \max(\mu_i, 10^{-9}) \ge 5.0$ ($\ge 5\times$ enrichment over null).

### Gate 2 — Adaptive 1D Gaussian mixture BIC test

On positive called cells ($v_i \ge 1$, requiring $n_{\text{pos}} \ge 20$),
ViralScan transforms viral fractions to log-space,

$$
x_i = \log_{10}\!\left(\frac{v_i + 0.5}{H_i + v_i}\right),
$$

and compares a 1-component Gaussian against a deterministic 2-component
Gaussian mixture ($\sigma \ge 0.05$, `tol = 1e-6`, `max_iter = 100`) by
Bayesian Information Criterion ($\Delta\mathrm{BIC} = \mathrm{BIC}_1 -
\mathrm{BIC}_2$):

- **Bimodal regime** ($\Delta\mathrm{BIC} > 10.0$ and component separation
  $\hat{\mu}_{\text{high}} - \hat{\mu}_{\text{low}} \ge 0.5\text{ dex}$,
  $\approx 3.16\times$): super-expressors must additionally achieve posterior
  probability $P(Z_i = \text{high} \mid x_i) \ge 0.95$.
- **Unimodal / insufficient-positive regime**: Gate 1 alone applies without
  forcing an artificial split in uniformly lytic or uniformly latent samples.

### Gate 3 — Multi-gene unique-molecule breadth

When the `counts_unique` layer is present and the virus has $G \ge 2$ indexed
genes, a super-expressor must express at least $\min(2, G)$ distinct viral
genes with non-zero **unique** molecules. This prevents single-locus homology
bleed or homopolymer PCR jackpots from entering the super-expressor set.

## Threshold-free concentration and apoptotic-barcode audit

Every `SuperExpressor_<virus>.json` summary additionally reports three
threshold-free metrics plus an uncalled-cell safety audit:

- **`viral_gini` & `viral_gini_positive`**: exact Lorenz/Gini coefficient
  computed over all called cells and over positive called cells ($0$ = uniform
  expression, $1$ = all viral RNA in one cell):

  $$
  G = \frac{2 \sum_{r=1}^{n} r\, v_{(r)}}{n \sum_{r=1}^{n} v_{(r)}} - \frac{n + 1}{n}.
  $$

- **`top_1pct_viral_share`**: fraction of all called-cell viral molecules held
  by the top $1\%$ of called cells.
- **`n_uncalled_high_burden` & `max_uncalled_viral_molecules`**: counts
  non-called barcodes carrying $\ge 10$ viral molecules, flagging severely
  lytic or apoptotic cells whose depleted host transcriptome caused EmptyDrops
  to exclude them from `called_cells.tsv`.
