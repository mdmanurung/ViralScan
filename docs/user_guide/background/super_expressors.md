# Principled super-expressor calling

Viral reactivation and productive bursts in single-cell RNA-seq are often
concentrated in a small fraction of cells (for example, rare HHV-6B
reactivation in CAR-T products where $< 1\%$ of cells hold $> 95\%$ of viral
molecules). Fixed molecule cutoffs (such as $\ge 10$ UMIs) fail to generalize
across sequencing depths and ambient-RNA fractions: they miss true bursts in
shallowly sequenced cells while falsely flagging deeply sequenced cells in
high-ambient libraries.

ViralScan replaces reliance on a single fixed molecule cutoff with a
**three-gate ambient- and depth-aware statistical classifier** and
threshold-free concentration metrics (`viralscan._internal.super_expressor`),
writing per-virus outputs to `plots/SuperExpressor_<virus>.{tsv,json,png}`.

::::{grid} 1 2 2 2
:gutter: 2

:::{grid-item-card} Strengths
:class-card: vs-card-pro

- Anchors each cell's null expectation to the empirical empty-droplet ambient viral fraction (`ambient_viral_fraction_ub95`) and host molecule depth $H_i$.
- Distinguishes bimodal populations (such as mixed latent and lytic cells) from unimodal populations using a deterministic 1D Gaussian mixture model (GMM) BIC test.
- Audits high-burden uncalled barcodes (`n_uncalled_high_burden`) so apoptotic viral-burst cells excluded by host-only EmptyDrops remain visible.
:::

:::{grid-item-card} Limitations
:class-card: vs-card-con

- Serves as a diagnostic per-cell classification and does not alter `detected` calls or `viral_summary.tsv` gates.
- Falls back transparently to `null_basis = "threshold_fallback"` when host molecule depth is unavailable (for example, virus-only indices without a host count matrix).
- Requires $\ge 20$ virus-positive called cells to test for bimodality; samples with fewer positive cells rely on Gates 1 and 3 alone.
:::
::::

```{topic} Related tutorials:

- {doc}`/vignettes/herpes_hhv6b_rare_cells_and_star` — rare HHV-6B super-expressor bursts in 10x Genomics 5′ CAR-T cells
- {doc}`/vignettes/herpes_kshv_gene_programs_veto` — distinguishing high-burden lytic and latent KSHV populations
```

## The three statistical gates

For each called cell $i$ carrying $H_i$ host molecules and $v_i$ allocated
viral molecules, define the cellular viral fraction as
$\phi_i = v_i / (H_i + v_i)$.

### Gate 1 — Ambient / depth-proportional Poisson excess

ViralScan computes each cell's null expected viral count $\mu_i$ from the
strongest available background estimate:

$$
\mu_i =
\begin{cases}
\dfrac{f_U}{1 - f_U}\, H_i & \text{if empty-droplet } f_U = \texttt{ambient\_viral\_fraction\_ub95} \text{ is available (capped at } 0.99\text{),} \\[8pt]
\dfrac{\sum_j v_j}{\sum_j H_j}\, H_i & \text{otherwise (host-depth proportional null).}
\end{cases}
$$

Scaling by $f_U / (1 - f_U) \cdot H_i$ rather than $f_U (H_i + v_i)$ prevents
an endogenous viral burst ($v_i \gg H_i$) from inflating its own null
expectation. Each called cell is tested against
$H_0: V_i \sim \mathrm{Poisson}(\mu_i)$ using the upper-tail probability
$p_i = P(V_i \ge \lceil v_i \rceil \mid \mu_i)$, with Benjamini–Hochberg FDR
adjustment ($q_i$) across all called cells. A cell passes Gate 1 when all four
conditions hold:

1. $q_i < 0.01$ (`DEFAULT_SE_FDR_ALPHA`),
2. $v_i \ge 2.0$ (`DEFAULT_SE_MIN_MOLECULES`),
3. $\phi_i \ge 10^{-3}$ ($\ge 10$ viral molecules per $10{,}000$ total molecules), and
4. $v_i / \max(\mu_i, 10^{-9}) \ge 5.0$ ($\ge 5\times$ enrichment above the null expectation).

### Gate 2 — Adaptive 1D Gaussian mixture BIC test

Among positive called cells ($v_i \ge 1$, requiring $n_{\text{pos}} \ge 20$),
ViralScan transforms each cell's viral fraction to $\log_{10}$ space,

$$
x_i = \log_{10}\!\left(\frac{v_i + 0.5}{H_i + v_i}\right),
$$

and compares a single-component Gaussian model against a deterministic
two-component Gaussian mixture ($\sigma \ge 0.05$, `tol = 1e-6`,
`max_iter = 100`) using the Bayesian Information Criterion
($\Delta\mathrm{BIC} = \mathrm{BIC}_1 - \mathrm{BIC}_2$):

- **Bimodal regime** ($\Delta\mathrm{BIC} > 10.0$ and component separation
  $\hat{\mu}_{\text{high}} - \hat{\mu}_{\text{low}} \ge 0.5\text{ dex}$,
  $\approx 3.16\times$): candidate super-expressors must additionally reach a
  high-component posterior probability $P(Z_i = \text{high} \mid x_i) \ge 0.95$.
- **Unimodal / insufficient-positive regime**: Gate 2 imposes no additional
  filter, avoiding an artificial split in uniformly lytic or uniformly latent
  samples.

### Gate 3 — Multi-gene unique-molecule breadth

When the `counts_unique` layer is present and the virus has $G \ge 2$ indexed
genes, a candidate super-expressor must show non-zero **unique** molecule
support across at least $\min(2, G)$ distinct viral genes. This requirement
prevents single-locus homology bleed or homopolymer PCR amplification artifacts
from entering the super-expressor set.

## Threshold-free concentration and apoptotic-barcode audit

Each `SuperExpressor_<virus>.json` summary also reports three threshold-free
concentration metrics alongside an audit of high-burden uncalled barcodes:

- **`viral_gini` & `viral_gini_positive`**: exact Gini coefficient computed
  across all called cells and across virus-positive called cells ($0$ indicates
  uniform viral expression across cells; $1$ indicates that all viral RNA
  resides in a single cell), where $v_{(1)} \le \dots \le v_{(n)}$ are the
  sorted cell-level viral counts:

  $$
  G = \frac{2 \sum_{r=1}^{n} r\, v_{(r)}}{n \sum_{r=1}^{n} v_{(r)}} - \frac{n + 1}{n}.
  $$

- **`top_1pct_viral_share`**: fraction of all viral molecules in called cells
  accounted for by the top $1\%$ of called cells.
- **`n_uncalled_high_burden` & `max_uncalled_viral_molecules`**: number of
  uncalled barcodes carrying $\ge 10$ viral molecules and the maximum viral
  molecule count observed among uncalled barcodes, flagging severely lytic or
  apoptotic cells whose depleted host transcriptomes fell below the EmptyDrops
  calling threshold for `called_cells.tsv`.
