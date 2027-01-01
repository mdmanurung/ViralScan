# Denominators, ambient RNA & LOD95

Estimates of viral prevalence and detection sensitivity in single-cell RNA-seq
are distorted by three recurring pitfalls: empty droplets diluting infected-cell
percentages, host-read filtering shifting the set of called cells, and
unmeasured k-mer capture making a zero count appear to prove viral absence.
ViralScan quantifies and reports each factor explicitly in
`results/viral_summary.tsv` and `results/sensitivity.tsv`.

::::{grid} 1 2 2 2
:gutter: 2

:::{grid-item-card} Strengths
:class-card: vs-card-pro

- Calls cells strictly from host transcripts so high-burden viral bursts cannot alter the cell denominator.
- Computes a calibration-free $\rho = 1$ upper bound on ambient-RNA false positives (`soup_screen`) without assuming a contamination fraction.
- Separates Poisson sequencing-depth floors from k-mer capture efficiency and attaches exact 95% Clopper–Pearson confidence intervals when a positive control is available.
:::

:::{grid-item-card} Limitations
:class-card: vs-card-con

- `soup_screen` is strictly diagnostic: `soup_rejected_rho1` rules out uniform ambient RNA as the sole source of signal, but does not exclude doublets or barcode swapping.
- Under ViralScan 1.0's default cell gate (`infected_min_molecules = 2.0`), `lod95_is_floor` is `true` and `informative_negative` is always `false`.
- Divergent viral strains can evade exact 31-mer matching regardless of sequencing depth.
:::
::::

```{topic} Related tutorials:

- {doc}`/vignettes/cell_calling_denominators` — comparing all-barcode, called-cell, and external-list denominators
- {doc}`/vignettes/specificity_true_negative` — interpreting `sensitivity.tsv` and `negative_blockers` on negative controls
```

## Three per-cell denominators

Let $\mathcal{B}$ be the set of all barcodes in the count matrix,
$\mathcal{C} \subseteq \mathcal{B}$ the set of called cells (determined by
running EmptyDrops on host gene columns alone, or supplied via
`--called-cells-file`), and $\mathcal{C}_{200} = \{i \in \mathcal{C} : H_i \ge
200\}$ the subset of called cells containing at least $200$ host molecules. For
a virus $v$ evaluated at cell-level threshold $\tau_{\text{cell}}$
(`--infected-min-molecules`, default `2.0`), let $I(S) = |\{i \in S : V_{i,v}
\ge \tau_{\text{cell}}\}|$ denote the number of barcodes in set $S$ meeting the
threshold:

| Summary column | Definition | Intended use |
|---|---|---|
| `pct_infected_barcodes` | $100 \times I(\mathcal{B}) / |\mathcal{B}|$ | Screening view; diluted by empty droplets (`NA` in two-step runs) |
| `pct_infected_called` | $100 \times I(\mathcal{C}) / |\mathcal{C}|$ | Primary within-run per-cell rate |
| `pct_infected_comparable` | $100 \times I(\mathcal{C}_{200}) / |\mathcal{C}_{200}|$ | Cross-strategy comparison unaffected by host-filtering shifts in cell calling |

## Calibration-free ambient RNA screen (`soup_screen`)

Empty droplets (non-called barcodes with total molecules $\le$
`ambient_max_molecules`, default `100`) provide a direct empirical sample of
ambient RNA. Let $V_{\text{amb}}$ and $T_{\text{amb}}$ denote the summed viral
and total molecules across those ambient barcodes, and let
$f_U = \min\!\left(1,\, \mathrm{PoissonUB}_{0.95}(V_{\text{amb}}) / T_{\text{amb}}\right)$
be the exact 95% upper Poisson confidence bound on the ambient viral fraction
$\hat{f} = V_{\text{amb}} / T_{\text{amb}}$.

Under the maximally conservative assumption that **100%** ($\rho = 1$) of every
called cell's $N_i$ molecules originate from ambient RNA, cell $i$ receives at
most $\mathrm{Poisson}(f_U N_i)$ ambient viral molecules. Using the integer
threshold $k = \max(1, \lceil \tau_{\text{cell}} \rceil)$, the upper bound on
the expected number of false-positive called cells attributable to ambient RNA
alone is:

$$
E_1 = \sum_{i \in \mathcal{C}} P\!\left(\mathrm{Poisson}(f_U N_i) \ge k\right),
\qquad
p_{\text{tail}} = P\!\left(\mathrm{Poisson}(E_1) \ge I(\mathcal{C})\right).
$$

- When $p_{\text{tail}} < 0.01$, `ambient_assessment` is set to
  `soup_rejected_rho1`: even a $\rho = 1$ ambient background cannot account for
  the observed number of threshold-passing called cells.
- Otherwise, `ambient_assessment` is set to `soup_sufficient`: ambient RNA
  alone is sufficient to account for the observed called-cell counts (as seen
  in co-sequenced mock libraries affected by index hopping).

`soup_screen` is strictly diagnostic and never alters `detected`.

## Poisson LOD95 depth floor and k-mer capture

Detection sensitivity depends on sequencing depth and k-mer capture efficiency,
with a fragment-level counterpart for bulk RNA-seq:

1. **Sequencing depth ($D$):** across $D = \sum_{i \in \mathcal{C}} H_i$ total
   host molecules in called cells, a virus present at true library fraction $a$
   and captured with efficiency $c \in (0, 1]$ yields $\lambda = D \cdot a
   \cdot c$ expected observed molecules. Under a single-molecule Poisson
   process, observing at least one molecule with 95% probability requires
   $\lambda_{95} = -\ln(0.05) \approx 2.996$, yielding the conservative linear
   depth floor at detection threshold $\tau$ (`--detection-threshold`):

   $$
   \mathrm{LOD}_{95}(D, c, \tau) = \frac{2.996 \cdot \tau}{D \cdot \min(1, c)},
   \qquad
   \mathrm{LOD}_{95,\text{per 10k}} = 10^4 \times \mathrm{LOD}_{95}.
   $$

   Whenever `--infected-min-molecules > 1` (default `2.0`) or
   `--detection-min-cells > 1`, viral molecules must concentrate within
   individual cells rather than appear anywhere in the pooled library; the
   pooled formula therefore acts as a **lower bound** (`lod95_is_floor = true`,
   `negative_blockers` includes `lod95-is-floor`, and
   `informative_negative = false`).

2. **Exact 31-mer capture ($c$):** pseudoalignment requires at least one exact
   31-bp ($k = 31$) match within a fragment of length $L$. Under an
   independent-substitution heuristic at per-base sequence divergence $d$, an
   exact dynamic program (`fragment_capture_exact`, $L = 90\text{ bp}$) yields
   $c = 0.71$ at $d = 5\%$, $0.25$ at $10\%$, $0.063$ at $15\%$, and $0.013$ at
   $20\%$. Because empirical sensitivity is also reduced by indels and
   competing reference sequences, this heuristic never certifies a negative
   result; empirical capture estimation requires an `exact_sequence` positive
   control, for which ViralScan reports the exact 95% Clopper–Pearson
   confidence interval (`capture_lo`, `capture_hi`).

3. **Bulk RNA-seq floor (`viralscan bulk`):** applies the same Poisson
   framework at the **fragment** unit (`unit = fragments`) using an exact
   chi-square quantile corresponding to `--min-counts` and `--min-rpm`, and
   sets `lod95_is_floor` whenever multi-gene or RPM gates exceed the pooled
   count floor.
