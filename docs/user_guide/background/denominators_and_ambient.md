# Denominators, ambient RNA & LOD95

Viral abundance in single-cell data is easily distorted by three denominator
traps: empty droplets diluting percentages, host filtering shifting the
called-cell universe, and unmeasured k-mer capture making a zero count look
like proven viral absence. ViralScan exposes each term explicitly in
`results/viral_summary.tsv` and `results/sensitivity.tsv`.

::::{grid} 1 2 2 2
:gutter: 2

:::{grid-item-card} Strengths
:class-card: vs-card-pro

- Calls cells strictly on the host transcriptome so viral bursts never alter the denominator.
- Reports a calibration-free $\rho = 1$ upper bound for ambient RNA (`soup_screen`) without assuming a contamination parameter.
- Separates Poisson depth floors from k-mer capture and attaches exact 95% Clopper-Pearson intervals when a positive control is present.
:::

:::{grid-item-card} Limitations
:class-card: vs-card-con

- `soup_screen` is descriptive only: `soup_rejected_rho1` rules out uniform ambient soup, not doublets or barcode swapping.
- Under ViralScan 1.0's default gate (`infected_min_molecules = 2.0`), `lod95_is_floor` is `true` and `informative_negative` is always `false`.
- Diverged strains can evade exact 31-mer matching regardless of sequencing depth.
:::
::::

```{topic} Related tutorials:

- {doc}`/vignettes/cell_calling_denominators` — comparing all-barcode, called-cell, and external-list denominators
- {doc}`/vignettes/specificity_true_negative` — reading `sensitivity.tsv` and `negative_blockers` on negative controls
```

## Three per-cell denominators

Let $\mathcal{B}$ be all barcodes in the count matrix, $\mathcal{C} \subseteq
\mathcal{B}$ the host-called cell set (EmptyDrops on host gene columns only, or
an external `--called-cells-file`), and $\mathcal{C}_{200} = \{i \in
\mathcal{C} : H_i \ge 200\}$ the subset clearing an absolute floor of $200$
host molecules. For a virus $v$ with cell-level threshold $\tau_{\text{cell}}$
(`--infected-min-molecules`, default `2.0`), let $I(S) = |\{i \in S : V_{i,v}
\ge \tau_{\text{cell}}\}|$:

| Summary column | Definition | Intended use |
|---|---|---|
| `pct_infected_barcodes` | $100 \times I(\mathcal{B}) / |\mathcal{B}|$ | Screening view; diluted by empty droplets (`NA` in two-step runs) |
| `pct_infected_called` | $100 \times I(\mathcal{C}) / |\mathcal{C}|$ | Primary within-run per-cell rate |
| `pct_infected_comparable` | $100 \times I(\mathcal{C}_{200}) / |\mathcal{C}_{200}|$ | Cross-strategy comparison immune to host-filter cell-calling shifts |

## Calibration-free ambient RNA screen (`soup_screen`)

Empty droplets (non-called barcodes with total molecules $\le$
`ambient_max_molecules`, default `100`) provide a direct empirical sample of
the ambient RNA soup. Let $V_{\text{amb}}$ and $T_{\text{amb}}$ denote the
summed viral and total molecules across those ambient barcodes, and let
$f_U = \min\!\left(1,\, \mathrm{PoissonUB}_{0.95}(V_{\text{amb}}) / T_{\text{amb}}\right)$
be the exact 95% upper Poisson confidence bound on the ambient viral fraction
$\hat{f} = V_{\text{amb}} / T_{\text{amb}}$.

Under the maximally conservative assumption that **100%** ($\rho = 1$) of every
called cell's $N_i$ molecules could arise from ambient soup, cell $i$ draws at
most $\mathrm{Poisson}(f_U N_i)$ soup viral molecules. With integer rule
$k = \max(1, \lceil \tau_{\text{cell}} \rceil)$, the upper bound on expected
false-positive called cells from soup alone is:

$$
E_1 = \sum_{i \in \mathcal{C}} P\!\left(\mathrm{Poisson}(f_U N_i) \ge k\right),
\qquad
p_{\text{tail}} = P\!\left(\mathrm{Poisson}(E_1) \ge I(\mathcal{C})\right).
$$

- When $p_{\text{tail}} < 0.01$, `ambient_assessment` is `soup_rejected_rho1`:
  even a $\rho = 1$ ambient soup cannot explain the observed infected-cell
  count.
- Otherwise, `ambient_assessment` is `soup_sufficient`: ambient RNA alone is
  sufficient to account for the called-cell counts (as seen in co-sequenced
  index-hopping mocks).

`soup_screen` is strictly diagnostic and never alters `detected`.

## Poisson LOD95 depth floor and k-mer capture

Three independent terms govern whether a truly present virus is detected:

1. **Sequencing depth ($D$):** over called-cell host molecules $D = \sum_{i \in
   \mathcal{C}} H_i$, a virus at true library fraction $a$ with capture
   efficiency $c \in (0, 1]$ yields $\lambda = D \cdot a \cdot c$ expected
   observed molecules. Under a single-molecule Poisson process, observing at
   least one molecule with 95% probability requires
   $\lambda_{95} = -\ln(0.05) \approx 2.996$, giving the conservative linear
   depth floor at threshold $\tau$ (`--detection-threshold`):

   $$
   \mathrm{LOD}_{95}(D, c, \tau) = \frac{2.996 \cdot \tau}{D \cdot \min(1, c)},
   \qquad
   \mathrm{LOD}_{95,\text{per 10k}} = 10^4 \times \mathrm{LOD}_{95}.
   $$

   Whenever `--infected-min-molecules > 1` (default `2.0`) or
   `--detection-min-cells > 1`, molecules must concentrate inside individual
   cells rather than anywhere in the library, so the pooled formula is a
   **lower bound** (`lod95_is_floor = true`, `negative_blockers` includes
   `lod95-is-floor`, and `informative_negative = false`).

2. **Exact 31-mer capture ($c$):** pseudoalignment requires at least one exact
   $k = 31$ match across a fragment of length $L$. Under an i.i.d. substitution
   heuristic at per-base divergence $d$, an exact dynamic programme
   (`fragment_capture_exact`, $L = 90\text{ bp}$) yields $c = 0.71$ at $d = 5\%$,
   $0.25$ at $10\%$, $0.063$ at $15\%$, and $0.013$ at $20\%$. Because real
   recall also suffers from indels and competing references, this heuristic
   never certifies a negative; measured capture requires an `exact_sequence`
   positive control, whose uncertainty is reported as the exact 95%
   Clopper-Pearson interval (`capture_lo`, `capture_hi`).

3. **Bulk RNA-seq floor (`viralscan bulk`):** uses the same Poisson framework
   at the **fragment** unit (`unit = fragments`) with an exact chi-square
   quantile matching `--min-counts` and `--min-rpm`, and marks `lod95_is_floor`
   whenever multi-gene or RPM gates exceed the pooled count floor.
