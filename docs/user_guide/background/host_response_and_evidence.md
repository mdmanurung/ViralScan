# Host response & read-level evidence

Two downstream stages turn a candidate detection into testable biology:
**depth-controlled host-response modelling** (`viralscan rerun hostresponse`)
and **competitive read-level verification** (`viralscan evidence run` and
`viralscan bulk --evidence`). Both live strictly under `<sample>/posthoc/` and
never mutate primary count tables.

::::{grid} 1 2 2 2
:gutter: 2

:::{grid-item-card} Strengths
:class-card: vs-card-pro

- Eliminates library-size confounding by default (`--depth-match`) and checks residual confounding with `depth_alone_auc_mean` and common-outcome E-values.
- Supports donor-disjoint group cross-validation (`--cv auto` / `--cv group`) and exchangeability permutation nulls (`--permutations`).
- Verifies viral molecules directly against the full host genome with competitive `minimap2`, BLAST+, and canonical splice-motif checks.
:::

:::{grid-item-card} Limitations
:class-card: vs-card-con

- Stability-selected host-response genes and E-values are descriptive diagnostics, not causal proof of infection-driven regulation.
- Competitive alignment verdicts compare emitted aligner scores; they are not calibrated probabilities and cannot prove specificity against unindexed sequences.
- Spliced realignment covers only `counted_virus_best` molecules that the primary kallisto index captured.
:::
::::

```{topic} Related tutorials:

- {doc}`/vignettes/host_response_depth_control` — depth matching, `depth_alone_auc_mean`, and E-value sensitivity diagnostics
- {doc}`/vignettes/qc_and_read_evidence` — competitive host-vs-virus alignments, coverage maps, and BLAST checks
- {doc}`/vignettes/herpes_hsv1_denominators_and_lat` — verifying canonical `GT-AG` viral splice junctions
```

## Depth matching & donor-disjoint cross-validation

In single-cell RNA-seq, raw viral detection (`counts >= threshold`) correlates
strongly with per-cell host sequencing depth: deeper cells have higher chance
of capturing both viral transcripts and low-abundance host genes, driving
apparent classifier AUCs of `0.68–0.79` even from depth alone.

ViralScan addresses this on three fronts (`viralscan._internal.scripts.hostresponse`):

1. **Coarsened-exact depth matching (`--depth-match`, enabled by default):** matches
   virus-positive and virus-negative called cells 1:1 on raw host library size
   (`obs["_raw_depth"]`, never host+viral depth), bringing
   `depth_alone_auc_mean` from `0.68–0.79` down to `~0.50` across tested public
   cohorts (pass `--no-depth-match` to disable).
2. **Depth-only and panel+depth baselines:** fits L2 logistic regression on
   $\log(1 + \text{host depth})$ alone (`depth_alone_auc_mean`) and on the
   stability-selected host gene panel augmented with depth on identical splits.
3. **Donor-disjoint evaluation (`--cv auto` / `--cv group --groups COL`):**
   auto-detects an unambiguous donor/subject column when present and holds out
   whole donors across 5 folds, fitting HVGs and scaling strictly inside each
   training fold.

## Common-outcome E-values with Wald 95% CIs

For each stability-selected host gene, `<virus>_depth_diagnostics.csv` fits a
depth- and `%mito`-adjusted logistic regression for viral positivity and
computes VanderWeele & Ding (2017) E-values measuring the minimum unmeasured
confounder association needed to explain away the observed adjusted odds ratio
$\mathrm{OR}$.

Because 1:1 depth matching fixes cohort outcome prevalence at $\pi = 0.50$
(a **common outcome** where $\mathrm{OR}$ substantially overstates the risk
ratio $\mathrm{RR}$), ViralScan applies the square-root conversion whenever
$0.15 < \pi < 0.85$:

$$
\mathrm{RR}_{\text{eff}} =
\begin{cases}
\sqrt{\max(\mathrm{OR},\, \mathrm{OR}^{-1})} & \text{if } 0.15 < \pi < 0.85, \\
\max(\mathrm{OR},\, \mathrm{OR}^{-1}) & \text{otherwise},
\end{cases}
\qquad
E = \mathrm{RR}_{\text{eff}} + \sqrt{\mathrm{RR}_{\text{eff}}(\mathrm{RR}_{\text{eff}} - 1)}.
$$

ViralScan also computes the 95% Wald confidence interval
$[\mathrm{OR}_{\text{low}}, \mathrm{OR}_{\text{high}}]$ from the penalized
Fisher information matrix and evaluates `E_value_ci` at the confidence limit
closest to $1$ (`1.0` whenever the interval crosses $1$, capping the fragility
label at `"fragile"`). Rules of thumb: `< 1.5` fragile, `1.5–3.0` moderate,
`≥ 3.0` robust (descriptive only).

## Competitive read-level scoring & splice verification

`viralscan evidence run` extracts the raw reads backing a candidate call and
re-aligns them **competitively** with `minimap2` against a combined FASTA
containing both the target viral genome (`--viral-fasta`) and the full host
genome (`--host-fasta`):

- **Per-molecule verdict (`molecule_verdicts.tsv.gz`):** for each corrected
  `(CB, UMI)` molecule, ViralScan compares the best primary alignment score
  (`AS`) on viral contigs ($S_V$) against host contigs ($S_H$), classifying the
  molecule as `virus_best` ($S_V > S_H + \delta$), `host_best` ($S_H > S_V +
  \delta$), `tie` ($|S_V - S_H| \le \delta$), or `unaligned`.
- **Bulk paired-end verification (`viralscan bulk --evidence`):** extracts
  kallisto-pseudoaligned viral fragments in mate-synchronized pairs (`samtools
  collate` + `samtools fastq -1/-2`), sums per-mate `AS` scores per fragment,
  and classifies each virus as `supported`, `host_dominated`, `ambiguous`,
  `weak`, `no_reads`, or `contig_missing`.
- **Canonical splice junctions (`--splice`):** realigns member reads of
  `counted_virus_best` molecules to the viral genome with `minimap2 -ax
  splice:sr`. A junction contributes to `spliced_molecules` only when its
  dinucleotide motif is canonical (`GT-AG`, `GC-AG`, `AT-AC`) or matches an
  annotated intron exactly; non-canonical junctions are retained and audited
  separately in `junctions.tsv` and `splice_summary.tsv`.
