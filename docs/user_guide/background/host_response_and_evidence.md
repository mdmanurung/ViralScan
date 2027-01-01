# Host response & read-level evidence

Two downstream analyses evaluate transcriptional and sequence-level support for
a candidate viral call: **depth-controlled host-response modeling**
(`viralscan rerun hostresponse`) and **competitive read-level verification**
(`viralscan evidence run` and `viralscan bulk --evidence`). Both write strictly
to `<sample>/posthoc/` and leave primary count tables unchanged.

::::{grid} 1 2 2 2
:gutter: 2

:::{grid-item-card} Strengths
:class-card: vs-card-pro

- Controls library-size confounding by default (`--depth-match`) and diagnoses residual confounding using `depth_alone_auc_mean` and common-outcome E-values.
- Supports donor-disjoint group cross-validation (`--cv auto` / `--cv group`) and exchangeability-based permutation nulls (`--permutations`).
- Evaluates viral molecules directly against the full host genome through competitive `minimap2` realignment, BLAST+, and canonical splice-motif checks.
:::

:::{grid-item-card} Limitations
:class-card: vs-card-con

- Stability-selected host-response genes and E-values are descriptive sensitivity diagnostics rather than causal proof of infection-induced transcriptional regulation.
- Competitive alignment verdicts compare aligner-emitted scores rather than calibrated probabilities and cannot exclude homology to unindexed sequences.
- Spliced realignment evaluates only `counted_virus_best` molecules originally captured by the primary kallisto index.
:::
::::

```{topic} Related tutorials:

- {doc}`/vignettes/host_response_depth_control` — library-depth matching, `depth_alone_auc_mean`, and E-value sensitivity diagnostics
- {doc}`/vignettes/qc_and_read_evidence` — competitive host-versus-virus alignments, coverage maps, and BLAST checks
- {doc}`/vignettes/herpes_hsv1_denominators_and_lat` — verifying canonical `GT-AG` viral splice junctions
```

## Depth matching & donor-disjoint cross-validation

In single-cell RNA-seq, raw viral detection (`counts >= threshold`) correlates
strongly with per-cell host sequencing depth: more deeply sequenced cells have
a higher probability of capturing both viral transcripts and low-abundance host
genes, producing apparent classifier AUCs of `0.68–0.79` from depth alone.

ViralScan controls for library-size confounding in three ways
(`viralscan._internal.scripts.hostresponse`):

1. **Coarsened-exact depth matching (`--depth-match`, enabled by default):**
   matches virus-positive and virus-negative called cells 1:1 on raw host
   library size (`obs["_raw_depth"]`, excluding viral molecules), reducing
   `depth_alone_auc_mean` from `0.68–0.79` to `~0.50` across tested public
   cohorts (pass `--no-depth-match` to disable).
2. **Depth-only and panel-plus-depth baselines:** fits L2-regularized logistic
   regression on $\log(1 + \text{host depth})$ alone (`depth_alone_auc_mean`)
   and on the stability-selected host gene panel combined with host depth
   across identical cross-validation splits.
3. **Donor-disjoint evaluation (`--cv auto` / `--cv group --groups COL`):**
   detects an unambiguous donor or subject column when available and holds out
   entire donors across 5 folds, selecting highly variable genes (HVGs) and
   fitting feature scaling strictly within each training fold.

## Common-outcome E-values with Wald 95% CIs

For each stability-selected host gene, ViralScan fits a logistic regression
model for viral positivity adjusted for host depth and mitochondrial transcript
fraction (`%mito`), writes the results to `<virus>_depth_diagnostics.csv`, and
computes VanderWeele and Ding (2017) E-values quantifying the minimum strength
of association an unmeasured confounder would require to explain away the
observed adjusted odds ratio $\mathrm{OR}$.

Because 1:1 depth matching fixes outcome prevalence in the matched sample at
$\pi = 0.50$ (a **common outcome** for which $\mathrm{OR}$ substantially
overstates the risk ratio $\mathrm{RR}$), ViralScan applies the square-root
conversion whenever $0.15 < \pi < 0.85$:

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
closest to $1$ (assigning `1.0` whenever the interval spans $1$, which caps the
fragility classification at `"fragile"`). Descriptive reference categories are
`< 1.5` (`"fragile"`), `1.5–3.0` (`"moderate"`), and `≥ 3.0` (`"robust"`).

## Competitive read-level scoring & splice verification

`viralscan evidence run` extracts the raw reads supporting a candidate call and
realigns them **competitively** using `minimap2` against a combined FASTA
containing both the target viral genome (`--viral-fasta`) and the full host
genome (`--host-fasta`):

- **Per-molecule verdict (`molecule_verdicts.tsv.gz`):** for each corrected
  cell barcode and UMI (`(CB, UMI)`), ViralScan compares the best primary
  alignment score (`AS`) on viral contigs ($S_V$) against that on host contigs
  ($S_H$), classifying the molecule as `virus_best` ($S_V > S_H + \delta$),
  `host_best` ($S_H > S_V + \delta$), `tie` ($|S_V - S_H| \le \delta$), or
  `unaligned`.
- **Bulk paired-end verification (`viralscan bulk --evidence`):** extracts
  kallisto-pseudoaligned viral fragments as synchronized mate pairs (`samtools
  collate` followed by `samtools fastq -1/-2`), sums per-mate `AS` scores
  within each fragment, and classifies each virus as `supported`,
  `host_dominated`, `ambiguous`, `weak`, `no_reads`, or `contig_missing`.
- **Canonical splice junctions (`--splice`):** realigns member reads of
  `counted_virus_best` molecules to the viral genome using `minimap2 -ax
  splice:sr`. A junction contributes to `spliced_molecules` only when its
  dinucleotide motif is canonical (`GT-AG`, `GC-AG`, `AT-AC`) or matches an
  annotated intron exactly; non-canonical junctions are retained and reported
  separately in `junctions.tsv` and `splice_summary.tsv`.
