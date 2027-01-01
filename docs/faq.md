# Frequently Asked Questions

Symptom-first troubleshooting and methodological answers for common ViralScan
questions. For guided workflows, see [Run ViralScan](quickstart.md) and
[Results](results.md); for exact file and column definitions, consult the
[Output reference](output_reference.md).

<div class="vs-jump-row">
<a href="#installation">Installation</a>
<a href="#running-viralscan">Running ViralScan</a>
<a href="#results">Results &amp; denominators</a>
<a href="#reference-panel">Reference panel</a>
<a href="#reducing-false-positives">False positives &amp; host control</a>
<a href="#development">Development</a>
</div>

## Installation

### Why do I get an error about `connection_pool` when installing with pip?

`snakemake` depends transitively on `connection_pool`, which fails to build
under recent versions of `setuptools`. To avoid this build failure, install
`snakemake` and `kb-python` with conda first, then install ViralScan with pip:

```bash
conda install -c conda-forge -c bioconda snakemake kb-python
pip install ViralScan
```

A standard `pip install ViralScan` no longer installs `snakemake`; this
lightweight installation supports `build ref`, `evidence`, `check run`, and
`check env --profile pip`. To include Python workflow dependencies, install the
`full` extra (`pip install "viralscan[full]"`). Native alignment and counting
tools (`kb`, `kallisto`, `bustools`, and `STAR`) must always be installed
through conda, with Python 3.11 on `linux-64` as the supported full-workflow
platform.

Alternatively, create a complete environment from the provided
`environment.yml`:

```bash
conda env create -f environment.yml
```

---

## Running ViralScan

### My run exits with "no reads pseudoaligned" — what does that mean?

`kb count` reported that no sequencing reads aligned to the reference index.
Common causes include:

- The reference index was built for a different host organism than the sample.
- The sequencing chemistry flag (`-x`) does not match the library (for example,
  `10xv2` specified for a `10xv3` library).
- One or both FASTQ files are empty or corrupted.
- Read 1 (`R1`) and Read 2 (`R2`) files are swapped.

Inspect available chemistries and the first few reads of each file:

```bash
kb --list | less
zcat sample_R1.fastq.gz | head
zcat sample_R2.fastq.gz | head
```

For a direct test, run the barcode-whitelist preflight check to measure the
fraction of R1 barcodes matching a given chemistry whitelist:

```bash
viralscan check whitelist --r1 sample_R1.fastq.gz -w whitelist.txt -x 10xv3
```

A low match rate confirms a chemistry or whitelist mismatch—the most common
cause of a silently empty count matrix (for example, a GEM-X 5′ library
mislabeled as `10xv3`). Test alternative `-x` values until the match rate is
high.

Cell Ranger–style whitelists containing a `-1` (or `-2`, and so on) GEM-group
suffix are matched on the bare barcode sequence, matching the behavior of the
main workflow rather than triggering a false chemistry mismatch. Explicit
`-x bc:umi:seq` geometries are accepted by `--host-filter`, `--read-filter`,
`--auto-evidence`, and `check whitelist` only when the barcode begins at base 0
of R1 (file 0) and is followed immediately by the UMI
(`0,0,16:0,16,28:1,0,0`). Any other explicit geometry halts the run with an
error because those steps read barcodes and UMIs from the start of R1 and would
otherwise ignore custom offsets or file indices; named technologies and
standard `kb count` runs are unaffected.

Before quantification begins, `viralscan run` automatically checks chemistry
compatibility by reading the first 100,000 R1 reads of each sample, scoring
barcodes against `kb` on-lists (and any user-supplied `-w` whitelist), and
inferring the UMI length from the start of the template-switching
oligonucleotide (TSO, 5′) or poly-T (3′) adapter. When `-x` is omitted,
ViralScan adopts the detected chemistry. R1 reads longer than barcode plus UMI
are permitted—for example, a 28-cycle R1 on 10x v2 leaves 2 trailing bases
ignored by `kb` and recorded as `trailing_bases`—whereas an R1 shorter than
barcode plus UMI, or an adapter position that contradicts the on-list UMI
length, stops the run. Execution also stops if:

- reads match no single supported chemistry (such as GEM-X 5′ without its Cell
  Ranger on-list, which `kb` does not bundle);
- samples within one run disagree in chemistry; or
- an explicit `-x` flag contradicts the observed reads (such as running a 10x
  v2 library with `-x 10xv3`).

Passing `--force-technology` overrides these stops and proceeds with your
specified `-x` while still logging the diagnostic output under
`chemistry_detection` in `run_manifest.json`. Because Drop-seq lacks a barcode
on-list, ViralScan infers Drop-seq when no 10x on-list matches and R1 length is
20 bp. If reads pseudoaligned successfully yet the viral count matrix remains
empty, inspect the cell-calling denominator next (see [Results](results.md)).

### Can I process multiple samples in one run?

Yes. Pass comma-separated paths to `--r1` and `--r2`:

```bash
viralscan run -t t2g.txt -i index.idx -o output/ --strand auto \
  --r1 A_R1.fastq.gz,B_R1.fastq.gz \
  --r2 A_R2.fastq.gz,B_R2.fastq.gz
```

ViralScan writes a separate output directory for each sample under `output/`
(for example, `output/A/` and `output/B/`).

### The UMAP step takes a very long time. Can I skip it?

Yes. Omit `--umap` (disabled by default); viral detection and report generation
run without it.

---

## Results

### What does `viral_neighbor_enrichment` measure?

This permutation test evaluates whether cells with candidate viral molecule
support are over-represented among one another's nearest neighbors in
host-transcriptome space. The neighborhood graph is constructed strictly from
host genes (host size factors, PCA, and k-nearest neighbors) rather than from
the visualization UMAP, which force-includes viral genes to keep them visible;
testing labels derived from viral counts inside an embedding shaped by those
same counts is circular and produced `p < 0.05` in 15 of 15 runs with random
labels.

A small p-value indicates that viral-support cells cluster in
host-transcriptome space more tightly than expected under label permutation,
but it does not distinguish true infection from ambient RNA, viral uptake, or
doublets. Because the null distribution is not yet fully calibrated—producing
`p < 0.05` in 4 of 15 runs on pure-noise host profiles—interpret this metric
strictly as a descriptive diagnostic. When fewer than two highly variable host
genes are present, ViralScan skips the test and annotates the output
accordingly.

### How is `pct_infected_barcodes` calculated? Why are there two infection percentages?

```
pct_infected_barcodes   = candidate-support barcodes / ALL barcodes             × 100
pct_infected_called     = candidate-support cells / CALLED cells               × 100
pct_infected_comparable = candidate-support cells / CALLED cells clearing the host floor × 100
```

These column names are retained for schema compatibility and represent
candidate viral support rather than proof of biological infection; a nonzero
viral molecule count alone does not establish infection. Because
`pct_infected_barcodes` is diluted by empty droplets, `summary.txt` and
`report.html` (including the summary badge) lead with `pct_infected_called`.
Under two-step host pre-subtraction (`--host-filter starsolo`), the kallisto
matrix retains only barcodes with non-host reads, which would artificially
inflate `pct_infected_barcodes` to 100 % and `viral_molecules_per_10k_est` to
10,000 for any detected virus; both fields are therefore written as `NA` with
an explanation in `denominator_note`, and you should use `pct_infected_called`
or `pct_infected_comparable` instead.

With `--cell-calling auto`, ViralScan uses an external Cell Ranger or STARsolo
barcode list when supplied and runs EmptyDrops otherwise. Knee-based calling is
available only when explicitly requested, with no silent fallback, and serves
strictly as a sensitivity check rather than a source of reported estimates: on
real libraries, the knee estimator hits the 10-molecule floor and calls empty
droplets as cells, inflating all `*_called` denominators.

EmptyDrops always calls cells on the host transcriptome alone, never on viral
reads. In combined-reference mode, viral columns are excluded before EmptyDrops
runs (the `total` column of `emptydrops_cells.tsv` records host UMIs); because
host gene columns depend on the reference D-list, updating the D-list shifted
cell calls on HPV16 raft libraries (exact shift magnitude not registered),
whereas two-step STARsolo `GeneFull` matrices and external barcode lists are
unaffected. If the viral gene partition is missing, if the Virus Identity table
does not cover every matrix column, or if the index contains only viral genes
(leaving no host transcriptome), the run stops rather than calling cells across
all columns; for virus-only indexes, use two-step mode
(`--host-filter starsolo`) or supply `--called-cells-file`. EmptyDrops uses
`--emptydrops-seed` for reproducibility: because the frozen
`seeds.cell_calling` value (`20260727002`) exceeds R's 32-bit integer maximum,
`emptydrops.R` reduces it modulo `2147483647` (seeds within R's integer range
are used unchanged), and the run receipt records both `seed` and
`effective_seed`.

In two-step runs (`--host-filter starsolo`), EmptyDrops operates on
`intermediate/host_filtered/star_tmp/Solo.out/GeneFull/raw`, retaining cells
with zero surviving viral reads; a missing or incomplete matrix halts the run
rather than falling back to exon-only `Gene/raw` or virus-only `kb` matrices.
To override EmptyDrops, supply an external barcode list with
`--called-cells-file` alongside `--cell-calling auto` or `external`. The
complete external list defines the called-cell denominator even for cells
absent from the viral matrix: `results/host_called_cells.tsv` records that full
universe, `results/called_cells.tsv` records its intersection with the viral
matrix, and `results/cell_calling_input.json` records which matrix or list was
used.

The `--detection-threshold` setting (default 1) applies to a virus's molecule
total summed across all of its genes and across **called cells**, rather than
to individual genes or empty droplets. A virus is marked detected when at least
`--detection-min-cells` (default 1) called cells meet the infected-cell
criterion and called cells collectively contain at least
`--detection-threshold` (default 1) viral molecules. An individual cell counts
as infected for a virus when its summed allocated molecules reach
`--infected-min-molecules` (default 2.0); cells with lower nonzero support are
recorded as `infected_subthreshold_cells` rather than discarded. Viruses
observed only in the all-barcode screen remain in `viral_summary.tsv` as
candidates (`detected` = False) together with their `background_molecules`.

Because `pct_infected_called` divides by the called cells of the current run,
applying host pre-subtraction moves the denominator by shifting called-cell
counts and viral molecule counts by different factors—so infection prevalence
can increase even as viral molecule counts fall. To permit depth-matched
comparisons, `pct_infected_comparable` restricts both numerator and
denominator to called cells meeting an absolute floor of 200 host UMIs
(excluding viral columns) and is left blank (unavailable, not zero) whenever
host depth cannot be determined, including virus-only matrices and external
barcode overrides without a host matrix. Cross-arm comparisons should always
apply the same frozen reference cell set across all arms.

For guidance on interpreting these metrics, see [Results](results.md); for
exact field definitions, see the [Output reference](output_reference.md).

### ViralScan found nothing. Is there really nothing there?

**Absence of a reported virus does not by itself establish true absence—which
is why every run writes `results/sensitivity.tsv` and reports the detection
limit in `summary.txt`.** Three factors determine whether a virus present in
the library is reported, and only the first can be estimated internally from a
run:

1. **Sequencing depth.** Because observed molecules follow a thinned Poisson
   process, the abundance detectable with 95 % probability is approximately
   **3 expected observed molecules** (`2.996 / capture` true molecules once a
   capture probability applies, or 5.991 at capture 0.5). <!-- viralscan-claim:lod95-poisson-depth-floor status=validated_v3 --> A
   typical 10x library quantifies 5–20 M molecules, yielding an LOD95 of roughly
   0.001–0.006 estimated viral molecules per 10k host molecules. Depth is
   therefore rarely the limiting constraint.

2. **k-mer capture.** Pseudoalignment requires an *exact* 31-mer match. Under
   the substitution-only heuristic (exact, i.i.d. substitutions), a 90 bp
   fragment is captured with probability 0.25 at 10 % sequence divergence,
   0.063 at 15 % divergence, and 0.013 at 20 % divergence. <!-- viralscan-claim:capture-cliff-substitution-model status=validated_v3 --> Recall
   on real sequencing reads can be even lower. **Capture probability typically
   governs false negatives**, yet it is invisible in a count matrix.

3. **Multimapping allocation survival.** The default
   `host-conservative-em-cell-af` method assigns zero viral weight to molecules
   whose equivalence class is compatible with both host and viral transcripts.

Check `informative_negative` in `results/sensitivity.tsv`. Under ViralScan
1.0's default per-cell gate (`infected_min_molecules = 2.0`),
**`informative_negative` is always `false`**, and default runs do **not**
certify viral absence: `lod95_is_floor` is `true`, `negative_blockers` includes
`lod95-is-floor`, and `lod95_per_10k` represents only a pooled-library Poisson
depth floor over called-cell host molecules.

That pooled LOD95 counts molecules anywhere across called cells, whereas
calling a virus requires at least `--detection-min-cells` called cells that
each reach `--infected-min-molecules` molecules (default `2.0`). Whenever
either threshold exceeds 1, a virus present at the pooled depth floor is not
guaranteed a 95 % detection probability. `informative_negative` can become
`true` only if you relax the gate to 1 molecule in 1 cell **and** provide a
receipt-verified `exact_sequence` positive control (`capture_lo` and
`capture_hi` report the exact 95 % Clopper–Pearson confidence interval for
`capture`). Otherwise, inspect candidate reads directly against the target
genome with `viralscan evidence run` ([Results](results.md)).

As a concrete example, the bundled 20-genome Torque teno virus (TTV) panel
covers only a small fraction of the 31-mer space spanned by the 2,042 human
anellovirus genomes originally measured (one duplicate has since been removed,
leaving 2,041), and most of those genomes share *zero* 31-mers with the bundled
panel (single measurement; exact overlap proportions not registered). A
negative TTV call from that default panel therefore does not rule out
anelloviruses in the sample. Rebuilding with
`viralscan build ref --anellovirus` expands coverage across the full human
anellovirus sequence space at a 1.21x index size increase (6 MB).

### My `hostresponse` model AUC is high — is the host-response signal real?

Inspect `depth_alone_auc_mean` in `hostresponse_metrics.csv` first. Because the
default `counts >= threshold` candidate-support label **correlates strongly
with sequencing depth** (more deeply sequenced cells carry more viral and more
host molecules), a high model AUC can reflect library-size confounding rather
than a biological host response. When `depth_alone_auc_mean` approaches the
full model AUC, treat the headline performance as depth-confounded.

ViralScan provides three controls and diagnostics for measured depth imbalance:

- `--label cpm`: defines a prevalence-matched label from estimated viral
  molecules divided by estimated total molecules.
- `--depth-match`: constructs a coarsened-exact sequencing-depth-matched
  case–control cohort (enabled by default; pass `--no-depth-match` to analyze
  an unmatched cohort).
- Per-gene **E-values** in `<virus>_depth_diagnostics.csv`, computed
  automatically with mitochondrial fraction (`%mito`) controlled by default.
  When cohort outcome prevalence falls in `(0.15, 0.85)` (always true under
  default `--depth-match`, where prevalence is 50%), ViralScan applies
  VanderWeele and Ding's common-outcome approximation (`RR ≈ sqrt(OR)`) instead
  of equating `adj_OR` with `RR`, reporting both the point `E_value` (`< 1.5`
  fragile, `1.5–3.0` moderate, `≥ 3.0` robust) and `E_value_ci` (evaluated at
  the 95% Wald confidence limit closest to 1). Because these genes undergo
  stability selection on the same labels, treat E-values as descriptive
  sensitivity diagnostics rather than causal evidence.

None of these adjustments guarantees the elimination of all depth, technical,
or biological confounding; always inspect cohort balance alongside the
depth-only baseline. See the [CLI reference](cli_reference.md) for flag
specifications.

### Can I compare candidate reads against prespecified viral alternatives?

Yes. Pass `--competitor-fasta alternatives.fa --competitor-manifest references.tsv`
to `viralscan evidence run` alongside `--viral-fasta`, `--host-fasta`, and
optionally `--blast`. The manifest TSV must list every target, host, and
competitor FASTA record exactly once using the required columns `reference_id`,
`source_role`, `class`, `virus_key`, `reporting_group`, `accession`,
`display_name`, `sequence_sha256`, `source`, and `relationship`. Valid values
are `target`, `host`, or `competitor` for `source_role`, and `target`,
`same_reporting_group`, `related_virus`, `host`, or `decoy` for `class`. Target
accessions and reporting keys must match the completed run's identity table;
`sequence_sha256` hashes uppercase DNA IUPAC sequences with whitespace stripped
(gzipped and wrapped FASTA files are supported), and identical sequences
assigned contradictory classes fail validation.

Competitor mode validates all inputs before read replay and requires an empty
output directory. Because a binary host-versus-virus verdict is undefined when
multiple viral alternatives compete, `molecule_verdicts.tsv.gz` and
`molecule_verdict_summary.tsv` are omitted, and the manifest records
`competition.molecule_verdict = "not_produced_in_competitor_mode"`. Reference
classes are preserved across FASTA/BAM identifiers, quality-control metrics,
coverage tracks, and plots. When `--blast` is enabled, ViralScan retains every
sampled query—including no-hit queries and failed searches—along with all
top-scoring and tied subjects (exact top-bitscore ties, tie delta fixed at
`0.0`). Although the subject cap covers every database record, BLAST remains a
heuristic search; raw hits and exact sampled query identifiers are retained for
audit.

`competitor_summary.tsv` reports BLAST fractions over sampled reads while
listing total, sampled, and unsampled corrected `(CB, UMI)` candidate molecule
counts separately; it neither classifies an entire molecule from a single read
nor extrapolates sampled fractions across all molecules. Omitting BLAST leaves
BLAST fractions unassessed, and failed searches leave them unavailable.
`molecule_competition.tsv` separately records primary `(CB, UMI, reference)`
representatives and emitted secondary candidate classes; because `minimap2`
limits secondary alignments, a single emitted primary alignment cannot
establish specificity. These competition diagnostics neither suppress ViralScan
calls nor prove biological infection. Without competitor inputs, the standard
host-versus-virus workflow retains its existing reference identifiers and
output tables (see the [Output reference](output_reference.md) for full file
and field specifications).

### How do I evaluate host response across donors or samples?

To hold out entire biological groups during cross-validation, pass
`--cv group --groups donor_id` to `viralscan rerun hostresponse` (which
performs 5-fold group cross-validation). Under the default `--cv auto`,
specifying `--groups COL` behaves identically to `--cv group --groups COL`;
when `--groups` is omitted, ViralScan automatically selects a single `.obs`
metadata column whose name contains `donor`, `sample`, `subject`, `patient`, or
`individual` (provided it has more than one unique value and fewer values than
cells) and logs the chosen column. If no matching column exists, or if multiple
columns match, ViralScan avoids guessing, runs cell-level cross-validation, and
emits a donor-leakage warning. If group cross-validation cannot proceed on an
auto-selected column (for example, owing to too few groups, missing values, or
no virus with usable positive groups), ViralScan falls back to cell-level
cross-validation with a warning and records the reason under `cv_auto_fallback`
in `hostresponse_manifest.json`. By contrast, explicit `--cv group` (or
`--cv auto` with `--groups`) fails cleanly rather than falling back to balanced
cell holdouts, whereas legacy `--cv cell` ignores `--groups` (with a warning)
and allows cells from the same donor to appear in both training and held-out
folds. The grouping column may reside in either the host or viral H5AD; if
normalized host `X` contains `uns["log1p"]`, group cross-validation requires
raw counts in `layers["counts"]`. Fold assignments, group support, and metrics
are written alongside a manifest recording input, software, and artefact
hashes.

Pass `--cell-type-column cell_type` to benchmark gene-expression models against
depth-only, cell-type-only, and combined baselines on identical cohorts and
folds. Group cross-validation learns highly variable genes (HVGs), feature
scaling, and cell-type indicators strictly within each training fold, assigning
zero indicator values to cell types unseen during training. Whole-cohort
stability selection frequencies (uncalibrated because the regularization
parameter `C` is fixed rather than scaled with sample size, allowing noise
genes to exceed the `0.6` threshold when hundreds of positives are present;
ViralScan warns above 300 positives), differential p-values, and E-values
remain cell-wise descriptive analyses, as does the legacy cell-mode
panel-plus-depth comparison.

Combine `--cell-types T_cells,B_cells` with `--cell-type-column` to evaluate
selected cell-type strata independently, each with its own class and group
support checks, output directory, and status record. The headline group-CV AUC
averages folds equally within each random seed and then averages seeds equally,
weighting cells equally within each fold; equal-group AUC is also reported,
with single-class groups marked not estimable. Repeated cross-validation folds
are not independent biological replicates.

An optional permutation null can be run on `viralscan rerun hostresponse` using
`--permutations`, `--permutation-unit` (`cell_within_block` or `group`), and
`--permutation-block`, which exchange cell labels within blocks or whole label
vectors across equally sized groups in sorted barcode order. These schemes
represent explicit exchangeability assumptions rather than properties inferred
from the grouping variable. Every replicate refits the full evaluation
pipeline, including label-dependent cohort selection and feature learning, and
retains failed replicates; any failed replicate renders the empirical p-value
not estimable. For a complete null distribution of `N` replicates, the
empirical p-value is `(1 + count(null AUC >= observed AUC)) / (1 + N)`. No
permutations run by default.

### What units is `viral_molecules_per_10k_est` in?

This metric is expressed in corrected viral molecules per 10,000 corrected
total molecules (not raw reads):
`viral_molecules_total_est / molecules_total_est × 10 000`. Under two-step host
pre-subtraction (`--host-filter starsolo`), it is reported as `NA` (see
`denominator_note`). For interpretation and formal definitions, see
[Results](results.md) and the [Output reference](output_reference.md).

### Can we tell whether EBV is latent or lytic? Can we do this for other viruses?

**Yes, as a second analytical layer covering ten viruses—though not by
comparing total gene counts, and latency classification is complete only for
EBV and KSHV.**

Enable this layer with `--gene-programs`, which writes
`results/gene_program_summary.tsv` and `results/gene_program_cells.tsv` (one
row per called cell and virus detected in layer 1). Programme calls require at
least `--program-min-breadth` distinct **non-overlapping ORF groups** (overlap
groups) rather than raw gene counts, because latent and lytic herpesvirus open
reading frames (ORFs) frequently share exonic sequence; summing gene totals
produces an uninformative ratio even in a latently infected cell line. Primary
calls rely on uniquely placed molecules, while multimap-allocated counts are
reported alongside them for comparison.

On the bundled EBV lymphoblastoid cell line (LCL) dataset, per-cell
classifications remain directionally consistent across both count layers: no
cell classified as latent on the unique layer switches to productive on the
allocated layer, and the unique layer recovers more latent cells. Reporting
both sets of counts makes any sensitivity difference explicit rather than
assumed.

| `panel_completeness` | Viruses |
|---|---|
| `complete` | EBV, KSHV |
| `partial` | CMV, HSV-1, HSV-2, HHV-6A, HHV-6B, HHV-7, VZV, HPV16 |

For viruses marked `partial`, the latency anchor panel is too sparse to support
an absence claim: `latency_observable_in_rna` is `false`, the `latent` state is
**unreachable by construction**, and cells are classified only as `productive`
or `indeterminate`. The exploratory `reactivating` state is reachable only for
EBV and KSHV. CMV is classified as `partial` for a biological reason:
single-cell HCMV latency transcriptionally mirrors a low-level late-lytic
programme, so marker presence alone cannot separate the two states.

Two interpretive boundaries apply throughout. First, ViralScan is strictly a
transcriptomic assay: a transcriptionally silent HIV provirus, a silent
integrated HPV genome, and an inactive HBV cccDNA pool generate no transcripts
and are therefore **invisible rather than latent**. Second, an `indeterminate`
call is not a negative detection; it indicates that viral transcripts were
detected without any single gene programme meeting the breadth threshold,
reflecting assay breadth rather than a virological classification.

To run layer 2 on an existing ViralScan output, execute
`viralscan rerun programs --run-dir <run root>` (adding `--sample NAME` for
multi-sample runs). Because this layer reads only layer 1 counts and summaries,
results are written under `<run root>/<sample>/posthoc/programs/`. See the
[Output reference](output_reference.md) for all states, columns, and caveats.

---

## Reference panel

### How do I add a virus that is not in the bundled panel?

Pass `--ncbi-accession` to retrieve any RefSeq nucleotide record directly:

```bash
viralscan run --ncbi-accession NC_045512.2 -o output/ --strand auto --r1 R1.fastq.gz --r2 R2.fastq.gz
```

Alternatively, supply custom sequence and annotation files with
`--reference --fasta my_virus.fasta --gtf my_virus.gtf`. See
[Reference panel](reference_panel.md) for custom-reference preparation and GTF
conventions.

### The virus name in the output shows the gene_id prefix (e.g. "HUM_SARS"). How do I get the full name?

Viral gene identifiers are mapped to virus names in two sequential tiers
defined in `src/viralscan/_internal/constants.py` (used by `virus_catalog.py`):

1. `VIRUS_NAME_MAP` — strict prefix matching at underscore or digit boundaries.
   This boundary rule prevents false name collisions, such as
   `EPSTEIN_HHV4_BORF1` matching Orf virus or `BUNYAMW_...` matching La Crosse
   bunyavirus.
2. `VIRUS_GENE_ID_ALIASES` — plain prefix matching consulted **only** when
   tier 1 yields no match. This fallback handles reference schemes that
   concatenate the virus and gene tokens without a delimiter (`Ydvgp129`,
   `TTVgp1`, `HHV1gp00p39`, `HHV5wtgp045`), which tier 1 rejects by design.
   Because tier 2 runs only on unmatched identifiers, it is strictly additive
   and cannot override a tier 1 resolution.

If an identifier matches neither tier, ViralScan outputs the raw gene ID.
Although still visible, unmatched genes are split into one row per gene, which
disrupts `accession_breadth`, sibling cross-mapping, `eve_risk`, and
`artifact_risk` for that virus. Add the prefix to `VIRUS_NAME_MAP` when
underscore-delimited, or to `VIRUS_GENE_ID_ALIASES` when concatenated. Leave
tokens without a confident virus assignment unmapped: a wrong taxonomic label
is more misleading than falling back to the raw identifier.

---

## Reducing false positives

### Why might ViralScan report a virus that isn't really there?

ViralScan relies on kallisto k-mer pseudoalignment, so any 31-mer shared
between a host transcript and a viral genome can route host reads to a viral
feature. Three sequence features account for most false-positive assignments:

- **Endogenous viral elements (EVEs and HERVs):** a minority of the human
  genome (reported in the literature; not independently verified here) consists
  of ancient integrated retroviral sequences that share k-mers with exogenous
  viruses, especially retroviruses.
- **Low-complexity and poly-A tracts:** repetitive sequence motifs generate
  promiscuous k-mers that confound pseudoalignment.
- **Viral homologs of host genes:** several viruses encode proteins with strong
  sequence similarity to host genes (for example, viral IL-10).

The recommended safeguard is competitive mapping against a combined host–virus
reference built with `viralscan build ref`. By default, multimapping uses
`host-conservative-em-cell-af` (`host-conservative` for host–virus classes,
with virus–virus and host–host classes resolved by per-cell
expectation–maximization): whenever a multi-gene equivalence class is
compatible with both host and viral transcripts, all molecule mass is allocated
exclusively to the compatible host genes. This prevents host–virus ambiguity
from generating viral support while preserving diagnostic evidence in
`results/multimap_evidence.tsv`; formal false-positive rates still require
evaluation against a ground-truth panel.

Equal splitting remains available via `--multimap-method equal`. ViralScan
summarizes the full matrix produced by the selected multimapping method and
reports unique, virus–virus ambiguous, and host–virus ambiguous molecule
evidence separately. See [Results](results.md) for mapping-support diagnostics.

---

### Can ViralScan tell me which HPV genotype is present?

Only partially. ViralScan supports determining whether HPV transcripts are
present and contrasting early oncoprotein expression (`E6`/`E7`) against late
capsid expression (`L1`/`L2`, which indicates productive infection).
Per-genotype attribution from `L1` or other late-region reads is not supported,
because `L1` is the most conserved coding region across the genus and its reads
cross-map readily among genotypes. Low-level counts assigned to a secondary HPV
type similarly do not establish co-infection; they most plausibly reflect
cross-mapping from the dominant genotype or library background, and a
cross-mapped count is not an independent transcript count. Finally, because
ViralScan assays RNA, a transcriptionally silent integrated HPV genome is
invisible rather than confirmed absent (see
[Reference panel](reference_panel.md) for panel HPV coverage).

### How far can I trust anellovirus calls?

Treat anellovirus detections as screening leads that require read-level
validation. Because anelloviruses form part of the commensal human virome and
are detectable in most individuals (Kane et al., *Front. Microbiol.*,
doi:10.3389/fmicb.2025.1716110, plasma DNA metagenomics), detection alone
reflects expected background rather than a specific biological finding. Known
technical artefacts affecting this family include poly-G no-signal reads on
two-color sequencing chemistry and poly-A or low-complexity read accumulation
along reference homopolymer tracts. Because no human-sample anellovirus call
from ViralScan has yet been read-validated, run `viralscan evidence run` on the
candidate accession before reporting any detection and consult
[Results](results.md) for alignment checks.

### How do I use host pre-subtraction to reduce false positives?

Host pre-subtraction is an optional conservative filter that aligns reads
against the full host genome **before** viral quantification, discarding
host-aligned fragments and passing only unmapped reads to `kb count`. For
routine host-aware quantification, prefer a combined host–virus reference with
the default `--multimap-method conservative-em`. Reserve host pre-subtraction
for analyses that specifically require removing host-aligned reads prior to
viral counting; the trade-offs among combined indexing, host pre-subtraction,
and genome D-list masking are summarized in
{ref}`Reference panel → Host control and reference strategies <host-control>`.

ViralScan supports one exact-fragment host pre-subtraction aligner via
`--host-filter`:

| Aligner | Flag value | What it does |
|---|---|---|
| STARsolo | `starsolo` | Full genome alignment; unmapped reads collected from STAR's `--outReadsUnmapped Fastx` output |

**STARsolo host subtraction**

This mode requires a STAR genome index. Build one once if it is not already
available:

```bash
# Build STAR genome index (human GRCh38 example; needs ~30 GB RAM, ~30 min)
STAR --runMode genomeGenerate \
     --genomeDir /path/to/star_hg38/ \
     --genomeFastaFiles GRCh38.primary_assembly.genome.fa \
     --sjdbGTFfile gencode.v44.primary_assembly.annotation.gtf \
     --runThreadN 16
```

Then pass the index to ViralScan:

```bash
viralscan run \
  -t t2g.txt -i index.idx -o output/ --strand auto \
  --r1 R1.fastq.gz --r2 R2.fastq.gz \
  --host-filter starsolo \
  --host-index /path/to/star_hg38/
```

**Workflow behavior**

1. A Snakemake rule (`host_filter`) executes prior to `kb_count`.
2. Filtered FASTQ files are written to
   `{output}/{sample}/intermediate/host_filtered/` and consumed automatically
   by `kb_count` without modifying the original input files.
3. Read-pair synchronization is verified before and after filtering. Retained
   read identifiers are recorded in `fragment_lineage.tsv.gz`, with aggregate
   filtering counts in `host_filter_audit.tsv`.

When `--host-filter` is omitted, no host pre-subtraction is performed.

### Which option should I choose?

For most 10x Genomics experiments, begin with a combined host–virus reference
and the default `host-conservative-em-cell-af` multimapping method. Enable
STARsolo host pre-subtraction only when its irreversible removal of ambiguous
fragments is acceptable for your study design. The empirical comparison across
strategies—including genome D-list masking—and its methodological limitations
are detailed in
{ref}`Reference panel → Host control and reference strategies <host-control>`.

### What does each reference strategy lose?

Each host-control strategy entails distinct trade-offs. A combined host–virus
reference preserves host–virus ambiguity so it can be allocated conservatively
and audited; two-step host pre-subtraction irreversibly discards
host-homologous and ambiguous fragments before viral quantification, alters the
called-cell set, and eliminates visibility into lost ambiguity; genome D-list
masking removes only exact k-mer matches and therefore misses divergent host
sequences. All three trade-offs and the single measured three-arm comparison
are presented in
{ref}`Reference panel → Host control and reference strategies <host-control>`.
Earlier pre-v3 side-by-side comparisons are historical and do not constitute
current ViralScan performance claims.

---

## Development

### How do I run the test suite?

```bash
PYTHONPATH=src python -m pytest tests/ -v
```

Tests requiring network access are selected with the `network` marker:

```bash
PYTHONPATH=src python -m pytest tests/ -v -m network
```

### How do I contribute?

1. Fork the repository on GitHub.
2. Create a feature branch.
3. Make your changes following the conventions in `CONTRIBUTING.md`.
4. Run `ruff check . && ruff format . && pytest tests/`.
5. Open a pull request against `main`.

See the [release policy](release_policy.md) for project governance and the
[API reference](api.md) for the public Python interface.
