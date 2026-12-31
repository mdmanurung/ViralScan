# Frequently Asked Questions

Troubleshooting answers, symptom first. For the guided path use
[Run ViralScan](quickstart.md) and [Results](results.md); exact file and field
definitions are in the [Output reference](output_reference.md).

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

`snakemake` has a transitive dependency (`connection_pool`) that fails to build
with recent versions of setuptools. Install `snakemake` and `kb-python` via conda
first, then `pip install ViralScan`:

```bash
conda install -c conda-forge -c bioconda snakemake kb-python
pip install ViralScan
```

A plain `pip install ViralScan` no longer pulls in `snakemake` (pip tier:
`build ref`, `evidence`, `check run`, `check env --profile pip`). The workflow
dependencies live in the `full` extra, `pip install "viralscan[full]"`; `kb`,
`kallisto`, `bustools` and `STAR` always come from conda. Python 3.11 on
`linux-64` is the supported full-workflow platform.

Or use the provided `environment.yml`:

```bash
conda env create -f environment.yml
```

---

## Running ViralScan

### My run exits with "no reads pseudoaligned" — what does that mean?

`kb count` reported that none of the sequencing reads aligned to the reference.
Common causes:

- The reference was built for a different organism than the sample.
- The technology flag (`-x`) is wrong (e.g. `10xv2` vs `10xv3`).
- The FASTQ files are corrupted or empty.
- The sample files are swapped (R1 ↔ R2).

Useful checks:

```bash
kb --list | less
zcat sample_R1.fastq.gz | head
zcat sample_R2.fastq.gz | head
```

A fast, direct check is the built-in whitelist preflight, which reports the
fraction of R1 barcodes that match the whitelist for a given chemistry:

```bash
viralscan check whitelist --r1 sample_R1.fastq.gz -w whitelist.txt -x 10xv3
```

A low match rate confirms a chemistry/whitelist mismatch — the single most common
cause of a silent all-empty matrix (e.g. a GEM-X 5′ library mislabeled `10xv3`).
Try other `-x` values until the match rate is high.

A Cell Ranger-style whitelist with a `-1` (or `-2`, ...) GEM-group suffix is matched on the
bare barcode, as the main run does, so it is not reported as a wrong chemistry. Explicit
`-x bc:umi:seq` geometries are only accepted by `--host-filter`, `--read-filter` and
`--auto-evidence` (and by this check) when the barcode starts at R1 base 0 on file 0 and
the UMI follows it directly (`0,0,16:0,16,28:1,0,0`); anything else stops the run with an
error, because those paths read the barcode and UMI from the first bases of R1 and would
ignore the offset or file index. Named technologies and plain `kb count` are unaffected.

Since 2026-10-03 (PLAN `DEF-02`) the main run checks this itself before
anything is counted. It reads the first 100k R1 reads of each sample, scores
them against kb's on-lists (and your `-w` list), and reads the UMI length from
where the TSO (5′) or poly-T (3′) starts. Without `-x` it uses the detected
chemistry. An R1 longer than barcode + UMI is fine (a 28-cycle R1 on 10x v2 leaves 2
bases that kb ignores); the report lists them as `trailing_bases`. An adapter that
contradicts the on-list's UMI length, or an R1 shorter than barcode + UMI, stops the run. It stops the run when:
- the reads fit no single chemistry (for example GEM-X 5′ without its Cell
  Ranger on-list, which kb does not ship);
- samples in one run disagree;
- an explicit `-x` contradicts the reads (a 10x v2 library run as `-x 10xv3`).

`--force-technology` runs with your `-x` anyway; the detection is still logged
and saved in `run_manifest.json` under `chemistry_detection`. Drop-seq has no
on-list, so it is inferred when no 10x list matches and R1 is 20 bp.

If the matrix is all empty but reads aligned, the denominator is the next thing
to check; see [Results](results.md).

### Can I process multiple samples in one run?

Yes — provide comma-separated paths to `--r1` and `--r2`:

```bash
viralscan run -t t2g.txt -i index.idx -o output/ --strand auto \
  --r1 A_R1.fastq.gz,B_R1.fastq.gz \
  --r2 A_R2.fastq.gz,B_R2.fastq.gz
```

This creates separate run directories under `output/`, for example
`output/A/` and `output/B/`.

### The UMAP step takes a very long time. Can I skip it?

Yes — omit `--umap` (it is off by default). The detection and reporting steps run
without it.

---

## Results

### What does `viral_neighbor_enrichment` measure?

It is a permutation test that asks: are cells with candidate viral molecule support over-represented
among each other's nearest neighbours in a host-transcriptome space? That space is a viral-free
graph (host genes only, host size factors, PCA, kNN), not the UMAP: the UMAP figure force-includes
the viral genes so they stay visible, and testing clustering of labels derived from viral counts
inside an embedding built from those same counts is circular (audit P5-01; random labels gave
p < 0.05 in 15/15 runs). A low p-value indicates host-transcriptome clustering of the labelled cells
beyond what shuffling the labels gives. It does not distinguish infection from ambient RNA, uptake
or doublets, and the null is not yet calibrated (on pure-noise host cells the viral-free test still
gave p < 0.05 in 4 of 15 runs; PLAN `AUD3-02-OPEN`), so treat it as descriptive. With fewer than two
highly variable host genes the test is skipped and the annotation says so.

### How is `pct_infected_barcodes` calculated? Why are there two infection percentages?

```
pct_infected_barcodes   = candidate-support barcodes / ALL barcodes             × 100
pct_infected_called     = candidate-support cells / CALLED cells               × 100
pct_infected_comparable = candidate-support cells / CALLED cells clearing the host floor × 100
```

The field names are retained for schema compatibility; they do not establish
biological infection. The all-barcode value is diluted by empty droplets, so it is
secondary: `summary.txt` and `report.html` lead with `pct_infected_called` (the report
badge uses it too). **Two-step caveat:** with `--host-filter starsolo` the kallisto
matrix holds only barcodes with a non-host read, so `pct_infected_barcodes` (and
`viral_molecules_per_10k_est`) would have a host-filtered denominator and read 100 % /
10,000 for any virus present. They are written as NA in that mode, with the reason in
the `denominator_note` column; use `pct_infected_called` or `pct_infected_comparable`. In v3,
`cell_calling=auto` uses an external
CellRanger/STARsolo list when supplied and otherwise runs EmptyDrops. Knee
calling is available only when explicitly requested; there is no silent
fallback. It is a sensitivity-only check, not a source of reported numbers: on
real libraries its estimator lands at the 10-molecule floor and calls empty
droplets as cells, inflating the `*_called` denominators. A nonzero viral molecule is candidate evidence, not by itself proof
of infection.

EmptyDrops always calls cells on the host transcriptome, never on viral reads. In combined
mode it sees the host gene columns of the kb matrix (viral columns are dropped before the
call; the `total` column of `emptydrops_cells.tsv` is host UMIs). Those columns depend on the
reference's D-list (`cat42b` to `cat42d` moved calls on the HPV16 rafts, `REF-06`; size of the shift not registered);
the two-step STARsolo `GeneFull` matrix and an external list do not. If the viral gene
partition is missing, or the Virus Identity table does not list every matrix column, the run
stops instead of calling cells on every column. A virus-only index (every column viral) always
stops too: it has no host transcriptome, so use two-step mode (`--host-filter starsolo`) or
`--called-cells-file`. The seed is `--emptydrops-seed` (the frozen `seeds.cell_calling`
20260727002 is larger than R's integer range, so `emptydrops.R` reduces it modulo 2147483647;
seeds inside R's range are used unchanged, and the receipt records `seed` and `effective_seed`).

For two-step runs (`--host-filter starsolo`), EmptyDrops uses
`intermediate/host_filtered/star_tmp/Solo.out/GeneFull/raw`, including cells with no surviving
viral reads. A missing or incomplete matrix is an error; the exon-only `Gene/raw`
matrix and the virus-only `kb` matrix do not replace it. Supply an external list
with `--called-cells-file` and `--cell-calling auto` or `external` to override
EmptyDrops. The full external list sets the called-cell denominator, even for
cells absent from the viral matrix. `results/host_called_cells.tsv` records that
universe; `results/called_cells.tsv` records its intersection with the viral
matrix. `results/cell_calling_input.json` records the matrix or list used.

`--detection-threshold` (default 1) applies to the virus's molecules summed over
all its genes and over the **called cells**, not to each gene and not to empty
droplets. A virus is detected when at least `--detection-min-cells` (default 1)
called cells are infected and the called cells hold at least
`--detection-threshold` (default 1) of its molecules in total. A cell is
infected for a virus when its summed allocated molecules reach
`--infected-min-molecules` (default 2.0); weaker cells are counted as
`infected_subthreshold_cells`, not dropped. Viruses seen only in the all-barcode
screen stay in `viral_summary.tsv` as candidates (`detected` = False) with their
`background_molecules`.

`pct_infected_called` divides by the called cells of *this run*. When host
pre-subtraction is used, cell calling runs after it, so the denominator moves. Host filtering changes
the number of called cells and the number of viral molecules by different
factors, so prevalence can rise while viral molecules fall. That is why
`pct_infected_comparable` exists: it uses an absolute host-UMI floor (200 host
molecules), counts only called cells clearing that floor in both numerator and
denominator, excludes viral columns, and is blank (unavailable, not zero) when
host depth cannot be established, including virus-only matrices and external
overrides without a host matrix. Cross-arm comparisons should use the same frozen
reference cell set for every arm.

[Results](results.md) explains how to read these fields; the
[Output reference](output_reference.md) gives their exact definitions.

### ViralScan found nothing. Is there really nothing there?

**Usually you cannot tell from the output alone — which is why every run writes
`results/sensitivity.tsv` and states the limit in `summary.txt`.** Three separate
terms decide whether a virus that *is* present gets reported, and only the first
is measurable from inside a run:

1. **Depth.** Molecules arrive as a thinning Poisson process, so the abundance
   resolved with 95 % probability is about **3 expected observed molecules**
   (`2.996 / capture` true molecules once a capture term applies: 5.991 at
   capture 0.5). <!-- viralscan-claim:lod95-poisson-depth-floor status=validated_v3 --> A routine 10x run
   quantifies 5–20 M molecules, giving an LOD95 of roughly 0.001–0.006 estimated
   viral molecules per 10k host molecules. Depth is almost never the binding
   constraint.

2. **k-mer capture.** Pseudoalignment needs an *exact* 31-mer match. A 90 bp
   fragment at 15 % divergence is captured with probability 0.063 under the
   substitution-only heuristic (exact, i.i.d. substitutions); at 10 %, 0.25; at
   20 %, 0.013. <!-- viralscan-claim:capture-cliff-substitution-model status=validated_v3 --> Real recall can be lower. **Capture is the term that decides
   your negative**, and it does not appear anywhere in a count matrix.

3. **Allocation survival.** The default `host-conservative-em-cell-af` multimap method
   credits host–virus-ambiguous molecules *zero* to the virus.

Read `informative_negative` in `results/sensitivity.tsv`. Under ViralScan 1.0's
default gate (`infected_min_molecules = 2.0`), **`informative_negative` is always
`false`**, and default 1.0 runs do **not** certify negative absence: `lod95_is_floor`
is `true`, `negative_blockers` includes `lod95-is-floor`, and `lod95_per_10k` is
reported purely as a pooled-library Poisson depth floor over called-cell host
molecules.

The LOD95 above counts molecules anywhere in called cells, whereas a call needs
`--detection-min-cells` called cells that each hold `--infected-min-molecules`
molecules (default `2.0`). Whenever either setting exceeds 1, a virus at the
pooled floor is not guaranteed the stated 95 % probability of being reported.
Only if you explicitly relax the gate to 1 molecule in 1 cell **and** supply a
receipt-verified `exact_sequence` positive control can `informative_negative`
become `true` (`capture_lo` and `capture_hi` give the exact 95 % Clopper-Pearson
interval of `capture`). Otherwise, align candidate reads to the target directly
with `viralscan evidence run` ([Results](results.md)).

A concrete reference case: the bundled 20-genome Torque teno virus panel shares
only a small part of the 31-mer space of the 2,042 real human anellovirus genomes (the
panel as measured; one duplicate has since been dropped, leaving 2,041), and
most of those genomes share *zero* 31-mers with it (single measurement, exact shares not registered). A TTV negative from that
panel is not a statement about the sample. Build with
`viralscan build ref --anellovirus` and the panel captures the whole anellovirus
sequence space (1.21x index inflation, 6 MB).

### My `hostresponse` model AUC is high — is the host-response signal real?

Check `depth_alone_auc_mean` in `hostresponse_metrics.csv` first. The default
`counts >= threshold` candidate-support label **tracks sequencing depth** (deeper
cells carry more viral *and* more host counts), so a high model AUC can be a
library-size artifact rather than biology. If `depth_alone_auc_mean` is close to
the model AUC, treat the headline as depth-confounded.

To reduce and diagnose measured depth imbalance:

- `--label cpm` — a prevalence-matched label based on the viral molecule estimate
  divided by the total molecule estimate;
- `--depth-match` — a coarsened-exact depth-matched case/control cohort (enabled by default; pass `--no-depth-match` for an unmatched cohort);
- per-gene **E-values** in `<virus>_depth_diagnostics.csv`, reported automatically
  with `%mito` controlled by default. When cohort outcome prevalence is in `(0.15, 0.85)`
  (always true under default `--depth-match`, where prevalence is 50%), ViralScan
  applies VanderWeele & Ding's common-outcome conversion (`RR ≈ sqrt(OR)`) instead
  of treating `adj_OR` as `RR`, and reports both the point `E_value` (`< 1.5`
  fragile, `1.5–3.0` moderate, `≥ 3.0` robust) and `E_value_ci` (evaluated at the
  95% Wald CI limit closest to 1). Because these genes were stability-selected on
  the same labels, treat E-values as descriptive sensitivity diagnostics rather
  than causal proof.

None of these controls proves that all depth, technical, or biological
confounding has been removed. Inspect cohort balance and the depth-only baseline.
The [CLI reference](cli_reference.md) documents the flags.

### Can I compare candidate reads against prespecified viral alternatives?

Add `--competitor-fasta alternatives.fa --competitor-manifest references.tsv`
to `viralscan evidence run` together with `--viral-fasta`, `--host-fasta`, and
optionally `--blast`. The TSV covers every target, host and alternative FASTA
record exactly once. Its required columns are `reference_id`, `source_role`,
`class`, `virus_key`, `reporting_group`, `accession`, `display_name`,
`sequence_sha256`, `source`, and `relationship`. Source roles are `target`,
`host`, or `competitor`; classes are `target`, `same_reporting_group`,
`related_virus`, `host`, or `decoy`. Target accessions/reporting keys must agree
with the completed run's identity table. Sequence hashes cover uppercase DNA
IUPAC letters with whitespace removed; gzip inputs and wrapped sequences are
supported. Identical sequences assigned contradictory classes fail validation.

This mode validates inputs before replay and requires an empty output directory.
Because a two-sided host-versus-virus verdict is undefined here,
`molecule_verdicts.tsv.gz` and `molecule_verdict_summary.tsv` are not written, and
the manifest records
`competition.molecule_verdict = "not_produced_in_competitor_mode"`.
It keeps each reference's class in FASTA/BAM identifiers, QC, coverage and plots.
BLAST retains every sampled query, including no hits and failed searches, and all
best/tied subjects (exact top-bitscore ties, tie delta fixed at `0.0`). The subject cap covers every database record, while BLAST remains
a heuristic alignment search; raw hits and exact sampled query IDs are retained
for audit.

`competitor_summary.tsv` reports BLAST fractions over sampled reads, with total,
sampled and unsampled corrected `(CB, UMI)` candidate molecule counts separately.
It does not classify a molecule from one selected read or extrapolate sampled
fractions to all molecules. Missing BLAST is not assessed; failed searches leave
fractions unavailable. `molecule_competition.tsv` separately records primary
`(CB, UMI, reference)` representatives and emitted secondary candidate classes.
Minimap2's secondary output is limited, so one emitted primary alignment cannot
prove specificity. These diagnostics do not suppress ViralScan calls or establish
infection. Without competitor inputs, the corrected legacy HOST/VIRUS workflow
continues to use its existing reference identifiers and tables. The
[Output reference](output_reference.md) lists every competition file and field.

### How do I evaluate host response across donors or samples?

For an evaluation that holds out whole biological groups, add
`--cv group --groups donor_id` to `viralscan rerun hostresponse` (uses 5-fold group CV).
The default is `--cv auto`: with `--groups COL` it is exactly `--cv group --groups COL`; without
`--groups` it uses the one obs column whose name contains donor/sample/subject/patient/individual
(and has more than one value but fewer than one per cell), logging which column it chose. With no such
column, or with several (it never guesses), it runs cell-level CV and logs a donor-leakage warning.
If group CV cannot run on an auto-selected column (too few groups, missing values, no virus with
usable positive groups), it falls back to cell-level CV with a warning and records the reason as
`cv_auto_fallback` in `hostresponse_manifest.json`. `--cv cell` is the explicit legacy mode:
`--groups` is then ignored (with a warning) and held-out cells share donors with training cells,
so donor leakage is possible.
The metadata column can be in the host or viral h5ad. Explicit `--cv group` (or `--cv auto` with
`--groups`) fails explicitly when valid folds cannot be built; it never falls back to the
repeated balanced cell holdouts. Normalized host `X` with `uns["log1p"]` needs a raw
`layers["counts"]` matrix for group CV. Fold membership, support and metrics are
saved beside a manifest containing input, software and artifact hashes.

Add `--cell-type-column cell_type` to compare expression with depth, cell-type
and combined baselines on the same cohorts and folds. The group evaluation
learns HVGs, scaling and cell-type categories in each training fold; unseen test
categories have zero indicator values. Whole-cohort
selection frequency (uncalibrated: C is fixed and not scaled with n, so with hundreds of
positives noise genes pass the selection-frequency threshold of `0.6`; ViralScan warns above 300 positives), differential p-values and E-values remain cell-wise descriptive
analyses. The legacy cell-mode panel-plus-depth result also uses whole-cohort
panel selection and must be treated as descriptive.

Use `--cell-types T_cells,B_cells` with `--cell-type-column` to run those strata
separately. Each stratum has its own class/group support checks, output directory
and status row. Group-CV headline AUC averages folds equally within each seed,
then seeds equally; cells within a fold contribute equally. Equal-group AUC is
also saved, with single-class groups marked not estimable. Repeated folds are not
independent biological replicates.

An optional permutation null is available on `viralscan rerun hostresponse` via
`--permutations`, `--permutation-unit` (`cell_within_block` or `group`), and
`--permutation-block`, exchanging cell labels within blocks or whole label vectors
between equally sized groups in sorted barcode order.
These are declared exchangeability assumptions, not inferences from the grouping column.
Every replicate refits the evaluation, including label-dependent cohort selection and feature
learning. Failed replicates are retained; any failure makes the empirical p-value not
estimable. For a complete null, the p-value is `(1 + count(null AUC >= observed AUC)) / (1 + N)`.
No permutations run by default.

### What units is `viral_molecules_per_10k_est` in?

Corrected molecules per 10,000 corrected molecules, not reads:
`viral_molecules_total_est / molecules_total_est × 10 000`. In a two-step
(`--host-filter starsolo`) run it is NA (see `denominator_note`). Units and
denominators are explained under [Results](results.md); the exact definition is
in the [Output reference](output_reference.md).

### Can we tell whether EBV is latent or lytic? Can we do this for other viruses?

**Yes, as a second layer, for ten viruses — but not by comparing gene totals,
and the result is only complete for EBV and KSHV.**

Run it with `--gene-programs`. It writes `results/gene_program_summary.tsv` and
`results/gene_program_cells.tsv`, one row per called cell and detected virus,
over the viruses the first layer already detected. Programme calls use
`--program-min-breadth` distinct **non-overlapping overlap groups** rather than
a count of genes, because herpesvirus latent and lytic ORFs share exonic
sequence; summing latent and lytic genes gives an uninformative ratio in a
latently infected cell line. Evidence comes from the uniquely-placing molecule
layer, and the multimap-allocated layer is reported alongside it for comparison.

On the bundled EBV LCL run, per-cell calling is directionally consistent between
the two layers: no cell moves from latent on the unique layer to productive on
the allocated layer, and the unique layer recovers more latent cells. The summary
reports both counts, so the sensitivity gain is visible rather than assumed.

| `panel_completeness` | Viruses |
|---|---|
| `complete` | EBV, KSHV |
| `partial` | CMV, HSV-1, HSV-2, HHV-6A, HHV-6B, HHV-7, VZV, HPV16 |

For a `partial` virus the latency anchor set is too thin to support an absence
claim. `latency_observable_in_rna` is `false`, the `latent` state is
**unreachable by construction**, and those rows can read `productive` or
`indeterminate`. `reactivating` (exploratory) is reachable for EBV and KSHV only. CMV is partial for a
different reason: single-cell HCMV latency mirrors a low-level late-lytic
programme, so marker presence cannot separate the states.

Two things it will not tell you. It is a transcriptomic assay throughout: a
silent HIV provirus, a transcriptionally silent integrated HPV genome and the HBV
cccDNA pool produce no reads, so they are **invisible, not latent**. And
`indeterminate` is not a negative — it means the virus was detected but no
programme met its threshold, which is a statement about breadth, not virology.

Already have a run? `viralscan rerun programs --run-dir <run root>` writes its tables under
`<run root>/<sample>/posthoc/programs/` (add `--sample NAME` when the run has several samples),
because layer 2 only reads the counts and layer 1's summary.
The [Output reference](output_reference.md) lists every state, field and caveat.

---

## Reference panel

### How do I add a virus that is not in the bundled panel?

Use `--ncbi-accession` to fetch any RefSeq nucleotide record:

```bash
viralscan run --ncbi-accession NC_045512.2 -o output/ --strand auto --r1 R1.fastq.gz --r2 R2.fastq.gz
```

Or use `--reference --fasta my_virus.fasta --gtf my_virus.gtf` with your own
reference files. The [Reference panel](reference_panel.md) covers custom
references and the GTF conventions.

### The virus name in the output shows the gene_id prefix (e.g. "HUM_SARS"). How do I get the full name?

Viral gene IDs are resolved in two tiers, both in
`src/viralscan/_internal/constants.py` (consumed by `virus_catalog.py`):

1. `VIRUS_NAME_MAP` — underscore/digit-boundary prefix match. This is strict on
   purpose: it is what stops `EPSTEIN_HHV4_BORF1` being read as Orf virus and
   `BUNYAMW_...` as Bunyavirus La Crosse.
2. `VIRUS_GENE_ID_ALIASES` — plain prefix match, consulted **only** when tier 1
   matches nothing. This exists for panel schemes that write the virus token and
   the gene token with no separator (`Ydvgp129`, `TTVgp1`, `HHV1gp00p39`,
   `HHV5wtgp045`), which tier 1 rejects by design. Being consulted second, it is
   strictly additive and can never rename a gene that already resolves.

If your prefix is in neither, the raw gene ID is reported — visible, but split
one row per gene, which also breaks `accession_breadth`, sibling cross-mapping,
`eve_risk` and `artifact_risk` for that virus. Add it to `VIRUS_NAME_MAP` if the
token is underscore-delimited, or to `VIRUS_GENE_ID_ALIASES` if it is
concatenated. A token with no confident virus assignment should be left out on
purpose: a wrong name is worse than the raw-ID fallback.

---

## Reducing false positives

### Why might ViralScan report a virus that isn't really there?

ViralScan uses kallisto pseudo-alignment, which is k-mer based. Any 31-mer shared
between a host transcript and a viral genome will cause host reads to land on the
viral feature. The main culprits are:

- **Endogenous viral elements (EVEs/HERVs)** — a literature-reported minority of the human genome (not cited or verified here) is
  ancient integrated retroviral sequence, which shares k-mers with many exogenous
  viruses (especially retroviruses).
- **Low-complexity / poly-A regions** — repetitive sequences produce shared
  k-mers that confuse pseudo-alignment.
- **Viral homologs of host genes** — some viruses encode genes with strong host
  homology (for example viral IL-10).

The recommended mitigation is a combined host + virus reference built with
`viralscan build ref` (competitive mapping). By default, multimapping uses the
`host-conservative-em-cell-af` method (`host-conservative` for host-virus classes; virus-virus and host-host classes are shared by a per-cell EM): if a multi-gene equivalence class is compatible with
both host and viral genes, its molecule mass is allocated only among the
compatible host genes. This prevents that mixed ambiguity from creating viral
molecule support while preserving diagnostic evidence in
`results/multimap_evidence.tsv`; formal false-positive performance remains a
truth-panel question.

The `equal` method remains available with `--multimap-method equal`. v3 always
uses the complete selected-method matrix for summaries and reports unique,
virus–virus ambiguous, and host–virus ambiguous molecule evidence separately.
See [Results](results.md) for the mapping-support checks.

---

### Can ViralScan tell me which HPV genotype is present?

Only partly. Supported: whether HPV transcripts are present at all, and the
oncogene-versus-capsid contrast (E6/E7 are early-region oncoproteins; L1/L2 are
late-region and indicate productive infection). Not supported: per-genotype
attribution from L1 or other late-region reads, because L1 is the most conserved
coding region in the genus and its reads cross-map between genotypes. Low-level
calls for an off-type HPV are likewise not evidence of that type: they are most
plausibly cross-mapping from the true type or a library noise floor. A
cross-mapped count is not a transcript count. Because ViralScan is
transcriptomic, a transcriptionally silent integrated genome is invisible, not
negative. The [Reference panel](reference_panel.md) explains the panel's HPV
coverage.

### How far can I trust anellovirus calls?

Treat them as screening leads that need read-level validation. Anelloviruses are
a commensal virome detectable in most people (Kane et al., *Front. Microbiol.*,
doi:10.3389/fmicb.2025.1716110, plasma DNA metagenomics), so a detection alone is
expected background rather than a finding. Known artefacts of this reference
family are poly-G no-signal reads on two-colour chemistry, and poly-A or
low-complexity sinks on homopolymer tracts in the reference. No anellovirus call
in a human sample has been read-validated yet. Use `viralscan evidence run` on the
specific accession before reporting one, and read [Results](results.md) for the
alignment checks.

### How do I use host pre-subtraction to reduce false positives?

Host pre-subtraction is an optional advanced filter. It maps reads to the full
host genome **before** viral quantification and discards fragments that align;
the remaining reads are passed to `kb count`. For routine host-aware analysis,
prefer the combined host + virus reference plus the default
`--multimap-method conservative-em`. Use pre-subtraction when you want an extra
conservative filter or need to remove host-aligned reads before viral
quantification. The trade-offs between the combined index, pre-subtraction and
genome D-list masking are documented in one place:
{ref}`Reference panel → Host control and reference strategies <host-control>`.

v3 supports one exact-fragment host filter via `--host-filter`:

| Aligner | Flag value | What it does |
|---|---|---|
| STARsolo | `starsolo` | Full genome alignment; unmapped reads collected from STAR's `--outReadsUnmapped Fastx` output |

**STARsolo host subtraction**

Requires a STAR genome directory. If you do not already have one, build it once:

```bash
# Build STAR genome index (human GRCh38 example; needs ~30 GB RAM, ~30 min)
STAR --runMode genomeGenerate \
     --genomeDir /path/to/star_hg38/ \
     --genomeFastaFiles GRCh38.primary_assembly.genome.fa \
     --sjdbGTFfile gencode.v44.primary_assembly.annotation.gtf \
     --runThreadN 16
```

Then pass it to ViralScan:

```bash
viralscan run \
  -t t2g.txt -i index.idx -o output/ --strand auto \
  --r1 R1.fastq.gz --r2 R2.fastq.gz \
  --host-filter starsolo \
  --host-index /path/to/star_hg38/
```

**What happens internally**

1. A Snakemake rule (`host_filter`) runs before `kb_count`.
2. Filtered FASTQ files are written to `{output}/{sample}/intermediate/host_filtered/`;
   `kb_count` uses them automatically, and the originals are never modified.
3. Pair synchronization is validated before and after filtering. Retained read
   IDs are written to `fragment_lineage.tsv.gz`, with aggregate counts in
   `host_filter_audit.tsv`.

When `--host-filter` is not supplied, no pre-subtraction is performed.

### Which option should I choose?

For most 10x experiments, start with a combined host + virus reference and the
default `host-conservative-em-cell-af` multimapping. Use STARsolo pre-subtraction only when
its irreversible information loss is acceptable. The measured comparison (including genome
D-list masking) and its limits are in
{ref}`Reference panel → Host control and reference strategies <host-control>`.

### What does each reference strategy lose?

The combined reference keeps host–virus ambiguity visible and can allocate it
conservatively; two-step pre-subtraction irreversibly removes host-homologous
and ambiguous fragments before the viral pass, changes the called-cell set, and
cannot report the lost ambiguity; genome D-list masking only removes exact
k-mer matches and therefore misses divergent host sequence. All three trade-offs,
and the one measured three-arm comparison, are documented together in
{ref}`Reference panel → Host control and reference strategies <host-control>`.
Pre-v3 side-by-side comparisons are historical and are not v3 claims.

---

## Development

### How do I run the test suite?

```bash
PYTHONPATH=src python -m pytest tests/ -v
```

Network-dependent tests are gated by the `network` marker:

```bash
PYTHONPATH=src python -m pytest tests/ -v -m network
```

### How do I contribute?

1. Fork the repository on GitHub.
2. Create a feature branch.
3. Make your changes (follow the conventions in `CONTRIBUTING.md`).
4. Run `ruff check . && ruff format . && pytest tests/`.
5. Open a pull request against `main`.

Project policies are in the [release policy](release_policy.md); the Python
API is under [API](api.md).
