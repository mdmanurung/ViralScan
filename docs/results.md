# Results

After `viralscan check run --run-dir output/` reports `"ok": true`, open
`output/<sample>/report.html` for a run-level overview, followed by
`results/viral_summary_core.tsv` and `results/sensitivity.tsv`
([recommended reading order](quickstart.md#what-to-open-first)). The first half
of this guide defines the core output tables, measurement units, and cell
denominators; the second half outlines five verification checks to distinguish
technically valid runs from biologically interpretable candidate calls. Exact
column definitions appear in the [Output reference](output_reference.md). All
`results/` paths below are relative to `output/<sample>/`.

```{topic} Related tutorials:

- {doc}`/vignettes/cell_calling_denominators` — called-cell vs all-barcode denominators and `--cell-calling external`
- {doc}`/vignettes/multimapping_correction` — how `conservative-em` allocates ambiguous molecules
- {doc}`/vignettes/specificity_true_negative` — evaluating true-negative specificity and whitelist preflight
```

## Which file answers which question

| Question | File | Key fields to inspect |
|---|---|---|
| Which viruses passed detection? | `results/viral_summary_core.tsv` (12 columns; full table in `results/viral_summary.tsv`) | `virus_name`, `viral_molecules_total_est`, `infected_called_cells`, `n_called_cells`, `pct_infected_called`, `detected` |
| Which cells carry viral support? | `results/per_cell_viral.tsv` | `barcode`, `virus_name`, `viral_molecules_total_est`, `viral_fraction`, `is_called_cell` |
| Which barcodes form the per-cell denominator? | `results/called_cells.tsv` | `barcode` (one row per called cell) |
| Can a negative result be interpreted? | `results/sensitivity.tsv` | `virus_name`, `observed_molecules`, `detected`, `capture`, `lod95_molecules`, `informative_negative`, `negative_blockers` |
| What is summarized in the HTML report? | `report.html` | Run metadata, QC summary, per-virus detection table, multimapping evidence, histograms |
| Which inputs and settings produced this run? | `run_manifest.json`, `run_complete.json` | Options, input hashes, software identity, completion marker, artifact hashes |
| Which reference index and annotations were used? | `results/reference_provenance.json` | Index, `t2g`, GTF, technology, multimapping settings, viral accessions |

`report.html` is self-contained and opens offline; rows with `detected = false`
are excluded from its viral overlays. `summary.txt` provides the same per-virus
counts and summaries in plain text and labels candidates that fail the
called-cell gate as `CANDIDATE ONLY`.

## Units: molecules, not reads

ViralScan quantifies corrected **(cell barcode, UMI) molecules** rather than
raw reads. PCR and sequencing duplicates of the same molecule are collapsed
before counting; the BUS `count` column records raw read multiplicity for
auditing only.

`viral_molecules_total_est` sums two disjoint components:

- **Unique support**: molecules whose compatible gene set contains a single
  gene.
- **Allocated ambiguous support**: molecules compatible with multiple genes and
  apportioned by the chosen multimapping method. Because this quantity is a
  model estimate, its value changes if the allocation method changes.

In the count matrix, `counts_unique` and `counts_ambiguous_allocated` are
disjoint layers that sum to `adata.X`. `viral_molecules_per_10k_est` equals
`viral_molecules_total_est / molecules_total_est × 10 000`, using corrected
molecule estimates for both terms; in a two-step (`--host-filter starsolo`) run,
this field is `NA` and `denominator_note` records the reason.

### When the EM allocation stops at the iteration limit

Under an expectation-maximization (EM) multimapping method, a per-cell model
can reach the `100`-iteration limit before meeting the convergence tolerance
(`1e-4`). ViralScan uses the final iterate, yielding valid counts that have not
reached the target tolerance, and logs the number of non-converged cell models
as a `Warning:` line in `summary.txt` and in the run log. Earlier runs with a
stricter `1e-6` tolerance reached the iteration limit on 2,510 of 192,901 EBV
cell models; setting the default tolerance to `1e-4` matched `1e-6` to 0.000000
called-cell L1 error across EBV, HSV-1, and HHV-6B while eliminating
non-convergence warnings.

## `detected` is a configured threshold result

A row with `detected = true` met both run-level criteria configured for the
analysis:

- at least `--detection-min-cells` called cells exceed the per-cell viral
  molecule threshold (default 1), **and**
- called cells contain at least `--detection-threshold` viral molecules in
  total (default 1).

A cell crosses the per-cell positivity threshold when its summed allocated
viral molecules reach `--infected-min-molecules` (default 2.0). Cells with
subthreshold viral support are retained in `infected_subthreshold_cells` rather
than discarded.

A row with `detected = false` is *candidate only*: the virus had signal across
all barcodes but missed the called-cell gate. Neither outcome is definitive on
its own: `detected = false` does not establish viral absence, and
`detected = true` provides candidate evidence rather than confirmed infection.

## Denominators: all barcodes versus called cells

| Field | Numerator / denominator | Intended use |
|---|---|---|
| `pct_infected_barcodes` | Positive barcodes over **all barcodes** | Broad screening view; diluted by empty droplets |
| `pct_infected_called` | Positive called cells over `n_called_cells` | Within-run per-cell candidate-support rate |
| `pct_infected_comparable` | Positive cells in the comparable set over called barcodes meeting an absolute host-UMI floor (200 host molecules) | Comparisons across runs using different host-filtering strategies |

`pct_infected_called` uses the called-cell set of *that specific run*. In a
two-step host-subtraction run, cell calling occurs after host filtering, which
shifts the denominator: host filtering can alter called-cell counts and viral
molecule counts by different factors. Do not compare `pct_infected_called`
across host-filtering strategies.

`pct_infected_comparable` fixes a denominator that host filtering does not
shift. Its denominator, numerator, and percentage remain **blank (unavailable),
never zero**, when no cell meets the 200-molecule host-depth floor, when host
depth is unavailable, or when the run uses a virus-only matrix or external cell
list without a host matrix. Cross-arm comparisons should evaluate every arm on
the same frozen reference cell set.

None of these fields establishes biological infection; column names containing
`infected` are retained for schema compatibility.

## Reading one row

The values below are **illustrative**, not from an actual dataset.

| virus_name | viral_molecules_total_est | infected_called_cells | n_called_cells | pct_infected_called | background_molecules | detected |
|---|---:|---:|---:|---:|---:|---|
| Epstein-Barr virus | 412.0 | 37 | 9,850 | 0.38 | 19.5 | true |
| Human herpesvirus 6B | 6.0 | 0 | 9,850 | 0.00 | 6.0 | false |

In the first row, 412 estimated viral molecules are observed overall, with 37
of 9,850 called cells (0.38%) meeting the per-cell positivity threshold and
19.5 molecules falling outside the called-cell set. Because the candidate meets
both configured thresholds, `detected` is `true`.

In the second row, all 6 estimated viral molecules occur in barcodes outside
the called-cell set (`background_molecules = 6.0`), and no called cell meets
the positivity threshold. This candidate fails the called-cell gate. Although
such a distribution is consistent with ambient RNA, barcode swapping, or empty
droplets, it does not demonstrate viral absence.

For each candidate row you plan to interpret:

1. Filter on `detected` to separate rows passing the configured gate from
   subthreshold candidates.
2. Inspect `n_called_cells` and `background_molecules` before interpreting any
   percentage.
3. Review `role`, `reference_risk_flags`, `artifact_risk`, and
   `sibling_crossmap_note`; these fields annotate risk and never filter calls.
4. Check `host_homology_status`; `not_measured` does not imply zero homology.
5. Complete the five verification checks below before drawing biological
   conclusions.

## The AnnData file

For downstream analysis, load the corrected matrix via `open_run` or directly from disk:

```python
from viralscan import open_run

run = open_run("output")
adata = run.adata()
print(adata)
```

Or read the H5AD file directly at
`output/sample/intermediate/kb-python/counts_unfiltered/adata_multimap.h5ad`.

`adata.X` stores the complete count matrix for the selected multimapping method.
`obs` contains per-cell metadata, and `layers` retains the underlying count
components, including `counts_unique`, `counts_ambiguous_allocated`, alternative
allocation layers, and host–virus ambiguity diagnostics. Every layer and column
is documented in the [Output reference](output_reference.md).

An empty field anywhere in ViralScan output indicates that the measurement was
unavailable—never that its value was zero or free of artifacts. Examples include
`pct_infected_comparable` when host sequencing depth cannot be established,
`capture` when no positive control covers the row, and anellovirus alignment
columns when that branch did not run. Report empty fields explicitly as
unavailable.

## Bulk RNA-seq results (`viralscan bulk`, experimental)

Bulk RNA-seq runs (`run_manifest.json` with `modality: "bulk"`,
`arm_status: "experimental"`) quantify unconstrained fragment-level kallisto
abundances (`est_counts`, `tpm`, `rpm`, without host-conservative multimap
masking) aggregated to the virus level via `VirusIdentityTable`, without cell
barcodes or AnnData matrices. Each sample directory contains `report.html`,
`summary.txt`, `results/viral_summary.tsv`, `results/viral_summary_core.tsv`,
`results/viral_genes.tsv`, `results/sensitivity.tsv` (reporting a
gate-consistent fragment-level Poisson `lod95_rpm` floor with `lod95_is_floor`,
set to `NA` on virus-only indices, with `informative_negative` always `false`),
and `results/virus_identity.tsv`; the run root writes `combined_summary.tsv`.

A virus row is marked `detected = true` when three provisional thresholds are
met: `est_counts` reaches `--min-counts` (default 10.0), expressed viral genes
(`est_counts >= 1.0`, excluding fractional EM estimates below one count) reach
`--min-genes` (default 1), and viral RPM reaches `--min-rpm` (default 0.5,
which scales with sequencing depth to suppress sub-0.5-RPM host-homologous
background in libraries exceeding 100 M read pairs). None of these thresholds
has been validated against held-out bulk ground truth
(`defaults_status: "provisional"`).

When `--evidence` is enabled, ViralScan performs two-stage competitive
`minimap2` alignment for each detected virus against the target viral contigs
and the read-only `--host-fasta`. This populates `evidence_virus_best`,
`evidence_host_best`, `evidence_tie`, `evidence_virus_best_frac`,
`evidence_coverage_breadth`, `evidence_mean_depth`, and `evidence_status`
(`supported`, `host_dominated`, `ambiguous`, `weak`, `no_reads`, or
`contig_missing`), and writes `viral_reads.bam`, `fragment_verdicts.tsv`,
`coverage.tsv`, `alignment_qc.tsv`, and `interpretation_flags.tsv` under
`<sample>/posthoc/evidence/<virus>/`.

## Assess a candidate: five checks

A `detected` row represents a candidate call, not a confirmed infection. Work
through these five checks in order; each identifies the relevant artifacts,
what they can and cannot establish, and the next action. No universal breadth,
sequence-identity, or molecule cutoff separates genuine infection from technical
artifact, and ViralScan's evidence tiers are rule-based categories rather than
calibrated probabilities.

### 1. Run integrity

**Artifacts.** `viralscan check run --run-dir output/` and its JSON report;
`output/run_complete.json`; `output/run_manifest.json`;
`results/reference_provenance.json`.

Validation verifies the manifest schema, run fingerprint, input file hashes,
completion marker, recorded artifact hashes, and count invariants in the H5AD
file. Absence of `run_complete.json` indicates an interrupted or in-progress
run. Inspect these manifest fields before relying on any count:

- `software_identity`: package content digest and, in a source checkout, Git
  commit and working-tree cleanliness status.
- `input_fingerprints` / `input_paths`: exact byte digests and paths for input
  FASTQs, index, `t2g`, GTF, and external cell lists.
- `options`: configured thresholds and allocation methods for the run.
- `defaults_status`: set to `provisional` regardless of the package version
  string because the default settings, including the multimapping method, have
  not yet been validated against a planted-truth panel. Counts produced under
  provisional defaults should be interpreted accordingly; this field becomes
  `final` once planted-truth validation is completed and the defaults are
  approved.
- `chemistry_sanity`: post-count library diagnostics, including failed or
  unavailable checks.
- `reference_catalogue` / `catalogue_drift`: whether the packaged virus catalog
  still matches the index build. Drift raises a warning rather than an error.

**Next action.** Resolve any validation error before interpreting outputs:
restore the original inputs, rebuild the reference, or run into a fresh output
directory. Passing validation confirms technical integrity only; it does not
establish that the reference covers the virus of interest or that a call
reflects true infection.

### 2. Cell support

**Artifacts.** `results/called_cells.tsv`, `results/viral_summary.tsv`
(`n_called_cells`, `infected_called_cells`, `pct_infected_called`,
`background_molecules`), `results/chemistry_sanity.json`, and (for two-step
runs) `results/cell_calling_input.json`.

The called-cell list defines the per-cell denominator. Molecules assigned to
barcodes outside this set are recorded as `background_molecules` and never
count toward the detection gate. Background signal is consistent with ambient
RNA, barcode swapping, or empty droplets, which a single run cannot
disambiguate. Confirm that the cell-calling mode matches the experimental
design:

- `--cell-calling auto` uses an external list when `--called-cells-file` is
  provided and otherwise runs EmptyDrops on the host transcriptome alone, never
  on viral counts. `external` requires a supplied cell list.
- `knee` is intended for sensitivity exploration only. On real single-cell
  libraries it typically falls back to the 10-molecule floor and classifies
  empty droplets as cells, making its denominators unreportable.
- `none` evaluates all barcodes and is restricted to deliberate synthetic or
  toy datasets; do not use it to bypass failed cell calling.
- Two-step runs require the complete STARsolo `GeneFull/raw` host matrix for
  EmptyDrops. A missing or incomplete host matrix raises an error; the
  virus-only matrix cannot substitute for it.
- An external cell list defines the full denominator, including cells absent
  from the viral matrix. `results/host_called_cells.tsv` records that complete
  universe, whereas `results/called_cells.tsv` records its intersection with
  the viral matrix.

Verify library chemistry before interpreting an empty or background-only
result. `viralscan check whitelist` reports the barcode–whitelist match rate,
and the main workflow infers chemistry from the first 100,000 R1 reads,
halting if reads match no single chemistry, if samples within a run disagree,
or if an explicit `--technology` flag contradicts the sequencing data.
Post-count chemistry checks are logged in `results/chemistry_sanity.json` as
advisory diagnostics.

**Next action.** If the denominator is incorrect, supply the proper external
cell list or chemistry setting and re-run. If viral signal appears solely in
`background_molecules`, treat the row as an unconfirmed candidate and proceed
to checks 3 through 5. The
[cell-calling and denominators](vignettes/cell_calling_denominators.ipynb)
notebook walks through a valid external cell list and a mismatched-list failure
on synthetic data.

### 3. Mapping support

**Artifacts.** `results/viral_summary.tsv` (`host_viral_ambig_fraction`,
`accession_breadth`, `sibling_crossmap_note`, `host_homology_status`,
`host_homology_max_identity`, `artifact_risk`, `role`, `reference_risk_flags`),
`results/multimap_evidence.tsv`, and the H5AD count layers.

Distinguish unambiguous support from model-allocated counts:

- **Unique support** reflects molecules mapping unambiguously to one gene.
- **Allocated ambiguous support** is a model estimate. On a combined host +
  virus reference, the default `host-conservative-em-cell-af` method assigns
  mixed host–virus molecule weight exclusively to compatible host genes,
  excluding it from primary viral counts. `host_viral_ambig_fraction` reports
  the proportion of viral signal that was host–virus ambiguous.
- `accession_breadth` gives the fraction of indexed genes for a virus with at
  least one supporting molecule. Endogenous-element artifacts typically
  concentrate at one or two loci, whereas genuine infection spans multiple
  genes. Note that this metric measures gene-level breadth rather than
  nucleotide genome coverage.
- `sibling_crossmap_note` flags closely related viruses capable of exchanging
  molecules (for example, HHV-6A/6B or EBV types 1 and 2). A weaker sibling is
  flagged when its unique molecules (`molecules_unique`) are at least 50-fold
  lower than those of the dominant sibling, or equal zero while carrying
  allocated molecules; the note also reports allocated totals. Multimapping
  allocation alone cannot identify which sibling virus is present.
- `host_homology_status` indicates whether the viral reference genomes were
  screened against the host genome; `not_measured` does **not** mean zero
  homology. Maximum identity and coverage fields are reported as raw
  observations without threshold filtering.
- `artifact_risk` identifies viral families prone to low-complexity read
  artifacts (currently Anelloviridae only). Like `role` and
  `reference_risk_flags`, this field qualifies interpretation without
  suppressing calls: low-complexity reads can coexist with genuine infection.

**Next action.** For high-priority candidates, compare allocation methods
explicitly with
`viralscan rerun multimap --run-dir output/ -o output_equal/ --multimap-method equal`
and inspect target reads under check 4. If incomplete reference representation
explains the pattern, rebuild with the host genome or the extended anellovirus
panel (see [Reference panel](reference_panel.md)). The
[multimapping correction](vignettes/multimapping_correction.ipynb) notebook
illustrates a host–virus ambiguity case on synthetic data.

### 4. Read inspection

The [read-level evidence guide](read_level_evidence.md) details each output
below and explains how to interpret the coverage map, the igv.js read browser,
and `strand_qc.tsv`.

**Artifacts.** Output directory produced by `viralscan evidence run`. This
command requires a completed run, an exact viral target, and—for competitive
alignment—both the viral and host FASTA files. Competitive alignment requires
`minimap2` and `samtools` on `PATH`; `--blast` additionally requires BLAST+
(`blastn`, `makeblastdb`):

```bash
viralscan evidence run \
  --run-dir output/ \
  --viral-fasta EBV.fa \
  --host-fasta GRCh38.fa \
  --virus EBV \
  --blast --read-start-profile --cell-tags
# writes output/sample/posthoc/evidence/EBV/; add --sample NAME when the run has several samples
```

`--viral-fasta` requires `--host-fasta` so that alignment and BLAST evaluate
target reads competitively against host sequence rather than in isolation.
`--virus` accepts an exact accession, registered alias, or canonical detected
call; substring matching is disallowed. Reusing a non-empty evidence directory
requires a matching `evidence_manifest.json`; specify a fresh output directory
for earlier outputs.

These outputs trace the corrected molecules supporting a call:

- `read_lineage.tsv.gz`: read-level provenance recording exact read ID, cell
  barcode (`CB`), corrected UMI (`UB`), equivalence class, compatible genes,
  ambiguity class, assigned weight, allocation method, tier, and exclusion
  reason.
- `molecule_verdicts.tsv.gz` / `molecule_verdict_summary.tsv`: one row per
  corrected `(CB, UMI)` molecule with best viral and host alignment scores and
  a verdict (`virus_best`, `host_best`, `tie`, or `unaligned` when no member
  read aligns to either reference). UMI deduplication retains one deterministic
  representative per corrected `(CB, UMI, reference)` molecule.
- `alignment_qc.tsv`, `per_cell_alignment_qc.tsv`, `coverage.*`, and
  competitive BAM files: coverage depth, sequence identity, breadth,
  duplication rate, sequence complexity, host competition, read-start hotspots,
  and per-cell support.
- `interpretation_flags.tsv`: diagnostic annotations for host homology,
  low-complexity sequence, multimapping ambiguity, and read-start hotspots.

The support fraction `S` includes only molecules with a viral alignment.
Counted molecules aligning exclusively to host sequence (`n_excluded_host_only`)
or failing to align (`n_excluded_unaligned`) are omitted from `S` and reported
separately, although `molecule_verdicts.tsv.gz` labels host-only molecules as
`host_best`.

Each verdict compares scores among alignments emitted by the aligner; it is
neither a posterior probability nor a formal host-contamination call. Because
candidate search is restricted to emitted alignments, a single primary
alignment cannot establish sequence specificity.

**Next action.** Downgrade confidence in a call when molecules are predominantly
`host_best`, composed of low-complexity or reagent-derived reads, or confined
to a single read-start hotspot. Conversely, `virus_best` verdicts accompanied by
broad gene coverage and high sequence complexity across the read body provide
stronger candidate support, though neither outcome constitutes a clinical
diagnosis. The [QC and read evidence](vignettes/qc_and_read_evidence.ipynb)
notebook walks through this verification workflow on synthetic data.

### 5. Conclusion limits

`detected`, `detection_source`, `claim_scope`, and alignment verdicts represent
rule-based evidence tiers rather than calibrated probabilities. A call tagged
`claim_scope = screening_only` (the default for Anelloviridae) supports
screening-level reporting only, never confirmed infection or sensitivity claims.

Passing technical validation and configured detection thresholds does not prove
cellular infection. Candidate viral counts can arise from ambient RNA, barcode
swapping, cell doublets, cellular uptake of infected material, or host sequence
homology. ViralScan does not call doublets, and a single library
cannot quantify cross-sample barcode swapping; the cross-run helper
`scripts/swap_check.py` (available in a source checkout only) performs a
screening check, and without a pooling manifest barcode swapping remains
`not_assessed`.

**Interpreting negatives.** Under default settings
(`infected_min_molecules = 2.0`), ViralScan 1.0 does **not** certify viral
absence: `lod95_is_floor` is `true` and `informative_negative` is always
`false`. Inspect `results/sensitivity.tsv` before reporting a negative result:

- `lod95_per_10k` reports a **pooled-library Poisson depth floor** over
  called-cell host molecules rather than a per-cell detection limit whenever
  `infected_min_molecules > 1` or `detection_min_cells > 1`.
  `informative_negative` is `true` only when the virus is undetected, depth is
  sufficient, a verified `exact_sequence` positive control covers that row,
  **and** `lod95_is_floor` is `false` (`infected_min_molecules = 1`,
  `detection_min_cells = 1`). `negative_blockers` enumerates every unmet
  requirement, and `capture_lo` and `capture_hi` provide the exact 95%
  confidence interval for `capture`.
- `capture` is quantified solely from a valid positive control whose scope
  covers the target row. Without one, `capture` remains blank and
  `capture_status` records the reason; the depth-only floor in `lod95_per_10k`
  does not measure capture efficiency.
- Reference choice governs sensitivity. Because the bundled 20-genome
  Anelloviridae panel shares minimal 31-mer space with the broader human
  anellovirus diversity, a negative result from that panel does not exclude
  anellovirus presence; build with `--anellovirus` when anellovirus sensitivity
  is required.

When explicitly overriding the per-cell rule to 1 molecule in 1 cell with a
receipt-verified positive control introduced at known abundance, supply
`--positive-control-gene`, `--positive-control-molecules`,
`--positive-control-scope exact_sequence`, `--positive-control-virus-key`,
`--positive-control-receipt`, and `--require-positive-control`. The recovered
fraction defines the capture estimate and applies strictly to the named target.
See the FAQ entry
[ViralScan found nothing](faq.md#viralscan-found-nothing-is-there-really-nothing-there)
for the underlying depth, capture, and allocation formulas.

**Virus- and chemistry-specific limits.** Report these constraints alongside
any candidate call:

- **Anelloviridae**: commensal human virome members are common background;
  verify any reported accession with `viralscan evidence run`.
- **HPV**: transcript presence and the E6/E7-versus-L1/L2 expression contrast
  are supported, whereas genotype attribution from L1 or other late-region
  reads is not, because conserved L1 sequences cross-map across genotypes.
- **Viral latency**: because ViralScan analyzes RNA transcripts,
  transcriptionally silent proviruses, silent integrated HPV genomes, and
  untranscribed HBV cccDNA pools generate no reads and remain undetectable;
  absence of viral RNA therefore cannot distinguish transcriptional latency
  from absence of viral DNA.
- **10x 5′ chemistry**: 5′ libraries require `reverse` or `unstranded` strand
  settings; quantifying a 5′ library as forward-stranded discards most reads.

**Permitted and unsupported statements**

| Statement | Supported when |
|---|---|
| "This run produced candidate viral molecule support in N called cells." | Validation passed and the denominator matches the experimental design |
| "The candidate passed the configured detection gate." | `detected = true` in this run |
| "Reads supporting this target align better to the viral reference than to the host genome and show high sequence complexity." | `viralscan evidence run` was executed with host and viral FASTAs and supports this |
| "The virus was absent." | Rarely from a single run; requires an informative negative with measured capture efficiency |
| "These cells are infected." | Never from ViralScan alone; requires orthogonal experimental confirmation |

Record which verification checks were performed, the reference digest, the run
fingerprint, and any unavailable fields reported as unavailable, and state the
result as candidate evidence rather than confirmed infection.
