# Multimapping, Homology & Read-Level Evidence Outputs

This page defines ViralScan's multimapping evidence tables, reference-level
host-homology loci, ambient-RNA and barcode-swapping diagnostics,
`viralscan evidence run` artifacts, and exploratory QC outputs. See the
[Output reference](../../output_reference.md) for the directory layout and
[Column vocabulary](../../output_reference.md#column-vocabulary).

## Ambient RNA and barcode swapping

Two non-infection mechanisms generate low-level viral signal and require
distinct controls. **Ambient (cell-free) RNA** distributes across all droplets,
so the single-run screen compares called cells against empty droplets within the
same run (reported in the `ambient_*` and `soup_*` columns of
`viral_summary.tsv`). **Barcode or index swapping** transfers a molecule
carrying the donor library's barcode into a recipient library—where that barcode
is usually uncalled—and can therefore be assessed only by comparing libraries
that shared a sequencing pool and barcode whitelist, which cannot be inferred
from a single run. Both diagnostics are strictly descriptive: `detected`,
`pct_infected_*`, and all denominators remain unchanged, and empty-droplet
observations stay separate from called-cell counts. In `interpretation_flags.tsv`
(from `viralscan evidence run`), the `contamination` row reports
`soup_tail_p_cells` in `metric` and the ambient assessment in `basis`, while its
`status` remains `not_assessed` because single runs never measure cross-library
swapping.

### `scripts/swap_check.py` (cross-run, tier 1)

```bash
python scripts/swap_check.py pool_manifest.tsv --out swap_check.tsv
```

Supply a tab-separated `pool_manifest.tsv` with a header row and one row per
**library**. `library_id` and `run_dir` identify each library and its completed
ViralScan run directory (relative paths resolve against the manifest directory).
`pool_id` and `whitelist` are user-defined labels; two libraries are compared
only when both labels match and `library_id` differs. List sequencing lanes or
technical replicates of a single library only once, because shared barcodes
between technical replicates are expected and would otherwise appear as 100%
swapping. Chemistries using random per-library barcodes (such as Drop-seq) lack
a shared whitelist and are ineligible.

```text
library_id	run_dir	pool_id	whitelist
donor_lib	runs/donor_lib/out	flowcell_A_lane1	10x-3M-february-2018
recipient_lib	runs/recipient_lib/out	flowcell_A_lane1	10x-3M-february-2018
neg_lib	runs/neg_lib/out	flowcell_A_lane1	10x-3M-february-2018
```

The output contains one row per ordered `(recipient, donor, virus)` triplet
having at least one uncalled viral barcode in the recipient. Let `S` denote the
recipient's uncalled barcodes carrying the virus, `D` the donor's barcodes
carrying that virus (called or uncalled), and `U` all barcodes observed in the
recipient outside its called-cell set
(`intermediate/kb-python/counts_unfiltered/cells_x_genes.barcodes.txt` minus
`results/called_cells.tsv`, with `-1` suffixes stripped on both sides):

| Column | Description | Kind |
|--------|-------------|------|
| `pool_id`, `whitelist` | Shared manifest labels matching the library pair | observation |
| `recipient_library`, `donor_library` | Ordered library pair evaluated | observation |
| `virus_name` | Curated virus name | observation |
| `n_noncalled_virus_barcodes` | `\|S\|` | observation |
| `n_donor_virus_barcodes` | `\|D\|` | observation |
| `n_noncalled_observed` | `\|U\|` | observation |
| `n_noncalled_in_donor` | `\|U ∩ D\|`, recipient uncalled barcodes eligible to overlap the donor | observation |
| `overlap_with_donor` | `\|S ∩ D\|` | observation |
| `overlap_expected` | `\|S\| × \|U ∩ D\| / \|U\|`, expected overlap under independence | model estimate |
| `overlap_p` | Upper hypergeometric tail probability `P(X ≥ overlap_with_donor)` | model estimate |
| `swap_assessment` | `overlap_above_chance` (`overlap_p` < 0.05), `not_above_chance`, or `not_assessed` (no donor barcode is observed uncalled in the recipient, yielding zero statistical power). Descriptive only; evaluating multiple donors and viruses introduces multiple testing | diagnostic flag |

Overlap exceeding random expectation indicates a shared-origin signature (index
hopping, chimeric reads, carry-over contamination, or technical replicates
entered as distinct libraries) rather than identifying a single physical
mechanism. Absence of overlap among listed donors does not exclude unlisted
libraries. Because `per_cell_viral.tsv` retains only barcodes meeting
`--infected-min-molecules`, lower-abundance swapping is not detected here. A
shared `(CB, UMI)` key test across BUS files (tier 2) is provided via the
pool-scoped tier-2 molecule fingerprint mode below. Without a pool manifest,
barcode swapping remains `not_assessed`.

### Scope limits of ambient and swapping controls

- **Doublets and cellular uptake.** A droplet containing both an infected and an
  uninfected cell—or a cell that phagocytosed or bound viral RNA—carries genuine
  viral transcripts that molecule counts alone cannot distinguish from
  intracellular infection. ViralScan includes no doublet caller, and none of the
  columns above resolves cellular origin; called-cell support constitutes
  candidate evidence rather than proof of infection or replication (which
  requires orthogonal markers such as spliced or lytic transcripts, strand
  specificity, or viral gene-program activity).
- **Uncalibrated thresholds.** The ambient screen relies solely on the
  calibration-free `rho = 1` upper bound and conventional cutoffs (95% upper
  bound, 0.05 tail probability). Neither `rho`, the ambient UMI ceiling, nor any
  hop-rate threshold is empirically estimated or tuned, so these diagnostics
  never gate calls prior to formal calibration on held-out training data.
- **Heterogeneous ambient RNA.** Lysis of infected cells can locally enrich
  nearby droplets, so empty-droplet composition need not mirror ambient RNA
  inside called cells; conversely, in truly infected libraries, ambient RNA
  itself reflects viral presence, so `soup_sufficient` indicates non-separability
  rather than absence.

---


## `multimap_evidence.tsv`

Tab-separated table with one row per indexed viral gene. This additive table
complements `viral_summary.tsv` without altering its schema.

| Column | Description | Kind |
|--------|-------------|------|
| `virus_name` | Curated display name or accession fallback | observation |
| `gene_id` | Viral gene or accession identifier | observation |
| `viral_molecules_unique` | Integer count of molecules resolving exclusively to this viral gene | observation |
| `viral_molecules_ambiguous_allocated` | Fractional ambiguous molecule mass allocated to this gene | model estimate |
| `host_virus_ambiguous_molecules` | Molecules compatible with both host and viral genes | observation |
| `viral_molecules_total_est` | Sum of unique molecules and allocated ambiguous molecule mass | model estimate |
| `viral_molecules_upper_bound` | Unique support plus all viral-compatible ambiguous mass split equally across each molecule's compatible viral genes (including host-shared molecules). Upper-bounds host–virus allocation rather than virus–virus sharing; total compatible molecules per virus are reported as `molecules_compatible` in `viral_summary.tsv` | model estimate |
| `n_unique_viral_cells` | Barcodes carrying unique viral molecules for this gene | observation |
| `n_ambiguous_viral_cells` | Barcodes carrying viral-compatible ambiguous molecules for this gene | observation |
| `multimap_method` | Active allocation method: `equal`, `host-conservative`, `unique-weighted`, `sibling-weighted`, `em-global`, `em-cell`, `em-cell-af`, or `host-conservative-em-cell-af` | observation |
| `evidence_tier` | Molecule-level evidence tier: `candidate_unique`, `candidate_virus_ambiguous`, `candidate_host_virus_ambiguous`, or `not_detected` | evidence tier |
| `locus_id` | Independent genomic locus identifier: genes whose annotated intervals overlap by at least 1 bp on either strand share one locus; empty when `results/viral_loci.tsv` is absent | observation |
| `n_unique_positive_cells_called` | Per-virus count (repeated on each of the virus's rows) of called barcodes carrying ≥1 unique-layer molecule at any gene of the virus (union across genes, not the per-gene maximum) | observation |

The default `multimap_method` is `host-conservative-em-cell-af`, which withholds
host–virus ambiguous mass from viral genes while resolving remaining ambiguous
classes via per-cell expectation-maximization (EM); specify `host-conservative`
for the prior default or `equal` for uniform allocation comparisons. The
`evidence_tier` values reflect molecule-level evidence only: attaining `probable`
requires calibrated read-level evidence and is never assigned from molecule
counts alone. There is no `strong` tier in 1.0.

(evidence-tiers)=
### Probable tier (`viralscan._internal.evidence_tiers`)

The `evidence_tier` column in `multimap_evidence.tsv` never takes the value
`probable`. Assignment of `probable` is implemented in
`viralscan._internal.evidence_tiers`, a standalone pure-Python module (without
file I/O and not yet connected to `detection` or the Snakefile) built against
the frozen `calibration.threshold_search` contract in
`ViralScan-reproducibility/analysis/v3_validation/protocol.yaml`:

- Threshold triples `(distinct supporting molecules per cell, distinct supporting features per sample, exact-fragment support fraction)` are searched strictly over the protocol's 45-point grid loaded by `grid_from_protocol`; off-grid thresholds are rejected.
- A grid point is eligible only if it yields zero `probable` calls across both synthetic host-only negatives and planted host-homology training negatives; among eligible points within one standard error of the highest training F1 score, the most conservative point is selected (ordered by molecule cutoff, feature cutoff, and support fraction).
- If no grid point satisfies eligibility, calibration fails and assigns `no_tier` rather than relaxing constraints.
- Without a supplied calibration object, the tier defaults to `uncalibrated`. Threshold comparisons are inclusive (`>=`), and an unmeasured support fraction never qualifies for a tier. The molecule cutoff applies the same `1e-6` relative tolerance as `infected_masks` (`INFECTED_RELATIVE_TOLERANCE`), so `1.999999` molecules satisfy a cutoff of `2`. `assign_tier` currently has no production caller, leaving shipped run outputs unaffected.
- There is no `strong` tier in 1.0: the calibration grid defines `probable` only, and any calibration result specifying a `strong` threshold is rejected.

Package evidence tiers and study-level claim scales
(`scripts/adjudicate_candidates.py`, `level`) are distinct. The adjudicator's
final column, `package_tier_analogue`, records positional correspondence without
implying equivalence or reproducing the package's assigned tier: package tiers
reflect calibrated molecule-count rules, whereas study claim levels layer
read-level and functional evidence above them.

| Study level | Package tier analogue |
|-------------|-----------------------|
| `L0` | `candidate` |
| `L1` | `probable` |
| `L2` | `probable` (highest package tier; there is no `strong` tier in 1.0) |
| `L3` | `probable` (the gene-programme gate has no package counterpart) |

(molecule-assignments)=
## `molecule_assignments.tsv.gz`

Optional output enabled by `--multimap-molecule-assignments` (off by default).
Written in a second pass over the same resolved BUS text used for matrix
construction, it contains one row per corrected `(CB, UMI)` molecule belonging
to an on-list barcode without altering any count. Reported weights correspond to
the selected `--multimap-method`: summing weights per cell and gene recovers
`counts_ambiguous_allocated`, and `unique` rows match `counts_unique`. Records
whose barcodes are absent from the on-list are excluded. When this file is
present, running `rerun multimap` with a different method executes a full
multimapping pass rather than swapping precomputed layers so that weights remain
consistent with the output tree.

| Column | Description | Kind |
|--------|-------------|------|
| `barcode` | Corrected cell barcode (trailing `-1` stripped) | observation |
| `umi` | Molecule UMI sequence | observation |
| `ec_ids` | Semicolon-delimited equivalence-class IDs of the molecule's BUS records | observation |
| `status` | Resolution class: `unique` (single compatible gene), `ambiguous` (multiple compatible genes), or `unresolved` (disjoint gene sets across BUS records) | observation |
| `genes` | Semicolon-delimited compatible gene IDs; empty when `unresolved` | observation |
| `weights` | Fractional weight assigned to each gene (aligned with `genes`, summing to 1; `1` for `unique`; empty when `unresolved`) | model estimate |
| `host_virus_boundary` | `true` if an ambiguous molecule is compatible with both host and viral genes; blank when `unresolved` | observation |

---

## `viral_loci.tsv`

Written by the `analysis` step, containing one row per viral gene with its
genomic interval and independent locus assignment (genes whose annotated
intervals overlap by at least 1 bp on either strand share one locus).

| Column | Description | Kind |
|--------|-------------|------|
| `gene_id` | Viral gene identifier matching `virus_identity.tsv` | observation |
| `seqname` | Viral genome contig name containing the gene | observation |
| `start`, `end` | 1-based inclusive coordinates of the gene on `seqname` | observation |
| `locus_id` | Independent genomic locus identifier | observation |

## `host_homology_loci.tsv`

Contains one row per host-homology locus detected on a viral reference genome
when the index was built with a host-genome D-list (read from
`reference_manifest.json` beside the index). Always written, containing header
columns only when the index lacks homology measurements. Records the exact
coordinates of sequence homology without modifying any count, `detected` status,
or `eve_risk` flag (locus-based demotion awaits dedicated calibration).

| Column | Description | Kind |
|--------|-------------|------|
| `virus_name` | Curated display name of the virus | observation |
| `accession_version` | Viral genome accession with version | observation |
| `viral_start`, `viral_end` | Aligned viral interval (0-based, half-open) | observation |
| `host_contig`, `host_start`, `host_end` | Aligned host interval (0-based, half-open) | observation |
| `strand` | PAF alignment orientation: `+` (same strand) or `-` (reverse complement) | observation |
| `identity` | Matching bases divided by alignment block length (0 to 1) | observation |
| `aligned_bases` | Alignment block length (bp) | observation |
| `mapq` | minimap2 mapping quality | observation |
| `eve_risk` | Virus-level `eve_risk` flag copied from `viral_summary.tsv` | diagnostic flag |

---


## `viralscan evidence run` output

Read-level evidence outputs are written to `--output` (default
`<run-dir>/<sample>/posthoc/evidence/<virus>`) for one exact accession,
registered alias, or canonical virus call. Specifying `--viral-fasta` also
requires a full `--host-fasta`, ensuring that both alignment and BLAST operate
competitively rather than against viral sequence alone.

Reusing a non-empty evidence directory requires matching canonical target, gene
set, allocation method, and non-empty run fingerprint in its manifest receipt;
use a fresh output directory for legacy directories lacking provenance. Batch
extraction disambiguates colliding target names with deterministic hash
suffixes. Reads compatible with multiple genes of the same virus remain
`unique_target` whenever no host gene or distinct virus competes.

Although implementation and automated tests cover this workflow, no immutable
execution receipt is yet registered; its execution claim therefore remains
provenance-incomplete.

| Output | Description | Kind |
|--------|-------------|------|
| `read_lineage.tsv.gz` | Per-read lineage recording read ID, CB, UB, equivalence class (EC), compatible genes, ambiguity class, assigned weight, allocation method, tier, and exclusion reason | observation |
| `evidence_manifest.json` | Receipt storing schema version, exact target, allocation method, run fingerprint, reference hashes, output hashes, and a `replay` block (`strand` from `config.yaml`, null if no strand flag was passed to `kb count`; `kallisto_strand_flag`; `technology`; and `kallisto_technology`, the `-x` string passed to kallisto, where `10xv4` maps to `10XV3`). Legacy manifests omit `replay` | observation |
| `competitive_reads.raw.bam` | Coordinate-sorted and indexed raw competitive host-plus-target alignments | observation |
| `competitive_reads.<mode>_dedup.bam` | Separate UMI-deduplicated, coordinate-marked, or non-deduplicated evidence BAM | observation |
| `competitive_reads.deduplicated.tagged.bam` | Optional indexed BAM carrying CB and UB tags for per-cell grouping in IGV | observation |
| `coverage.raw.tsv`, `coverage.deduplicated.tsv` | Per-reference raw and deduplicated sequencing coverage summaries | observation |
| `<reference>_coveragemap.raw.{png,pdf}`, `<reference>_coveragemap.deduplicated.{png,pdf}` | Coverage track figures per viral reference and BAM layer (`bamCoverage` signal track in green above labeled GTF gene tracks, rendered via `pyGenomeTracks`); generated only when `bamCoverage` and `pyGenomeTracks` are installed | observation |
| `alignment_qc.tsv` | Per-reference breadth at 1x, 3x, and 10x depth, mean depth, covered intervals, hotspot metrics (`read_start_entropy`, `read_start_gini`, and `max_50bp_window_fraction`—the maximum share of read starts within any 50 consecutive reference bases; `read_start_gini` computes the Gini coefficient across **all** reference positions including zero-start positions, so single-site pileups approach 1 rather than 0), strand counts, mapping quality, identity, host competition, cells, molecules, duplication rate, and sequencing-orientation read artefact labels (`complex_body_fraction` for primary reads with a complex non-poly-A body and `reagent_fraction` for primary reads containing TSO or TruSeq adapter sequence; labels only, never filters) | observation |
| `strand_qc.tsv` | Gene-relative strand orientation of viral reads (one row per viral reference plus `ALL_VIRAL`). Evaluates member reads of counted virus-best molecules (`docs/read_level_evidence.md`), splitting each read's best viral alignment at `N` splice gaps into aligned blocks classified against panel GTF gene rows as `sense`, `antisense`, `ambiguous_overlap` (overlapping features on both strands), or `outside_annotation`, summarized by `blocks_<class>`, `reads_<class>`, and `molecules_<class>`. Expected library orientation is calibrated from counted host-best molecules whose aligned blocks overlap exons of exactly one host gene (`--host-gtf`): `host_blocks_used` (sense + antisense blocks), `host_sense_fraction`, and `expected_orientation` (`sense` for 3′ libraries, `antisense` for 5′ libraries) are populated when ≥200 host blocks exist with ≥80% agreement, enabling `blocks_expected_orientation`, `blocks_unexpected_orientation`, and `fraction_expected_orientation` (over sense + antisense blocks). `status` is `assessed`, `not_assessed` (with `reason`: `chemistry_unknown` or `verdicts_not_produced_in_competitor_mode` skip calculation; `host_gtf_missing`, `too_few_host_blocks`, or `host_orientation_mixed` retain viral class counts), or `not_evaluable` (no counted virus-best molecule has a viral alignment). Also reports the five molecule and read categories of `docs/read_level_evidence.md`. Because host calibration reads comprise only reads initially mapped to the target virus that aligned better to the host, sample sizes may be small. Written only during competitive alignment (`--viral-fasta` and `--host-fasta`), without altering `alignment_qc.tsv` | observation |
| `per_cell_alignment_qc.tsv` | Per-cell competitive host and viral read counts, molecules, strand balance, mapping quality, and sequence identity | observation |
| `blast_identity.tsv` | Best host and viral BLAST hits per queried read with identity, query coverage, E-value, bit score, bit-score difference, and sequence-complexity flag. A blank `viral_minus_host_bitscore` indicates no BLAST hit (unassessed) and is never counted as host-preferred in `interpretation_flags.tsv` | observation |
| `blast_sampling.json` | Deterministic read-sampling strategy, random seed, sampled counts, and sampling fraction | observation |
| `interpretation_flags.tsv` | Diagnostic-only flags covering host homology, sequence complexity, multimapping ambiguity, and read-start hotspots. `status` is `flagged`, `not_flagged`, `not_assessed`, or—for `host_homology` exclusively—`host_best_all` (indicating that alignment QC contains host alignments with zero viral target alignments, so every aligned molecule favored the host; `metric` equals 1 and BLAST rows do not alter this status). `not_assessed` is retained when zero molecules or zero alignments exist. BLAST-derived fractions (`low_complexity`, the BLAST component of `host_homology`, `related_virus_competition`, and `within_group_ambiguity`) divide by **all queried reads** including no-hit reads, reported alongside `n_queried` and `n_hit` (blank for non-BLAST rows). Outside competitor mode, reads without hits lack rows and are counted as not low-complexity. `sibling_or_host_ambiguity` counts zero-weight reads as ambiguous whenever their class is not `unique_target` | diagnostic flag |
| `viralscan_evidence.igv.xml` | IGV desktop session referencing the raw, deduplicated, and optional CB/UB-tagged BAM files | observation |
| `molecule_verdicts.tsv.gz` | One row per corrected `(CB, UMI)` molecule recording `reads` (including unmapped reads), `counted` (at least one read with `assigned_weight > 0`), best viral and host alignment scores (`virus_as`, `host_as`; blank when scoring below minimap2's secondary threshold), and `verdict` (`unaligned` with both scores blank when all reads are unmapped). Omitted when `--competitor-fasta` is supplied | observation |
| `molecule_support.tsv`, `read_support_summary.tsv` | Provisional per-molecule read-support **flags** (one row per corrected `(CB, UMI)` using the read with the best viral alignment as representative) and a call-level summary row. Evaluated gates: viral aligned length >= 60 (M/=/X operations) covering >= 60% of the trimmed query (`aligned_bases`, `query_coverage`); >= 20 DUST-unmasked aligned bases (`dust_unmasked_bases`, symmetric DUST w64 l20), with `aligned_AT_warning` at max(A,T) >= 0.70; competitive human alignment (`human_equal_or_better` when human AS >= viral AS); and `hotspot_only` plus DNAJB6 `host_decoy` checks from `src/viralscan/data/read_support_loci.tsv`. `known_artefact` (`human_DNAJB6`, `low_complexity_hotspot`) is assigned per molecule, and at the call level only when every counted molecule fails for that reason (`known_artefact_mixed` when every molecule fails across multiple reasons). `counted` follows the `molecule_verdicts.tsv.gz` rule (`assigned_weight > 0`); summary totals (`n_molecules`, `n_pass_all_gates`, `n_human_equal_or_better`, which counts viral-aligned molecules carrying that flag) evaluate counted molecules only and report excluded molecules in `n_molecules_not_counted`. Flags neither discard data nor shift detection thresholds. Molecules whose primary viral alignment has `SEQ=*` without a companion query FASTA are skipped with one aggregated warning. Omitted when `--competitor-fasta` is supplied | observation |
| `viral_reads.umi_dedup.fasta` | Single representative read per corrected `(CB, UMI)` molecule, chosen after competitive alignment as the read with the strongest viral alignment; serves as input for BLAST sampling and interpretation-flag fractions. Because read-support gates 1, 2, and 4, BLAST sampling, and ambiguity flags evaluate this viral-best representative whereas gate 3 and `molecule_verdicts` evaluate all member reads of a molecule, molecules mixing a viral-looking read with higher-scoring host reads appear biased toward the viral side in representative-based metrics; treat these as diagnostic only | observation |
| `molecule_verdict_summary.tsv` | Counts of molecules stratified by `scope` (`all`, `counted`) and `verdict`, including zero-count verdicts; downstream verdict adjudication evaluates the `counted` scope | observation |
| `splice/splice.bam` (+ `.bai`) | `--splice` only. Coordinate-sorted, indexed realignment of member reads from counted `virus_best` molecules against the viral genome alone using `minimap2 -ax splice:sr --secondary=no -G 100000`. Retains primary, supplementary, and unmapped records; splice-junction filtering inspects primary mapped records only | observation |
| `splice/junctions.tsv` | `--splice` only. One row per candidate intron (`contig`, `start`, `end`: 1-based inclusive intron coordinates), `strand` and `motif` (transcript-oriented donor–acceptor dinucleotides such as `GT-AG`; `strand` is `.` and `motif` reports the forward sequence if neither strand is canonical), `motif_canonical` (`GT-AG`, `GC-AG`, or `AT-AC`), `supporting_molecules` (each molecule counted once regardless of spanning read count) and `supporting_reads`, `annotated` (exact coordinate match to an intron between consecutive `exon` rows sharing one `transcript_id` in the viral GTF; **empty** when that contig has no exon annotations), `annotated_transcript` (exact coordinate match only; 1-bp shifts are unannotated), and `counted_in_spliced_molecules` (`True` when the motif is canonical or the intron is annotated) | observation |
| `splice/splice_summary.tsv` | `--splice` only. Single summary row containing `status` (`assessed`, `not_evaluable`, or `not_assessed`), `reason`, the five molecule categories of `docs/read_level_evidence.md` (`counted_virus_best`, `counted_host_best`, `counted_tie`, `counted_unaligned`, `not_counted`), `reads_realigned`, `reads_aligned`, `spliced_reads` (all accepted junctions), `spliced_molecules` (canonical or exact annotated introns only), `spliced_molecules_annotated`, `unique_junctions`, `unique_junctions_excluded_noncanonical` (non-canonical and unannotated junctions), `molecules_excluded_noncanonical` (molecules supported solely by excluded junctions), `junction_calls_rejected` (`N` CIGAR operations failing junction rules), `annotation_status`, and `note`. Only counted `virus_best` molecules are realigned | observation |
| `splice/splice_manifest.json` | `--splice` only. Provenance receipt storing input hashes (`molecule_verdicts.tsv.gz`, `read_lineage.tsv.gz`, `competitive_reads.raw.bam`, viral FASTA, and GTFs), minimap2 version and flags, junction filter constants, per-rule rejection counts, and output hashes. Its SHA-256 digest appears in `evidence_manifest.json` `outputs` (`splice/splice_manifest.json`), while `evidence_manifest_sha256` inside it remains null because the parent manifest is written afterward | observation |
| `igv_browser.html` | `--html` only. Self-contained offline `igv.js` 2.15.11 genome browser embedding the viral reference, a seeded sample of member reads from counted `virus_best` molecules, a spliced-read track when `splice/splice.bam` exists, and a BED12 gene track via `data:` URIs under a strict no-network Content-Security-Policy. Embeds its provenance receipt (filter constants, per-contig counts, input hashes, and `igv.js` hash) as JSON in `<script id="viralscan-receipt">` and is indexed in `evidence_manifest.json` `outputs` | observation |

Every manifest produced by a minimap2 alignment (competitor or host-verdict
mode) includes top-level `minimap2_options` and records the aligner version in
`tool_binaries.minimap2.version`. Legacy manifests lacking `minimap2_options`
predate `--secondary=yes`: their BAM files retain only one alignment per read,
so molecule verdicts cannot emit `tie` and break exact host–virus ties
arbitrarily between `host_best` and `virus_best`.

Read-start hotspot flags are uncalibrated diagnostics; when two or fewer reads
are present or read counts are unavailable, hotspot status is reported as
`not_assessed`.

`verdict` equals `virus_best` when the highest viral `AS` exceeds the highest
host `AS`, `host_best` for the reverse, `tie` on equality, and `unaligned` when
neither side aligned. Because alignment retains secondary hits scoring at least
0.8 of the primary alignment (`-p 0.8 -N 5`), exact host–virus score ties are
recorded faithfully as `tie`. When only one side yields an alignment, the
opposing side scored below the secondary cutoff and the aligned side wins.
Verdicts strictly compare emitted alignment scores and represent neither
posterior probabilities nor host-contamination calls.

### `--splice`: splice junctions in supporting reads

Disabled by default; requires `--viral-fasta` and minimap2 >= 2.29 for the
`splice:sr` preset (older minimap2 versions halt prior to replay without falling
back to plain `splice`). Analysis operates on the evidence unit defined in
`docs/read_level_evidence.md`: all member reads (`read_lineage.tsv.gz` rows
matching each CB and UB) belonging to `counted`, `virus_best` molecules in
`molecule_verdicts.tsv.gz`, using read sequences from primary records in
`competitive_reads.raw.bam` (never `viral_reads.umi_dedup.fasta`). Reads are
realigned solely to the viral contigs they hit in the competitive BAM, excluding
host contigs. A molecule supports a junction if at least one member read spans
it. Under `--competitor-fasta` (where two-sided verdicts are absent),
`splice_summary.tsv` records a single `not_assessed` row with no computation;
when zero counted `virus_best` molecules exist, it records `not_evaluable`
alongside the five molecule category counts.

Junction acceptance rules (defined as constants in
`src/viralscan/_internal/splice.py`): primary mapped alignments only (excluding
secondary, supplementary, and unmapped records); ≥8 aligned bases (`MIN_ANCHOR`)
flanking each side of an `N` operation up to the adjacent `N` or read terminus;
intron span between 20 bp (`MIN_INTRON_LENGTH`) and 100,000 bp
(`MAX_INTRON_LENGTH`, matching minimap2 `-G`); mismatch rate (`NM / aligned bases`)
≤ 0.08 (`MAX_MISMATCH_FRACTION`); and soft-clipped bases ≤ 0.25 of read length
(`MAX_CLIP_FRACTION`). Failing the mismatch or clipping limits rejects all
junctions on that alignment, whereas failing anchor or length rules rejects only
the offending `N` operation. Rejection counts are recorded in
`junction_calls_rejected` and itemized by rule in `splice/splice_manifest.json`.

Annotated introns are derived strictly from gaps between consecutive `exon` rows
of a single `transcript_id`. Genomes whose GTF provides CDS rows without exon
records (for example, HHV-6B `AF157706.1`) receive
`annotation_status = intron_matching_not_evaluable` with an empty `annotated`
field, because CDS gaps are never inferred as introns. Values
`annotated_introns_available` and `no_annotated_introns` (exons present without
intronic gaps) indicate that intron matching was evaluated.

**Interpretation.** Because realignment runs against viral contigs alone,
detected splice junctions support viral RNA processing but do not establish
cellular origin, active infection, or lytic reactivation. Both ambient RNA and
integrated viral genomes can yield spliced viral transcripts—for example,
chromosomally integrated HHV-6 (ciHHV-6) expresses spliced `U90` and `U100`
transcripts (Peddu 2019, doi:10.1128/JVI.01418-19). Molecules never captured by
the kallisto index lie outside this check.

### `--html`: interactive read browser for a candidate call

Disabled by default; requires `--viral-fasta` and is disallowed in competitor
mode. Running `viralscan evidence plot --evidence-dir DIR --html` generates the
identical standalone browser page for an existing evidence directory (replacing
static plots for that invocation), sourcing the viral genome from
`--viral-fasta` or an existing `splice/target_genome.fa` and adding gene
annotations via `--annotation GTF` (`evidence run --html` automatically loads
the run's viral GTFs). Post-hoc `evidence plot --html` leaves
`evidence_manifest.json` untouched and embeds the source manifest digest inside
the HTML receipt.

The browser ships as a single offline HTML document bundling `igv.js` 2.15.11
(MIT license; vendored under `src/viralscan/vendor/igv/` and included in the
page and wheel) configured with `loadDefaultGenomes: false` to block external
genome lookups. Reference sequences, BAM slices, and gene annotations are
embedded as `data:` URIs under a Content-Security-Policy meta tag prohibiting
network access, allowing the file to open locally from any directory.

Read population and downsampling (constants defined in
`src/viralscan/_internal/igv_html.py`): reads consist strictly of **primary**
viral alignments belonging to member reads of counted `virus_best` molecules
(`docs/read_level_evidence.md`), extracted from `competitive_reads.raw.bam`
(member reads whose primary alignment maps to the host are counted and omitted
from display). Per viral contig, ViralScan samples up to `MAX_READS` = 4000
reads uniformly without replacement using seed `SEED` = 20261103 (per-contig
seed `"<seed>:<contig>"`), plus up to `MAX_SPLICED` = 1500 reads from
`splice/splice.bam` carrying an accepted splice junction; `igv.js` renders up to
10000 reads per viewport. If the assembled HTML would exceed
`MAX_HTML_BYTES` = 25,000,000 bytes, the per-contig cap halves iteratively until
the file fits (halting with an error if it would drop below `MIN_READS` = 100)
and reports the applied cap. When no counted `virus_best` molecules or
`molecule_verdicts.tsv.gz` exist, no HTML file is written (`evidence run --html`
logs a warning and omits it from the manifest; `evidence plot --html` exits with
an error).

Gene track construction renders one BED12 record per transcript (or per gene if
no transcript rows exist), building exon blocks from `exon` rows, falling back
to CDS rows, and finally to the gene span. CDS-only genes extend to the outer
UTR boundaries of their parent gene record and split into separate copies when
adjacent CDS blocks lie more than `COPY_GAP` = 10 kb apart (for example,
terminal repeats). Features spanning more than `MAX_FEATURE_BP` = 20 kb (such as
long spliced EBV latency transcripts) are omitted and listed explicitly on the
page.

**Interpretation.** This browser is strictly for visual inspection and displays
no statistics derived from the downsampled draw (the coverage track is disabled;
summary tables report only population versus sampled read counts per contig).
All quantitative counts, junctions, and verdicts come from the full-population
TSV tables. Reads are oriented as aligned to the viral genome (10x 3′ reads map
sense to the transcribed gene; 10x 5′ reads map antisense). Visualizing aligned
reads does not by itself establish infection or reactivation.

### `results/evidence/<genus>/` and `log/auto_evidence.done`

Generated only when `--auto-evidence` is explicitly enabled (off by default),
requiring `--host-fasta` and a viral-only FASTA (`--viral-fasta`, defaulting to
`viral.fa` beside the index). Following detection, ViralScan executes
competitive `viralscan evidence run` once for each detected Anelloviridae genus
in `results/viral_summary.tsv`, skipping `detection_source = alignment_only`
rows whose reads are absent from kallisto replay. Each `<genus>/` directory
contains the full suite of `viralscan evidence run` outputs, including
`evidence_manifest.json`; all outputs remain diagnostic and do not independently
confirm infection. `log/auto_evidence.done` lists processed genera or `none`.

### Competitor mode (`--competitor-fasta`)

When `--competitor-fasta` and `--competitor-manifest` are supplied, the
reference combines target, host, and alternate/related/decoy sequences, rendering
a binary host-versus-virus verdict undefined. Accordingly,
`molecule_verdicts.tsv.gz` and `molecule_verdict_summary.tsv` are **not
written**, and the manifest records
`competition.molecule_verdict = "not_produced_in_competitor_mode"`. Competitor
mode requires a fresh, empty output directory; all outputs are strictly
diagnostic.

| Output | Description | Kind |
|--------|-------------|------|
| `molecule_competition.tsv` | One selected `(CB, UMI, reference)` representative per molecule reporting `selected_reference_id`, `selected_class`, `n_candidate_alignments`, semicolon-delimited `candidate_classes`, `mapping_quality`, `identity`, `alignment_span`, `ambiguity_class` (`emitted_multiclass`, `candidate_search_not_exhaustive`, or `unresolved`), `status` (`selected`, `unresolved`, or `failed`), and `candidate_search`. Unaligned molecules are retained as `unresolved` with blank selection fields | observation |
| `competitor_summary.tsv` | Single summary row containing molecule and read totals (`n_molecules`, `n_reads_total`, `n_reads_sampled_blast`, `n_unsampled_*`, `n_no_hit_reads`, `n_failed_reads`), `fraction_<class>` per BLAST diagnostic class, `median_target_minus_related_bitscore`, `median_target_minus_host_bitscore`, `blast_status`, and `competitor_manifest_sha256`. Class fractions use sampled UMI representatives (one read per molecule from `viral_reads.umi_dedup.fasta`) as the denominator (`blast_fraction_denominator`), making them molecule-level fractions (blank if BLAST failed); molecule totals derive from the exact read lineage | diagnostic flag |
| `blast_identity.tsv` | Per-sampled-read classification reporting `diagnostic_class`, `top_class`, tied hits (`tie_classes`, `top_tied_hits`, `n_top_tied_hits`), `search_status`, and best hit, bit score, identity, and query coverage for each reference class (`target`, `same_group`, `related`, `host`, `decoy`); reads lacking hits are retained as `no_hits` rows | diagnostic flag |
| `competition_failure.txt` | Written only when competitive alignment or BLAST fails; lineage and status files are preserved and `competition.qc_status` is set to `failed` | diagnostic flag |

Candidate evaluation covers only alignments emitted by minimap2
(`-ax sr --secondary=yes -p 0.8 -N 5`; unlike the default `sr` preset, which
sets `--secondary=no`, this retains up to 5 secondary hits per read scoring ≥0.8
of the primary alignment). Consequently, `candidate_classes` demonstrates
observed competition rather than an exhaustive reference search, and
`unresolved` molecules are counted neither for nor against any reference.

The `competition` block of `evidence_manifest.json` records:

| Field | Description | Kind |
|-------|-------------|------|
| `mode`, `manifest_sha256` | Mode (`explicit_manifest`) and SHA-256 digest of the competitor manifest | observation |
| `sequence_hash_normalization` | FASTA normalization rule used for manifest checksum verification (`uppercase_remove_whitespace_DNA_IUPAC`) | observation |
| `tie_delta`, `sampling_seed`, `max_sampled_reads` | BLAST bit-score tie margin, sampling seed, and maximum sampled reads (500) | observation |
| `molecule_representative`, `candidate_search` | Representative selection policy (`corrected_CB_UMI_reference_rank_v1`) and alignment scope (`emitted_alignments_only`) | observation |
| `minimap2_options`, `minimap2_candidate_policy` | Exact aligner arguments and explicit statement that secondary retention is non-exhaustive | observation |
| `blast_status`, `qc_status` | Evaluation outcome (`not_assessed`, `assessed`, or `failed`) | observation |
| `extraction_status`, `n_extracted_reads`, `n_candidate_molecules` | Read extraction status (`extracted` or `empty`) and extracted read count (`n_candidate_molecules` is written as `0` only on the `empty` path) | observation |
| `interpretation` | Fixed as `diagnostic_only` | diagnostic flag |
| `molecule_verdict` | Fixed as `not_produced_in_competitor_mode` (see above) | observation |
| `summary`, `failure` | Verbatim copy of the `competitor_summary.tsv` row, plus error message when `qc_status` is `failed` | diagnostic flag |

`r1_tso_fraction` is intentionally omitted in competitor mode because exact
lineage extraction retains only corrected on-list barcodes, making R1 TSO
matches approximately zero by construction.

Contamination, expected 3′ positional bias, and subgenomic-RNA-like patterns
remain `not_assessed` in the absence of a matched negative-control or
target-specific reference model. No diagnostic flag constitutes an automated
biological conclusion.

---


## Exploratory high-burden plots and opt-in evidence diagnostics

When plotting is enabled, `plots/SuperExpressor_<virus>.png` displays allocated
viral molecules across the run's called-cell mask and highlights cells flagged
as super-expressors by a depth- and ambient-aware three-gate model: (1)
upper-tail Poisson excess relative to the empty-droplet
`ambient_viral_fraction_ub95` null (or a host-depth-proportional null when empty
droplets are unavailable) at Benjamini–Hochberg FDR `q < 0.01`, `>= 2`
molecules, viral fraction `>= 1e-3`, and `>= 5x` fold enrichment; (2) when
`>= 20` positive cells exist, a deterministic 1- versus 2-component Gaussian
mixture BIC test (`delta_BIC > 10`, component separation `>= 0.5` dex, high-mode
posterior probability `>= 0.95`), falling back to Gate 1 when unimodal; and (3)
`>= 2` distinct viral genes detected in `counts_unique` for multi-gene viruses.
When host depth is unavailable, calling falls back transparently to the legacy
fixed cutoff `se_threshold` (default `10`). Outputs report both
`n_super_expressors` and the legacy fixed-cutoff count `n_high_burden`, together
with threshold-free concentration indices (`viral_gini`, `viral_gini_positive`,
and `top_1pct_viral_share`) and `n_uncalled_high_burden` to flag high-burden
apoptotic barcodes outside `called_mask`. All metrics describe elevated viral
RNA burden rather than confirmed infection.

The companion TSV includes every barcode in the evaluated universe, including
exact zeros: `barcode`, `viral_molecules`, `host_molecules`, `is_called`,
`null_expected`, `rank_observed`, `rank_null`, followed by statistical columns
`viral_fraction`, `se_null_expected`, `se_fold_enrichment`, `se_pvalue`,
`se_qvalue`, `se_high_mode_prob`, `n_unique_viral_genes`, and
`is_super_expressor` (missing host-depth and null fields remain blank). The
companion JSON records sample, virus, count layer and allocation method, cutoff,
`null_status`, `denominator_kind`, universe/display/zero/high-burden/super-expressor
counts, model metadata (`se_method`, `se_null_basis`, `se_regime`,
`se_delta_bic`, Gini and top-1% concentration metrics, and uncalled high-burden
counts), display floor, rank truncation limit, software identity, host-partition
source, called-mask source, and the called-cell digest when available. The
host-depth null excludes all viral features and uses the identical called-cell
set as the observed curve; without host depth, `null_status` is `not_estimable`
and no null curve is drawn. Standalone invocations lacking a called-cell mask
are explicitly labeled `all_barcodes`.

The 0.5 display floor and 50,000-rank truncation cap apply strictly to the PNG
figure (where both are labeled) and never alter the TSV. The standalone
`scripts/super_expressors.py` summary tool (maintained in the companion
`ViralScan-reproducibility` repository rather than the core package) resolves
`--called-cells-file`, then `<run>/results/called_cells.tsv`, halting if neither
exists. Passing `--denominator viral_positive_called` reproduces the legacy
subset statistic with a warning, distinguished from complete called-cell
percentages by its trailing `denominator_kind` column; empty inputs still emit
the complete header.

### Accession coverage map

```bash
viralscan evidence plot --coverage-map --evidence-dir results/evidence/target \
    --target 'VIRUS|accession' --annotation genes.gtf
```

This opt-in plotting command reads `competitive_reads.raw.bam` and exactly one
`competitive_reads.<mode>_dedup.bam` without replaying FASTQ files or altering
the workflow graph. `--target` must match the BAM reference name and may be
omitted only when the BAM contains a single explicitly classified viral
reference. `--annotation` is optional; its `seqid` must match `--target` or (for
viral references only) the bare accession following `CLASS|`, with the matched
`seqid` recorded in the JSON output. All annotation coordinates must fall within
the BAM reference length (without needing to span to the final base), and both
BAMs must agree on reference length. Known transcript accessions and
whole-reference exon placeholders are labeled `reference-transcript coverage`
with genome tracks omitted; explicit origin-spanning intervals are split into
two blocks.

The figure plots one deduplicated-depth coverage track (molecules) above
separate `+` and `-` strand gene lanes rendered as directional boxes with 3′
arrowheads; raw read depth is omitted from the plot and retained in `.tsv.gz`.
Gene boxes are derived from exons, falling back to CDS records and then gene
rows. CDS-only genes extend to the boundaries of their parent gene row, and
genes annotated across terminal repeats are drawn once per copy whenever CDS
blocks are separated by >10 kb. Genes or transcripts longer than 20 kb (such as
spliced EBV latency transcripts) are omitted, with the excluded count noted in
the caption. Up to the 8 highest-depth covered genes are labeled (red boxes)
across at most three non-overlapping rows per lane, dropping and counting any
label that cannot be placed; unstranded genes are drawn without labels. The JSON
records `coverage_track` and `gene_track` metadata (drawn genes, length-omitted
genes, placed and unplaced labels, caption, and mean deduplicated depth per
drawn gene).

Outputs written into the evidence directory are `coverage_map.<target>.png`,
`.pdf`, `.tsv.gz`, and `.json`. The gzipped table reports 1-based inclusive
`position`/`end` coordinates and `raw_depth`/`dedup_depth` (including zeros);
for references exceeding 5 Mb, coverage is binned into at most 50,000 intervals
reporting mean depth across all bases including uncovered regions. The JSON
records input BAM hashes, annotation digest, reference length, bin size,
software identity, and `status` (`ok`, `no_coverage`, `annotation_missing`,
`annotation_mismatch`, `target_not_in_bam`, or `transcript_reference`, with
`no_coverage` taking precedence on empty tracks while preserving
`annotation_status` separately). Invalid target or annotation inputs raise an
error while still writing a status JSON whenever a target is identified.
Standard comparison PNGs likewise display uncovered viral bases accurately while
leaving raw/deduplicated depth TSVs and `samtools depth` behavior unchanged.

### Candidate evidence review

```bash
viralscan evidence run --review-candidates --run-dir completed/ --sample SAMPLE \
    --output completed/SAMPLE/posthoc/evidence/review
```

This opt-in diagnostic writes `evidence_review.tsv` in the output directory
(default `posthoc/evidence/review_candidates/`), with one row per Anelloviridae
candidate including sub-threshold and `alignment_only` rows. Columns are
`virus_name`, `detection_source`, `detected`, `evidence_source`, `n_reads`,
`n_unique_cb_umi`, `complex_body_fraction`, `reagent_fraction`, `status`, and
`reason_codes`; the sample namespace corresponds to the containing run
directory.

Kallisto-detected candidates draw from exact replay (`kallisto_replay`), whereas
STAR-only candidates draw from the retained
`anello_align/Aligned.sortedByCoord.out.bam` (`star_bam`); the two streams are
never pooled. Missing BAMs report `evidence_source=none`,
`status=not_assessed`, and `alignment_bam_missing`; unsupported sources report
`unsupported_source`, and missing corrected tags or sequence metrics remain
`not_assessed`. STAR alignments never supply kallisto equivalence-class metrics,
and primary counts and `detected` flags remain unchanged. Saved typed
configurations may set `review_candidates: true` for opt-in auto-evidence runs
without adding any default workflow rule.

### Pool-scoped tier-2 molecule fingerprint

```bash
PYTHONPATH=src python scripts/swap_check.py pool_manifest.tsv --tier2 --out fingerprints.tsv
```

Compares only distinct libraries sharing identical `pool_id` and `whitelist`
values. The script reads `intermediate/kb-python/output.resolved.sorted.bus`
(falling back to `intermediate/kb-python/output.corrected.bus`) and resolves
corrected CB–UMI target compatibility using the run's equivalence-class map,
transcript mapping, and `virus_identity.tsv`. A shared molecular fingerprint
requires matching viral targets. Results provide a descriptive shared-origin
diagnostic rather than a definitive barcode-swapping call.

The tier-2 TSV reports observed versus expected shared keys, an empirical
upper-tail p-value, status and reason codes, and
`insert_confirmation=not_assessed` (insert-sequence confirmation is not
implemented even when BAMs are present). The companion `<out>.json` sidecar
records BUS paths and digests, the random seed (default 42), 1,000 permutations,
and the null model: permuting recipient barcode labels across the observed
recipient library while preserving per-barcode molecule loads and UMI-to-target
associations, yielding `p = (1 + number of permuted overlaps >= observed) / 1001`.
Missing BUS or identity inputs and degenerate collision nulls report
`not_assessed` rather than a zero p-value. No primary count or detection status
is modified, and empirical calibration remains deferred without altering frozen
validation gates.
