# Multimapping, Homology & Read-Level Evidence Outputs

This page documents multimapping evidence, host-homology loci, ambient/swapping diagnostics, `viralscan evidence run` tables, and exploratory plots. See the [Output reference](../../output_reference.md) for the directory layout and [Column vocabulary](../../output_reference.md#column-vocabulary).

## Ambient RNA and barcode swapping (`M-03`)

Two mechanisms give low-level viral signal that is not infection of the cell carrying it, and they
need different controls. **Ambient (cell-free) RNA** appears in every droplet, so the single-run
screen compares called cells with the empty droplets of the same run (the `ambient_*` and `soup_*`
columns of `viral_summary.tsv`). **Barcode or index swapping** keeps the donor library's barcode,
so a swapped molecule mostly sits in a barcode the recipient did not call; it can only be seen by
comparing libraries that shared a sequencing pool and a barcode whitelist, which ViralScan cannot
infer. Both are descriptive: `detected`, `pct_infected_*` and every denominator are unchanged, and
empty-droplet evidence stays separate from the called-cell denominator. The `contamination` row of
`interpretation_flags.tsv` (`viralscan evidence run`) shows the screen's `soup_tail_p_cells` in `metric`
and the assessment in `basis`, and its `status` stays `not_assessed`: one run never measures swapping.

### `scripts/swap_check.py` (cross-run, tier 1)

```bash
python scripts/swap_check.py pool_manifest.tsv --out swap_check.tsv
```

`pool_manifest.tsv` is written by the user, one row per **library**, tab-separated, header required.
`library_id` and `run_dir` identify a library and its finished ViralScan run directory (relative paths
resolve against the manifest's folder). `pool_id` and `whitelist` are free labels: two libraries are
compared only when both match and `library_id` differs. List the lanes or technical replicates of one
library once, because their shared barcodes are legitimate and would read as 100 % swapping. Drop-seq
and other chemistries with random per-library barcodes have no shared whitelist and do not apply.

```text
library_id	run_dir	pool_id	whitelist
donor_lib	runs/donor_lib/out	flowcell_A_lane1	10x-3M-february-2018
recipient_lib	runs/recipient_lib/out	flowcell_A_lane1	10x-3M-february-2018
neg_lib	runs/neg_lib/out	flowcell_A_lane1	10x-3M-february-2018
```

One row per ordered (recipient, donor, virus) with at least one non-called viral barcode in the
recipient. With `S` the recipient's non-called barcodes carrying the virus, `D` the donor's barcodes
carrying it (called or not) and `U` every barcode the recipient observed that is not a called cell
(`intermediate/kb-python/counts_unfiltered/cells_x_genes.barcodes.txt` minus `results/called_cells.tsv`; `-1`
suffixes stripped on both sides):

| Column | Description | Kind |
|--------|-------------|------|
| `pool_id`, `whitelist` | The manifest labels the pair shares | observation |
| `recipient_library`, `donor_library` | The ordered pair | observation |
| `virus_name` | Virus | observation |
| `n_noncalled_virus_barcodes` | `\|S\|` | observation |
| `n_donor_virus_barcodes` | `\|D\|` | observation |
| `n_noncalled_observed` | `\|U\|` | observation |
| `n_noncalled_in_donor` | `\|U ∩ D\|`, the barcodes that could overlap | observation |
| `overlap_with_donor` | `\|S ∩ D\|` | observation |
| `overlap_expected` | `\|S\| × \|U ∩ D\| / \|U\|`, the overlap expected by chance | model estimate |
| `overlap_p` | Upper hypergeometric tail `P(X ≥ overlap_with_donor)` | model estimate |
| `swap_assessment` | `overlap_above_chance` (`overlap_p` below 0.05), `not_above_chance`, or `not_assessed` (no donor barcode is observed unclaimed in the recipient, so there is no power). Descriptive; several donors and viruses are several tests | diagnostic flag |

Overlap above chance is a signature of a shared origin (index hopping, a chimeric read, carry-over, a
technical replicate declared as two libraries), not a mechanism. No overlap with the donors listed
says nothing about libraries not listed. `per_cell_viral.tsv` lists only barcodes at or above
`--infected-min-molecules`, so weaker swapping is invisible. A shared `(CB, UMI)` key test over the BUS
files (tier 2) is not implemented. Without a pool manifest, swapping stays `not_assessed`.

### What these controls do not support

- **Doublets and uptake.** A droplet holding an infected and an uninfected cell, or a cell that took up
  infected material, carries real viral RNA that RNA counts cannot separate from infection. ViralScan
  has no doublet caller and none of the columns above addresses this; a called-cell hit is
  candidate evidence, not infection or replication in that cell. Replication evidence (spliced or lytic
  transcripts, strand, programme state) is a different axis.
- **Calibration.** The screen uses only the calibration-free `rho = 1` bound and conventional levels
  (0.95 bound, 0.05 tail). `rho`, the ambient-range ceiling and any hop-rate cutoff are not estimated
  or tuned, so nothing here can gate a call before a protocol amendment and calibration on frozen
  training data.
- **Soup that is not homogeneous.** Lysis of infected cells enriches nearby droplets, so the empty
  droplets need not match the soup inside a cell, and in a genuinely infected sample the soup is itself
  signal (`soup_sufficient` is then "not separable").

---


## `multimap_evidence.tsv`

Tab-separated, one row per viral gene in the reference. This table is additive:
it does not replace `viral_summary.tsv` or change its default schema.

| Column | Description | Kind |
|--------|-------------|------|
| `virus_name` | Human-readable virus name or accession fallback | observation |
| `gene_id` | Viral gene/accession ID | observation |
| `viral_molecules_unique` | Integer molecules resolving only to this viral gene | observation |
| `viral_molecules_ambiguous_allocated` | Fractional ambiguous molecule mass assigned here | model estimate |
| `host_virus_ambiguous_molecules` | Molecules compatible with host and viral genes | observation |
| `viral_molecules_total_est` | Unique molecules plus allocated ambiguous mass | model estimate |
| `viral_molecules_upper_bound` | Unique signal plus the viral-compatible ambiguous mass split equally among each molecule's viral genes, host-shared molecules included. It bounds host-virus allocation, not virus-virus sharing; every molecule compatible with a virus is `molecules_compatible` in `viral_summary.tsv` | model estimate |
| `n_unique_viral_cells` | Cells with unique viral signal | observation |
| `n_ambiguous_viral_cells` | Cells with viral-compatible ambiguous signal | observation |
| `multimap_method` | `equal`, `host-conservative`, `unique-weighted`, `sibling-weighted`, `em-global`, `em-cell`, `em-cell-af`, or `host-conservative-em-cell-af` | observation |
| `evidence_tier` | `candidate_unique`, `candidate_virus_ambiguous`, `candidate_host_virus_ambiguous`, or `not_detected` | evidence tier |
| `locus_id` | Independent locus of this gene (LOCK-01 D1): genes whose annotated intervals share at least one base on either strand form one locus; empty when `results/viral_loci.tsv` is absent | observation |
| `n_unique_positive_cells_called` | Per virus (repeated on each of its rows): called barcodes with at least one unique-layer molecule at any gene of the virus, the union over genes and not the maximum (LOCK-01 D2) | observation |

The default `multimap_method` is `host-conservative-em-cell-af` (keeps host-virus ambiguous
mass off viral genes and shares the other ambiguous classes by a per-cell EM); use `host-conservative` for the earlier default or `equal` for an equal-allocation comparison. These are
molecule-evidence tiers only. `probable` requires calibrated
read-level evidence and is never assigned from molecule counts alone. There is no `strong` tier in 1.0.

(evidence-tiers)=
### Probable tier (`viralscan._internal.evidence_tiers`, PLAN `TIER-01`)

The `evidence_tier` column above is never `probable`. That tier comes from
`viralscan._internal.evidence_tiers`, a pure module (no file I/O, not yet wired into `detection` or the Snakefile)
built to the frozen `calibration.threshold_search` contract in `ViralScan-reproducibility/analysis/v3_validation/protocol.yaml`:

- the cutoff triple is (distinct supporting molecules per cell, distinct supporting features per sample,
  exact-fragment support fraction), searched over the protocol's 45-point grid, read by
  `grid_from_protocol`; no cutoff off the grid is accepted;
- a grid point is eligible only with zero probable calls in synthetic host-only and in planted
  host-homology training negatives; among eligible points within one standard error of the best training
  F1, the most conservative wins (largest molecule cutoff, then feature cutoff, then support fraction);
- no eligible point means calibration failed: the tier is `no_tier`, never a relaxed point;
- without a supplied calibration result the tier is `uncalibrated`. Comparisons are inclusive (`>=`);
  an unmeasured support fraction never reaches a tier. The molecule cut-off carries the same 1e-6 relative
  slack as `infected_masks` (`INFECTED_RELATIVE_TOLERANCE`), so 1.999999 molecules meets a cut-off of 2;
  `assign_tier` has no production caller yet, so no shipped output is affected;
- there is no `strong` tier in 1.0 (user decision 2026-11-04). The grid defines only `probable`, and a
  calibration result that carries a `strong` point is refused.

Package tiers and the study claim levels (`scripts/adjudicate_candidates.py`, `level`) are separate scales. The
adjudicator's last column `package_tier_analogue` is the one explicit mapping between them. It names the analogue
by position, not an equivalence and not the tier the package assigned to the row: a package tier is a calibrated
molecule-count rule, and a study level adds read-level evidence on top of its package analogue.

| Study level | Package tier analogue |
|-------------|-----------------------|
| `L0` | `candidate` |
| `L1` | `probable` |
| `L2` | `probable` (the highest package tier; there is no `strong` tier in 1.0) |
| `L3` | `probable` (the gene-programme gate has no package counterpart) |

(molecule-assignments)=
## `molecule_assignments.tsv.gz`

Optional (`--multimap-molecule-assignments`, off by default; PLAN `SW-03`). One gzip TSV
row per corrected (CB, UMI) molecule of an on-list barcode, written in a second pass over
the same BUS text that the count layers come from. It changes no count. The weights are
those of the *selected* `--multimap-method`: summed per cell and gene they equal
`counts_ambiguous_allocated`, and the `unique` rows equal `counts_unique`. Records of
barcodes absent from the barcode list are not molecules of the run and are not written.
`rerun multimap` to another method runs a full multimap pass instead of a layer swap
when this file exists, so it never describes a different method than its tree.

| Column | Description | Kind |
|--------|-------------|------|
| `barcode` | Corrected cell barcode (trailing `-1` removed) | observation |
| `umi` | UMI of the molecule | observation |
| `ec_ids` | Equivalence-class IDs of its BUS records, `;`-joined | observation |
| `status` | `unique` (one compatible gene), `ambiguous` (several), or `unresolved` (the records' gene sets are disjoint) | observation |
| `genes` | Compatible gene IDs, `;`-joined; empty when `unresolved` | observation |
| `weights` | Fraction of the molecule given to each gene, aligned with `genes` and summing to 1; `1` for `unique`; empty when `unresolved` | model estimate |
| `host_virus_boundary` | `true` when an ambiguous molecule is compatible with both host and viral genes; blank when `unresolved` | observation |

---

## `viral_loci.tsv`

Written by the `analysis` rule (PLAN `LOCK-01` D1). One row per viral gene with the interval it occupies and its
independent locus: genes whose annotated intervals share at least one base on either strand form one locus.

| Column | Description | Kind |
|--------|-------------|------|
| `gene_id` | Viral gene identifier, as in `virus_identity.tsv` | observation |
| `seqname` | Name of the viral genome sequence the gene lies on | observation |
| `start`, `end` | 1-based interval of the gene on `seqname` | observation |
| `locus_id` | Identifier of the independent locus the gene belongs to | observation |

## `host_homology_loci.tsv` (PLAN `ANDET-02`)

One row per host-homology locus retained for a viral genome of the index when built with a host
genome D-list (read from `reference_manifest.json` beside the index). The file is always
written, with the header only when the index carries no measurement. It records **where** the
homology lies; no call, `detected` value or `eve_risk` changes because of it (demotion waits for
the `REF-08` calibration).

| Column | Description | Kind |
|--------|-------------|------|
| `virus_name` | Display name of the virus the genome belongs to | observation |
| `accession_version` | Viral genome accession with version | observation |
| `viral_start`, `viral_end` | Aligned interval on the viral genome (0-based, half-open) | observation |
| `host_contig`, `host_start`, `host_end` | Aligned host interval (0-based, half-open) | observation |
| `strand` | PAF strand: `+` when the host contig aligns to the viral genome in the same orientation, `-` for the reverse complement | observation |
| `identity` | Matching bases divided by alignment block length (0 to 1) | observation |
| `aligned_bases` | Alignment block length of the locus, in bases | observation |
| `mapq` | minimap2 mapping quality | observation |
| `eve_risk` | The virus's `eve_risk` flag from `viral_summary.tsv` | diagnostic flag |

---


## `viralscan evidence run` output

Evidence is generated in the `--output` directory (default `<run-dir>/<sample>/posthoc/evidence/<virus>`) for one exact
accession, registered alias, or canonical call. With `--viral-fasta` it also
requires a full `--host-fasta`; alignment and BLAST are competitive rather
than virus-only.

Reusing a non-empty evidence directory requires a matching canonical target,
gene set, allocation method, and non-empty run fingerprint in its receipt.
Use a fresh directory for older outputs without that provenance.
Batch extraction disambiguates colliding target names with deterministic hash suffixes.
Reads compatible with several genes of the same virus remain `unique_target`
when no other virus or host gene competes.

The implementation and test sources cover this workflow, but no immutable
successful execution receipt is registered; its execution claim therefore
remains provenance-incomplete.

| Output | Description | Kind |
|--------|-------------|------|
| `read_lineage.tsv.gz` | Exact read ID, CB, UB, EC, compatible genes, ambiguity class, assigned weight, method, tier, and exclusion reason | observation |
| `evidence_manifest.json` | Schema version, exact target, allocation method, run fingerprint, reference hashes, the `replay` block (`strand` from `config.yaml`, null when `kb count` was given no flag; `kallisto_strand_flag`; `technology`; `kallisto_technology`, the `-x` string kallisto received, where `10xv4` becomes `10XV3`), and output hashes. Manifests written before this block lack `replay` | observation |
| `competitive_reads.raw.bam` | Sorted/indexed raw competitive host-plus-target alignments | observation |
| `competitive_reads.<mode>_dedup.bam` | Separate UMI, coordinate-marked, or non-deduplicated evidence BAM | observation |
| `competitive_reads.deduplicated.tagged.bam` | Optional indexed BAM with CB/UB tags for per-cell IGV grouping | observation |
| `coverage.raw.tsv`, `coverage.deduplicated.tsv` | Raw and deduplicated coverage summaries | observation |
| `<reference>_coveragemap.raw.{png,pdf}`, `<reference>_coveragemap.deduplicated.{png,pdf}` | scPathoQuant-style coverage map per viral reference and BAM layer (`bamCoverage` track in green, gene track from the GTF with labels, drawn by `pyGenomeTracks`). Written when `bamCoverage` and `pyGenomeTracks` are installed; absent otherwise | observation |
| `alignment_qc.tsv` | Per-reference breadth at 1x/3x/10x, depth, intervals, hotspots (`read_start_entropy`, `read_start_gini`, `max_50bp_window_fraction`, the maximum fraction of starts in any 50 consecutive reference bases; `read_start_gini` is the Gini coefficient of read-start counts over **all** reference positions, positions without a start counting as zero, so a single-position pile-up scores near 1 rather than 0), strands, mapping quality, identity, host competition, cells, molecules, duplicate fraction, and the read-side artefact labels `complex_body_fraction` (primary reads with a complex non-poly-A body) and `reagent_fraction` (primary reads carrying TSO or TruSeq adapter sequence); both are measured in sequencing orientation and are labels, never filters | observation |
| `strand_qc.tsv` | Gene-relative strand of viral reads (PLAN `EVID-03`), one row per viral reference plus `ALL_VIRAL`. Unit: the member reads of counted virus-best molecules (`docs/read_level_evidence.md`); each read's best viral alignment is cut at `N` gaps into aligned blocks, and each block is `sense`, `antisense`, `ambiguous_overlap` (features on both strands) or `outside_annotation` against the panel GTF (gene rows). Columns `blocks_<class>`, `reads_<class>`, `molecules_<class>` count each class. The expected orientation is calibrated on the same library's host reads: blocks of counted host-best molecules that overlap exons of exactly one gene (`--host-gtf`). `host_blocks_used` (sense plus antisense blocks), `host_sense_fraction` and `expected_orientation` (`sense` for a 3' library, `antisense` for a 5' one) are filled when at least 200 host blocks exist and 80 % of them agree. Then `blocks_expected_orientation`, `blocks_unexpected_orientation` and `fraction_expected_orientation` (over sense plus antisense blocks) are filled. `status` is `assessed`, `not_assessed` (`reason`: `chemistry_unknown` and `verdicts_not_produced_in_competitor_mode` compute nothing; `host_gtf_missing`, `too_few_host_blocks` and `host_orientation_mixed` keep the viral class counts) or `not_evaluable` (no counted virus-best molecule has a viral alignment). The five molecule and read category counts of `docs/read_level_evidence.md` sit beside them. The host calibration reads are only the reads the index sent to the target virus that aligned better to the host, so the set can be small. `alignment_qc.tsv` is unchanged. Written only with the competitive alignment (`--viral-fasta` and `--host-fasta`) | observation |
| `per_cell_alignment_qc.tsv` | Per-cell host/virus competitive reads, molecules, strands, mapping quality, and identity | observation |
| `blast_identity.tsv` | Best host and viral hit with identity, query coverage, E-value, bit score, score difference, and sequence-complexity flag. A blank `viral_minus_host_bitscore` means the read was not assessed (no hit), and `interpretation_flags.tsv` does not count it as host-preferred | observation |
| `blast_sampling.json` | Deterministic sampling strategy, seed, counts, and fraction | observation |
| `interpretation_flags.tsv` | Transparent host-homology, low-complexity, ambiguity, and hotspot diagnostics; all are diagnostic only. `status` is `flagged`, `not_flagged`, `not_assessed` or, for `host_homology` only, `host_best_all`: the alignment QC has host rows but no virus/target row, so every aligned molecule was host-best and no target-reference alignment exists (`metric` is the host competitive fraction, 1; BLAST rows do not change it). `not_assessed` is kept for no molecules or nothing aligned. BLAST-based fractions (`low_complexity`, the BLAST part of `host_homology`, `related_virus_competition`, `within_group_ambiguity`) divide by **all queried reads**, no-hit reads included; `n_queried` and `n_hit` (queried reads with a BLAST hit) sit beside them and are blank elsewhere. Without competitor mode, a read with no hit has no row, so its complexity is unknown and it counts as not low-complexity. `sibling_or_host_ambiguity` counts weight-0 reads as ambiguous when their class is not `unique_target` | diagnostic flag |
| `viralscan_evidence.igv.xml` | IGV session containing raw, deduplicated, and optional CB/UB-tagged BAMs | observation |
| `molecule_verdicts.tsv.gz` | One row per corrected (CB, UMI) molecule: `reads`, `counted` (at least one read with `assigned_weight > 0`), best viral and host alignment score (`virus_as`, `host_as`; blank when that side scored below the minimap2 secondary cutoff), and `verdict`. `reads` includes unmapped reads; a molecule whose reads are all unmapped is `unaligned` with both scores blank. Written only without `--competitor-fasta` | observation |
| `molecule_support.tsv`, `read_support_summary.tsv` | Q137 provisional read-support **flags** per molecule (one row per corrected (CB, UMI); the representative read is the one with the best viral alignment) and one call-level summary row. Gates: viral aligned length >= 60 (M/=/X) and >= 60% of the trimmed query (`aligned_bases`, `query_coverage`); >= 20 DUST-unmasked aligned bases (`dust_unmasked_bases`, symmetric DUST w64 l20), with `aligned_AT_warning` at max(A,T) >= 0.70; competitive human alignment (`human_equal_or_better` when human AS >= viral AS); `hotspot_only` and the DNAJB6 `host_decoy` from `src/viralscan/data/read_support_loci.tsv`. `known_artefact` (`human_DNAJB6`, `low_complexity_hotspot`) is set per molecule and, in the summary, only when every molecule fails for that reason (`known_artefact_mixed` when every molecule fails for one of several). `counted` marks molecules with a member read of `assigned_weight > 0` (the `molecule_verdicts.tsv.gz` rule); the summary scores counted molecules only and reports the rest as `n_molecules_not_counted` (EVID-COUNTED-01). `n_molecules`, `n_pass_all_gates`, `n_human_equal_or_better` (molecules carrying that flag, so only those with a viral alignment). Flags remove nothing and move no threshold. A molecule whose viral-aligned primary record has `SEQ=*` (and no queries FASTA) has no read to assess and is skipped, with one aggregated warning giving the count; every other molecule stays. Written only without `--competitor-fasta` | observation |
| `viral_reads.umi_dedup.fasta` | One representative extracted read per corrected (CB, UMI) molecule, chosen after the competitive alignment; the BLAST sample and the interpretation-flag fractions are drawn from it. The representative is the read with the best viral alignment, so the BLAST/UMI-dedup FASTA, Q137 gates 1, 2 and 4 and the ambiguity flag are built from that read of each molecule, while gate 3 and `molecule_verdicts` use all reads of the molecule. A molecule that mixes a viral-looking read with better-scoring host reads is therefore biased toward the virus side in the former; treat them as diagnostic only (audit P3-01). | observation |
| `molecule_verdict_summary.tsv` | Molecules per `scope` (`all`, `counted`) and `verdict`; every verdict is listed, zeros included. `scripts/dsr02_verdicts.py` decides on the `counted` scope | observation |
| `splice/splice.bam` (+ `.bai`) | `--splice` only. Member reads of counted virus-best molecules realigned to the viral genome alone with `minimap2 -ax splice:sr --secondary=no -G 100000`, sorted and indexed. Primary, supplementary and unmapped records are all kept; junction rules read only primary mapped ones | observation |
| `splice/junctions.tsv` | `--splice` only. One row per intron (`contig`, `start`, `end`: 1-based, inclusive intron coordinates on the genome), `strand` and `motif` (donor-acceptor in transcript orientation, e.g. `GT-AG`; `strand` is `.` and `motif` the forward reading when neither strand reads canonical), `motif_canonical` (GT-AG, GC-AG or AT-AC), `supporting_molecules` and `supporting_reads` (a molecule counts once however many of its reads span the intron), `annotated` (exact match to a gap between consecutive `exon` rows of one `transcript_id` in the viral GTF; **empty** when that contig has no exon rows) and `annotated_transcript` (exact match only: a gap shifted by 1 bp is not annotated) and `counted_in_spliced_molecules` (`True` when the motif is canonical or the intron is annotated; EVID-DECISIONS-01) | observation |
| `splice/splice_summary.tsv` | `--splice` only. One row: `status` (`assessed`, `not_evaluable`, `not_assessed`) and `reason`; the five molecule counts of `docs/read_level_evidence.md` (`counted_virus_best`, `counted_host_best`, `counted_tie`, `counted_unaligned`, `not_counted`); `reads_realigned`, `reads_aligned`, `spliced_reads` (every accepted junction), `spliced_molecules` (only junctions with a canonical motif or an exact annotated intron), `spliced_molecules_annotated`, `unique_junctions`, `unique_junctions_excluded_noncanonical` (junctions with a non-canonical motif and no exact annotated intron), `molecules_excluded_noncanonical` (molecules whose only junctions are those), `junction_calls_rejected` (N operations that failed a rule below); `annotation_status`; `note`. Only the counted virus-best molecules are realigned | observation |
| `splice/splice_manifest.json` | `--splice` only. Receipt: input hashes (`molecule_verdicts.tsv.gz`, `read_lineage.tsv.gz`, `competitive_reads.raw.bam`, viral FASTA, GTFs), minimap2 version and options, the rule constants, rejections per rule, output hashes. Its SHA-256 is listed in `evidence_manifest.json` `outputs` (`splice/splice_manifest.json`); `evidence_manifest_sha256` inside it is null because the evidence manifest is written after the check | observation |
| `igv_browser.html` | `--html` only. One self-contained igv.js 2.15.11 page: the viral genome, a seeded sample of the member reads of counted virus-best molecules, a splice-read track when `splice/splice.bam` exists, and a BED12 gene track. It embeds its data as `data:` URIs and its Content-Security-Policy allows no network. Its receipt (rule constants, per-contig counts, input hashes, igv.js hash) is the JSON in `<script id="viralscan-receipt">`. Listed in `evidence_manifest.json` `outputs` | observation |

Every manifest of a run that aligned with minimap2 (competitor or host-verdict mode) also has a top-level
`minimap2_options` list and the minimap2 version string in `tool_binaries.minimap2.version`. A manifest without
`minimap2_options` predates `--secondary=yes` (AUD3-04): its BAM holds one record per read, so its molecule
verdicts cannot contain `tie` and split exact host/virus ties arbitrarily between `host_best` and `virus_best`.

Read-start hotspot flags are uncalibrated diagnostics. With two or fewer reads,
or unavailable read counts, hotspot assessment is `not_assessed`.

`verdict` is `virus_best` when the best viral `AS` exceeds the best host `AS`,
`host_best` for the reverse, `tie` when equal, and `unaligned` when neither side
aligned. The alignment keeps secondaries with at least 0.8 of the primary score
(`-p 0.8 -N 5`), so an exact host/virus tie is reported as `tie`. When only one
side has an alignment the other scored below that cutoff, so the present side wins. A verdict compares scores of the
emitted alignments; it is not a probability and not a host-contamination call.

### `--splice`: junctions in the reads behind a call

Off by default; needs `--viral-fasta` and minimap2 >= 2.29 (the `splice:sr` preset; an older minimap2 stops the
run before the replay, with no fallback to plain `splice`). The unit is the one of `docs/read_level_evidence.md`: the
member reads (all `read_lineage.tsv.gz` rows with that CB and UB) of molecules that are `counted` and
`virus_best` in `molecule_verdicts.tsv.gz`, with sequences taken from the primary record of
`competitive_reads.raw.bam`. `viral_reads.umi_dedup.fasta` is not used. The reads are aligned to the viral
contigs that those reads aligned to in the competitive BAM, not to the host. A molecule supports a junction
when any member read does. In competitor mode (`--competitor-fasta`) no verdicts exist, so
`splice_summary.tsv` has one `not_assessed` row and nothing is computed. With no counted virus-best molecule
the row is `not_evaluable` and carries the five counts.

Junction rules (named constants in `src/viralscan/_internal/splice.py`): primary alignments only (no secondary,
supplementary or unmapped record); at least 8 aligned bases (`MIN_ANCHOR`) on each side of an N, up to the
next N or the read end; intron length 20 bp (`MIN_INTRON_LENGTH`) to 100,000 bp (`MAX_INTRON_LENGTH`, also
minimap2's `-G`); NM over aligned bases at most 0.08 (`MAX_MISMATCH_FRACTION`); soft clips at most 0.25 of the
read (`MAX_CLIP_FRACTION`). An alignment that fails the last two reports no junction; an N that fails the first
three is refused alone. Refusals are counted in `junction_calls_rejected` and, per rule, in the manifest.

Annotated introns come only from the gap between consecutive `exon` rows of one `transcript_id`. A genome whose
GTF has only CDS rows (for example HHV-6B AF157706.1) gets `annotation_status =
intron_matching_not_evaluable` and an empty `annotated`: CDS gaps are never treated as introns.
`annotated_introns_available` and `no_annotated_introns` (exon rows, no gaps) mean matching was evaluated.

**What it means.** A viral-only alignment: a junction supports viral RNA processing. It does not establish the
origin of the molecule, infection or reactivation. Ambient RNA and integrated genomes give spliced viral reads
too: ciHHV-6 expresses U90 and U100 (Peddu 2019, doi:10.1128/JVI.01418-19). Molecules the kallisto index never
captured are outside the check.

### `--html`: a read browser for a call

Off by default; needs `--viral-fasta` and is refused in competitor mode. `viralscan evidence plot --evidence-dir DIR
--html` writes the same page for an existing evidence directory (it replaces the figures in that call). It needs the
viral genome from `--viral-fasta`, or from `splice/target_genome.fa` of an earlier `--splice` run; `--annotation GTF`
adds the gene track (`evidence run --html` takes the run's viral GTFs). The post-hoc call does not rewrite
`evidence_manifest.json`; the page's receipt records the manifest hash it was built from.

The page is one file. igv.js 2.15.11 (MIT; `src/viralscan/vendor/igv/`, licence shown in the page and shipped in the
wheel) runs with `loadDefaultGenomes: false`, so it fetches no genome list. Genome, BAMs and genes are `data:` URIs;
a Content-Security-Policy meta tag blocks every other request. The page works from any directory with no network.

Population and sampling (named constants in `src/viralscan/_internal/igv_html.py`): the reads are the **primary** viral
alignments of the member reads of counted virus-best molecules (`docs/read_level_evidence.md`), from
`competitive_reads.raw.bam`. A member read whose primary alignment is on the host is never drawn; the page counts
them. Per viral contig, at most `MAX_READS` = 4000 reads are drawn uniformly without replacement with seed
`SEED` = 20261103 (per-contig seed `"<seed>:<contig>"`), and at most `MAX_SPLICED` = 1500 reads of
`splice/splice.bam` that carry a junction accepted by the `--splice` rules. igv.js shows at most 10000 reads per
window. If the page would exceed `MAX_HTML_BYTES` = 25,000,000 bytes, the draw is halved until it fits (never below
`MIN_READS` = 100, then the page is refused) and the page states the new cap.
With no counted virus-best molecule (or no `molecule_verdicts.tsv.gz`) no page is written: `evidence run --html` logs a warning and the manifest lists no page; `evidence plot --html` stops with an error.

Gene track: one BED12 row per transcript (per gene when there are no transcript rows); exons give the blocks,
else CDS rows, else the span. A CDS-only gene reaches out to the UTR ends of its gene row and is split into
copies where its CDS are more than `COPY_GAP` = 10 kb apart (terminal repeats). A feature longer than
`MAX_FEATURE_BP` = 20 kb (EBV latency transcripts) is left out; the page lists how many and which.

**What it means.** The page is for looking. It shows no number computed from the drawn sample: the coverage track
is switched off, and the table on the page gives only the size of the population and of the draw per contig. Counts,
junctions and verdicts come from the TSV tables, which use every molecule. Reads are drawn as aligned to the viral
genome; 10x 3' reads are sense to the gene they cover and 10x 5' reads antisense. A read in the browser supports
neither infection nor reactivation by itself.

### `results/evidence/<genus>/` and `log/auto_evidence.done`

Written only with `--auto-evidence` (off by default; PLAN `ANDET-04`), which needs
`--host-fasta` and a viral-only FASTA (`--viral-fasta`, default `viral.fa` next to the index).
After detection, `viralscan evidence run` runs with host confirmation once for each
detected Anelloviridae genus in `results/viral_summary.tsv`, skipping `detection_source =
alignment_only` rows, whose reads the kallisto replay cannot see. Each `<genus>/` holds the
normal `viralscan evidence run` outputs, including `evidence_manifest.json`; the evidence is
diagnostic and does not by itself confirm infection. `log/auto_evidence.done` lists the
genera processed, or `none`.

### Competitor mode (`--competitor-fasta`)

With `--competitor-fasta` and `--competitor-manifest`, the competitive FASTA
holds target, host, and alternate/related/decoy references, so a two-sided
host-versus-virus verdict is undefined. `molecule_verdicts.tsv.gz` and
`molecule_verdict_summary.tsv` are **not written**, and the manifest records
`competition.molecule_verdict = "not_produced_in_competitor_mode"`. The run
needs a fresh, empty output directory. Everything is diagnostic only.

| Output | Description | Kind |
|--------|-------------|------|
| `molecule_competition.tsv` | One selected (CB, UMI, reference) representative per molecule: `selected_reference_id`, `selected_class`, `n_candidate_alignments`, `candidate_classes` (semicolon-joined), `mapping_quality`, `identity`, `alignment_span`, `ambiguity_class` (`emitted_multiclass`, `candidate_search_not_exhaustive`, or `unresolved`), `status` (`selected`, `unresolved`, or `failed`), `candidate_search`. Molecules with no alignment are kept as `unresolved` with blank selection fields | observation |
| `competitor_summary.tsv` | One row: molecule and read counts (`n_molecules`, `n_reads_total`, `n_reads_sampled_blast`, `n_unsampled_*`, `n_no_hit_reads`, `n_failed_reads`), `fraction_<class>` per BLAST diagnostic class, `median_target_minus_related_bitscore`, `median_target_minus_host_bitscore`, `blast_status`, `competitor_manifest_sha256`. Fractions use the **sampled UMI representatives** (one read per molecule, `viral_reads.umi_dedup.fasta`) as the denominator (`blast_fraction_denominator`), so they are molecule fractions and are blank when BLAST failed; molecule counts come from the exact lineage | diagnostic flag |
| `blast_identity.tsv` | Per sampled read: `diagnostic_class`, `top_class`, tied hits (`tie_classes`, `top_tied_hits`, `n_top_tied_hits`), `search_status`, and best hit, bitscore, identity and coverage per class (`target`, `same_group`, `related`, `host`, `decoy`). Reads with no hit are kept as `no_hits` rows | diagnostic flag |
| `competition_failure.txt` | Present only when competitive alignment or BLAST failed; lineage and status artifacts are kept and `competition.qc_status` is `failed` | diagnostic flag |

Candidate search is limited to the alignments minimap2 emitted
(`-ax sr --secondary=yes -p 0.8 -N 5`: the `sr` preset alone is `--secondary=no`; here secondaries scoring at least
0.8 of the primary are kept, at most 5 per read), so
`candidate_classes` is evidence of competition, never an exhaustive search.
`unresolved` molecules are not counted for or against any reference.

The `competition` block of `evidence_manifest.json` records:

| Field | Description | Kind |
|-------|-------------|------|
| `mode`, `manifest_sha256` | `explicit_manifest` and the SHA-256 of the competitor manifest file | observation |
| `sequence_hash_normalization` | How FASTA records were hashed for the manifest check (`uppercase_remove_whitespace_DNA_IUPAC`) | observation |
| `tie_delta`, `sampling_seed`, `max_sampled_reads` | BLAST tie tolerance, sampling seed, and the sampled-read cap (500) | observation |
| `molecule_representative`, `candidate_search` | Representative rule (`corrected_CB_UMI_reference_rank_v1`) and search scope (`emitted_alignments_only`) | observation |
| `minimap2_options`, `minimap2_candidate_policy` | Aligner options and the statement that the secondary policy is not exhaustive | observation |
| `blast_status`, `qc_status` | `not_assessed`, `assessed`, or `failed` | observation |
| `extraction_status`, `n_extracted_reads`, `n_candidate_molecules` | `extracted` or `empty`, with the extracted read count; `n_candidate_molecules` is written only on the `empty` path (0) | observation |
| `interpretation` | Always `diagnostic_only` | diagnostic flag |
| `molecule_verdict` | `not_produced_in_competitor_mode` (see above) | observation |
| `summary`, `failure` | Copy of the `competitor_summary.tsv` row; failure message when `qc_status` is `failed` | diagnostic flag |

`r1_tso_fraction` is deliberately not reported here: exact-lineage reads carry
corrected on-list barcodes only, so a TSO-in-R1 fraction would be about zero by
construction.

Contamination, expected 3-prime bias, and subgenomic-RNA-like patterns remain
`not_assessed` unless a suitable negative-control or target-specific model is
available. No diagnostic flag is an automatic biological conclusion.

---


## Exploratory high-burden plots and opt-in evidence diagnostics

When visuals are enabled, `plots/SuperExpressor_<virus>.png` shows allocated viral
molecules across the run's called-cell mask and highlights cells classified as
super-expressors by a depth- and ambient-aware three-gate model: (1) upper-tail
Poisson excess over the empty-droplet `ambient_viral_fraction_ub95` null (or
host-depth proportional null when empty droplets are unavailable) at BH FDR
`q < 0.01`, `>= 2` molecules, viral fraction `>= 1e-3`, and `>= 5x` fold
enrichment; (2) an adaptive deterministic 1- vs 2-component Gaussian mixture BIC
check (`delta_BIC > 10`, separation `>= 0.5` dex, high-mode posterior `>= 0.95`)
on positive cells when `>= 20` positive cells exist, falling back to Gate 1 when
unimodal; and (3) `>= 2` distinct viral genes in `counts_unique` for multi-gene
viruses. When host depth is unavailable, calling falls back transparently to the
legacy `se_threshold` cutoff (default `10`). Both `n_super_expressors` and the
legacy fixed-cutoff count `n_high_burden` are reported, along with threshold-free
concentration metrics (`viral_gini`, `viral_gini_positive`, `top_1pct_viral_share`)
and `n_uncalled_high_burden` to flag high-burden apoptotic barcodes sitting
outside `called_mask`. This is descriptive high viral burden, not proof of infection.

The matching TSV contains every barcode in that universe, including exact zeros:
`barcode`, `viral_molecules`, `host_molecules`, `is_called`, `null_expected`,
`rank_observed`, `rank_null`, followed by the statistical columns
`viral_fraction`, `se_null_expected`, `se_fold_enrichment`, `se_pvalue`,
`se_qvalue`, `se_high_mode_prob`, `n_unique_viral_genes`, and
`is_super_expressor`. Missing host depth and null values are blank. The JSON
records sample, virus, count layer/allocation method, cutoff, `null_status`,
`denominator_kind`, universe/display/zero/high-burden/super-expressor sizes,
statistical model metadata (`se_method`, `se_null_basis`, `se_regime`,
`se_delta_bic`, Gini/top-1% shares, uncalled high-burden audit), display floor,
truncation limit, software identity, host partition source, called-mask source,
and the called-cell file digest when available. The host-depth null excludes all
viral features and uses the same called cells as the observed curve. Without host
depth it is `not_estimable` and no null curve is drawn. Standalone callers without
a mask are explicitly labelled `all_barcodes`.

Only the PNG applies a 0.5 display floor and a 50,000-rank cap, both labelled.
Neither changes the TSV. The standalone `scripts/super_expressors.py` summary (in the
ViralScan-reproducibility repository since `REPO-SPLIT-01`, not in the package)
resolves `--called-cells-file`, then `<run>/results/called_cells.tsv`, or stops with an error.
`--denominator viral_positive_called` reproduces the historical subset statistic
with a warning. Its final `denominator_kind` column distinguishes that statistic
from a complete called-cell percentage. Empty input still produces the full header.

### Accession coverage map

```bash
viralscan evidence plot --coverage-map --evidence-dir results/evidence/target \
    --target 'VIRUS|accession' --annotation genes.gtf
```

This opt-in command reads `competitive_reads.raw.bam` and exactly one
`competitive_reads.<mode>_dedup.bam`; it never replays FASTQs or adds a workflow
rule. `--target` must equal the BAM reference name. It is optional only when the
BAM contains one explicitly classified viral reference. `--annotation` is optional;
its seqid must equal the target, or (viral references only) the bare accession
after `CLASS|`; the matched seqid is recorded in the JSON. All feature coordinates must lie within the BAM
reference length. Features need not extend to the final reference base. Both BAMs
must agree on target length. Known transcript accessions and whole-reference exon
placeholders are labelled `reference-transcript coverage`; genome tracks are
omitted for them. Explicit origin-spanning coordinates are split into two blocks.

The figure has one coverage track, deduplicated depth (molecules), above a `+` strand
lane and a `-` strand lane of gene boxes with a head at the 3' end. Raw depth is not
drawn; it stays in the `.tsv.gz`. Boxes come from exons, else CDS, else the gene
row. CDS-only genes reach the ends of their gene row, and one gene annotated in both
terminal repeats is drawn once per copy (CDS blocks more than 10 kb apart). Genes or
transcripts longer than 20 kb (for example spliced EBV latency transcripts) are not
drawn; the caption states how many. Only the 8 most covered genes with reads are
labelled (red boxes), in up to three rows per lane with no two labels overlapping; a
label that fits no row is dropped and counted. Unstranded genes are drawn but never
labelled. The JSON adds `coverage_track` and a `gene_track` object: genes drawn,
genes left out for length, labelled and unplaced names, the caption, and every drawn
gene with its mean deduplicated depth.

The evidence directory receives `coverage_map.<target>.png`, `.pdf`, `.tsv.gz`,
and `.json`. The compressed table uses 1-based inclusive `position`/`end` and
`raw_depth`/`dedup_depth`, including zeros. Above five million bases, at most
50,000 bins report mean depth including uncovered bases. JSON records input BAM
hashes, annotation digest, reference length, bin size, software identity, and status:
`ok`, `no_coverage`, `annotation_missing`, `annotation_mismatch`,
`target_not_in_bam`, or `transcript_reference`. `no_coverage` takes precedence
for empty tracks; `annotation_status` remains available separately. Invalid
annotation/target inputs raise an error and write a status JSON when a target is
known. Existing comparison PNGs also show uncovered viral bases correctly; their
raw and deduplicated depth TSVs and samtools depth policy are unchanged.

### Candidate evidence review

```bash
viralscan evidence run --review-candidates --run-dir completed/ --sample SAMPLE \
    --output completed/SAMPLE/posthoc/evidence/review
```

This opt-in diagnostic writes `evidence_review.tsv` in the output directory (default `posthoc/evidence/review_candidates/`), one row per
Anelloviridae candidate, including below-gate and `alignment_only` candidates.
Columns are `virus_name`, `detection_source`, `detected`, `evidence_source`,
`n_reads`, `n_unique_cb_umi`, `complex_body_fraction`, `reagent_fraction`, `status`,
`reason_codes`. The sample namespace is the containing run directory.

Kallisto candidates use existing exact replay (`kallisto_replay`); STAR-only
candidates use the retained `anello_align/Aligned.sortedByCoord.out.bam`
(`star_bam`). Streams are never added together. Missing BAMs yield
`evidence_source=none`, `status=not_assessed`, `alignment_bam_missing`.
Unsupported sources yield `unsupported_source`; unavailable corrected tags or
sequence metrics remain `not_assessed`. STAR evidence never supplies kallisto EC
metrics. `detected` and primary count files are unchanged. A saved typed config
may set `review_candidates: true` for an already opt-in auto-evidence run; this
adds no default DAG rule.

### Pool-scoped tier-2 molecule fingerprint

```bash
PYTHONPATH=src python scripts/swap_check.py pool_manifest.tsv --tier2 --out fingerprints.tsv
```

Only distinct libraries with matching declared `pool_id` and `whitelist` are
compared. The script prefers `intermediate/kb-python/output.resolved.sorted.bus`, falls back
to `intermediate/kb-python/output.corrected.bus`, and resolves corrected CB–UMI compatibility
using the run's EC map, transcript mapping, and Virus Identity table. A shared key
must have the same viral target. This is a descriptive shared-origin diagnostic,
not a definitive swapping label.

The tier-2 TSV reports observed/expected shared keys, an empirical upper-tail
p-value, status/reasons, and `insert_confirmation=not_assessed`. Insert confirmation
is not implemented, including when BAMs exist. The `<out>.json` sidecar records
BUS sources/digests, the seed (default 42), 1,000 permutations, and the null rule:
permute recipient barcode labels within its observed library, preserving the
per-barcode molecule loads and UMI/target associations. The p-value is
`(1 + number of permuted overlaps >= observed) / 1001`. Missing BUS or identity
inputs and a degenerate collision null yield `not_assessed`, never a zero p-value.
No count or detection field is changed. Scientific calibration remains deferred;
none of these diagnostics changes the frozen validation gate.
