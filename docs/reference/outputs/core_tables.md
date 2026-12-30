# Core Run & Summary Outputs

This page documents the core tables, completion receipts, expression normalization, and AnnData layers written by every standard `viralscan run`. See the [Output reference](../../output_reference.md) for the directory layout and [Column vocabulary](../../output_reference.md#column-vocabulary).

## `run_complete.json`

Written at the run root (beside `run_manifest.json`) only after every sample has finished, and again in the new result directory of `rerun multimap`. It is the completion marker: a run without it was interrupted or is still in progress. Fields: `schema_version`, `run_fingerprint` (must equal the manifest's), `viralscan_version`, `samples`, `completed_at`, and `artifacts`, a map of `<sample>/<path>` to sha256 for the narrow set `results/viral_summary.tsv`, `results/virus_identity.tsv`, `results/multimap_evidence.tsv` and `kb-python/counts_unfiltered/adata_multimap.h5ad` (each only if present).

The marker is deleted whenever a run starts, resumes or overwrites, and never touched by post-hoc commands. New runs set `completion_marker: true` in `run_manifest.json`; `viralscan check run` then treats a missing marker, a fingerprint mismatch or an artifact hash mismatch as an error. Runs whose manifest lacks the field only get a warning for a missing marker. Schema: `schemas/v3/run_complete.schema.json`.

A `--resume` keeps the first attempt's `chemistry_detection` and `tool_binaries` blocks and logs its own in `resume_attempts` (a list of `{at, chemistry_detection, tool_binaries}`). `Runtime` in a sample's `summary.txt` adds up the finished attempts, so a resume that finds nothing to do leaves it unchanged.

`run_manifest.json` also carries `defaults_status`. It is `provisional` whatever the version string, including release candidates: the defaults, including `multimap_method` (`host-conservative-em-cell-af`), are not yet validated against the truth panel (gate G5), so any number from such a run is provisional. It becomes `final` once G5 has closed and the defaults are approved (PLAN `DEF-FREEZE-01`). Like `completion_marker`, the field is outside `run_fingerprint`, so `--resume` still matches older manifests.

Two more `run_manifest.json` fields are also outside `run_fingerprint`. `input_paths` maps each hashed input (`<option>:<index>`, as in `input_fingerprints`) to its resolved absolute path, so `viralscan check run` finds the inputs from any working directory; manifests without it fall back to the option value. `fetched_reference` is written by an `--ncbi-accession` run once the NCBI FASTA and GTF have been fetched or read from the cache: the accessions and the sha256 of both files. On `--resume` a different hash is refused (the accession changed upstream); use `--force`.

---

## `virus_identity.tsv`

Tab-separated, one row per gene of the index: whether it is viral and which
virus it belongs to. The `analysis` step builds it from the index t2g, whose
fifth column is each transcript's genome accession, joined to the packaged
virus catalogue. On every cell-calling path, detection and multimapping stop when a kb matrix
column is not listed in the table (another run's table; re-run the analysis step to rewrite it)
and warn once when viral table genes are absent from the matrix (they cannot carry counts).

| Column | Description | Kind |
|--------|-------------|------|
| `gene_id` | Gene ID as in the index | observation |
| `genome_accession` | t2g column 5: the genome (GTF seqname) of the gene; empty for a pre-v3 t2g | observation |
| `status` | `catalogued` (accession in the catalogue), `uncatalogued` (in the viral GTF set, not catalogued; the run warns), `host`, or `legacy_prefix` (pre-v3 t2g, named by prefix maps) | observation |
| `viral` | `true` / `false` | observation |
| `virus_key` | One virus: `taxid:<n>`; `taxid:<n>\|<strain>` for one isolate of a segmented virus whose taxid several isolates share; `genus:<genus>` for anelloviruses; `accession:<acc>` for uncatalogued genomes; `name:<name>` for the legacy fallback | observation |
| `virus_name` | Display name of the virus: the curated name, else the NCBI organism | observation |
| `organism`, `taxid`, `species`, `genus`, `family` | NCBI organism and taxid of the genome; `species`/`genus`/`family` are the catalogue's GenBank labels, frozen at submission and not comparable across viruses (EBV: "Human gammaherpesvirus 4", Herpesviridae; EBV type 2: "Human herpesvirus 4 type 2", Orthoherpesviridae) | observation |
| `species_taxid`, `species_ncbi`, `genus_ncbi`, `subfamily_ncbi`, `family_ncbi` | NCBI Taxonomy lineage of `taxid` from the packaged `data/virus_taxonomy.tsv` (PLAN `TAXO-01`; regenerate with `extras/build_virus_taxonomy.py`): EBV types 1 and 2 share species taxid 3050299 *Lymphocryptovirus humangamma4*. Empty for uncatalogued genomes and for NCBI "… sp." bins (unclassified isolates are not one species). Tables written before this change lack these columns and still read | observation |
| `segment`, `strain` | Segment and strain/isolate of the genome, when recorded | observation |
| `sibling_group` | Near-identical viruses that allocation can move molecules between (e.g. `HHV-4` for EBV types 1 and 2) | observation |
| `risk_class` | `eve` for families with endogenous or ubiquitous-commensal risk, `low_complexity` for a known low-complexity read-artefact risk. **Blank means unknown (not assessed), not "no risk"**; a blank row is not evidence that the virus is free of endogenous or artefact risk | diagnostic flag |
| `role` | `decoy` for lab-contaminant decoy genomes | diagnostic flag |

A run with no viral gene in its index stops at this step.


## `viral_summary.tsv`

Tab-separated, one row per candidate virus: every virus with signal in the
all-barcode screen, whether or not it passes the called-cell detection gate. The
`detected` column carries the gate result; filter on it for the detected set.
Since ANDET-09 an anellovirus that only the alignment branch saw also gets a row
(`detection_source = alignment_only`, kallisto counts 0); see the anellovirus
alignment branch below.

`viral_summary_core.tsv` (same step, same rows, same values) keeps 12 of these columns for a
first look: `virus_name`, `role`, `detected`, `viral_molecules_total_est`, `infected_called_cells`,
`n_called_cells`, `pct_infected_called`, `viral_molecules_per_10k_est`, `claim_scope`,
`host_homology_status`, `ambient_assessment` and `denominator_note`. In Python,
`run.summary(core=True)` reads it. Both tables are listed in `table_columns.json`.

| Column | Description | Kind |
|--------|-------------|------|
| `virus_name` | Human-readable virus name | observation |
| `role` | Curated reference role from `virus_identity.tsv`: `target`, `contaminant`, `endogenous` or `decoy`. Empty means uncurated/unknown, including legacy runs without role metadata. Shown in the HTML report as Reference role. This label does not filter counts or establish infection; contaminant, endogenous and decoy signals require interpretation in that context. Conflicting nonempty roles within one virus are rejected | diagnostic flag |
| `reference_risk_flags` | Pipe-separated reference-context cautions for endogenous sequences, vector/reagent contaminants and possible chromosomally integrated HHV-6. Flags do not filter counts or diagnose integration | diagnostic flag |
| `viral_molecules_total_est` | Unique viral molecules plus allocated ambiguous molecule mass, over all barcodes | model estimate |
| `infected_barcodes` | Barcodes (all of them, empty droplets included) whose summed allocated molecules across the virus's genes reach `--infected-min-molecules` (default 2.0); not confirmed infection. Cells with less than that are in `infected_subthreshold_cells` | model estimate |
| `n_barcodes` | Number of barcodes in the count matrix (**all** barcodes, called or not) | observation |
| `pct_infected_barcodes` | `infected_barcodes / n_barcodes × 100` (all-barcode denominator; secondary to `pct_infected_called`). **Blank (NA) in a two-step (`--host-filter starsolo`) run**: the viral matrix holds only barcodes with a non-host read, so there is no usable all-barcode denominator; see `denominator_note` | model estimate |
| `infected_subthreshold_cells` | Cells (all barcodes) with `0 <` summed molecules `<` `--infected-min-molecules`: fractional multimapper or EM weight that does not make a cell infected. Counted, never dropped | model estimate |
| `infected_subthreshold_called` | The same, restricted to called cells | model estimate |
| `background_molecules` | Viral molecules (allocated molecule estimate) in barcodes that are **not** called cells (empty droplets), i.e. `viral_molecules_total_est` minus the molecules in called cells. They never count toward the detection gate. Molecules outside called cells can come from ambient RNA, barcode swapping or empty droplets; this column does not tell which. With `--cell-calling none` every barcode is called and it is 0. The `ambient_*` and `soup_*` columns below size and test this signal | model estimate |
| `detected` | `true` when the virus passes the called-cell gate: at least `--detection-min-cells` (default 1) called cells are infected, **and** the called cells hold at least `--detection-threshold` of its molecules in total (compared with a relative tolerance of 1e-6, the same as the infected-cell rule, so a molecule split over several genes whose float shares sum to just under 1 still counts as 1). `false` marks a candidate that has signal in the all-barcode screen but misses the called-cell gate (for example, signal only in empty droplets). Passing is candidate evidence, not a confirmed infection, and does not exclude ambient RNA | evidence tier |
| `viral_molecules_per_10k_est` | Viral molecule estimate divided by full-matrix molecule estimate × 10,000. **Blank (NA) in a two-step run** (the full matrix is the virus-only matrix, so the ratio would read 10,000 whatever the load) and **blank (NA) when the index has no host genes** (a virus-only index or unavailable gene identity; never a silent virus-only fallback; MECH-F); see `denominator_note` | model estimate |
| `denominator_note` | Why `pct_infected_barcodes` and `viral_molecules_per_10k_est` are blank, in a two-step run, or why `viral_molecules_per_10k_est` alone is blank when the index has no host genes (`pct_infected_barcodes` keeps its barcode denominator); empty otherwise (combined-index runs, values unchanged) | diagnostic flag |
| `n_called_cells` | Number of **called** cells (real, non-empty droplets) — see cell-calling below | observation |
| `infected_called_cells` | Infected called cells (same `--infected-min-molecules` rule) restricted to the called-cell set | model estimate |
| `pct_infected_called` | `infected_called_cells / n_called_cells × 100`; a called-cell candidate-support rate, not a biological infection rate. **Within-run only** — see below | model estimate |
| `infected_comparable` | Candidate-support cells over the strategy-independent denominator | model estimate |
| `n_comparable_cells` | Barcodes clearing an absolute host-UMI floor (200 molecules), intersected with the called set | observation |
| `pct_infected_comparable` | `infected_comparable / n_comparable_cells × 100`. Use this to compare runs that used different host-filtering strategies. **Blank (unavailable), not 0, when `n_comparable_cells` is 0 or blank**: no cell cleared the floor, or host depth is unavailable, so the rate is undefined | model estimate |
| `sibling_crossmap_note` | Text note when the virus has near-identical siblings that allocation can move molecules between and its `molecules_unique` is at least 50 times lower than the dominant sibling's (or zero while allocated molecules are above zero); the note names both the unique counts and the allocated totals; empty otherwise | diagnostic flag |
| `molecules_unique` | All-barcode molecules compatible only with genes of this virus (two genes of one virus still count). Larger than the gene-level `viral_molecules_unique` of `multimap_evidence.tsv`. Blank without multimapping or an identity table | observation |
| `molecules_compatible` | All-barcode molecules compatible with any gene of this virus, each counted whole (also those shared with another virus or the host). `molecules_unique` ≤ `viral_molecules_total_est` ≤ `molecules_compatible` under every method | observation |
| `unique_fraction` | `molecules_unique / molecules_compatible`: how much of the signal reads can place on this virus alone | observation |
| `aggregate_note` | When `unique_fraction` < 0.05 (`ASSIGNMENT_UNIQUE_FRACTION_MIN`), the total is mostly an allocation: the note names the species and, if needed, genus row of `viral_summary_by_species.tsv` / `viral_summary_by_genus.tsv` and their unique fractions. A label only; it changes no count or `detected` call | diagnostic flag |
| `accession_breadth` | Fraction of the virus's **index** genes with ≥1 molecule in any barcode (endogenous-element artefact check: an EVE concentrates on 1–2 loci, a genuine infection spreads across its genes). Before 2026-10-04 it was computed over the detected genes only and was always 1.0 (`ANDET-01`). Gene-level breadth, not genome-coverage breadth | diagnostic flag |
| `n_features_supported`, `n_index_genes` | Tier measure F and its ceiling (`calibration.freeze_scope`, Q135): the number of the virus's index genes whose summed `adata.X` over the **called cells** is ≥1 molecule (fractions kept; ≥1, not >0, so 0.5 + 0.5 over two cells counts and a 0.5/0.5 split over two genes does not), and the number of index genes. A virus with fewer index genes than the cutoff `f` cannot reach `probable` | observation |
| `host_viral_ambig_fraction` | Host-virus mixed molecules over (unique viral + mixed) molecules, from the `counts_unique` and `counts_host_viral_ambiguous` layers, so it does not depend on the multimap method. NA only when both are 0 | diagnostic flag |
| `eve_risk` | Flag copied from the identity table's `risk_class` (`eve` families: germline endogenous viral elements). No shipped family has it: Anelloviridae were cleared on 2026-10-03, because no germline human anellovirus EVE is known (F-019 revised the original basis) | diagnostic flag |
| `artifact_risk` | `low_complexity` when the virus's family is prone to low-complexity read artefacts (poly-G no-signal reads, poly-A sinks; F-019, F-021), otherwise empty. Today this is Anelloviridae only. It is a label, **not a filter**: anelloviruses are commensal and a real call is expected. Check reads with `viralscan evidence run` | diagnostic flag |
| `claim_scope` | What the call may claim. `screening_only` for Anelloviridae (by catalogue family; genus-name fallback on legacy indexes): no orthogonally confirmed anellovirus-positive sample exists (`REF-10`), so a call is a screen, never a confirmed infection or a sensitivity claim. Empty means no scope restriction | diagnostic flag |
| `host_homology_status` | Genome-level host homology of the virus's reference genomes, read from `reference_manifest.json` beside the index (populated when built with a host genome D-list): `measured` (every genome), `partial` (some) or `not_measured` (none, or no manifest). `not_measured` is not zero homology; indexes built without a host genome, or by another builder, always report it (the build now logs a warning when it records this status, AUD3-05) | observation |
| `host_homology_max_identity` | Highest minimap2 `asm10` identity of any alignment of the virus's genomes to the host genome (maximum over genomes). Empty when `not_measured`. No threshold is applied; where reads land is the evidence route's question (`ANDET-02`, `REF-08`) | observation |
| `host_homology_max_query_coverage` | Fraction of the genome covered by its longest host alignment (maximum over genomes). Empty when `not_measured` | observation |
| `host_homology_max_aligned_bases` | Length in bases of the longest host alignment (maximum over genomes). Empty when `not_measured` | observation |
| `ambient_viral_fraction` | Viral molecules over total molecules in the **ambient barcodes**: barcodes that are not called cells and hold at most 100 molecules (the EmptyDrops ambient floor). Total molecules are host plus viral (a two-step run takes the host part from STARsolo `GeneFull/raw`). Blank, never 0, when the screen is `not_assessed` | model estimate |
| `ambient_viral_fraction_ub95` | One-sided 95 % exact Poisson upper bound on that fraction (`f_U`; with no viral molecule in the ambient barcodes it is `2.996 / total ambient molecules`). The bound, not the point estimate, enters the test, so a clean run does not look enriched by default | model estimate |
| `n_ambient_barcodes_with_virus` | Ambient barcodes with any viral molecule mass (`> 0` on the detection layer) | observation |
| `soup_expected_cells_max` | `E1`: the expected number of called cells that ambient RNA alone could push over the infected rule (`--infected-min-molecules`), taking the whole droplet to be soup (contamination fraction `rho = 1`, the largest soup any `rho <= 1` gives): the sum over called cells of `P(Poisson(f_U × N) ≥ ceil(rule))`, `N` the cell's total molecules. Called cells absent from the viral matrix (two-step runs) are included | model estimate |
| `soup_expected_cells_ge2_max` | `E2`: the same with at least two molecules (soup rarely puts two in one cell, infection often does) | model estimate |
| `soup_tail_p_cells` | Upper Poisson tail `P(X ≥ infected_called_cells)` with mean `E1`. A small value means ambient RNA at any `rho <= 1` would rarely give this many infected called cells. It assumes independent soup counts, so over-dispersed soup or PCR duplicates make it optimistic | model estimate |
| `viral_depth_spearman` | Spearman correlation of viral molecules with total molecules over the called cells (zeros included). Soup scales with droplet size, but infected cells may also be larger. Blank below 3 infected called cells | diagnostic flag |
| `ambient_assessment` | `soup_rejected_rho1` (`soup_tail_p_cells` below 0.05), `soup_sufficient` (at or above 0.05, including when no called cell is infected) or `not_assessed`. **Descriptive: `detected` and every tier ignore it** (decision 2026-10-12, M-03). It is a weak necessary screen: `soup_rejected_rho1` does not show infection, replication, or that the cells are the source (doublets, uptake), and `soup_sufficient` means "not separable from soup", not "absent" or "soup". `not_assessed` for `--cell-calling none`/`knee`, no ambient barcode, no called cell, a virus-only index with no host depth, a two-step run without STARsolo `GeneFull/raw` totals, and alignment-only rows | diagnostic flag |
| `ambient_basis` | One sentence: the level and tail used, or the reason it is `not_assessed`. It always says that swapping between libraries is not assessed in a single run (see `scripts/swap_check.py` below) | diagnostic flag |
| `detection_source` | `kallisto`, `kallisto+alignment` (anellovirus with ≥1 genus-unique alignment molecule) or `alignment_only` (the alignment branch saw it, kallisto did not) | evidence tier |
| `alignment_status` | Anellovirus rows only: `ok`, `disabled` (`--no-anello-align`), `skipped_no_host_filter` or `skipped_no_anello_index`. Empty for other viruses | diagnostic flag |
| `alignment_reads` | Host-unmapped reads STARsolo aligned to the virus's genomes | observation |
| `alignment_unique_reads` | Of those, reads with a single placement (NH = 1) | observation |
| `alignment_molecules_unique` | Distinct (CB, UB) among reads whose every placement is this virus; STARsolo-corrected barcodes, homopolymer UMIs dropped | observation |
| `alignment_cells_unique` | Barcodes holding those molecules (all barcodes, not only called cells) | observation |
| `alignment_median_identity` | Median over accessions of the per-accession median `1 − NM / aligned bases` (edit-distance identity, indels included). **Read it beside `alignment_median_query_coverage`**: normalised by *aligned* length, so a soft-clipped 34-nt perfect match scores 1.0 exactly like a full-length one | observation |
| `alignment_median_query_coverage` | Median fraction of the read that took part in the alignment (aligned bases / read length). The soft-clipped remainder is where falsifying evidence hides — in the covid case the whole TSO sat in it | diagnostic flag |
| `alignment_accessions` | Genomes of this virus with ≥1 aligned read | observation |
| `alignment_start_sites` | Distinct read start positions, summed over accessions; one hotspot gives a low number | diagnostic flag |
| `alignment_homopolymer_fraction` | Read-weighted fraction of aligned reads carrying a ≥15-nt homopolymer (the F-019/F-021 artefact class). **Not diagnostic on its own**: a genuine 3′-end read carries a poly-A tail by definition | diagnostic flag |
| `alignment_complex_body_fraction` | Read-weighted fraction of aligned reads whose *body* — the sequence after any leading TSO/TruSeq reagent and 5′ of the first ≥15-nt homopolymer run — is ≥20 nt and either has dinucleotide entropy ≥2.0 bits or has ≥25 nt (the whole body, if shorter) inside the alignment. A genuine 3′-end read is `[complex viral sequence][untemplated poly-A]` and scores ≈1; a TSO/poly-A chimera has no body and scores ≈0. **Measures complexity, not viral origin**: G/C/A mosaic chimeric bodies (2.1–2.9 bits) and Alu or other non-viral bodies also score 1. Read it with `alignment_reagent_fraction` and `alignment_median_query_coverage` | diagnostic flag |
| `alignment_reagent_fraction` | Read-weighted fraction of aligned reads carrying reagent in a shape no genuine molecule has: forward TruSeq R1 (an adapter chimera), or the 10x TSO (either orientation, ≤2 mismatches, or a read starting inside it) **not** followed by a complex body — the `TSO|poly-T` zero-length insert. A TSO followed by a complex body is not counted: 10x documents TSO at the R2 start on full-length short molecules. Reverse-complement TruSeq after the poly-A is read-through on a short genuine insert and is not counted either | diagnostic flag |
| `alignment_r1_tso_fraction` | Read-weighted fraction of aligned reads whose R1 — raw barcode + UMI (`CR`/`UR`, else `CB`/`UB`) — contains TSO sequence (any 15-mer, ≤1 mismatch). The bead oligo defines those positions, so this is a chimera by construction; empty when no read carried an R1 tag | diagnostic flag |
| `alignment_splice_reads` | Aligned reads with an `N` CIGAR operation (spliced) | observation |
| `alignment_breadth` | Read-weighted mean over the virus's genomes of the fraction of genome bases covered by any aligned record (`breadth` in `anello_alignment_by_accession.tsv`, secondary placements included). **A label, never a gate**: 5′ capture concentrates true reads near the start site, so a low value does not argue against a call, and the F-005 ≤3.41 % line is not applied. Anellovirus alignment branch only (off by default); empty otherwise and for rows without breadth | diagnostic flag |
| `alignment_breadth_unique` | The same, counting only single-placement (NH = 1) records, so secondary placements cannot make related genomes look covered. Same caveats; not a gate | diagnostic flag |
| `alignment_breadth_max` | Breadth of the single best-covered genome of this virus (maximum of the per-accession `breadth`, circular-safe: positions are taken modulo the genome length). The read-weighted mean in `alignment_breadth` dilutes a well-covered genome among many sparsely covered relatives; this does not. Reporting only: not a gate, no call changes. Anellovirus alignment branch only; empty otherwise | diagnostic flag |
| `alignment_breadth_unique_max` | The same, counting only single-placement (NH = 1) records (maximum of `breadth_unique`). Reporting only | diagnostic flag |
| `star_reads_primary` | `--star-confirm` only. Host-filtered reads whose primary STAR record (host+virus index) lies on one of this virus's contigs (counted once per read, however many accessions of the virus it hits). Empty when the flag is off | observation |
| `star_reads_any` | `--star-confirm` only. Reads with any record (primary or secondary) on this virus's contigs. A read on several accessions of one virus counts once. 0 when STAR placed nothing; empty when the flag is off | observation |
| `star_molecules` | `--star-confirm` only. Distinct (CB, UB) pairs STARsolo itself assigned to a GeneFull feature on this virus's contigs (Unique mode, strand respected). This is not read support: STAR leaves multimapping, intergenic and wrong-strand reads out of it, so use `star_reads_any` for read counts. It is a Unique-mode, repeat-depleted lower bound: a read with NH > 1 gets no UB even when every placement is on the same viral contig, so reads in terminal or internal repeats (herpesvirus direct repeats, repetitive anellovirus regions) drop out and `star_molecules` can be 0 or tiny next to a large `star_reads_any`. Not comparable to the kallisto molecule counts and not usable as a per-cell infection count | observation |
| `star_host_competing` | `--star-confirm` only. Reads with a viral record that also have a `HOST\|` record: the host-competition count the kallisto call cannot see | diagnostic flag |
| `star_other_virus` | `--star-confirm` only. Reads with a record on this virus that also have a record on a different virus (another accession of the same virus does not count) | diagnostic flag |

**Reading the artefact columns (F-019, update 2026-10-04).** The pileup
position, the homopolymer fraction and the identity are each equally consistent
with a genuine 3′-end read, so none of them settles anything alone: 10x 3′
chemistry sees only transcript ends, and an artefactual poly-A read lands on the
genome's longest templated A-tract, which in an anellovirus sits at the polyA
site. Judge a call on `alignment_complex_body_fraction`,
`alignment_reagent_fraction` and `alignment_r1_tso_fraction`, with
`alignment_median_query_coverage` beside the identity. A call with
complex-body ≈ 1, both reagent columns ≈ 0 and coverage ≈ 1 is real evidence;
complex-body ≈ 0 with reagent > 0 is the chimera class.

**These columns are filled only when `--anello-align` is on**, which is not the
default (PLAN `ANDET-09e`). On a default run an anellovirus row carries
`alignment_status = disabled` and these columns are empty, and the only
artefact signal is `artifact_risk`. Empty is "not measured", never "clean".
Note also that the branch's own `--outFilterMatchNminOverLread 0.80` already
rejects most chimeras before they are counted, so a branch run reports few of
them — the columns describe what survived that filter, not the raw library.

All of these are **labels, never filters**. Anelloviruses are a commensal
virome, so a call is biologically expected, and every homopolymer-based filter
removes precisely the genuine 3′-end reads it would take to prove one — such
evidence *bounds* a real infection, it never excludes one (user, 2026-10-04).

**Two denominators.** The all-barcode `pct_infected_barcodes` field is diluted by empty
droplets; `pct_infected_called` uses only the declared called-cell set and is the
appropriate denominator for a per-cell candidate-support rate. The field names
are retained for schema compatibility and do not establish infection. The v3
`auto` default uses an external called-cell list when one is supplied and
otherwise runs DropletUtils EmptyDrops. The approximate knee caller is explicit
only and is never a fallback. It is sensitivity-only and must not supply
reported numbers: on real libraries it calls empty droplets as cells. With `cell_calling=none`, the `*_called` columns
equal the all-barcode values.

**Two-step runs.** With `--host-filter starsolo` the kallisto matrix holds only barcodes
that carry a non-host read (host-filtered barcodes), so dividing by it gives 100 %
and 10,000 molecules per 10k for any virus present. `pct_infected_barcodes` and
`viral_molecules_per_10k_est` are therefore written as NA (blank in the TSV, `NA` in
`summary.txt` and the HTML report), with the reason in `denominator_note`. Use
`pct_infected_called` (denominator: the host called cells) or `pct_infected_comparable`.
The same data gave `0.04` / `0.0156` with a combined index and `100.0` / `10000.0` in two-step
mode before this change, while both called and comparable rates agreed (`0.2`).

**Report headline.** `report.html` leads with the called-cell rate
(`pct_infected_called`: the run summary and the main table, with the infected-called and
called-cell counts), and its "high" badge (above 1 %) uses that rate; the comparable rate
stands in when there are no called cells. The all-barcode rate is shown beside it,
labelled secondary.

**Three denominators, and why the middle one is not comparable across runs.**
`pct_infected_called` divides by the called cells *of this run*, and cell calling
runs after host subtraction, so the denominator moves with the strategy. Host filtering changes the number of called cells and the number of viral molecules by different factors, so the reported prevalence can rise while viral molecules fall; that is why `pct_infected_called` inverts across strategies. Note that the published covid *Alphatorquevirus* signal was an artefact of poly-G no-signal reads (most) and host-homologous reads (the rest) (F-005, F-019); low-level divergent anellovirus is not excluded. `pct_infected_comparable` uses an absolute host-UMI floor that host filtering cannot move, so it is the field to use across strategies; `pct_infected_called` remains the within-run primary.

**`summary.txt` wording.** The per-virus lines lead with the called-cell figures
(`<n>/<n_called_cells> called cells with viral reads (<pct>%)`) and give the all-barcode
figure second, labelled as such; they also report the sub-threshold and background counts
when nonzero. The gene table is headed "Candidate viral Gene IDs" because it is the
all-barcode screen. A virus that fails the called-cell gate is marked `CANDIDATE ONLY`
(with "no infected called cell" when `infected_called_cells` is 0), and a closing "Detection gate:"
paragraph states the rule in force (`--detection-min-cells`, `--infected-min-molecules`,
`--detection-threshold`) and lists the candidate-only viruses. "Official name of viral load
detected" lists only viruses with `detected` true. A parser of the old "cells infected (x%)"
phrasing must be updated.

**Count layer.** V3 summaries use `adata.X`, the complete selected-method
molecule matrix. `counts_unique` and `counts_ambiguous_allocated` are disjoint
and sum to `X`. Nonzero molecule support is candidate evidence; biological
interpretation requires calibrated evidence and may still require orthogonal
confirmation. The separate read-level workflow supplies diagnostics rather than
an automatic infection call.

---

## `sensitivity.tsv`

Tab-separated, one row per virus **in the index**, written on **every** run;
an undetected virus gets a row (`MECH-B`,
2026-10-04; before then only detected viruses had rows). Answers the question
a zero otherwise cannot: *is there nothing there, or did we not look hard enough?*

| Column | Description | Kind |
|--------|-------------|------|
| `virus_name` | Virus the row describes | observation |
| `observed_molecules` | Molecules attributed to the virus. For an undetected virus: the count in the detection matrix below the gate (`0` when there is none), so a nonzero value here with `detected = false` is a count below the gate, not an inferred absence | observation |
| `detection_threshold` | The sample-level gate that decided the call, applied to the virus's molecules summed over all its genes and, for the final call, over the **called cells** only (`--detection-min-cells` also applies; empty-droplet molecules are `background_molecules` in `viral_summary.tsv`). Before 2026-10-04 it was applied per gene, which could miss a virus spread thinly across genes | observation |
| `detected` | The actual detection decision: the virus cleared the gate. Not inferred from the count, so a nonzero `observed_molecules` with `detected = false` is a count below the gate (a negative, not an absence) | observation |
| `capture` | Measured recovery of the positive control, only on rows that control certifies; **empty** otherwise (the depth-only floor is not printed as a measurement) | observation |
| `capture_measured` | `true` only if the capture term came from a valid positive control whose scope covers this virus: never a default, another virus's control, a failed control or an over-recovered one | diagnostic flag |
| `capture_status` | Why: `measured`, `not-measured` (no control configured), `control-out-of-scope` (a control was measured but its scope does not cover this row, including every `panel_mechanics` control), `control-failed`, `control-over-recovered`, `control-gene-missing` | diagnostic flag |
| `lod95_per_10k` | True viral molecules per 10k host molecules at which the virus would be reported with at least 95 % probability, **adjusted by the effective capture** (1.0 when capture is not measured, so the depth-only floor; a measured capture above 1 is clamped to 1) <!-- viralscan-claim:lod95-poisson-depth-floor status=validated_v3 -->. `NA` when `index_kind` is `virus_only` or `gene_identity_source` is `unavailable` (no host depth to express it against; LOD95-DEPTH-01) | model estimate |
| `lod95_molecules` | **Required true** molecules at that limit: `2.996 x detection_threshold / capture`. For `depth > 0` it equals `depth x lod95_per_10k / 1e4`. At capture 0.5 and threshold 1 it is 5.991, not 2.996 | model estimate |
| `lod95_expected_observed_molecules` | **Expected observed** molecules at that limit: `2.996 x detection_threshold`, independent of capture. `lod95_molecules x capture` equals this | model estimate |
| `lod_interpretation` | `informative` / `adequate` / `shallow` / `insufficient-depth`, from the capture-adjusted `lod95_per_10k`. `NA` in the same runs | diagnostic flag |
| `depth_only_sufficient` | The LOD95 at capture 1.0 (depth alone) is in the `informative` band (at most 0.01 per 10k). `NA` in the same runs | diagnostic flag |
| `depth_sufficient` | The capture-adjusted `lod95_per_10k` is in the `informative` band. Legacy column, defined this way: it equals `depth_only_sufficient` for every row without a measured capture, and is stricter where capture costs depth. `NA` in the same runs | diagnostic flag |
| `sensitivity_eligible` | `depth_sufficient` **and** `capture_measured`: an adequate, measured sensitivity estimate exists for the row. Says nothing about the result | diagnostic flag |
| `informative_negative` | `sensitivity_eligible` **and not** `detected` **and not** `lod95_is_floor`. Always `false` for a called virus. Always `false` in the same runs | diagnostic flag |
| `negative_blockers` | `;`-joined reasons `informative_negative` is false: `detected`, `capture-not-measured`, `depth-insufficient`, `depth-not-certifiable` (depth fields `NA`), `lod95-is-floor` (see `lod95_is_floor`). Empty when it is true | diagnostic flag |
| `expected_molecules_at_1_per_10k` | Expected observed molecules for a virus at 1 estimated molecule per 10k host molecules (cf. `viral_molecules_per_10k_est`). `NA` in the same runs (virus-only index or unavailable gene identity) | model estimate |
| `p_detect_at_1_per_10k` | Probability of clearing the threshold at that abundance. `NA` in the same runs | model estimate |
| `p_zero_at_lod95` | ≈ 0.05 by construction; reported so the arithmetic is checkable | model estimate |
| `notes` | Why the LOD is a bound rather than an estimate, when a row is zero, etc. | diagnostic flag |
| `lod95_is_floor` | `true` when the run's detection gate asks for more than one molecule in one cell (`infected_min_molecules` above 1, the default is 2.0) or for more than one cell (`detection_min_cells` above 1). The LOD95 is then a pooled-library Poisson depth floor: it ignores that cell rule, so a virus at the limit is not guaranteed the stated 95 % probability of being reported. No LOD95 number changes; `informative_negative` is `false` and `negative_blockers` gains `lod95-is-floor`. `false` when both settings are 1 | diagnostic flag |
| `capture_lo`, `capture_hi` | Exact (Clopper-Pearson) 95 % interval of `capture`, read as `observed` of `expected` planted molecules (`scipy.stats.binomtest(...).proportion_ci(method="exact")`). **Empty** when `capture` is empty, or when the recovered or planted count is not a whole number or the control over-recovered. Reported only: the LOD95 still uses the point estimate `capture` | model estimate |

Two molecule counts, deliberately separate: **required true molecules**
(`lod95_molecules`) is how many viral molecules must be present, **expected observed
molecules** (`lod95_expected_observed_molecules`) is how many of them survive k-mer
capture and are counted. They coincide only at capture 1.

All four outputs (`sensitivity.tsv`, `positive_control.json`, `summary.txt` and
`report.html`) are rendered from the same per-target records, so for every target they
agree on whether capture was measured, whether it applies, whether the negative is
informative and why. The "LOD95" statements are probabilities under stated assumptions
(Poisson sampling of quantified molecules in the selected count layer, the stated
capture, a fixed gate), not a guarantee that a virus above the limit would have been
reported.

**`informative_negative` is always `false` under ViralScan 1.0 default settings (`infected_min_molecules = 2.0`), and default 1.0 runs do not certify negative absence.**
Under the default cell-level rule (`infected_min_molecules = 2.0`), `lod95_is_floor` is `true`,
so `lod95_per_10k` is reported purely as a pooled-library Poisson depth floor (not a certified
detection limit) and `negative_blockers` includes `lod95-is-floor`. Depth is rarely the
limiting term in practice: a deep library with 10 M quantified called-cell host molecules
yields a depth-only floor of `0.003` estimated viral molecules per 10k host molecules
(inside the `informative` band). What cannot be measured from inside a run is the k-mer
**capture** term. As a **substitution-only heuristic** (exact for i.i.d. substitutions
against one target; 90 bp, k=31; it ignores indels, sequencing error and competition
from the host and other panel members, so it is not a measurement) capture falls to
0.25 at 10 % sequence divergence, 0.063 at 15 % and 0.013 at 20 %. <!-- viralscan-claim:capture-cliff-substitution-model status=validated_v3 --> Without
a measured capture term and a matching 1-molecule/1-cell gate (`lod95_is_floor = false`),
a negative cannot be certified at any depth.

Depth is the sum of the count matrix, **not** raw reads: only quantified
molecules can be detected, and the two differ substantially — in this repo's own
benchmarks, pseudoaligned-read counts exceed quantified-molecule counts by
roughly 2x, so substituting reads for molecules would understate the LOD95 by
about the same factor. The Poisson floor was verified by molecule-level
downsampling of the bundled EBV LCL run: P(detect) stayed 1.0000 down to 1,270
downsampled reads and first reached 0 at 127.

## `positive_control.json`

Written on every run. Present so a negative can be audited.

| Field | Description | Kind |
|-------|-------------|------|
| `status` | `not-configured` / `measured` / `failed` / `over-recovered` / `gene-not-in-reference` | diagnostic flag |
| `certifies_negatives` | `true` only when `informative_negative_targets` is non-empty, i.e. at least one undetected row has a measured, in-scope capture, adequate adjusted depth, **and** `lod95_is_floor = false` (always `false` under default `infected_min_molecules = 2.0`). A run with a valid control on a shallow library, on a virus that was called, or under default 1.0 cell thresholds is `false` | diagnostic flag |
| `scope`, `target` | What the control certifies: `exact_sequence`, `virus_key` (rejected until a transfer calibration exists) or `panel_mechanics` (certifies no virus); `target` names the virus. A control with no scope is treated as `panel_mechanics` and warns | diagnostic flag |
| `certified_targets` | The sensitivity rows whose capture was measured in the control's scope (`capture_measured` in `sensitivity.tsv`); never panel-wide. A called or shallow row can be listed here without being an informative negative | diagnostic flag |
| `informative_negative_targets` | The subset of `certified_targets` that is also an informative negative (`informative_negative` in `sensitivity.tsv`) | diagnostic flag |
| `capture_used_for_sensitivity` | The control's raw recovery ratio when at least one row used it, else `null` | observation |
| `scope_note` | Plain-language statement of what was and was not certified | diagnostic flag |
| `gene`, `expected_molecules`, `observed_molecules`, `capture` | The recovery ratio | observation |
| `implied_divergence` | Per-base divergence whose substitution-only heuristic capture matches, by bisection; `null` when unidentifiable | model estimate |
| `implied_divergence_note` | Labels `implied_divergence` as the substitution-only heuristic, never a measurement | diagnostic flag |

### Receipt-verified `exact_sequence` controls

An `exact_sequence` control certifies only with a checksum-bound receipt
(`--positive-control-receipt JSON`). The receipt has these required fields: `schema_version`
(`3.0.0`), `gene`, `accession_version`, `sequence_sha256`, `index_sha256`,
`reference_fasta_sha256`, `expected_molecules` (> 0), `count_layer`, `count_strategy`
(`kb_count` or the multimap method), `reference_manifest{path,sha256}` and
`evidence{path,sha256}`; relative paths resolve against the receipt's own directory.
`positive_control.json` then adds the fields below. Failed or unavailable verification forces
an empty `certified_targets` and `certifies_negatives = false`.

| Field | Description | Kind |
|-------|-------------|------|
| `verification_status` | `verified`, `failed` or `unavailable` | diagnostic flag |
| `verification_detail` | Which check failed or why verification was unavailable | diagnostic flag |
| `certification_status` | `single_accession_group`, or `group_contains_other_accessions` when the target's group has other accessions (no certification) | diagnostic flag |
| `resolved_target`, `accession_version`, `sequence_sha256` | The target the receipt resolved to through the virus identity table | observation |
| `receipt_sha256`, `receipt` | Digest and verbatim copy of the receipt | observation |
| `measurement_archive{path,sha256}` | The immutable copy `results/control_receipts/<sha256>.json`, written by exclusive create | observation |
| `archive_error` | Set when the archive could not be written; the run then fails | diagnostic flag |

Supply a control with `--positive-control-gene` and `--positive-control-molecules`
(both required together), and state what it covers with `--positive-control-scope`
(and `--positive-control-virus-key`). `failed` means the planted control was invisible, which
makes every negative in that run uninterpretable. `over-recovered` means more was
recovered than planted — the control is not spike-in-specific — and is treated as
no measurable loss, which is the optimistic direction.

Add `--require-positive-control` to fail the run outright when nothing is
detected and no capture term could be measured.

---


## `per_cell_viral.tsv`

Tab-separated, one row per infected cell × virus combination, for every candidate
virus of `viral_summary.tsv` (`detected` true or false). A cell is listed for a virus only
when its summed allocated molecules reach `--infected-min-molecules` (the rule behind
`infected_barcodes`); sub-threshold cells are counted in `viral_summary.tsv`
(`infected_subthreshold_cells`) and are not listed here. Rows with `is_called_cell` false
are barcodes outside the called-cell set.

| Column | Description | Kind |
|--------|-------------|------|
| `barcode` | Cell barcode | observation |
| `virus_name` | Virus name | observation |
| `viral_molecules_total_est` | Viral molecule estimate for this cell from the selected-method matrix | model estimate |
| `molecules_total_est` | Full selected-method molecule estimate for this cell | model estimate |
| `viral_fraction` | Viral molecule estimate divided by full molecule estimate | model estimate |
| `is_called_cell` | Boolean flag: whether the barcode is in the primary called-cell denominator (see cell-calling above) | diagnostic flag |

---


## `report.html`

A self-contained HTML file with:

- Run metadata (date, parameters, sample names)
- QC summary table
- Per-virus detection table with normalised metrics
- Multimapping evidence table with unique and ambiguous viral support
- Embedded histogram plots (base64 PNG)
- Interpretation guidance

UMAP clustering annotations are written to the interactive UMAP HTML files
when `--umap` is supplied. The UMAP is viral-inclusive (viral genes are in the embedding); the
annotated p-value comes from a nearest-neighbour permutation test on a separate viral-free host
graph and is descriptive only: it does not distinguish infection from ambient RNA, uptake or
doublets. Virus overlays use the downstream detected-row filter.
Rows with `detected = false` are excluded. A legacy summary without `detected`
warns and retains all rows. Malformed flags in a newer summary stop processing.
Blank flags are retained only for `detection_source = alignment_only` rows.

With `--scautoqc`, the H5AD objects also store `scautoqc_*` per-cell QC metrics,
cellwise/clusterwise flags, QC cluster labels, and
`obsm['scautoqc_X_umap_qc']`. The generated `umap_scautoqc_*.html` plots use
that QC-space embedding and show only the called cells. The step runs after detection and
scores the barcodes in `results/called_cells.tsv`; other barcodes keep NA flags and NaN
coordinates. The scored count is stored in `uns['scautoqc']['n_cells_scored']` and in
the JSON `log/scautoqc.done`. The legacy UMAP count/gene filter is unchanged. Ensembl-indexed
features are annotated through Scanpy's Ensembl BioMart queries; the resulting
gene symbols and mitochondrial membership are cached in
`results/scautoqc_gene_annotations.tsv`.

Open in any modern browser — no internet connection required.

---

## `cell_type_enrichment.tsv`

Tab-separated, one row per detected virus and labeled cell type. Written only
when `--cell-type-labels cell_types.csv` is supplied.

| Column | Description | Kind |
|--------|-------------|------|
| `virus` | Virus name | observation |
| `cell_type` | Cell-type label from the CSV | observation |
| `n_infected` | Legacy-named field: labeled cells with candidate molecule support in this cell type, using the selected-method matrix | model estimate |
| `n_total` | Total labeled cells of this type | observation |
| `pct` | `n_infected / n_total × 100` | model estimate |
| `OR` | One-sided Fisher exact odds ratio | model estimate |
| `pvalue` | Raw Fisher exact p-value | model estimate |
| `padj` | Benjamini-Hochberg adjusted p-value across all tested `(virus, cell_type)` rows in the table together | model estimate |

Input CSV requirements: identical duplicate barcode labels are accepted.
Conflicting labels for one barcode stop processing.
A cell is counted as infected when its total molecules for the virus are at
least `infected_min_molecules * (1 - 1e-6)` (the `1e-6` relative tolerance
accounts for floating-point EM totals such as `1.999999` vs `2.0`).

```text
barcode,cell_type
AAACCCAAGAGT-1,T cell
AAACCCAGTGCA-1,Monocyte
```

Barcodes must match `adata.obs_names`. If no barcodes overlap, ViralScan skips
the enrichment table and logs a warning.

---

## `count_audit.tsv` and `molecule_audit`

One row per sample (also stored as `adata.uns["molecule_audit"]`), validated against `schemas/v3/count_audit.schema.json`. The molecule fields (`input_molecules`, `resolved_molecules`, `unique_molecules`, `ambiguous_molecules`, `unresolved_molecules`, `ignored_read_multiplicity`, `allocated_ambiguous_mass`) count only what survives barcode correction. The off-list drop fields (PLAN `MECH-F`) record what correction removed:

| Column | Description | Kind |
|--------|-------------|------|
| `barcode_correction` | Who corrected: `viralscan` (user on-list, `bustools correct` re-run), `kb` (kb's own corrected BUS), or `none` | observation |
| `bus_records_raw`, `bus_reads_raw` | Records / reads in kb's raw `output.bus` | observation |
| `bus_records_after_correction`, `bus_reads_after_correction` | Records / reads in the corrected BUS that molecule resolution used | observation |
| `offlist_dropped_records`, `offlist_dropped_reads` | Raw minus corrected: barcodes off the on-list with no unique one-mismatch neighbour. Reads is the figure comparable to kb's "reads on the whitelist" in `inspect.json` | observation |
| `bus_totals_source` | `bustools_inspect`, or `not_corrected` (then drops are 0 and the raw/corrected totals are absent) | observation |

| `offlist_barcode_molecules` | Distinct CB-UMIs in the BUS whose barcode is not in the kb barcode list. They are not molecules of this run, so they sit outside `input_molecules` and the conservation identity | observation |

The off-list fields are optional in the schema, so audits written before them still validate.

## `viral_summary_by_species.tsv` and `viral_summary_by_genus.tsv`

PLAN `TAXO-01`. Reads often cannot tell related viruses apart (EBV types 1 and 2, HSV-1 and HSV-2), but they
can tell the species or genus. One row per species or genus with at least one compatible molecule; groups come
from the NCBI lineage columns of `virus_identity.tsv` (a virus with no lineage is its own group; anelloviruses
keep their `ANDET-05` genus). Molecules are counted in the multimap pass and stored per cell in
`adata_multimap.h5ad` (`obsm["viral_groups_unique" | "viral_groups_compatible" | "viral_groups_host_shared"]`,
columns named by `uns["viral_groups"]`); they do not depend on the multimap method, so `rerun multimap` keeps
them valid. Written header-only when multimapping is off or the run has no identity table.

| Column | Description | Kind |
|--------|-------------|------|
| `level` | `species` or `genus` | observation |
| `group_key`, `group_name` | `species:taxid:<n>` / `genus:<name>`, or the virus key when there is no lineage; display name | observation |
| `members`, `n_members` | Indexed viruses in the group (`\|`-joined `virus_name`), with or without molecules | observation |
| `molecules_unique` | All-barcode molecules whose compatible genes are all viral genes of this group | observation |
| `molecules_package_total` | Sum of the selected-method matrix (`X`) over the group's genes: the members' `viral_molecules_total_est` added up | model estimate |
| `molecules_compatible` | All-barcode molecules compatible with any gene of the group, counted whole | observation |
| `molecules_host_shared` | Of those, molecules also compatible with a host gene | observation |
| `unique_fraction` | `molecules_unique / molecules_compatible`; report the lowest level where it is high | observation |
| `*_called`, `n_called_cells_unique`, `n_called_cells_compatible` | The same over called cells, and called cells holding at least one such molecule | observation |
| `multimap_method` | Method of `molecules_package_total` | observation |


## Expression normalization

UMAP preprocessing and detected raw host-response inputs use shifted-log
normalization: Scanpy `normalize_total(target_sum=None)` uses its default
median-library scaling, then `log1p` applies the natural logarithm
with pseudocount one. There is no fixed TP10K target. The host-only PCA graph
computes its library totals after excluding viral genes; host-response normalization
is within each analyzed cohort. Existing QC/HVG thresholds are unchanged.

Input count files and count layers are preserved. Host-response raw-depth covariates
are captured before normalization; inputs already marked as log-normalized are
preserved. The existing raw-input detection heuristic still applies. Its manifest's
`raw_input_normalization` field describes this conditional preprocessing policy;
source identity and logs distinguish it from older TP10K runs. Feature selection,
embeddings and fitted results can change; rerun downstream analyses in new output
roots when adopting this method. Previous outputs are not rewritten. Scanpy version
is recorded in the host-response
normalization policy; its treatment of zero-count rows can depend on representation
and version. Empty rows remain empty, with raw counts and depths preserved.

Reference: [Single-cell best practices: shifted logarithm](https://www.sc-best-practices.org/preprocessing-visualization/normalization/#shifted-logarithm).


## AnnData files (`.h5ad`)

The AnnData objects can be loaded with [scanpy](https://scanpy.readthedocs.io/):

```python
import scanpy as sc

adata = sc.read_h5ad("output/sample/intermediate/kb-python/counts_unfiltered/adata_multimap.h5ad")
print(adata)
# Layers: counts_unique, counts_ambiguous_allocated, plus diagnostic layers
```

Every layer of `adata_multimap.h5ad`, in the order `scripts/multimap.py` writes them. Rows are
barcodes, columns are genes; values are bustools-resolved molecules (`count_schema_version` 3.0.0).

| Layer | What it holds | Kind |
|-------|---------------|------|
| `counts_unique` | Molecules that resolve to one gene | observation |
| `counts_ambiguous_allocated` | Ambiguous molecules, allocated by the selected method (`uns["multimap_method"]`) | model estimate |
| `counts_multimap_equal` | Ambiguous molecules split equally among compatible genes | model estimate |
| `counts_multimap_host_conservative` | Mixed host-virus molecule mass allocated only among compatible host genes | model estimate |
| `counts_multimap_unique_weighted` | Heuristic split weighted by unique-gene evidence plus a pseudocount | model estimate |
| `counts_multimap_sibling_weighted` | Equal split with within-group shares changed for sibling viral genes | model estimate |
| `counts_unique_viral` | Unambiguous viral molecules, kept for auditing and layer 2 | observation |
| `counts_host_viral_ambiguous` | Host-virus ambiguous molecules, split equally among their viral genes only | observation |
| `counts_host_viral_selected` | Part of the selected allocation placed on viral genes from host-virus ambiguous molecules | model estimate |
| `counts_host_viral_selected_{equal,host_conservative,unique_weighted}` | The same diagnostic per method, so a `rerun multimap` swap keeps the evidence tiers consistent | model estimate |
| `counts_viral_ambiguous_upper` | Upper bound: each ambiguous molecule with any viral-compatible gene, its whole mass split equally among its viral genes only | model estimate |

`adata.X` = `counts_unique + counts_ambiguous_allocated` (complete selected-method matrix). Per-cell
per-virus group matrices sit in `obsm["viral_groups_{unique,compatible,host_shared}"]` (names in
`uns["viral_groups"]`). To load without the diagnostics, read `X` and `counts_unique` only.

Four alias layers written by earlier versions are gone (output change, 2026-11-01): `counts_original` is `counts_unique`, `counts_corrected` is `counts_ambiguous_allocated`, `counts_combined` is `adata.X`, and `counts_host_viral_selected_sibling_weighted` is `counts_host_viral_selected_equal` (`rerun multimap --multimap-method sibling-weighted` reads the latter). Older h5ads keep the old names; the package reads the new name and falls back to the old one.

---

## Bulk RNA-seq outputs (`viralscan bulk`, experimental)

When run with `viralscan bulk` (experimental arm; thresholds are provisional and unvalidated against held-out bulk ground truth), ViralScan writes fragment-level quantification tables under `<sample>/results/` and a stacked `combined_summary.tsv` at the run root. `viral_summary_core.tsv` retains the 12 core columns (`sample`, `virus_name`, `virus_key`, `taxid`, `detected`, `est_counts`, `tpm`, `rpm`, `n_genes_expressed`, `n_genes_indexed`, `lod95_rpm`, `evidence_status`).

| Column | Description | Kind |
|--------|-------------|------|
| `sample` | Sample name (from `--sample`, R1 stem, or `--samplesheet`) | observation |
| `virus_name`, `virus_key`, `taxid` | Display name, canonical key, and NCBI taxid from `virus_identity.tsv` | observation |
| `detected` | `True` when `est_counts >= --min-counts` (default 10.0), `n_genes_expressed >= --min-genes` (default 1), and `rpm >= --min-rpm` (default 0.5) | evidence tier |
| `est_counts`, `tpm`, `rpm` | Summed unconstrained kallisto transcript `est_counts` (no host-conservative masking), `tpm`, and reads per million pseudoaligned fragments (`rpm`) | model estimate |
| `n_genes_expressed`, `n_genes_indexed`, `gene_breadth` | Number and fraction of indexed viral genes with `est_counts >= 1.0` (filters sub-fragment EM dust) | observation |
| `top_gene`, `top_gene_counts` | Highest-count expressed viral gene ID and its `est_counts` | observation |
| `lod95_rpm` | Gate-consistent fragment-level Poisson 95% detection-limit floor (`NA` on virus-only indices); see `lod95_is_floor` in `sensitivity.tsv` | model estimate |
| `lod95_is_floor` | `True` when multi-gene or other gate rules make `lod95_rpm` a lower bound rather than an exact 95% detection limit (`informative_negative` is always `False` in bulk runs) | diagnostic flag |
| `claim_scope`, `eve_risk`, `host_homology_loci` | Reference-level caveats copied from `virus_identity.tsv` and index metadata | diagnostic flag |
| `evidence_virus_best`, `evidence_host_best`, `evidence_tie`, `evidence_virus_best_frac` | Competitive `minimap2` fragment verdicts (`AS` margin 5) when `--evidence` is enabled; blank otherwise | observation |
| `evidence_coverage_breadth`, `evidence_mean_depth` | Target viral contig breadth and mean depth from `viral_reads.bam`; blank when `--evidence` is off | observation |
| `evidence_status` | Competitive evidence category (`supported`, `host_dominated`, `ambiguous`, `weak`, `no_reads`, `contig_missing`, or `not_run`) | evidence tier |

