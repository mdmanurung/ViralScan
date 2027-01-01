# Gene Programmes, Optional Arms & Post-Hoc Outputs

This page defines optional pipeline arms (`--gene-programs`, `--anello-align`,
`--star-confirm`, and `--host-h5ad`), `posthoc/` directory layouts, and
`viralscan discover run` outputs. See the
[Output reference](../../output_reference.md) for the directory layout and
[Column vocabulary](../../output_reference.md#column-vocabulary).

## `gene_program_summary.tsv` and `gene_program_cells.tsv`

Second-layer viral gene-program classification applied to viruses detected by
layer 1; generated only when `--gene-programs` is enabled.

### Motivation: why aggregate viral gene sums fail

Summing latent and lytic gene counts directly produces misleading classifications
when viral loci overlap. On the bundled latently infected EBV lymphoblastoid
cell line (LCL) dataset (`SRR12682296`), naive gene-set summation yields:

| | UMI |
|---|---:|
| LATENT (10 genes) | 236,342 |
| LYTIC (12 genes) | 247,633 |

An aggregate latent-to-lytic ratio of **1.15** in a latently infected cell line
is an alignment artefact rather than biology: `EBNA-1`—expressed from the latent
episome across latency I–III—registers only 920 UMI (~155× below `BHLF1`). This
distortion arises from pervasive overlapping-ORF cross-mapping, because EBV
latent transcripts span regions densely populated with nested and antisense
lytic ORFs, causing short reads to cross-map in both directions. Aggregate
gene-set totals therefore cannot separate latent from lytic programmes.

The mechanism is directly visible in per-marker counts from an illustrative
pre-curation benchmark of the same LCL run comparing the uniquely-placing count
layer against multimapping allocation:

| marker | programme | uniquely-placing | multimap-allocated |
|---|---|---:|---:|
| `BARF1.2` | latent | **13,668** | 0 |
| `BNLF2a` | latent (subsequently removed) | **0** | 49,662 |
| `BNLF2b` | latent (subsequently removed) | **0** | 45,108 |
| `BZLF1` | productive | **0** | 9,308 |
| `BMRF1` | productive | **0** | 45,005 |
| `BcLF1` | productive | **6,609** | 59 |

On the uniquely-placing layer, the canonical lytic initiator `BZLF1` receives
**zero** molecules (consistent with latency) and `BARF1.2` retains 13,668
molecules, whereas multimapping allocation shifts reads onto `BZLF1` (9,308) and
`BMRF1` (45,005).

:::{note}
**Marker curation and current LCL benchmark.** Several markers present in the
illustrative table above were subsequently excluded from the B-cell latency
catalogue based on kinetic-class evidence: `BARF1` is latent only in epithelial
cancers (nasopharyngeal carcinoma and EBV-positive gastric cancer; PMID
32708965) and `BaRF1.1` encodes lytic ribonucleotide reductase; `BNLF2a`,
`BNLF2b`, and `BHRF1` are early lytic genes (CAGE kinetic class *early*, PMID
29864140), with `BNLF2a`/`BNLF2b` nested inside `LMP-1` and `BHRF1`-locus reads
potentially deriving from latent `EBNA-LP` transcripts (PMID 28950226). For
roseoloviruses, HHV-6A `U90`/`U86`, HHV-6B `U95`, and HHV-7 `U90` are
immediate-early productive markers (PMID 12706083, 33627386, 10573164), leaving
HHV-6A and HHV-7 as `partial` panels without an RNA-observable latency anchor.

Re-evaluating the same EBV LCL dataset on the current curated panel with
barcode correction restricted to EmptyDrops-called cells (**932** called cells
with EBV marker evidence out of 2,763 called cells; superseding earlier
unfiltered all-barcode measurements of 1,679 barcodes):

- **Uniquely-placing layer:** 526 latent, 67 productive, 184 mixed, 155 indeterminate.
- **Allocated layer:** 339 latent, 12 productive.

**0** cells flip from latent on the unique layer to productive on the allocated
layer: of the 526 unique-layer latent cells, 319 remain latent and 207 become
`mixed` under allocation, confirming that cross-mapping primarily injects
spurious lytic evidence rather than draining latent calls to `indeterminate`.
:::

### Classification safeguards

ViralScan enforces four safeguards when calling viral gene programmes:

1. **Overlap-group breadth rather than raw gene counts.** Overlap groups are
   constructed in `extras/build_gene_programs.py` from shared 31-mers rather
   than exon-interval overlaps: two genes are linked if ≥50% of the shorter
   gene's canonical 31-mers (from normalized exon sequences) appear in the
   other, and each group is a greedy maximal clique of that link graph (never a
   transitive chain). Because maximal cliques do not form a minimum partition,
   breadth can still over-count linked genes split across cliques (quantified in
   `ViralScan-reproducibility/analysis/audit_2026-10/aud01_sensitivity.tsv`). In
   EBV, `EBNA-1` forms an independent latent group, `EBNA-2` and `EBNA-LP` share
   one group, and `BTRF1` and `BcLF1` occupy separate groups, preventing
   productive markers such as `BMRF1` from being chained into latent groups.
   Genes within one overlap group cannot provide independent breadth evidence,
   removing the need for aggregate sums.
2. **Uniquely-placing molecule evidence.** Per-cell breadth calling is
   directionally consistent across both count layers (**0** cells shift from
   latent on the unique layer to productive on the allocated layer), while the
   uniquely-placing layer preserves sensitivity. On the pre-curation EBV LCL
   benchmark, unique counts classified **2,240** latent cells versus **1,277**
   on the allocated layer (where 1,263 cells dropped to `indeterminate` as
   cross-mapping shifted latent signal onto lytic ORFs; after excluding `BARF1`
   and `BaRF1.1` on that earlier run, unique versus allocated counts were
   **895** versus **856**, showing that `BARF1.2` accounted for much of that
   initial sensitivity gain).
3. **No latency inference without an RNA-observable anchor.** Viruses whose
   latency programme relies on a single poorly anchored transcript (such as
   HSV-1 `LAT`) cannot support absence-based latency inference; accordingly,
   `latency_observable_in_rna` is `false` and `latent` cannot be assigned.
4. **No absence claim when oligo-dT capture is unverified.** The shipped
   catalogue (`gene_programs.tsv`) annotates each marker with `polya_capture`
   (`yes`, `no`, or `unknown`) and `capture_basis`, indicating whether oligo-dT
   priming (10x 3′ and Drop-seq) is expected to capture the transcript.
   `unknown` is the default and never guessed; `yes` reflects RefSeq mRNA or
   protein-coding CDS annotation rather than empirical transcript capture
   measurement. HSV-1 `LAT` is marked `unknown` because the stable LAT introns
   dominating 3′ scRNA-seq signal are non-polyadenylated and captured solely via
   off-target priming (PMID 38445887), whereas the reference indexes the spliced
   transcript. Affected viruses carry an explicit note in `caveat` of
   `gene_program_summary.tsv` ("no reads on them is not evidence that the
   transcript is absent"). When a *productive* marker has uncertain capture,
   absence-based states (`reactivating` and `latent`) degrade to
   `indeterminate`, mirroring unresolved productive markers. Legacy catalogues
   lacking these columns behave as all `yes`.

### States

| State | Meaning |
|---|---|
| `productive` | ≥`min_breadth` distinct non-overlapping productive overlap groups carry uniquely-placing molecules |
| `latent` | ≥`latent_min_breadth` (default 1) latent overlap group(s), productive breadth below `min_breadth`, **and** `latency_observable_in_rna` is true |
| `reactivating` (**exploratory**) | Productive signal confined strictly to immediate-early markers (`kinetic_class`) in a cell not classified as `productive`, `mixed`, or `latent` (replaces what would otherwise be `indeterminate`). Reachable only for viruses setting `latency_observable_in_rna` true **and** possessing an immediate-early productive marker—currently EBV and KSHV (KSHV ORF50/RTA is curated as immediate-early, though no literature source formally assigns its class and ORF50 alone provides weak evidence because lytic cells express low ORF50 and ORF57 is likewise an 8 h transcript). Never emitted for VZV, HHV-6A/6B, HHV-7, HSV-1/2, or HCMV (`not_applicable`: no latency anchor exists, and HCMV latency resembles low-level late-lytic expression with detectable immediate-early UL122/UL123 transcripts). Also suppressed whenever any productive catalogue marker is unresolved against the index (see `indeterminate`) |
| `mixed` | Both productive and latent criteria satisfied in the same cell. **Load-driven**: under the `any` veto rule, a single latent molecule converts a `productive` cell to `mixed`, inflating the `mixed` fraction at high viral load. Interpret `productive` and `mixed` jointly as "lytic programme present" (`n_cells_lytic_programme` and per-cell `lytic_programme`) rather than interpreting their split biologically. Under `betabinomial` (the default catalogue rule for Human herpesvirus 8 / KSHV in `gene_program_vetoes.tsv`), latent markers trigger a veto only when their molecule count significantly exceeds expected lytic background at that viral load (one-sided beta-binomial test, `mixed_veto_*` columns), reducing spurious `mixed` calls in lytic KSHV `SRR17180394` by 96% (448 → 18) while preserving latent KSHV and BC-1 PEL coinfection calls |
| `indeterminate` | Virus detected without meeting any programme threshold and not classified as `reactivating`—not evidence of absence. Also assigned whenever a productive catalogue marker is unresolved against the index, degrading both absence-based states (`latent` and `reactivating`) to `indeterminate` while leaving positive calls (`productive`, `mixed`) unaffected; recorded in `n_markers_unresolved` and `caveat` |
| `not_applicable` | No gene-programme model exists for this virus (summary rows only) |

### `gene_program_cells.tsv`

One row per called cell × detected virus carrying marker evidence on either
layer: `barcode`, `virus_name`, `state`, `productive_breadth`, `latent_breadth`
(uniquely-placing layer), `selected_state`, `selected_productive_breadth`,
`selected_latent_breadth` (multimap-allocated layer), `evidence_layer`,
`latency_not_observable`, and `lytic_programme` (`true` when `state` is
`productive` or `mixed`; blank on placeholder rows for unmodeled viruses). A
cell is omitted only when all four breadth columns equal 0; cells with
allocated-only evidence (unique breadth 0, selected breadth > 0) are retained so
that `n_cells_*_selected_layer` summary counts remain accurate.

### Coverage and honesty fields

| Column | Description | Kind |
|---|---|------|
| `panel_completeness` | `complete` (EBV and KSHV, capturing both latency and reactivation), `partial` (CMV, HSV-1/2, HHV-6A/6B, HHV-7, VZV, and HPV16), or `not_applicable`. CMV is `partial` because single-cell latency mirrors a low-level late-lytic programme (PMID 29535194), so marker presence alone cannot separate states | diagnostic flag |
| `latency_observable_in_rna` | Whether `latent` is reachable; `false` forces `n_cells_latent` and `n_cells_mixed` to 0 **by construction** | diagnostic flag |
| `evidence_layer` | Fixed as `counts_unique_viral` | observation |
| `min_breadth` | Value of `--program-min-breadth` used | observation |
| `latent_min_breadth` | Minimum distinct latent overlap groups required (fixed at `1`) | observation |
| `productive_min_molecules` | Minimum molecules required per productive marker to count toward productive breadth; latent markers are unaffected (fixed at `1`, i.e. any nonzero integer count) | observation |
| `marker_min_umi` | Minimum molecules required for any marker to count toward breadth (fixed at `0`, allowing positive fractional allocated values to count) | observation |
| `n_cells_lytic_programme` | Sum of `n_cells_productive` + `n_cells_mixed`: called cells exhibiting lytic programme activity. Prefer this aggregate over either component because their split depends on viral load (see `mixed` under States) | model estimate |
| `mixed_veto_rule` | Active veto rule: `any` (one latent-veto molecule converts `productive` to `mixed`) or `betabinomial` (load-aware beta-binomial test); blank for unmodeled viruses | observation |
| `mixed_veto_mean` / `mixed_veto_rho` | Beta-binomial parameters from `gene_program_vetoes.tsv` (mean latent-veto share in lytic cells and overdispersion); empty when no fit exists | observation |
| `mixed_veto_alpha` | Per-cell significance level for the beta-binomial veto; empty unless `mixed_veto_rule` is `betabinomial` | observation |
| `n_cells_with_evidence` | Called cells carrying marker evidence on at least one count layer (formerly `n_cells_total`, values unchanged). Because `run_one` omits `indeterminate` cells with zero breadth across all four columns, this count is smaller than the full scored denominator (`n_called_cells`) | observation |
| `n_cells_indeterminate_with_evidence` | Subset of `n_cells_with_evidence` classified as `indeterminate` (formerly `n_cells_indeterminate`, values unchanged); called cells with zero marker evidence are also `indeterminate` but have no row and are excluded here | model estimate |
| `n_cells_reactivating` | Called cells classified as `reactivating` on the unique layer, or the literal string `not_applicable` whenever `reactivating` is structurally unreachable (all viruses except EBV and KSHV, plus any virus with an unresolved productive marker), preventing structural zeros from being misread as numeric zeros | model estimate |
| `productive_breadth_median` / `latent_breadth_median` | Median productive and latent overlap-group breadth on the uniquely-placing layer | model estimate |
| `n_cells_latent_selected_layer` / `n_cells_productive_selected_layer` | Cell counts obtained by applying the identical rule to the multimap-allocated layer for side-by-side comparison | model estimate |
| `selected_productive_breadth_median` / `selected_latent_breadth_median` | Median overlap-group breadth on the multimap-allocated layer, computed over cells with marker evidence (`n_cells_with_evidence`) rather than all called cells | model estimate |
| `layer1_molecules` | Layer-1 viral molecule total copied from `viral_summary.tsv` for direct cross-layer reference | observation |
| `n_called_cells` | Total scored cells (the full called-cell denominator from `called_cells.tsv`; legacy summaries predating called-cell restriction scored all barcodes in the H5AD, including empty droplets, inflating `n_cells_*`) | observation |
| `n_markers_resolved` | Number of catalogue markers matched in the active index and used for classification; blank in legacy summaries | observation |
| `n_markers_unresolved` | Catalogue markers absent from the active index (matched first by catalogue gene ID, then—on `build ref` indices—by unique gene symbol within the virus's genes). Nonzero values indicate classification on a reduced marker set; `panel_completeness` reflects the full catalogue rather than the reduced index | observation |
| `caveat` | Explicit note summarizing reduced marker coverage, capture uncertainty, or other reliability limits | diagnostic flag |

### Scope

Gene-programme scoring runs strictly on viruses **detected by layer 1**
(`detected` true in `viral_summary.tsv`), skipping both undetected viruses and
candidates failing the called-cell gate (`detected` false; legacy summaries
without a `detected` column are treated as all detected). Nondetection reflects
assay detection limits (`sensitivity.tsv`) and cannot be rescued by layer 2.
Because scRNA-seq is purely transcriptomic, transcriptionally silent DNA
latency—such as a latent HIV provirus, silent integrated HPV genome, or HBV
cccDNA pool—generates no transcripts and is **invisible rather than classified
as latent**.

---


## Anellovirus alignment branch (`anello_align/`)

Because kallisto requires exact 31-mer matches and the bundled anellovirus
reference is clustered at 95% sequence identity, divergent strains can share few
or no exact 31-mers with the nearest indexed genome. Whereas `viralscan evidence`
realigns only reads initially placed by kallisto, this optional branch aligns
**every** host-unmapped read against the panel's anellovirus genomes using
STARsolo, recovering divergent reads missed by pseudoalignment.

The branch executes only when all three conditions hold: `--anello-align` is
passed (off by default), `--host-filter starsolo` is active, and an
`anello_star/` index sits beside the `kb` index (built using
`scripts/build_bundled_panel_ref.py`, which ships only in a git checkout and
not in the sdist or wheel, or added via `--anello-star-only` to an existing
build). If any requirement is unmet, `alignment_status` in `viral_summary.tsv`
records which condition was missing.

STAR alignment settings (`viralscan._internal.anello_align.ALIGN_ARGS`):
- ≥80% of read length aligned with ≤8% mismatches;
- up to 100 placements per read, all retained in the BAM (`NH` reports exact multiplicity);
- two-pass splice-junction discovery;
- unstranded counting;
- barcode correction against the same on-list used by `kb`.

These parameter values serve as baseline settings calibrated on synthetic
anellovirus spike-in benchmarks.

- `anello_align/Aligned.sortedByCoord.out.bam` (+ `.bai`), `Solo.out/`, and
  `SJ.out.tab`: alignment artifacts for direct read inspection.
- `results/anello_alignment_by_accession.tsv`: one row per genome receiving ≥1
  aligned read, prefixed by a `# {json}` header recording the STAR version,
  index path, and barcode whitelist. Columns:
  - `reads`, `unique_reads`;
  - `weighted_reads` (Σ 1/NH; descriptive ambiguity weighting, not EM);
  - `median_nh`, `median_identity`;
  - `breadth` (all placements) and `breadth_unique` (NH = 1 only), preventing
    up to 100 secondary alignments from artificially inflating coverage across
    related genomes;
  - `start_sites`, `homopolymer_fraction`, `splice_reads`;
  - `sense_fraction` (fraction of aligned reads on the forward reference strand).
- `results/anello_alignment_by_virus.tsv`: virus-level summary merged into
  `viral_summary.tsv`.

All alignment-branch metrics serve strictly as **labels, never filters**.
Because anelloviruses form part of the human commensal virome, detections are
biologically expected, and no row constitutes confirmed infection.

---

## STARsolo host+virus confirmation (`star_hostvirus/`)

Running `viralscan run --star-confirm --star-hostvirus-index DIR` realigns
host-filtered reads against a unified STAR index combining host contigs
(`HOST|`) and the viral panel (`VIRUS|`), built once with
`viralscan build star-index`. Retaining up to 100 multimapping placements keeps
host-competing viral alignments visible. Barcodes are corrected against the
chemistry whitelist, and `--strand` maps to `--soloStrand` (`unstranded` when
unset).

The index must use ViralScan's CDS-to-exon annotation schema (manifest schema
`/2`), which adds an `exon` record for every CDS-only viral gene to match `kb`
indexing. Older STAR indices retain gene records only for explicitly
exon-annotated viral genes (for example, 16 of 96 genes for EBV-1), causing
severe undercounting in `star_*` columns; `run` rejects outdated indices and
requires rebuilding with `viralscan build star-index --force`.

- `star_hostvirus/viral.bam` (+ `.bai`): coordinate-sorted `VIRUS|`-only
  records carrying `CB` and `UB` tags; the full host+virus BAM and STAR
  temporary directory are removed after summarization.
- `star_hostvirus/star_read_fates.tsv.gz`: written prior to pruning with one
  row per read carrying a `VIRUS|` alignment—`read_id`, `cb`, `ub`, `primary`
  contig, semicolon-delimited `viral_contigs` accessions, and `host_competing`
  (1 if the read also aligned to a `HOST|` contig). Reads aligning exclusively
  to host contigs are omitted; evaluate host-filter losses using
  `viralscan dev host-loss` with a ground-truth read list.
- `results/star_support_by_virus.tsv`: one row per `virus_name` containing
  `star_reads_primary`, `star_reads_any`, `star_molecules`,
  `star_host_competing`, and `star_other_virus` (identical definitions to
  `viral_summary.tsv`); viruses with no STAR placements report 0.
- `log/star_confirm.done`: completion sentinel.

These metrics act strictly as **labels, not gates**: `--star-confirm` alters no
detection call, evidence tier, threshold, or `detection_source`. Key scope
limitations:

- Evaluates host-filtered reads only (requires `--host-filter starsolo`); reads
  already removed by host filtering are not re-evaluated.
- STAR may miss short fragments or divergent reads pseudoaligned by kallisto,
  so `star_reads_any = 0` does not refute a candidate call.
- STAR discards reads mapping to more than 100 loci
  (`--outFilterMultimapNmax 100`). Terminal and telomeric repeat reads from
  HHV-6A, HHV-6B, and HHV-7 (`TTAGGG`, identical to human telomeres) exceed
  this limit and are omitted from both the BAM and all `star_*` columns—including
  `star_host_competing`, which is therefore a lower bound excluding telomeric
  repeats. Telomere-driven calls can exhibit `star_reads_any` and
  `star_host_competing` near 0 despite extensive host homology.
- `star_molecules` is a Unique-mode, repeat-depleted lower bound; reads mapping
  to direct or internal viral repeats appear in `star_reads_any` only.
- Circular viral genomes are not linearized across the origin, so reads spanning
  the origin split or soft-clip.
- Spike-in limit-of-detection benchmarking has not yet been performed for this
  arm, so empirical sensitivity and specificity remain unmeasured and using
  `--star-confirm` as a call gate remains undecided.


## `posthoc/` — post-hoc verb outputs (layout version 3)

All post-hoc commands write by default beneath `<sample>/posthoc/<verb>/` and
never alter primary run outputs (matrices, `results/`, `config.yaml`,
`run_manifest.json`, or `run_complete.json`); `--output` overrides this
destination, and `check run` ignores `posthoc/`. Every verb refuses an existing
non-empty `--output` directory unless overridden. Specifically, `dev host-loss`,
`rerun programs`, and `rerun hostresponse` accept `--force` to overwrite
same-named files without deleting other contents; `rerun multimap` and
`discover translated` require an absent or empty directory; and `discover` and
`evidence run` verify provenance against any prior outputs.

Every post-hoc verb takes the **run root** via `--run-dir`. Single-sample verbs
(`dev host-loss`, `rerun programs`, `rerun hostresponse`, `evidence run`,
`discover run`, `discover states`, and `discover translated`) accept
`--sample NAME` (optional for single-sample runs), whereas `rerun multimap`,
`check run`, and `status` operate across the entire run. Incomplete runs
(lacking `run_complete.json`) are refused. Before 1.0.0rc1, `dev host-loss`,
`rerun programs`, `rerun hostresponse`, and `evidence run` accepted the sample
directory as `--run-dir`; that form remains supported with a deprecation warning
until 1.1.0.

As the sole run-level exception, `rerun multimap` copies the full run tree to
`<run>/posthoc/multimap_<method>/`. Legacy layout v2 placed `discover` and
`translated` under `<run>/posthoc/<verb>/<sample>/`, which remains readable.

| Verb | Default output |
|---|---|
| `evidence run` | `<sample>/posthoc/evidence/<virus>/` (`.../evidence/review_candidates/` with `--review-candidates`) |
| `evidence plot` | inside each `--evidence-dir` (unchanged) |
| `rerun multimap` | `<run>/posthoc/multimap_<method>/` (complete copy of the run; excludes `posthoc/` itself) |
| `rerun programs` | `<sample>/posthoc/programs/gene_program_{summary,cells}.tsv` (flat in layout v4) |
| `rerun hostresponse` | `<sample>/posthoc/hostresponse/` |
| `discover run` | `<sample>/posthoc/discovery/` (`candidates.tsv`, `cell_taxon.h5ad`, `qc.json`, `provenance.json`; `discover states` adds `candidate_states.tsv`) |
| `discover translated` | `<sample>/posthoc/translated/` (`counts/`, `summary.all.json`, `summary.cells.json`, `barcode_check.json`, `translated_receipt.json`, `translated_complete.json`; exploratory, never alters `detected`) |

Inline options (`run --host-h5ad` and `--auto-evidence`) execute as part of the
primary run and write to `<sample>/results/hostresponse/` and
`results/evidence/<genus>/`.

### Post-hoc records (`posthoc/records/`)

Every post-hoc command listed above—plus `discover collapse`—writes one JSON
execution record per invocation regardless of outcome. Each record stores the
canonical pre-grouping `verb` name (`rerun-multimap`, `hostresponse`,
`discover`, and so forth) independent of CLI spelling; list recorded attempts
with `viralscan status --run-dir RUN`.

- **Location.** Stored in `<run root>/posthoc/records/<attempt_id>.json` when
  writing inside the run tree (default). When `--output` targets an external
  directory, records go to `<output>.records/` beside that output, leaving the
  run directory completely read-only. Invocations lacking an ancestor
  `run_manifest.json` write no record.
- **Lifecycle.** Created with `state: started` before execution and atomically
  updated on exit to `succeeded`, `failed` (recording `exit_code`; internal
  `_die` exits register as failures), or `interrupted` (Ctrl-C or SIGTERM: exit
  codes 130 or 143). Any record left at `started` displays as `interrupted` once
  its process terminates on the same host, or `unfinished` otherwise.
- **Fields.** `attempt_id` (`<UTC time>-<verb>-<8 hex>`), `verb`, `argv`, parsed
  `settings`, `software` (version, build hash, and Git commit when run from a
  checkout), `host`, `pid`, `source_path`, `source_root`, `sample`, `target`,
  `requested_output`, `output_path` (resolved path), `output_preexisting`,
  `inputs` (`run_manifest.json`, `config.yaml`, and `evidence_manifest.json`
  with SHA-256 digests), and `outputs` (file size and modification time for
  every file under `output_path`, plus SHA-256 for files ≤64 MiB and `null`
  above; capped at 10,000 files with `truncated`).
- **Index.** `posthoc/records/index.json` is rebuilt automatically after each
  attempt and by `status` (deletable cache). Records are written to a temporary
  file and renamed atomically to prevent partial writes after crashes.
- **Exclusions.** Inline workflow steps (`run --discover`, `run --host-h5ad`,
  and `--auto-evidence`) are tracked within the primary run's provenance rather
  than here. Records provide an execution audit log only and never enable
  artifact reuse.


## Columns of optional-arm and post-hoc tables

`src/viralscan/schemas/v3/table_columns.json` pins the exact column order of
these optional tables under `optional_tables`, alongside the 12 core tables, and
`tests/test_optional_table_columns.py` verifies each emitted header against that
registry. Columns not defined earlier on this page are listed below:

| Table | Column | Meaning |
|---|---|---|
| `gene_program_summary.tsv` | `layer1_molecule_column` | Source column in layer-1 `viral_summary.tsv` supplying `layer1_molecules` |
| `gene_program_summary.tsv` | `host_filter` | Host-filtering aligner used in the run, or `none` when no host filter ran |
| `strand_qc.tsv` | `reference` | Viral reference contig name, or `ALL_VIRAL` for the pooled summary row |
| `strand_qc.tsv` | `host_blocks_sense`, `host_blocks_antisense`, `host_blocks_ambiguous`, `host_blocks_outside` | Host calibration alignment blocks classified as `sense`, `antisense`, overlapping multiple genes, or outside exons |
| `strand_qc.tsv` | `blocks_sense`, `blocks_antisense`, `blocks_ambiguous_overlap`, `blocks_outside_annotation` | Viral alignment blocks classified by gene-relative strand |
| `strand_qc.tsv` | `reads_sense`, `reads_antisense`, `reads_ambiguous_overlap`, `reads_outside_annotation` | Viral reads classified by gene-relative strand |
| `strand_qc.tsv` | `molecules_sense`, `molecules_antisense`, `molecules_ambiguous_overlap`, `molecules_outside_annotation` | Viral molecules classified by gene-relative strand |
| `strand_qc.tsv` | `n_molecules_counted_virus_best`, `n_molecules_counted_host_best`, `n_molecules_counted_tie`, `n_molecules_counted_unaligned`, `n_molecules_not_counted` | Molecule counts across the five evidence categories in `docs/read_level_evidence.md` |
| `strand_qc.tsv` | `n_reads_counted_virus_best`, `n_reads_counted_host_best`, `n_reads_counted_tie`, `n_reads_counted_unaligned`, `n_reads_not_counted` | Member read counts across the same five evidence categories |
| `strand_qc.tsv` | `n_reads_virus_best_without_viral_alignment` | Member reads of counted `virus_best` molecules lacking a viral alignment |
| `strand_qc.tsv` | `verdict_ties_resolvable` | Boolean flag emitted as `True` by the current writer |
| `molecule_support.tsv` | `read` | Representative read selected for the molecule (highest-scoring viral alignment) |
| `molecule_support.tsv` | `trimmed_query_bases` | Post-trimming query length (bp); `query_coverage` divides aligned bases by this value |
| `molecule_support.tsv` | `aligned_max_AT_fraction` | `max(A, T)` nucleotide fraction within aligned bases (`aligned_AT_warning` triggers at 0.70) |
| `molecule_support.tsv` | `viral_reference`, `host_locus` | Viral reference of the representative alignment and best host alignment as `contig:start` (blank if none) |
| `molecule_support.tsv` | `gate_aligned_length`, `gate_dust`, `gate_competitive` | Pass/fail indicators for aligned-length, DUST sequence-complexity, and competitive alignment gates (`gate_competitive` is true when `verdict` is `virus_best`) |
| `molecule_support.tsv` | `flags` | Semicolon-delimited failed gates and active flags (for example, `dust_unmasked_lt20`, `human_equal_or_better`, `hotspot_only`) |
| `molecule_support.tsv` | `passes_all_gates` | `True` when all three gates pass and `hotspot_only` is absent |
| `read_support_summary.tsv`, `read_support_calls.tsv` | `evidence_dir` | Evidence directory summarized by the row (`read_support_calls.tsv` stacks one summary row per directory) |
| `read_support_summary.tsv`, `read_support_calls.tsv` | `fraction_pass_all_gates` | `n_pass_all_gates / n_molecules`; blank when no counted molecules exist |
| `read_support_summary.tsv`, `read_support_calls.tsv` | `n_fail_aligned_length`, `n_fail_dust`, `n_hotspot_only`, `n_aligned_AT_warning`, `n_host_decoy` | Counts of counted molecules failing the respective gate or carrying the flag |
| `read_support_summary.tsv`, `read_support_calls.tsv` | `dust_method` | DUST complexity masking configuration (for example, `symmetric_dust_w64_l20`) |
| `evidence_kb.tsv`, `evidence_star.tsv`, `evidence_read_support.tsv`, `evidence.tsv` | `route` | Evidence route (`corroboration` or `read_support`) |
| `evidence_kb.tsv`, `evidence_star.tsv`, `evidence_read_support.tsv`, `evidence.tsv` | `source` | `kb` or `star` for `corroboration`, or the aligner label (`minimap2`) for `read_support` |
| `evidence_kb.tsv`, `evidence_star.tsv`, `evidence_read_support.tsv`, `evidence.tsv` | `n_adjudicated`, `n_taxon_best`, `n_shared_cells`, `n_shared_umis` | Units evaluated, units uniquely favoring the taxon, and counts of cells and distinct `(CB, UMI)` molecules shared with `umi_groups.tsv.gz` |

`evidence.tsv` concatenates all route tables produced by `discover states` using
the same column schema.


## `hostresponse/` — host-response outputs

Written by `viralscan rerun hostresponse` (under `<sample>/posthoc/hostresponse/`)
or inline during `viralscan run --host-h5ad` (under
`<sample>/results/hostresponse/`; legacy layout v1/v2 runs wrote
`<sample>/hostresponse/`). Because raw candidate-positive cell labels can be
confounded by sequencing depth, coarsened-exact depth matching (`--depth-match`)
is enabled by default on `viralscan rerun hostresponse` (pass
`--no-depth-match` to disable), and every output reports `depth_alone_auc_mean`
alongside model AUC, cohort balance, and sensitivity diagnostics.

All indexed genes belonging to each virus are pooled (summed) using
`virus_identity.tsv` (or name rules for legacy `results/analysis_genes.txt`)
before modeling, ensuring that sibling viral genes are never treated as negative
features. Consequently, `virus` holds the pooled curated **display name** (for
example, `Human herpesvirus 1`) rather than a gene or accession ID, and
per-virus filenames sanitize non-alphanumeric characters other than `_` and `-`
to `_` (`Human_herpesvirus_1_gene_weights.csv`). Colliding sanitized virus names
raise an error rather than silently overwriting files.

**`hostresponse_metrics.csv`** — one row per virus:

| Column | Description | Kind |
|--------|-------------|------|
| `virus`, `n_positive` | Pooled virus display name and count of candidate-positive cells under the selected label. Under the default `raw` label, cells with pooled viral molecules ≥`--min-molecules` (default 10 on `rerun hostresponse`, independent of the sample-level `--detection-threshold`) are labeled positive | observation |
| `cv_mode` | Executed cross-validation scheme (`group` or `cell`; default `--cv auto` resolves prior to fitting and records the requested mode in `cv_mode_requested`). Cell-split and group-split metrics estimate distinct statistical targets | observation |
| `label`, `depth_matched`, `mito_controlled` | Active deconfounding configuration (`raw`, `cpm`, or `fraction` label; coarsened-exact depth matching; mitochondrial-fraction covariate) | observation |
| `auc_mean` / `sensitivity_*` / `specificity_*` / `balanced_acc_*` / `mcc_*` | Held-out predictive performance metrics (mean and SD across random seeds) | model estimate |
| `depth_alone_auc_mean` | **Held-out AUC achieved by sequencing depth alone** on the identical cross-validation splits; values approaching `auc_mean` indicate that model discrimination is driven by library-size confounding | diagnostic flag |
| `n_stable_genes`, `n_genes_evalue_ge2` | Count of host genes reaching the uncalibrated selection-frequency threshold (`0.6`; legacy column name retained) and count surviving depth adjustment with a point E-value ≥2 (using the VanderWeele–Ding common-outcome `RR ≈ sqrt(OR)` conversion whenever outcome prevalence lies in `(0.15, 0.85)`, including default 1:1 `--depth-match`) | model estimate |
| `n_differential_fdr05` | (`--differential` only) Count of testable host genes reaching Benjamini–Hochberg FDR < 0.05 within the tested family; genes with zero residual variance receive NaN `fdr` and are excluded | model estimate |
| `observed_cv_auc` | (group CV with `--permutations`) Observed test statistic evaluated against the permutation null: mean across seeds of fold-averaged held-out AUC (`auc_statistic` in `hostresponse_manifest.json`), equal to `auc_mean` (formerly `observed_group_auc`) | model estimate |
| `empirical_p_auc` | (group CV with `--permutations`) Permutation p-value for `observed_cv_auc`, computed as `(1 + k) / (1 + n)` across `n` replicates with `k` null values at least as large; omitted unless all replicates succeed (see `permutation_status`) | model estimate |
| `null_auc_mean`, `null_auc_sd`, `observed_minus_null_auc` | (group CV with `--permutations`) Mean and SD of permuted null AUCs, and excess of `observed_cv_auc` over the null mean | model estimate |

**`<virus>_gene_weights.csv`** reports per-fold-HVG L2 logistic regression
coefficients (`weight_mean/sd`, `n_folds_selected`). **`<virus>_stability.csv`**
reports per-gene randomized-Lasso **uncalibrated selection frequencies**
(`stab_prob`, with `stable` = `stab_prob >= 0.6` acting as a ranking indicator
rather than formal error-rate control; because regularization strength `C` is
fixed, null genes can cross the threshold in large cohorts, triggering a warning
above 300 positive cells). Both tables include a `symbol` column when gene
symbols are supplied programmatically. Any failed selection-frequency fit halts
the run rather than silently dropping replicates from the denominator.

**`<virus>_depth_diagnostics.csv`** reports, for each above-threshold host gene,
the depth-adjusted (and by default %mito-adjusted) odds ratio (`adj_OR` with
95% Wald confidence bounds `adj_OR_ci_low` and `adj_OR_ci_high`), point
`E_value`, confidence-bound `E_value_ci`, `evalue_scale`
(`common_outcome_sqrt_or` when prevalence lies in `(0.15, 0.85)` such as under
default `--depth-match`, otherwise `rare_outcome_or`), and `evalue_flag`
(`fragile` < 1.5, `moderate` 1.5–3.0, `robust` ≥ 3.0). Post-selection E-values
serve strictly as descriptive confounding-sensitivity diagnostics and do not
exclude residual or unmeasured confounding.

**`<virus>_differential.csv`** (written with `--differential`) reports
depth- and %mito-adjusted partial correlations across selected host HVGs (or all
host genes when HVG selection is disabled): `partial_r`, `p_value`, `fdr`
(Benjamini–Hochberg), and `direction` (`up`, `down`, or `none`). `fdr_family`
records the tested gene set (`selected_host_hvg` or `all_host_genes`), while
`n_genes_tested` and `n_finite_pvalues` report total and testable family sizes.
`inference_unit = cell` and `donor_adjusted = false` explicitly denote
cell-level rather than donor-level inference. The two-sided t-test uses
`n - 2 - k` degrees of freedom (`k` residualized covariates: log sequencing
depth, optional %mito, intercept, and label, matching OLS). Genes or labels with
zero residual variance after residualization are untestable (`partial_r`,
`p_value`, and `fdr` set to NaN; `direction` set to `none`) and are excluded
from the Benjamini–Hochberg denominator so they do not alter adjusted p-values
for testable genes.

`hostresponse_manifest.json` records `barcode_alignment` with policy
`host_cell_universe_zero_fill`: the host AnnData defines the cell universe,
host cells absent from the viral matrix receive zero viral counts, and viral
barcodes absent from the host matrix are dropped. Tracked counts include
`n_host`, `n_viral`, `n_shared`, `n_viral_zero_filled`,
`frac_viral_zero_filled`, `n_viral_dropped_not_host_called`, and
`frac_viral_dropped_not_host_called`. Exact barcode matching is enforced; an
empty host cell set or a non-empty viral matrix sharing zero barcodes with the
host matrix raises an error.

---


## `viralscan discover run` output

Written to a dedicated directory by `viralscan discover run` (default
`<run-dir>/<sample>/posthoc/discovery/` or an external `-o DIR`, never inside
primary `results/`). Summarizes Kraken2 taxonomic classifications of
host-unmapped reads collapsed by `(corrected barcode, UMI)`. Classifications
represent k-mer taxonomic observations rather than infection calls and never
modify `detected`, evidence tiers, or primary H5AD count layers. For full
interpretation guidance, `qc.json` invariants, and scope limits, see
[optional analyses](../../optional_analyses.md).

| File | Content |
|------|---------|
| `cell_taxon.h5ad` | Called cells × resolved taxa (`X` holds resolved int32 UMI-group counts), kept separate from primary H5AD count layers |
| `umi_groups.tsv.gz` | Per `(corrected_cb, umi)` resolution table with `resolved_taxid`, `group_class` (`resolved`, `ambiguous`, `unclassified`), and audit columns |
| `offcell_taxon.tsv.gz` | Resolved taxonomic UMI groups belonging to barcodes outside the called-cell set |
| `candidates.tsv` | One row per resolved taxon with `state = observation` and uncalibrated binary (0/1) diagnostic flags |
| `taxonomy.tsv` | Taxonomic lineage table derived from the Kraken2 database, including `host_relation` |
| `reads.tsv.gz`, `barcodes.tsv.gz`, `classifications.tsv.gz`, `kraken.out.gz`, `kraken_report.txt`, `kraken_input.fa.gz` | Complete per-fragment classification audit trail |
| `qc.json`, `provenance.json`, `discovery_complete.json` | Conservation invariants; input digests, software versions, and settings; output SHA-256 digests and discovery fingerprint (written last) |

Running
`viralscan discover collapse --discovery-dir OUT --rank {species,genus,family}`
writes `cell_taxon_<rank>.h5ad` beside these artifacts (excluded from
`discovery_complete.json`).

