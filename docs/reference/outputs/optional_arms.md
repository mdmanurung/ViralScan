# Gene Programmes, Optional Arms & Post-Hoc Outputs

This page documents optional pipeline arms (`--gene-programs`, `--anello-align`, `--star-confirm`, `--host-h5ad`), `posthoc/` layouts, and `viralscan discover run` outputs. See the [Output reference](../../output_reference.md) for the directory layout and [Column vocabulary](../../output_reference.md#column-vocabulary).

## `gene_program_summary.tsv` and `gene_program_cells.tsv`

Second layer, over the viruses the first layer detected. Present only when
`--gene-programs` is supplied.

### What it is for, and why a naive version is wrong

The obvious implementation is to sum the latent genes, sum the lytic genes, and
compare. On the bundled EBV LCL run (`SRR12682296`), which is latently
infected by construction, that gives:

| | UMI |
|---|---:|
| LATENT (10 genes) | 236,342 |
| LYTIC (12 genes) | 247,633 |

A latent:lytic aggregate ratio of **1.15** in a cell line defined by latency is
not biology. `EBNA-1` — expressed from the latent episome in latency I-III, so a
latency I-III cell line should show it well above a lytic gene — is 920 UMI, ~155× below `BHLF1`. The cause is pervasive
overlapping-ORF cross-mapping: EBV's latent transcripts are transcribed from a
region densely packed with nested and antisense lytic ORFs, so reads cross-map
in both directions. **Per-gene aggregate totals are uninformative**, and no
amount of care applied to them recovers an answer.

> **Correction (2026-09-27).** `BARF1` is latent only in epithelial cancers (NPC, EBV-gastric; PMID 32708965) and `BaRF1.1` is the lytic ribonucleotide reductase, so neither is a latency marker in a B-cell line. Both have been removed from the catalogue. The per-marker figures and the 2,240 / 1,277 cell counts in this section were measured with them included. Re-measured without them on the same run: **895** cells latent on the uniquely-placing layer versus **856** on the allocated layer, so most of the apparent latent-sensitivity gain came from `BARF1.2` (PLAN `PROG-07`).

> **Correction (2026-10-02).** `BNLF2a`, `BNLF2b` and `BHRF1` are early lytic genes (CAGE kinetic class *early*, PMID 29864140), not latency markers, and have been removed from the catalogue: `BNLF2a`/`BNLF2b` lie inside `LMP-1`'s overlap group, and `BHRF1`-locus reads can come from latent `EBNA-LP` transcripts (PMID 28950226). The `BNLF2a`/`BNLF2b` rows below were labelled `latent` when measured. HHV-6A `U90`/`U86`, HHV-6B `U95` and HHV-7 `U90` are immediate-early, so they are `productive` (PMID 12706083, 33627386, 10573164). HHV-6A and HHV-7 are now `partial` with latency not observable: no remaining latent marker separates latency from productive infection.

> **Re-measured (2026-10-03, PLAN `PROG-07`, `PROG-17`).** The figures above came from an older index and a run without barcode correction (`SW-13`). On the current panel (`CAT-42`), after `PROG-11`, the same LCL run gives these counts over the **932** called cells with EBV marker evidence (of the run's 2,763 emptyDrops-called cells). A first re-measure the same day scored 1,679 barcodes, empty droplets included, because layer 2 did not yet restrict itself to called cells (`PROG-17`); those numbers are superseded.
> - **Uniquely-placing layer:** 526 latent, 67 productive, 184 mixed, 155 indeterminate.
> - **Allocated layer:** 339 latent, 12 productive.
>
> Still **0** cells go from latent on the unique layer to productive on the allocated layer. Of the 526 latent cells, 319 stay latent on the allocated layer and 207 become `mixed` there. So in this run cross-mapping mostly adds lytic evidence; it does not drain latent evidence to `indeterminate`.

The per-marker breakdown on that same run shows the mechanism directly:

| marker | programme | uniquely-placing | multimap-allocated |
|---|---|---:|---:|
| `BARF1.2` | latent | **13,668** | 0 |
| `BNLF2a` | latent (since removed) | **0** | 49,662 |
| `BNLF2b` | latent (since removed) | **0** | 45,108 |
| `BZLF1` | productive | **0** | 9,308 |
| `BMRF1` | productive | **0** | 45,005 |
| `BcLF1` | productive | **6,609** | 59 |

The uniquely-placing layer puts **zero** molecules on `BZLF1` — the canonical
lytic marker — which is the correct answer for a latent cell line, and puts
13,668 on `BARF1.2` where the allocated layer put none.

Two defences, and it is worth being precise about what each buys:

1. **Breadth in overlap groups, never a gene count.** Overlap groups are
   computed in `extras/build_gene_programs.py` from shared 31-mers, not from
   exon-interval intersection: two genes are linked when at least 50 % of the
   smaller gene's canonical 31-mers (from the normalised exon sequences) occur in
   the other, and a group is a greedy maximal clique of that link graph, never a
   transitive chain. The groups are maximal, not a minimum partition, so breadth
   can still over-count linked genes that land in different cliques (the sensitivity
   table `ViralScan-reproducibility/analysis/audit_2026-10/aud01_sensitivity.tsv` counts such pairs). In EBV, `EBNA-1` is its own latent group,
   `EBNA-2` and `EBNA-LP` share one, and `BTRF1` and `BcLF1` are separate groups; a
   productive marker such as `BMRF1` is no longer pulled into a latent group by
   a chain of overlapping genes. Genes in one group cannot give independent
   evidence for each other. This is what removes the need for an aggregate
   comparison at all.
2. **Uniquely-placing evidence.** Per-cell breadth calling is directionally
   consistent on *both* layers: on the real run the two never disagree in the
   dangerous direction (**0** cells go latent-on-unique to
   productive-on-allocated). What the unique layer buys is **sensitivity** —
   **2,240** cells called latent versus **1,277** on the allocated layer,
   because 1,263 cells fall to `indeterminate` there once cross-mapping has
   drained their latent signal onto lytic ORFs. The failure mode is lost
   sensitivity, not an inverted call.

A third defence is about honesty rather than arithmetic:

3. **No absence claim from a thin anchor set.** A virus whose latency side is a
   single transcript (HSV-1's `LAT`) cannot support "not detected, therefore
   latent", so `latency_observable_in_rna` is false and `latent` is unreachable.

4. **No absence claim from a marker that may not be captured.** The shipped catalogue
   (`gene_programs.tsv`) carries `polya_capture` (`yes`, `no` or `unknown`) and `capture_basis` per
   marker: whether oligo-dT priming (10x 3' and Drop-seq chemistries) is expected to capture the
   transcript. `unknown` is the default and is never a guess; `yes` means only that the RefSeq
   annotation describes an mRNA or a protein-coding gene with a CDS, so it is annotation-implied and
   not measured per transcript. HSV-1 `LAT` is `unknown`: the stable LAT introns that dominate 3'
   scRNA-seq signal are not polyadenylated and are seen only through off-target priming
   (PMID 38445887), and the indexed record is the spliced transcript. A virus with such a marker
   gets a note in the `caveat` column of `gene_program_summary.tsv` ("no reads on them is not evidence
   that the transcript is absent"). If the marker is *productive*, the absence-based states
   (`reactivating`, `latent`) are not called and read `indeterminate`, the same rule as for an
   unresolved productive marker. A catalogue without the columns behaves as all `yes`.

### States

| State | Meaning |
|---|---|
| `productive` | ≥ `min_breadth` distinct non-overlapping productive overlap groups carry uniquely-placing molecules |
| `latent` | ≥ `latent_min_breadth` (default 1) latent overlap group(s), productive below `min_breadth`, **and** `latency_observable_in_rna` |
| `reactivating` (**exploratory**) | productive evidence in which every productive marker carrying molecules is immediate-early (`kinetic_class`), and the cell is not `productive`, `mixed` or `latent`. It only replaces what would otherwise be `indeterminate`. It is reachable only for a virus whose catalogue rows set `latency_observable_in_rna` true **and** that has an immediate-early productive marker: today that is EBV and KSHV (KSHV ORF50/RTA is classed immediate early by a curation decision of 2026-11-09; no source names the class, and ORF50 alone is weak evidence because lytic cells carry low ORF50 and ORF57 is also an 8 h gene). VZV, HHV-6A/6B, HHV-7, HSV-1/2 and HCMV never emit it (`not_applicable`: there is no latency anchor, and for HCMV latency mirrors late-lytic expression at low levels while the IE genes UL122/UL123 are detectable in latent cells). It is also not called when a productive catalogue marker is unresolved against the index (see `indeterminate`) |
| `mixed` | both of the above in the same cell. **Load-driven** (PLAN `PROG-MIXED-VETO-01`): under `any`, one latent molecule turns `productive` into `mixed`, so in heavily lytic cells the mixed share rises with depth. Read `productive` and `mixed` together as "lytic programme present" (`n_cells_lytic_programme`, per-cell `lytic_programme`); do not read the split between them as biology. With `betabinomial` (now shipped as the default catalogue rule for Human herpesvirus 8 / KSHV in `gene_program_vetoes.tsv`, PLAN `DEFAULTS-CALIBRATION-01`) the latent markers veto only when their molecules are improbably many for a lytic cell at its load (one-sided beta-binomial test, `mixed_veto_*` columns), cutting spurious `mixed` calls on lytic KSHV `SRR17180394` by 96% (448 → 18) while preserving latent KSHV and BC-1 PEL coinfection calls |
| `indeterminate` | the virus was detected but no programme met its threshold, and the cell is not `reactivating` — not a negative. It is also what a cell reads when a productive catalogue marker is unresolved against this index: both absence-based states (`latent`, which asserts productive evidence is below threshold, and `reactivating`) degrade to `indeterminate`, because the markers that would show the absence are missing. Positive calls (`productive`, `mixed`) are unaffected. `n_markers_unresolved` and `caveat` record it |
| `not_applicable` | no programme model exists for this virus (summary rows only) |

### `gene_program_cells.tsv`

One row per called cell and detected virus that carries any marker evidence on either
layer: `barcode`, `virus_name`, `state`, `productive_breadth`, `latent_breadth`
(uniquely-placing layer), `selected_state`, `selected_productive_breadth`,
`selected_latent_breadth` (multimap-allocated layer), `evidence_layer` and
`latency_not_observable`, and `lytic_programme` (true when `state` is `productive` or `mixed`, blank on the placeholder row of a virus with no programme model). A cell is omitted only when all four breadths are 0. A cell
with allocated-only evidence (unique breadth 0, selected breadth above 0) **is** listed,
so `n_cells_*_selected_layer` in the summary counts it. Before 2026-10-11 such cells were
dropped and the selected-layer counts were understated. The never-filled `n_cells`
column was removed.

### Coverage and honesty fields

| Column | Description | Kind |
|---|---|------|
| `panel_completeness` | `complete` (EBV and KSHV — a real latency *and* reactivation split; KSHV since 2026-10-03, `PROG-08`), `partial` (CMV, HSV-1/2, HHV-6A/6B, HHV-7, VZV, HPV16), `not_applicable`. CMV is partial because single-cell latency mirrors a low-level late-lytic programme (PMID 29535194), so no marker's presence separates the states | diagnostic flag |
| `latency_observable_in_rna` | Whether a `latent` call is reachable. `false` ⇒ `n_cells_latent` and `n_cells_mixed` are 0 **by construction** | diagnostic flag |
| `evidence_layer` | Always `counts_unique_viral` | observation |
| `min_breadth` | The `--program-min-breadth` used | observation |
| `latent_min_breadth` | Minimum distinct latent overlap groups required (fixed at `1`) | observation |
| `productive_min_molecules` | Minimum molecules required per productive marker to count toward productive breadth; latent markers are unaffected (fixed at `1` = any nonzero value) | observation |
| `marker_min_umi` | Minimum molecules required for any marker to count toward breadth (fixed at `0` = any nonzero value, so the allocated layer's fractional values still count) | observation |
| `n_cells_lytic_programme` | `n_cells_productive` + `n_cells_mixed`: cells with the lytic programme present. Use this rather than either part, because the split between them depends on load (see `mixed` under States) | model estimate |
| `mixed_veto_rule` | The veto the virus was called with: `any` (one latent-veto molecule turns `productive` into `mixed`) or `betabinomial` (load-aware test); blank for a virus with no programme model | observation |
| `mixed_veto_mean` / `mixed_veto_rho` | The beta-binomial fit used for the veto, from `gene_program_vetoes.tsv` (mean latent-veto share of a lytic cell and its overdispersion); empty when the virus has no fit | observation |
| `mixed_veto_alpha` | The per-cell significance level of the beta-binomial veto; empty unless `mixed_veto_rule` is `betabinomial` | observation |
| `n_cells_with_evidence` | Cells with marker evidence on at least one layer: `run_one` gives no row to a cell that is `indeterminate` with 0 breadth on all four breadth columns, so this is not the number of cells scored. The full denominator is `n_called_cells`. Renamed from `n_cells_total` (PLAN `PROG-ZEROEV-01`); values unchanged | observation |
| `n_cells_indeterminate_with_evidence` | `indeterminate` cells among those counted in `n_cells_with_evidence`. Called cells with no marker evidence are also `indeterminate` but have no row, so they are not in this count. Renamed from `n_cells_indeterminate` (PLAN `PROG-ZEROEV-01`); values unchanged | model estimate |
| `n_cells_reactivating` | Cells called `reactivating` on the unique layer; the string `not_applicable` where the state is unreachable (every virus but EBV and KSHV, and any virus with an unresolved productive marker), so a number here is never a structural zero | model estimate |
| `productive_breadth_median` / `latent_breadth_median` | Breadth on the unique layer | model estimate |
| `n_cells_latent_selected_layer` / `n_cells_productive_selected_layer` | What the same rule would have called on the multimap-allocated layer — the honest comparison | model estimate |
| `selected_productive_breadth_median` / `selected_latent_breadth_median` | Breadth on the allocated layer, for reference. Medians over the cells with marker evidence (those counted in `n_cells_with_evidence`), not over all called cells | model estimate |
| `layer1_molecules` | Layer 1's molecule total, so the two layers need not be joined by hand | observation |
| `n_called_cells` | Cells scored: the full called-cell denominator, the called set from `called_cells.tsv`. Before 2026-10-03 (`PROG-17`) layer 2 scored every barcode in the multimap H5AD, so older `n_cells_*` counts include empty droplets | observation |
| `n_markers_resolved` | Catalogue markers found in this index's gene set and used for the calls (`PROG-14`); empty in summaries written before it | observation |
| `n_markers_unresolved` | Catalogue markers absent from this index (a marker is found by its catalogue gene ID, then, on a `build ref` index, by the index gene symbol among the virus's own genes when exactly one matches); non-zero means the calls use a reduced marker set and `panel_completeness` describes the catalogue, not this index | observation |
| `caveat` | Why a row is weaker than it looks | diagnostic flag |

### Scope

Only viruses **detected by layer 1** appear: those with `detected` true in
`viral_summary.tsv`. A virus layer 1 did not call gets no programme row, and a
candidate that only passed the all-barcode screen (`detected` false, see
`viral_summary.tsv`) is skipped too (a summary written by an older run without the
`detected` column is read as all detected). Not calling a virus is a
detection-limit problem (`sensitivity.tsv`), not something layer 2 can repair. This is a transcriptomic assay throughout:
DNA-level latency (a silent HIV provirus, a transcriptionally silent integrated
HPV genome, the HBV cccDNA pool) produces no reads and is **invisible, not
latent**.

---


## Anellovirus alignment branch (`anello_align/`, PLAN `ANDET-09`)

kallisto needs an exact 31-mer, and the panel's anellovirus set was clustered
at 95 % identity, so a divergent strain can share almost no k-mer with its
nearest genome (F-013). `viralscan evidence` only re-aligns reads that kallisto
already placed. This branch aligns **every** host-unmapped read to the panel's
own anellovirus genomes with STARsolo and reports what it finds. That covers
reads kallisto never placed.

It runs when all three hold: `--anello-align` (off by default; pass it to opt in), `--host-filter
starsolo`, and an `anello_star/` index next to the kb index (built by
`scripts/build_bundled_panel_ref.py`, which ships only in a git checkout and not in the
sdist or wheel, or `--anello-star-only` for an existing build). Otherwise `alignment_status` in `viral_summary.tsv` says which was
missing.

STAR settings (`viralscan._internal.anello_align.ALIGN_ARGS`):
- ≥80 % of the read aligned, ≤8 % mismatches;
- up to 100 placements, all written to the BAM (`NH` is the true count);
- two-pass splice discovery;
- unstranded counting (F-020);
- barcodes corrected against the same on-list kb uses.

These are starting values, calibrated by the `ANDET-09e` plant.

- `anello_align/Aligned.sortedByCoord.out.bam` (+ `.bai`), `Solo.out/`,
  `SJ.out.tab`: for read review.
- `results/anello_alignment_by_accession.tsv`: one row per genome with ≥1
  aligned read. A `# {json}` first line records the STAR version, the index
  and the barcode list. Columns:
  - `reads`, `unique_reads`;
  - `weighted_reads` (Σ 1/NH; describes ambiguity, it is not EM);
  - `median_nh`, `median_identity`;
  - `breadth` (all placements) and `breadth_unique` (NH = 1 only), so 100
    secondary placements cannot make every related genome look covered;
  - `start_sites`, `homopolymer_fraction`, `splice_reads`;
  - `sense_fraction` (reads on the record's forward strand).
- `results/anello_alignment_by_virus.tsv`: the virus-level columns merged into
  `viral_summary.tsv`.

All of it is a **label, never a filter**. Anelloviruses are commensal, so a real
call is expected. No row is a confirmed infection (`REF-10`).

---

## STARsolo host+virus confirmation (`star_hostvirus/`, PLAN `STAR-04`)

`viralscan run --star-confirm --star-hostvirus-index DIR` re-aligns the reads kallisto counted to one STAR
index holding the host genome (`HOST|` contigs) and the viral panel (`VIRUS|`), built once by
`viralscan build star-index`. Multimappers are kept (up to 100 loci), so a viral read that also fits the host stays
visible. Barcodes are corrected against the chemistry's on-list; `--strand` maps to `--soloStrand`
(`unstranded` when unset).

The index must come from ViralScan with `STAR-CDS-EXON-01` (manifest schema `/2`): the build adds an `exon` to every CDS-only viral gene, as kb indexes it. An older index has STAR genes only for exon-annotated viral genes (for example 16 of 96 for EBV-1), so its `star_*` columns undercount; `run` refuses it, and `viralscan build star-index --force` rebuilds it.

- `star_hostvirus/viral.bam` (+ `.bai`): the `VIRUS|`-only records, coordinate-sorted, with `CB`/`UB`
  tags. The full BAM and STAR's temporary directory are deleted after summarising.
- `star_hostvirus/star_read_fates.tsv.gz` (`STAR-FATE-01`): one row per read with a `VIRUS|` record,
  written before the prune: `read_id`, `cb`, `ub`, `primary` contig, `viral_contigs` (`;`-joined
  accessions), `host_competing` (1 when the read also placed on a `HOST|` contig). A read STAR placed on
  the host alone does not appear; use `viralscan dev host-loss` with a truth list for that.
- `results/star_support_by_virus.tsv`: one row per `virus_name` with `star_reads_primary`, `star_reads_any`,
  `star_molecules`, `star_host_competing`, `star_other_virus` (same definitions as the `viral_summary.tsv`
  columns above). Viruses STAR placed nothing on carry 0.
- `log/star_confirm.done`: marker file.

These are **labels, not a gate**: no call, tier, threshold or `detection_source` changes with
`--star-confirm`. What it does **not** do:

- It sees host-filtered reads only (it needs `--host-filter starsolo`), so host reads already removed
  there are not re-tested.
- STAR can miss short fragments and divergent reads kallisto places, so `star_reads_any = 0` is not evidence
  against a call.
- A read with more than 100 loci is dropped by STAR (`--outFilterMultimapNmax 100`). HHV-6A/6B/7 terminal and
  telomeric repeat reads (TTAGGG, identical to human telomeres) exceed that cap, never reach the BAM and are
  absent from every `star_*` column, including `star_host_competing`, which is therefore a lower bound that
  excludes them. A telomere-driven call can show `star_reads_any` and `star_host_competing` near 0 without
  the reads lacking host homology.
- `star_molecules` is a Unique-mode, repeat-depleted lower bound (see its column row); reads in direct or
  internal repeats of a viral genome are in `star_reads_any` only.
- Circular genomes are not wrapped: reads across the origin split or soft-clip.
- The spike-in detection-limit experiment (PLAN `SPIKE-01`) has **not been run**, so there is no measured
  sensitivity or specificity for this arm. Gating calls on it (`STAR-GATE-01`) is undecided.


## `posthoc/` — post-hoc verb outputs (layout version 3)

There is one post-hoc level: `<sample>/posthoc/<verb>/`. Each verb writes there by default and
never modifies the run's own outputs (matrix, `results/`, `config.yaml`, `run_manifest.json`,
`run_complete.json`). `--output` overrides the location. `check run` ignores `posthoc/`.
A verb refuses an `--output` that already holds files; `dev host-loss`, `rerun programs` and `rerun hostresponse` take `--force` to write into it (same-named files are replaced, nothing is deleted). `rerun multimap` and `discover translated` need an empty or absent directory, and `discover` and `evidence run` check their own earlier publication.
`--run-dir` is the **run root** for every post-hoc verb. `dev host-loss`, `rerun programs`, `rerun hostresponse`, `evidence run`, `discover run`, `discover states` and `discover translated` act on one sample and take `--sample NAME`, which is optional when the run has one sample; `rerun multimap`, `check run` and `status` act on the whole run. A run that is not finished (no `run_complete.json`) is refused. Before 1.0.0rc1 `dev host-loss`, `rerun programs`, `rerun hostresponse` and `evidence run` took the sample directory as `--run-dir`; that form still works, with a deprecation warning, until 1.1.0.
The one exception is `rerun multimap`, which copies the whole run and so writes
`<run>/posthoc/multimap_<method>/`. Layout v2 put `discover` and `translated` under
`<run>/posthoc/<verb>/<sample>/`; those directories are still readable.

| Verb | Default output |
|---|---|
| `evidence run` | `<sample>/posthoc/evidence/<virus>/` (`.../evidence/review_candidates/` with `--review-candidates`) |
| `evidence plot` | inside each `--evidence-dir` (unchanged) |
| `rerun multimap` | `<run>/posthoc/multimap_<method>/` (a complete copy of the run; `posthoc/` itself is not copied) |
| `rerun programs` | `<sample>/posthoc/programs/gene_program_{summary,cells}.tsv` (flat in layout v4) |
| `rerun hostresponse` | `<sample>/posthoc/hostresponse/` |
| `discover run` | `<sample>/posthoc/discovery/` (`candidates.tsv`, `cell_taxon.h5ad`, `qc.json`, `provenance.json`; `discover states` adds `candidate_states.tsv`) |
| `discover translated` | `<sample>/posthoc/translated/` (`counts/`, `summary.all.json`, `summary.cells.json`, `barcode_check.json`, `translated_receipt.json`, `translated_complete.json`; exploratory, never changes `detected`) |

`run --host-h5ad` and `--auto-evidence` are part of the run itself and still write
`<sample>/results/hostresponse/` and `results/evidence/<genus>/`.

### Post-hoc records (`posthoc/records/`, PLAN `EVID-01`)

Every post-hoc verb in the table above, plus `discover collapse`, writes one JSON record per invocation,
whatever its outcome. The record's `verb` is the canonical name from before the command groups (`rerun-multimap`, `hostresponse`, `discover`, ...), whichever spelling was typed. `viralscan status --run-dir RUN` lists them.

- **Where.** `<run root>/posthoc/records/<attempt_id>.json` when the output is inside the run (the default).
  With `--output` outside the run, the record goes to `<output>.records/` beside that output and the run is
  not written to at all. A verb whose source has no `run_manifest.json` above it (not a run) leaves no record.
- **When.** The record is written with `state: started` before the verb runs and rewritten when it ends:
  `succeeded`, `failed` (with `exit_code`; `_die` exits are failures), or `interrupted` (Ctrl-C, SIGTERM:
  exit 130 or 143). A record still at `started` is shown as `interrupted` once its process is gone on the
  same host, else `unfinished`.
- **What.** `attempt_id` (`<UTC time>-<verb>-<8 hex>`), `verb`, `argv`, parsed `settings`, `software`
  (version, build hash, git commit when run from a checkout), `host`, `pid`, `source_path`, `source_root`,
  `sample`, `target`, `requested_output`, `output_path` (the resolved output), `output_preexisting`,
  `inputs` (`run_manifest.json`, `config.yaml`, `evidence_manifest.json` with SHA-256) and `outputs` (every
  file under the output with size and mtime; SHA-256 for files up to 64 MiB, `null` above; capped at 10,000
  files with `truncated`).
- **Index.** `posthoc/records/index.json` is rebuilt from the records after each attempt and by `status`. It
  is a view: delete it and `status` rebuilds it. Records are written to a temp file and renamed, so a crash
  never leaves half a record.
- **Not covered.** `run --discover`, `run --host-h5ad` and `--auto-evidence` run inside `run` and are part
  of the run's own provenance. A record does not make a rerun reuse anything; it only reports what ran.


## Columns of optional-arm and post-hoc tables (PLAN `TABLE-SCHEMA-02`)

`src/viralscan/schemas/v3/table_columns.json` pins the column order of these tables under `optional_tables`, beside the 12 default tables. `tests/test_optional_table_columns.py` writes each one from a small fixture and compares the header. The columns not described elsewhere on this page are listed here.

| Table | Column | Meaning |
|---|---|---|
| `gene_program_summary.tsv` | `layer1_molecule_column` | Name of the layer-1 `viral_summary.tsv` column that `layer1_molecules` was read from |
| `gene_program_summary.tsv` | `host_filter` | Host-filter aligner of the run, or `none` when no host filter ran |
| `strand_qc.tsv` | `reference` | Viral reference, or `ALL_VIRAL` for the row over all of them |
| `strand_qc.tsv` | `host_blocks_sense`, `host_blocks_antisense`, `host_blocks_ambiguous`, `host_blocks_outside` | Host calibration blocks by class: `sense`, `antisense`, overlapping several genes, outside every exon |
| `strand_qc.tsv` | `blocks_sense`, `blocks_antisense`, `blocks_ambiguous_overlap`, `blocks_outside_annotation` | Viral aligned blocks by class |
| `strand_qc.tsv` | `reads_sense`, `reads_antisense`, `reads_ambiguous_overlap`, `reads_outside_annotation` | Reads by the same classes |
| `strand_qc.tsv` | `molecules_sense`, `molecules_antisense`, `molecules_ambiguous_overlap`, `molecules_outside_annotation` | Molecules by the same classes |
| `strand_qc.tsv` | `n_molecules_counted_virus_best`, `n_molecules_counted_host_best`, `n_molecules_counted_tie`, `n_molecules_counted_unaligned`, `n_molecules_not_counted` | Molecules per category of `docs/read_level_evidence.md` |
| `strand_qc.tsv` | `n_reads_counted_virus_best`, `n_reads_counted_host_best`, `n_reads_counted_tie`, `n_reads_counted_unaligned`, `n_reads_not_counted` | Member reads per the same categories |
| `strand_qc.tsv` | `n_reads_virus_best_without_viral_alignment` | Member reads of counted virus-best molecules that carry no viral alignment |
| `strand_qc.tsv` | `verdict_ties_resolvable` | Written as `True` by the current writer |
| `molecule_support.tsv` | `read` | Representative read of the molecule (the one with the best viral alignment) |
| `molecule_support.tsv` | `trimmed_query_bases` | Query bases after trimming; `query_coverage` is the aligned share of them |
| `molecule_support.tsv` | `aligned_max_AT_fraction` | max(A, T) fraction of the aligned bases; `aligned_AT_warning` is set at 0.70 |
| `molecule_support.tsv` | `viral_reference`, `host_locus` | Viral reference of the representative alignment, and the best host alignment as `contig:start` (empty without one) |
| `molecule_support.tsv` | `gate_aligned_length`, `gate_dust`, `gate_competitive` | Pass or fail of the length, DUST and competitive gates (`gate_competitive` is true when the molecule's `verdict` is `virus_best`) |
| `molecule_support.tsv` | `flags` | `;`-joined gate failures and flags that fired (for example `dust_unmasked_lt20`, `human_equal_or_better`, `hotspot_only`) |
| `molecule_support.tsv` | `passes_all_gates` | All three gates pass and the molecule is not `hotspot_only` |
| `read_support_summary.tsv`, `read_support_calls.tsv` | `evidence_dir` | Evidence directory the row summarises; `read_support_calls.tsv` stacks one summary row per evidence directory |
| `read_support_summary.tsv`, `read_support_calls.tsv` | `fraction_pass_all_gates` | `n_pass_all_gates / n_molecules`; empty with no counted molecule |
| `read_support_summary.tsv`, `read_support_calls.tsv` | `n_fail_aligned_length`, `n_fail_dust`, `n_hotspot_only`, `n_aligned_AT_warning`, `n_host_decoy` | Counted molecules failing that gate or carrying that flag |
| `read_support_summary.tsv`, `read_support_calls.tsv` | `dust_method` | The DUST setting, for example `symmetric_dust_w64_l20` |
| `evidence_kb.tsv`, `evidence_star.tsv`, `evidence_read_support.tsv`, `evidence.tsv` | `route` | `corroboration` or `read_support` |
| `evidence_kb.tsv`, `evidence_star.tsv`, `evidence_read_support.tsv`, `evidence.tsv` | `source` | `kb` or `star` for `corroboration`; the aligner label (`minimap2`) for `read_support` |
| `evidence_kb.tsv`, `evidence_star.tsv`, `evidence_read_support.tsv`, `evidence.tsv` | `n_adjudicated`, `n_taxon_best`, `n_shared_cells`, `n_shared_umis` | Units tested, units best for the taxon alone, and the cells and distinct (CB, UMI) molecules also resolved in `umi_groups.tsv.gz` |

`evidence.tsv` is the concatenation of the route tables that `discover states` produced, with the same columns.


## `hostresponse/` — host-response outputs

Written by `viralscan rerun hostresponse` (or a main run with `--host-h5ad`) under
`<sample>/results/hostresponse/` (the post-hoc command: `<sample>/posthoc/hostresponse/`; layout v1/v2 runs wrote `<sample>/hostresponse/`). See the CLI reference for the flags; the key point is
that the raw candidate-support label can be **depth-confounded**, so coarsened-exact depth
matching (`--depth-match` on `viralscan rerun hostresponse`) is enabled by default (`--no-depth-match`
to disable) and every run reports `depth_alone_auc_mean` beside the model AUC, cohort balance,
and sensitivity metrics.

Each virus is one feature: the viral gene columns of the run are pooled (summed) per
virus before anything else, using the run's `virus_identity.tsv` (or, for a legacy
`results/analysis_genes.txt`, the name rule), so another gene of the same virus never counts as a
negative. `virus` below is therefore the pooled virus **display name** (for example
`Human herpesvirus 1`), not a gene or accession ID, and the per-virus file names use it
with characters other than letters, digits, `_` and `-` replaced by `_`
(`Human_herpesvirus_1_gene_weights.csv`). Two viruses whose names sanitise to the same
string are refused rather than overwritten.

**`hostresponse_metrics.csv`** — one row per virus:

| Column | Description | Kind |
|--------|-------------|------|
| `virus`, `n_positive` | Virus display name (pooled over its genes); number of candidate-positive cells under the chosen label. With the default `raw` label a cell is positive when its pooled viral molecule estimate is at least `--min-molecules` (default 10 on `rerun hostresponse`; separate from `--detection-threshold`, the sample gate) | observation |
| `cv_mode` | The concrete evaluation scheme the row was computed with, `group` or `cell` (`--cv auto`, the default, is resolved before the fit; see the manifest's `cv_mode_requested`). Cell-mode and group-mode numbers are different estimands | observation |
| `label`, `depth_matched`, `mito_controlled` | Which de-confounding design was used (`raw`/`cpm`/`fraction`; depth-matched cohort; %mito covariate) | observation |
| `auc_mean` / `sensitivity_*` / `specificity_*` / `balanced_acc_*` / `mcc_*` | Held-out model metrics (mean/SD over seeds) | model estimate |
| `depth_alone_auc_mean` | **AUC from sequencing depth ALONE** under the identical split. If this ≈ `auc_mean`, the model AUC is a depth artifact | diagnostic flag |
| `n_stable_genes`, `n_genes_evalue_ge2` | Genes at or above the stability threshold (`0.6`, uncalibrated selection frequency; the column name is kept), and how many survive depth adjustment with a point E-value ≥ 2 (computed with VanderWeele–Ding's common-outcome `RR ≈ sqrt(OR)` transform whenever outcome prevalence is in `(0.15, 0.85)`, including default 1:1 `--depth-match`) | model estimate |
| `n_differential_fdr05` | (with `--differential`) genes significant at FDR < 0.05 in the selected host-gene family. Counts testable genes only: a gene with no residual variance has a NaN `fdr` and is not counted | model estimate |
| `observed_cv_auc` | (group CV with `--permutations`) the observed statistic the permutation null is compared with: the mean over seeds of the fold-mean held-out AUC (`auc_statistic` in `hostresponse_manifest.json`). It equals `auc_mean` of the same row. Called `observed_group_auc` before 2026-10-11 although it is not group-specific | model estimate |
| `empirical_p_auc` | (group CV with `--permutations`) the permutation p-value of `observed_cv_auc`: `(1 + k) / (1 + n)` over `n` replicates, `k` of them at least as large. Absent unless every replicate was valid; see `permutation_status` | model estimate |
| `null_auc_mean`, `null_auc_sd`, `observed_minus_null_auc` | (group CV with `--permutations`) mean and SD of the null AUCs, and `observed_cv_auc` minus the null mean | model estimate |

**`<virus>_gene_weights.csv`** — per-fold-HVG L2 coefficients (`weight_mean/sd`,
`n_folds_selected`). **`<virus>_stability.csv`** — per-gene randomized-Lasso
**uncalibrated selection frequency** (`stab_prob`; `stable` = `stab_prob >= 0.6`, a
ranking flag, not error control: C is fixed, so noise genes pass it with many positives, and
a warning is logged above 300 positives). Both gain a `symbol` column when a gene-symbol
mapping is supplied programmatically.
A failed requested selection-frequency fit stops the analysis; failed fits are not
silently removed from the selection-frequency denominator.

**`<virus>_depth_diagnostics.csv`** — per above-threshold gene, the depth- (and, by
default, %mito-) adjusted odds ratio (`adj_OR`, with 95% Wald CI `adj_OR_ci_low` /
`adj_OR_ci_high`), point `E_value`, CI-bound `E_value_ci`, `evalue_scale`
(`common_outcome_sqrt_or` when prevalence is in `(0.15, 0.85)` such as default
`--depth-match`, else `rare_outcome_or`), and `evalue_flag` (`fragile` < 1.5,
`moderate` 1.5–3.0, `robust` ≥ 3.0). Post-selection E-values are descriptive
sensitivity diagnostics and do not prove absence of residual or unmeasured confounding.

**`<virus>_differential.csv`** (with `--differential`) — a
depth/%mito-adjusted differential table over selected host HVGs, or all host
genes when HVG selection is disabled: `partial_r`,
`p_value`, `fdr` (Benjamini-Hochberg), `direction` (`up`/`down`/`none`).
`fdr_family` names that selection (`selected_host_hvg` or `all_host_genes`);
`n_genes_tested` and `n_finite_pvalues` report the tested and finite-p-value
family sizes. `inference_unit = cell` and `donor_adjusted = false` make the
inferential scope explicit. These p-values do not provide donor-level inference.
The t-test has `n - 2 - k` degrees of freedom (`k` residualised covariates: log depth,
and %mito when used, plus the intercept and the label), as in an OLS fit. A gene with no
residual variance after residualisation (or a label with none) is untestable: `partial_r`,
`p_value` and `fdr` are NaN and `direction` is `none`. Benjamini-Hochberg runs over the
testable genes only, so untestable genes do not change the other genes' `fdr`.

`hostresponse_manifest.json` records `barcode_alignment` with policy
`host_cell_universe_zero_fill`. The host AnnData defines the cell set. Host cells
absent from the viral matrix receive zero viral counts; viral barcodes absent
from the host matrix are dropped. The record includes `n_host`, `n_viral`,
`n_shared`, `n_viral_zero_filled`, `frac_viral_zero_filled`,
`n_viral_dropped_not_host_called`, and `frac_viral_dropped_not_host_called`.
An empty host cell set or a nonempty viral matrix with no matching host barcode
raises an error. Barcode strings must match exactly.

---


## `viralscan discover run` output (PLAN `DISC`)

A separate directory written by `viralscan discover run` (default `<run-dir>/<sample>/posthoc/discovery/`, or an external `-o DIR`; never inside the primary `results/` tree). It holds
Kraken2 classifications of host-unmapped reads grouped by (corrected barcode, UMI). They
are taxonomic observations, not infection calls, and nothing here changes `detected`, the
tiers or the primary H5AD layers. Full description, `qc.json` reading guide and limits:
[optional analyses](../../optional_analyses.md).

| File | Content |
|------|---------|
| `cell_taxon.h5ad` | Called cells x resolved taxa (`X` = resolved UMI groups, int32); a separate object, never merged with the primary layers |
| `umi_groups.tsv.gz` | Per (`corrected_cb`, `umi`): `resolved_taxid`, `group_class` (`resolved`, `ambiguous`, `unclassified`), audit columns |
| `offcell_taxon.tsv.gz` | Resolved groups on barcodes outside the called cells |
| `candidates.tsv` | One row per resolved taxon; `state = observation`, uncalibrated 0/1 flags |
| `taxonomy.tsv` | Taxonomy derived from the Kraken2 database, with `host_relation` |
| `reads.tsv.gz`, `barcodes.tsv.gz`, `classifications.tsv.gz`, `kraken.out.gz`, `kraken_report.txt`, `kraken_input.fa.gz` | Per-fragment audit trail |
| `qc.json`, `provenance.json`, `discovery_complete.json` | Invariant counts; hashes, versions and settings; output sha256s and the discovery fingerprint (written last) |

`viralscan discover collapse --discovery-dir OUT --rank {species,genus,family}` writes
`cell_taxon_<rank>.h5ad` beside these (not listed in `discovery_complete.json`).

