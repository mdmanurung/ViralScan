# Read-level evidence

`viralscan evidence` inspects the sequencing reads supporting a single
candidate viral call. Executed after a completed quantification run, it writes
diagnostic outputs under `posthoc/` without modifying primary calls, count
matrices, or summary tables. Use this workflow for borderline detections,
candidates intended for reporting, or viruses sharing sequence similarity with
the host genome. It addresses a narrow verification question: do the molecules
behind a call align better to the viral reference than to the host genome, and
how are those reads distributed across the viral genome?

This guide explains how to run `viralscan evidence`, defines each output file,
and describes how to interpret the coverage map, the embedded igv.js read
browser, and `strand_qc.tsv`. Complete column definitions appear in the
[output reference](reference/outputs/evidence_and_qc.md#viralscan-evidence-run-output).

```{topic} Related tutorials:

- {doc}`/vignettes/qc_and_read_evidence` — competitive host-vs-virus alignments, coverage maps, and sibling bleed flags
- {doc}`/vignettes/herpes_hsv1_denominators_and_lat` — verifying canonical `LAT` splicing with `evidence run --splice`
```

## When to use it

Run `viralscan evidence` for a detected virus whenever any of the following
apply:

- The call is supported by few molecules or few called cells.
- The target virus shares sequence homology with the host genome (see the
  host-homology entry in the [FAQ](faq.md)).
- You want to inspect genomic read distribution before reporting a candidate.
- You need to evaluate whether supporting reads span splice junctions.

Skip read-level inspection during initial screening; begin instead with
`report.html` and `results/viral_summary_core.tsv`
([Read the results](results.md)).

## What you need

- A completed quantification run containing both `run_manifest.json` and
  `run_complete.json`; incomplete runs are rejected.
- Both the viral genome FASTA (`--viral-fasta`) and the full host genome FASTA
  (`--host-fasta`). Specifying `--viral-fasta` requires `--host-fasta` so that
  reads align competitively to host and virus together, preventing host-preferring
  reads from being scored as viral.
- `minimap2` and `samtools` available on `PATH`. Enabling `--blast`
  additionally requires BLAST+, and `--splice` requires `minimap2` 2.29 or
  newer (older releases are rejected without fallback). Coverage maps require
  `pyBigWig` ([installation](installation.md)).
- An exact viral target supplied via `--virus` (an accession, registered alias,
  or canonical detected virus name; substring matching is disallowed).

## Run it

```bash
viralscan evidence run \
  --run-dir output/ --sample SAMPLE \
  --virus EBV \
  --viral-fasta EBV.fa --host-fasta GRCh38.fa --host-gtf GRCh38.gtf \
  --blast --splice --html
```

`--run-dir` specifies the primary run root (the `-o` directory from
`viralscan run`); `--sample` is required only for multi-sample runs. By
default, outputs are written to `output/SAMPLE/posthoc/evidence/EBV/` unless
overridden with `-o`. A non-empty output directory is reused only if its
`evidence_manifest.json` matches both the target virus and the parent run
fingerprint; otherwise specify a new output directory.

All optional analyses (`--splice`, `--html`, `--blast`, `--read-start-profile`,
and `--cell-tags`) are disabled by default; enabling any option adds its own
outputs without altering the others.

## The unit: a molecule

Molecule-level checks count corrected `(cell barcode, UMI)` molecules rather
than raw reads. Each molecule comprises all member reads sharing that corrected
pair, and a molecule supports a feature if any member read does. Strand QC
(`strand_qc.tsv`), splice-junction analysis (`splice/`), and the interactive
HTML read browser restrict attention to molecules counted in the primary run
that align better to the virus than to the host (`counted_virus_best`), while
reporting how many molecules fell outside that subset (see the
[Output reference](reference/outputs/evidence_and_qc.md#viralscan-evidence-run-output)).

By contrast, coverage tracks (`coverage.raw.tsv`, `coverage.deduplicated.tsv`,
and the coverage map) and alignment QC summarize a broader population: every
read in the competitive BAM, together with its UMI-deduplicated counterpart,
regardless of molecule verdict or `counted` status. Because reads from tied,
host-best, or uncounted molecules can contribute depth to those files, the
coverage map can suggest stronger viral support than the counted-molecule
subset alone provides; these coverage tables do not report the underlying
population counts.

Molecules not captured by the kallisto reference index remain outside every
evidence run.

## What each output is

| Output | Contents |
|---|---|
| `read_lineage.tsv.gz` | One row per extracted read: read ID, cell barcode, UMI, compatible genes, ambiguity class, and assigned weight. |
| `molecule_verdicts.tsv.gz`, `molecule_verdict_summary.tsv` | One alignment verdict per molecule (`virus_best`, `host_best`, `tie`, or `unaligned`), comparing alignment scores rather than posterior probabilities. |
| `competitive_reads.raw.bam`, `competitive_reads.<mode>_dedup.bam` | Reads aligned competitively against combined host and viral sequences; load in IGV with `viralscan_evidence.igv.xml`. |
| `alignment_qc.tsv`, `coverage.*.tsv` | Coverage breadth, depth, sequence identity, mapping quality, duplication rate, and read-start hotspots per viral reference. |
| `interpretation_flags.tsv` | Diagnostic labels for host homology, low-complexity sequence, multimapping ambiguity, and read-start hotspots (never filters). |
| `strand_qc.tsv` | Gene-relative strand orientation of viral alignments (detailed below). |
| `splice/` (with `--splice`) | `splice.bam`, `junctions.tsv`, `splice_summary.tsv`, and `splice_manifest.json`. |
| `igv_browser.html` (with `--html`) | Self-contained offline read browser (detailed below). |
| `coverage_map.<target>.png/.pdf/.tsv.gz/.json` | Genome-wide coverage map generated by `viralscan evidence plot --coverage-map` (detailed below). |

When `--splice` is enabled, ViralScan realigns member reads of
`counted_virus_best` molecules to the viral genome alone using
`minimap2 -ax splice:sr`, tabulating molecule counts alongside supporting read
counts for each junction. Observed splice junctions support viral RNA
processing but establish neither the biological origin of the RNA nor cellular
infection or reactivation. Viral genomes whose GTF contains only `CDS` features
are labeled `intron_matching_not_evaluable`, because intervals between `CDS`
rows are never inferred as introns.

## Read the coverage map

```bash
viralscan evidence plot --coverage-map \
  --evidence-dir output/SAMPLE/posthoc/evidence/EBV \
  --target 'VIRUS|<accession>' --annotation viral_genes.gtf
```

`viralscan evidence run` also writes `<reference>_coveragemap.*` plots when
`bamCoverage` and `pyGenomeTracks` are installed; those figures are distinct
from the coverage map produced by `evidence plot --coverage-map`.

`--target` identifies the viral contig name inside the evidence BAM, and
`--annotation` supplies a GTF whose sequence name matches that target (bare
accessions are also resolved for viral references). Plotting reads the retained
BAM files directly without replaying FASTQs.

![Coverage map of a synthetic three-gene virus: one deduplicated coverage track above a plus-strand lane with VG_alpha and VG_gamma and a minus-strand lane with VG_beta](_static/evidence/coverage_map_synthetic.png)

*Figure 1. Coverage map of a synthetic three-gene viral genome (not a real
virus). The sequence comprises 4,000 bp of seeded random sequence encoding
three genes, with 74 counted molecules across 40 cells carrying 10x v3
barcodes.*

From top to bottom, the figure displays:

- **Coverage track.** UMI-deduplicated molecule depth along the viral genome.
  Raw read depth is omitted from the plot and retained in
  `coverage_map.<target>.tsv.gz`.
- **Gene lanes.** Separate `+` and `-` strand tracks showing annotated gene
  models, with arrowheads indicating the 3′ end. Models are constructed from
  `exon` records when present, falling back to `CDS` and then `gene` records.
- **Labels.** Up to the 8 highest-coverage genes with supporting reads are
  labeled in red using non-overlapping placement (all three genes are labeled
  in Figure 1). Any label that cannot be placed without overlap is omitted and
  counted in the JSON receipt.
- **Caption.** Summarizes total genes drawn, genes labeled, and genes longer
  than 20 kb omitted from the track (such as long spliced EBV latency
  transcripts).

In Figure 1, coverage falls strictly within annotated gene bodies and clusters
within the terminal 600 bp of each gene, reflecting the simulated 3′ bias
typical of 10x 3′ libraries; empirical libraries can exhibit flatter or more
irregular profiles. When reviewing a real coverage map, inspect two warning
signs:

- signal falling entirely outside annotated viral genes; and
- an isolated, narrow pile-up without surrounding coverage (indicating a
  read-start hotspot; cross-check `alignment_qc.tsv`).

`coverage_map.<target>.json` logs the plotting status (`ok`, `no_coverage`,
`annotation_missing`, `annotation_mismatch`, `target_not_in_bam`, or
`transcript_reference`), input BAM hashes, and mean deduplicated depth for
every drawn gene.

## Read the browser page

Running `viralscan evidence run --html` writes `igv_browser.html`. To generate
the browser from an existing evidence directory, run
`viralscan evidence plot --evidence-dir DIR --html --viral-fasta FA [--annotation GTF]`;
this emits the HTML page rather than static coverage figures and leaves
`evidence_manifest.json` unchanged.

The standalone HTML file (~1 MB for the Figure 1 example) embeds igv.js 2.15.11
(MIT license, bundled in the package) and makes no network requests. It
displays:

- the viral reference sequence and a GTF gene track (one row per transcript;
  genes longer than 20 kb are omitted and listed in the page summary);
- a reproducible random sample (drawn without replacement using a fixed seed)
  of member reads from `counted_virus_best` molecules, capped at 4,000 reads
  per viral contig; and
- up to 1,500 reads from `splice/splice.bam` carrying an accepted splice
  junction when `--splice` was enabled.

A header banner states the underlying population size, sampled read count, and
sampling rule, accompanied by a per-contig summary table. For the synthetic
example, the page reported 74 member reads, all 74 displayed, and 0 spliced
reads.

Use `igv_browser.html` strictly for qualitative visual inspection. The coverage
histogram is disabled intentionally because subsampled alignments do not
represent true depth; obtain all quantitative counts, junction summaries, and
verdicts from the full-molecule TSV tables. If the HTML file would exceed
25 MB, ViralScan halves the read sample iteratively until it fits and notes the
adjustment on the page. No HTML file is written when a run yields zero
`counted_virus_best` molecules.

Reads are rendered in their genomic alignment orientation. Because 10x 3′ reads
typically map to the sense strand of the expressed gene whereas 10x 5′ reads
map to the antisense strand, expected read orientation relative to gene strand
depends on library chemistry.

No static screenshot of the browser is bundled in this documentation because
interactive rendering requires a web browser and the self-contained HTML file
is large.

## Read `strand_qc.tsv`

`strand_qc.tsv` contains one row per viral reference plus an aggregated
`ALL_VIRAL` row. Each read's best viral alignment is split at alignment gaps
into contiguous blocks, and each block is classified against the panel GTF as
`sense`, `antisense`, `ambiguous_overlap` (overlapping genes on both strands),
or `outside_annotation`. The `blocks_*`, `reads_*`, and `molecules_*` columns
tally each category.

Expected strand orientation is calibrated empirically from the same library's
host reads using blocks of `host_best` molecules that overlap exons of exactly
one host gene (supplied via `--host-gtf`). When at least 200 single-gene host
blocks achieve at least 80% strand agreement, ViralScan populates
`expected_orientation` (`sense` for a 3′ library, `antisense` for a 5′ library)
and `fraction_expected_orientation`. Consequently, antisense viral reads in a
10x 5′ library are recognized as expected rather than flagged as discordant.

The `status` column records calibration outcome:

- `assessed`: host calibration succeeded and `fraction_expected_orientation` is
  populated.
- `not_assessed` (with a `reason` code): under `host_gtf_missing`,
  `too_few_host_blocks`, or `host_orientation_mixed`, viral strand counts are
  still reported while the expected-orientation fraction stays blank. Under
  `chemistry_unknown` or `verdicts_not_produced_in_competitor_mode`, no strand
  metrics are computed.
- `not_evaluable`: no `counted_virus_best` molecule has a viral alignment.

In the Figure 1 synthetic run, `status` is `not_assessed` with reason
`too_few_host_blocks` (the fixture contains only 40 host reads, below the
calibration floor), and all 74 viral blocks, reads, and molecules are `sense`,
matching the sense-strand origin of the simulated reads. `strand_qc.tsv` is an
advisory consistency diagnostic—not a detection verdict—written only during
competitive host-versus-virus alignment (`--viral-fasta` and `--host-fasta`);
it neither modifies other tables nor sets the default `--strand` parameter.

## What this does not claim

- **Post-hoc diagnostics only.** `viralscan evidence` inspects a completed run
  and writes solely under `posthoc/`; primary `detected` calls, counts, and
  tables remain unchanged.
- **Score comparison, not probability.** A `virus_best` verdict indicates only
  that the best viral alignment outscored the best host alignment among
  alignments emitted by the aligner. It is not a calibrated probability, a
  formal contamination test, or a clinical diagnosis.
- **No proof of biological origin.** Ambient RNA and chromosomally integrated
  viral genomes (such as chromosomally integrated HHV-6) also yield viral
  molecules. Neither an observed splice junction nor visual read inspection
  alone proves active infection or viral reactivation.
- **No calibrated evidence verdict in this release.** Automated classification
  separating viral origin from read-level support, competitive spliced
  realignment (`splice:sr`) against host and virus simultaneously, and
  chemistry-specific template-switching oligo (TSO) and poly(A) trimming are
  not yet implemented pending evaluation on a held-out benchmark set. None of
  the diagnostic thresholds on this page are calibrated.
- **Partial support in competitor mode.** Running with `--competitor-fasta`
  does not generate host-versus-virus verdicts; accordingly, `--splice` and
  `strand_qc.tsv` report `not_assessed`, and `--html` is refused.

### A real example: HPV16

![Coverage map of HPV16 (NC_001526.4): a deduplicated coverage track above a plus-strand lane with E1, E1^E4, E2, E5, L2, L1, E6 and E7; the minus lane is empty](_static/evidence/coverage_map_hpv16_SRR19537341.png)

*Figure 2. Coverage map of HPV16 (`NC_001526.4`) from a public 10x 3′ v3
single-cell library of HPV16-infected keratinocyte rafts (SRA `SRR19537341`,
GEO `GSM5705760`). Coordinates follow the RefSeq record, placing `E6` and `E7`
at the right end.*

All eight annotated HPV16 genes reside on the plus strand, leaving the minus
lane empty. Deduplicated depth concentrates in two narrow peaks—one within `E5`
and one near the 3′ end of `E7`—with `E5` exhibiting the highest coverage
followed by `E7`, whereas late capsid genes `L2` and `L1` carry negligible
depth. Because 3′-capture libraries enrich fragments near transcript poly(A)
tails, peak locations reflect transcript termination sites rather than direct
relative expression levels across genes. This map summarizes read coverage
across all reads in the competitive BAM (see "The unit: a molecule") and does
not independently call gene expression or cellular infection.

## How Figure 1 was made

Figure 1 was generated from a seeded synthetic dataset. The helper script
[`make_example_fixture.py`](_static/evidence/make_example_fixture.py) creates
the viral genome, host transcript, 114 read pairs, and cell barcode list,
followed by:

```bash
python make_example_fixture.py fx

viralscan run -o out --reference --fasta fx/reference.fasta --gtf fx/combined.gtf \
  --r1 fx/R1.fastq --r2 fx/R2.fastq -x 10xv3 --strand unstranded --tchem off -c 2 \
  --no-visual --cell-calling external --called-cells-file fx/called_cells.txt \
  --infected-min-molecules 1 --yes

viralscan evidence run --run-dir out -o evidence --virus VIRAL_GENOME \
  --viral-fasta fx/viral.fasta --host-fasta fx/host.fasta --host-gtf fx/host.gtf \
  --splice --html -c 2

viralscan evidence plot --coverage-map --evidence-dir evidence \
  --target 'VIRUS|VIRAL_GENOME' --annotation fx/combined.gtf
```

`--infected-min-molecules 1` was specified because each simulated cell contains
one to three viral molecules. The resulting PNG
(`evidence/coverage_map.VIRUS|VIRAL_GENOME.png`) was copied unchanged to
`docs/_static/evidence/coverage_map_synthetic.png` from commit `70742f44`
using `minimap2` 2.31 and `samtools` in the `viralscan_test_full` environment.

## How Figure 2 was made

Figure 2 derives from the HPV16 evidence directory in the reproducibility
repository
(`data/runs/round_2026-11-04_target_verdicts/hpv16/SRR19537341/evidence_splice`,
generated with `viralscan evidence run --splice`), copied to a scratch
directory so the archived run remained unmodified. Because the panel GTF names
the contig `NC_001526.4` whereas the competitive BAM prefixes it as
`VIRUS|NC_001526.4`, the matching prefix was added to the GTF prior to
plotting:

```bash
sed 's/^NC_001526\.4\t/VIRUS|NC_001526.4\t/' \
  src/viralscan/data/Human_papillomavirus_16_18_NC_001526.gtf > hpv16.gtf

viralscan evidence plot --coverage-map --evidence-dir evidence_splice \
  --target 'VIRUS|NC_001526.4' --annotation hpv16.gtf -o hpv16_fig
```

The resulting PNG
(`hpv16_fig/evidence_splice/coverage_map.VIRUS|NC_001526.4.png`) was copied
unchanged to `docs/_static/evidence/coverage_map_hpv16_SRR19537341.png`. This
figure was produced under historical pre-1.0 development version `3.0.0b1`
(commit `632e9ae7`, prior to the `1.0.0rc1` release-line rename); the JSON
receipt records status `ok`, 8 genes drawn, and 0 omitted.

## Orthogonal STARsolo confirmation (`--star-confirm`)

Combine `--star-confirm` with an index built by `viralscan build star-index` to
perform orthogonal STARsolo alignment of host-unmapped reads against a combined
host + virus STAR index. This workflow compares gene-level molecule counts
(`star_molecules`) against total read-level alignments (`star_reads_any`) and
host-competing alignments (`star_host_competing`):

```bash
viralscan build star-index \
  --host-fasta GRCh38.fa \
  --host-gtf GRCh38.gtf \
  --viral-fasta viral.fa \
  --viral-gtf viral.gtf \
  -t ref_human_virus/t2g.txt \
  -o star_hostvirus_index/

viralscan run \
  -t ref_human_virus/t2g.txt \
  -i ref_human_virus/index.idx \
  -o output/ \
  --r1 sample_R1.fastq.gz \
  --r2 sample_R2.fastq.gz \
  --host-filter starsolo \
  --host-index star_host_genome/ \
  --star-confirm \
  --star-hostvirus-index star_hostvirus_index/ \
  --kb-params auto
```

`build star-index` automatically synthesizes `exon` features from `CDS` or
`gene` rows in viral GTFs (`prepare_viral_gtf`) so STAR does not silently drop
single-exon viral annotations.
