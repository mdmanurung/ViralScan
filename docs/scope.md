# Scope and limits

This page says what ViralScan answers, what it needs, and when not to rely on it.
It states each limit once. The pages it links hold the detail.

## The question ViralScan answers

For one single-cell RNA-seq library (`viralscan run`), how many corrected
(cell barcode, UMI) molecules map to each virus in the reference panel, and in
which called cells? For bulk RNA-seq (`viralscan bulk`), how many kallisto
estimated fragments (`est_counts`), TPM, and RPM map to each indexed virus and
viral gene, with fragment-level LOD95 sensitivity and optional competitive
`minimap2` viral-vs-host read evidence?
The answer is a per-library count with a configured detection gate
([Results](results.md)). It is not a diagnosis, a donor-level prevalence, or proof
of infection.

## What the input must be

- For single-cell (`viralscan run`): paired-end FASTQ where R1 carries the cell barcode and UMI. Supported
  chemistries are 10x 3′, 10x 5′ and Drop-seq ([Quickstart](quickstart.md)). For bulk RNA-seq (`viralscan bulk`, experimental): paired-end or single-end (`--single`) FASTQ files without cell barcodes.
- A reference built with `viralscan build ref` or fetched with `viralscan data fetch`,
  so host and virus transcripts compete in one index
  ([Reference panel](reference_panel.md)).
- A chemistry the run can confirm. `run` stops when the barcodes miss the
  whitelist, when the reads fit no single chemistry, or when an explicit `-x`
  contradicts the reads. `--kb-params auto` stops unless two signals agree
  ([Installation](installation.md), [FAQ](faq.md)).
- Linux for the full workflow. The pip install covers reference building,
  validation and read-level evidence only ([Installation](installation.md)).

## What one number means

- Counts are molecules, not reads. Allocated ambiguous molecules are a model
  estimate and move if the multimapping method changes ([Results](results.md)).
- The unit is the library. `pct_infected_called` is a per-cell rate over the called
  cells of that run. It does not describe donors. ViralScan makes no donor-level
  estimate; with several donors, treat each donor as one replicate in your own
  analysis, and group by donor in `rerun hostresponse` (`--cv group --groups`).
- `pct_infected_called` is not comparable across host-filtering strategies.
  `pct_infected_comparable` is, and it can be blank ([Results](results.md)).
- `detected = true` passed the gate set for this run. `detected = false` is a
  candidate, not absence. Default 1.0 runs (`infected_min_molecules = 2.0`) do **not**
  certify negative absence: `lod95_is_floor` is `true` and `informative_negative` is
  `false` in `results/sensitivity.tsv`, so LOD95 is reported as a pooled-library Poisson
  depth floor only.

## Conditions under which not to use a result

- The chemistry check failed or was overridden against its warning.
- A run reports an empty or near-empty matrix. Check the chemistry first
  ([FAQ](faq.md)).
- You need to exclude a virus. Read `results/sensitivity.tsv` first; capture
  needs exact 31-mer matches, so a diverged strain can be missed
  ([FAQ](faq.md)).
- Your question is HSV-1 latency in poly(A)-selected 10x libraries. Sensitivity
  there is not established either way ([Reference panel](reference_panel.md)).
- You rely on a label that is blank. A blank `risk_class` means unknown, and
  `not_measured` host homology is not zero ([Results](results.md)).
- You want a claim of anellovirus sensitivity. Treat anellovirus output as
  screening only until an orthogonal positive sample supports more.

## Experimental arms

These arms run, but their thresholds are not yet calibrated against held-out
ground truth. Treat their output as hypotheses to check with read-level evidence:

- `viralscan discover` (Kraken2 screening and collapse)
- `viralscan discover translated` (six-frame protein search)
- `--anello-align`
- `viralscan bulk` (bulk RNA-seq quantification; default `--min-counts` 10.0, `--min-genes` 1, and `--min-rpm` 0.5 are provisional)

## Validation status

The planted-truth validation of detection, specificity and limit of detection for this
release line is not finished. This documentation describes how each output is
computed and gives illustrative values. It does not report measured sensitivity or
specificity on a validated benchmark. No minimum number of cells, donors or
reads per cell has been validated, so the docs set none. The detection defaults are
provisional: `defaults_status` in `run_manifest.json` stays `provisional` until that
validation closes and the defaults are approved, whatever the version string.

## Where to go next

[Results](results.md) explains each table. [Read-level evidence](read_level_evidence.md)
checks a candidate against the reads. [Release policy](release_policy.md) says which
versions are supported.
