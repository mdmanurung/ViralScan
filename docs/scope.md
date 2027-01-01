# Scope and limits

This page defines the analytical questions ViralScan addresses, its input
requirements, and the conditions under which its outputs should not be relied
upon. Each boundary is stated once here and detailed in the linked guides.

## The question ViralScan answers

For a single-cell RNA-seq library (`viralscan run`), ViralScan estimates how
many corrected `(cell barcode, UMI)` molecules map to each virus in the
reference panel and identifies the called cells carrying those molecules. For
bulk RNA-seq (`viralscan bulk`), it estimates kallisto fragment counts
(`est_counts`), TPM, and RPM for each indexed virus and viral gene, alongside
fragment-level LOD95 sensitivity estimates and optional competitive `minimap2`
viral-versus-host read verification. Each output is a per-library quantitative
estimate evaluated against a configured detection gate ([Results](results.md));
it is not a clinical diagnosis, a donor-level prevalence estimate, or proof of
infection.

## What the input must be

- **Sequencing reads:** Single-cell runs (`viralscan run`) require paired-end
  FASTQ files in which R1 carries the cell barcode and UMI, using a supported
  chemistry (10x 3′, 10x 5′, or Drop-seq; [Quickstart](quickstart.md)).
  Experimental bulk runs (`viralscan bulk`) accept paired-end or single-end
  (`--single`) FASTQ files without cell barcodes.
- **Combined reference:** A reference built with `viralscan build ref` or
  fetched with `viralscan data fetch` so that host and viral transcripts compete
  in a single index ([Reference panel](reference_panel.md)).
- **Confirmable chemistry:** `viralscan run` halts if barcodes fail to match the
  whitelist, if reads fit no single supported chemistry, or if an explicit `-x`
  flag contradicts the reads. `--kb-params auto` halts unless two independent
  signals agree ([Installation](installation.md), [FAQ](faq.md)).
- **Operating system:** Linux is required for the full quantification workflow;
  the pip installation covers reference building, run validation, and read-level
  evidence only ([Installation](installation.md)).

## What one number means

- **Molecule counts:** Single-cell counts represent corrected molecules rather
  than raw reads. Allocated ambiguous molecules are model-dependent estimates
  that change if the multimapping method is altered ([Results](results.md)).
- **Library-level unit of observation:** `pct_infected_called` is a per-cell
  proportion calculated over the called cells of a single library, not a
  donor-level prevalence. ViralScan does not compute donor-level summaries;
  across multi-donor cohorts, treat each donor as a biological replicate in
  downstream statistical analysis and group by donor in
  `viralscan rerun hostresponse` (`--cv group --groups`).
- **Cross-strategy comparability:** `pct_infected_called` cannot be compared
  directly across host-filtering strategies. Use `pct_infected_comparable` for
  cross-strategy comparisons, noting that this field may be blank
  ([Results](results.md)).
- **Detection gate and non-detection:** `detected = true` indicates that a virus
  passed the configured detection gate for that run, whereas `detected = false`
  marks a sub-threshold candidate rather than confirmed absence. Default 1.0
  runs (`infected_min_molecules = 2.0`) do **not** certify viral absence: in
  `results/sensitivity.tsv`, `lod95_is_floor` is `true` and
  `informative_negative` is `false`, meaning that LOD95 reflects only a
  pooled-library Poisson depth floor.

## Conditions under which not to use a result

Do not rely on ViralScan outputs under any of the following conditions:

- The chemistry check failed or was manually overridden against its warning.
- A run yields an empty or near-empty count matrix; verify library chemistry
  first ([FAQ](faq.md)).
- You need to rule out a virus. Inspect `results/sensitivity.tsv` first;
  kallisto pseudoalignment requires exact 31-mer matches, so sequence-divergent
  strains can go undetected ([FAQ](faq.md)).
- The biological question concerns HSV-1 latency in poly(A)-selected 10x
  libraries, where sensitivity has not been established in either direction
  ([Reference panel](reference_panel.md)).
- Interpretation depends on a blank or unmeasured annotation field: a blank
  `risk_class` denotes unknown risk, and `not_measured` host homology does not
  imply zero homology ([Results](results.md)).
- You intend to make a quantitative sensitivity claim for anelloviruses. Treat
  anellovirus outputs as exploratory screening results until supported by an
  orthogonal positive sample.

## Experimental arms

The following modules are executable, but their thresholds have not yet been
calibrated against held-out ground truth. Treat their outputs as hypotheses
requiring read-level verification:

- `viralscan discover` (Kraken2 screening and taxonomic collapse)
- `viralscan discover translated` (six-frame translated protein search)
- `--anello-align`
- `viralscan bulk` (bulk RNA-seq quantification; default thresholds
  `--min-counts 10.0`, `--min-genes 1`, and `--min-rpm 0.5` are provisional)

## Validation status

Planted-truth validation of detection performance, specificity, and limit of
detection for this release line is not yet complete. This documentation explains
how each output is computed and provides illustrative values rather than
reporting sensitivity or specificity measured on a validated benchmark. Because
no minimum number of cells, donors, or reads per cell has been validated, none
is prescribed here. Detection defaults remain provisional: `defaults_status` in
`run_manifest.json` stays `provisional` regardless of version string until
planted-truth validation closes and the defaults are approved.

## Where to go next

See [Results](results.md) for output table definitions,
[Read-level evidence](read_level_evidence.md) for verifying candidate calls
directly against aligned reads, and [Release policy](release_policy.md) for
version support guarantees.
