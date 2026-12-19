# Exploratory Translated Protein Search

`viralscan build translated-index` and `viralscan discover translated` provide an
orthogonal 6-frame translated search in protein space (for example against
PalmDB RdRP sequences) to detect divergent RNA viruses or corroborate low-count
signals from nucleotide quantification.

For exact flags and schema details, see the [CLI reference](../cli_reference.md)
and [optional arms output reference](../reference/outputs/optional_arms.md).

## Requirements

- **`kallisto >= 0.51.1`** on `PATH`. Translated indexing combines `--aa`
  protein k-mers with a nucleotide host masking D-list, which requires kallisto
  `0.51.1` or newer.
- A host transcriptome FASTA (`--host-mask`) validated as FASTA (not a JSON
  retrieval receipt) so host-derived translated k-mers are masked during
  indexing.

## Step 1 — Build a translated index

Build a protein-space index from a directory of viral protein FASTAs or the
packaged PalmDB reference:

```bash
viralscan build translated-index \
  --proteins-dir viral_proteins/ \
  --host-mask Homo_sapiens.GRCh38.cdna.all.fa.gz \
  --palmdb \
  --cores 4 \
  -o translated_index/
```

## Step 2 — Run `viralscan discover translated`

Run translated search against a finished run directory:

```bash
viralscan discover translated \
  --run-dir output/ \
  --index translated_index/ \
  --cores 4 \
  -o output/sample/posthoc/translated/
```

Pass `--sample NAME` for multi-sample runs and optionally `--expected-taxa` to
highlight expected taxonomic IDs. `--index` accepts either the `-o` directory
from `build translated-index` or its `index/` subdirectory.

## Barcode space gate (`barcode_check.json`)

Before reporting protein-space counts, `viralscan discover translated` verifies that the
translated cell barcodes match the primary run's barcode space and writes
`barcode_check.json`. The gate checks that:

1. Barcode formats match (including `-1` suffix normalization) and are not
   reverse-complemented.
2. Called cells belong to the primary run's barcode space (including non-zero
   STARsolo raw host barcodes on `--host-filter starsolo` two-step runs).
3. At least **90%** overlap holds between translated barcodes, called cells, and
   primary/host barcode space (`max` over the three directions >= 90%).

If a genuine chemistry or sample mismatch fails the gate, `viralscan discover translated`
aborts with exit code 1 and leaves `barcode_check.json` explaining the mismatch.
Valid zero-hit negative samples (for example healthy PBMC runs with no viral
protein hits) pass when formats and primary/host barcode spaces align.

## Outputs and exploratory scope

A completed run writes `translated_complete.json`, `summary.cells.json`, and
the translated count matrix under the output directory. Treat translated hits
as **exploratory** candidate evidence: amino-acid k-mer matches do not replace
nucleotide alignment QC (`viralscan evidence`) or host-subtraction checks.
