# Viral Gene Programmes

`--gene-programs` and `viralscan rerun programs` classify viral marker-gene
expression per cell into kinetic/lifestyle programmes (`latent`,
`reactivating`, `productive`, `mixed`, or `indeterminate_with_evidence`).

For exact column definitions and caveated interpretations, see the
[optional arms output reference](../reference/outputs/optional_arms.md) and the
[CLI reference](../cli_reference.md).

## Running programme scoring

Enable gene-programme scoring during a primary run:

```bash
viralscan run \
  -t ref_human_virus/t2g.txt \
  -i ref_human_virus/index.idx \
  -o output/ \
  --r1 sample_R1.fastq.gz \
  --r2 sample_R2.fastq.gz \
  --kb-params auto \
  --gene-programs
```

Or run it post-hoc on an existing finished run without re-quantifying reads:

```bash
viralscan rerun programs \
  --run-dir output/ \
  --program-mixed-veto betabinomial \
  -o output/sample/posthoc/programs_bb/
```

When a run contains multiple samples, pass `--sample NAME` to select the target
sample.

## Catalogue completeness: `complete` vs `partial`

`results/gene_program_summary.tsv` reports `panel_completeness` for each
scored virus:

- **`complete`** (for example Epstein-Barr virus and KSHV / Human herpesvirus 8):
  the packaged catalogue defines both `latent` and `productive` markers,
  including an immediate-early productive trigger (`reactivation_reachable` is
  `true`).
- **`partial`** (for example HSV-1 or HHV-6B): the packaged catalogue covers a
  subset of markers or kinetic classes; absent states reflect marker coverage
  rather than biological absence.

## States and denominators

Programme calls are written per cell in `results/gene_program_cells.tsv` and
summarized per virus in `results/gene_program_summary.tsv`:

- `latent` — latent programme markers meet `--program-latent-min-breadth`
  (default `1`) with no active productive veto.
- `reactivating` — exploratory state triggered when an immediate-early
  productive marker is present without broader lytic gene breadth. Because this
  rests on a single kinetic class, treat `reactivating` as exploratory.
- `productive` — productive markers meet `--program-min-breadth` (default `2`)
  and `--program-productive-min-molecules` (default `1`).
- `mixed` — both latent and productive programmes pass their marker thresholds
  in the same cell after applying the mixed veto rule.
- `indeterminate_with_evidence` — cells carrying viral marker molecules that do
  not satisfy a specific programme rule.

Only cells with non-zero marker evidence enter `gene_program_cells.tsv`.
Therefore, `n_cells_with_evidence` and `n_cells_indeterminate_with_evidence`
use the evidence-bearing cell subset as their denominator, whereas
`n_called_cells` records the full called-cell denominator.

## Preventing load-driven `mixed` inflation (`--program-mixed-veto`)

In heavily lytic cells with high viral load, small amounts of ambient RNA or
low-level leaky transcription from latent loci can falsely trigger `mixed`
calls. `--program-mixed-veto` controls how latent markers are vetoed when
productive expression is high:

- `catalogue` (default): uses the packaged per-virus veto table
  (`gene_program_vetoes.tsv`).
- `any`: disables statistical suppression of co-occurring latent/productive
  markers beyond minimum molecule/breadth cut-offs.
- `betabinomial`: tests whether latent marker counts exceed a beta-binomial
  background expectation parameterized by `--program-mixed-veto-alpha`,
  preventing high-burden lytic cells from being mislabelled as `mixed`.
