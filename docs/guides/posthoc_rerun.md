# Post-Hoc Analysis & Re-Runs

ViralScan separates primary quantification (`viralscan run`) from post-hoc
re-analysis (`viralscan rerun`, `viralscan evidence`, `viralscan discover`,
and `viralscan discover translated`). Post-hoc verbs never modify `results/` or
`run_complete.json`; instead they write isolated outputs under `posthoc/` (or
an external `-o` path outside the primary run tree).

## The `posthoc/` safety contract & portable runs

Every post-hoc command checks that its `-o`/`--output` path does not overwrite
primary `results/`, `plots/`, or `kb-python/` directories. In addition,
post-hoc readers load sample metadata via `RunConfig.load_here`, which anchors
paths relative to the sample directory on disk rather than relying on stale
absolute paths recorded when the run was originally created. This makes copied
or relocated run folders directly re-analysable.

## Check run health and post-hoc history

Validate manifest hashes, `run_complete.json`, and H5AD count conservation:

```bash
viralscan check run --run-dir output/
```

List all post-hoc steps recorded on a run:

```bash
viralscan status --run-dir output/
```

## Re-allocate multimapping molecules (`rerun multimap`)

Compare multimap allocation methods (`conservative-em`, `conservative`, `em`,
`equal`) on a finished run without re-running `kb count`:

```bash
viralscan rerun multimap \
  --run-dir output/ \
  --multimap-method equal \
  --cores 6 \
  -o output/posthoc/multimap_equal/
```

The default method on primary runs is `host-conservative-em-cell-af` (alias
`conservative-em`). Comparing `conservative-em` against `conservative` or
`equal` isolates how much of a candidate signal depends on virus-virus
multimapping allocation.

## Evaluate host-response with depth control (`rerun hostresponse`)

Test whether host gene-expression differences between virus-positive and
virus-negative called cells survive sequencing-depth matching and cross-validation:

```bash
viralscan rerun hostresponse \
  --run-dir output/ \
  --host-h5ad host_adata.h5ad \
  --cv auto \
  -o output/sample/posthoc/hostresponse/
```

`--cv auto` selects group cross-validation when valid donor/group strata are
available and falls back to cell-level cross-validation otherwise, recording
the decision in `hostresponse_manifest.json`. See the
[host-response outputs reference](../reference/outputs/optional_arms.md) and the
[CLI reference](../cli_reference.md) for permutation, mito-control, and
enrichment flags.
