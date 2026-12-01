# em-cell-af: alevin-fry parsimony molecule resolution (PLAN EMAF-PARSIMONY-01)

Date 2026-12-01. Branch `codex/emaf-parsimony`. Status: explore, user-approved. Opt-in; default outputs unchanged.

## Question

`em-cell-af` (PLAN EM-CELL-AF-01) mirrors alevin-fry's per-cell EM but resolves molecules by intersecting the
equivalence classes of one corrected (CB, UMI). `alevin-fry quant -r parsimony-em` first builds a per-cell UMI graph
and resolves molecules by parsimony, then runs the EM. On EBV SRR12682296, `em-cell-af` gives EBV-2 4.1 % of EBV
molecules and simpleaf `parsimony-em` gives 2.6 %. This note says what the parsimony step does and how much of it a BUS
text stream can reproduce.

Source read: COMBINE-lab/alevin-fry tag `v0.19.0` (head `1117219`); `src/em.rs` and `src/pugutils.rs` last changed in
`36a7ec3` / `15eac32`. Line numbers below are for that tree.

## What alevin-fry does (v0.19.0)

Dispatch. `quant.rs:1180-1214` sends `parsimony`, `parsimony-em`, `parsimony-gene` and `parsimony-gene-em` through one
branch. The `-gene` variants build a gene-level equivalence map (`eq_class.rs:723` `init_from_chunk_gene_level`); the
others build a transcript-level map (`eq_class.rs:823` `init_from_chunk`). The `-em` variants hand the resolved
gene-set counts to the EM (`quant.rs:1211-1262`, `only_unique = false`); the others keep only gene-unique classes.
Defaults for parsimony: `umi_edit_dist = 1` (Hamming-1 edges on) and `large_graph_thresh = 1000`
(`main.rs:748-755`); `small_thresh = 100` (`main.rs:338`).

1. Per-cell table (`eq_class.rs:850-900`). Each read record is `(transcript set, UMI)`. Equal sets share one class; the
   class holds `(UMI, read count)` pairs after duplicate UMIs are collapsed (`eq_class.rs:781-`). Sorted BUS text is the
   same table keyed `(CB, UMI, EC, count)`: the information is the same. Two BUS ECs with the same transcript set are
   one class here, with summed counts.
2. Graph (`pugutils.rs:86-290` `extract_graph`). One node per (class, UMI). Two nodes get an edge when their class
   label sets overlap (same class, or classes sharing a transcript, `pugutils.rs:208-232`) and their UMIs are at
   Hamming distance 0 or 1 (`pugutils.rs:103-120`). Distance 0 gives a bidirected edge. Distance 1 gives `x -> y`
   when `count_x >= 2 * count_y`, `y -> x` when `count_y >= 2 * count_x`, else bidirected
   (`pugutils.rs:63-74` `one_edit_edge_direction`).
3. Components (`pugutils.rs:293-319`). Weakly connected components of the directed graph.
4. Single-vertex component (`pugutils.rs:1830-1890`): one molecule labelled with the node's genes (transcript set
   projected to genes, sorted, deduplicated).
5. Component of 2 to 1000 vertices (`pugutils.rs:1606-1829`). Repeat until every vertex is covered: for each
   uncovered vertex `v`, and each transcript `t` in `v`'s label, grow a breadth-first arborescence from `v` along
   outgoing edges, over uncovered vertices whose label contains `t` (`pugutils.rs:323-405` `collapse_vertices`). Keep
   the largest (strictly larger replaces; the first one found wins ties, `pugutils.rs:1671-1706`), stopping early when
   it covers every uncovered vertex. The molecule's label is the intersection of the transcript sets over the chosen
   arborescence, projected to genes (`pugutils.rs:1722-1790`). It adds 1 to that gene set's count. The covered vertices
   leave the uncovered set.
6. Component above `large_graph_thresh` (`pugutils.rs:1442-1513` and `1606-1632`): resolved with the cr-like rule
   without UMI correction. Per UMI, sum reads per gene over the component's nodes and keep the gene(s) with the maximum
   (`pugutils.rs:676-890`). Ties give one multi-gene molecule.
7. The EM (`quant.rs:1234-1262`, `em.rs:659-`, `SparseCellCounts::em`) is the one `em_cell_af_abundances` already
   mirrors. Its input is the per-cell map `gene set -> molecule count`.
8. Cells with fewer reads than `small_thresh` (100) skip all of this (`quant.rs:1300-1345`, threshold `quant.rs:1997`): winner-take-all, no EM.

Tie-breaking. The vertex iteration order in step 5 is a `HashSet` order from `ahash::RandomState::with_seeds(barcode, ...)`
(`quant.rs:1197`, `pugutils.rs:1545-1560`). The source says ties are not handled (`pugutils.rs:1674` NOTE). Per-molecule
output on tied arborescences therefore depends on ahash order and cannot be reproduced without reimplementing ahash.

## What a BUS text stream gives

- The `(UMI, EC, count)` triples of each barcode are contiguous in the sorted BUS text, so one cell at a time can be
  built and released. That matches step 1 with no loss.
- Transcript-level labels. `read_ec` (`scripts/multimap.py`) parses each EC's transcript indices before projecting to
  genes, so the transcript set of an EC is available. This port keeps nodes at transcript level and projects at the end,
  as `parsimony-em` does. Without transcript labels (unit tests, callers without `matrix.ec`) the label is the gene set,
  which is `parsimony-gene-em`.
- The BUS `count` column is the per-(CB, UMI, EC) read count, the same quantity as the node count in alevin-fry. Under
  `cb-umi` it is audit-only; under `parsimony` it directs edges.

## What is ported, and where it deviates

Ported: nodes keyed by (label, UMI) with summed counts; overlap test; Hamming-0 and Hamming-1 edges with the 2x rule;
weakly connected components; greedy largest monochromatic arborescence with early exit; molecule label = intersection
projected to genes; singleton components; the cr-like fallback above 1000 vertices.

Deviations, each recorded in `multimap_diagnostics`/docs:

1. Tie-breaking: vertices are tried in sorted order (label tuple, then UMI), genes of a label in ascending order. The
   result is deterministic and can differ from alevin-fry on tied arborescences.
2. No tiny-cell fast path (`small_thresh`): every cell is resolved by parsimony and fitted, as `em-cell-af` already does.
3. Float64 EM and the 0.01 cut-off are those of `em-cell-af` (unchanged).
4. No unresolved molecules. Two ECs of one CB-UMI whose labels do not overlap get no edge and become two molecules;
   `cb-umi` calls this a collision and drops the CB-UMI. The audit counts a CB-UMI with only gene-less ECs as
   unresolved.
5. Molecule counts change for unique molecules too. Two Hamming-1 UMIs of one gene become one molecule, so the `unique`
   layer, `viral_molecule_keys` and the audit differ from `cb-umi`. `input_molecules` counts post-covering molecules
   plus unresolved CB-UMIs; `multimap_diagnostics.umi_resolution.collapsed_cb_umis` records the difference to the
   distinct CB-UMI count.
6. The cr-like fallback for components above 1000 vertices is ported without alevin-fry's `--dump-molecules`
   bookkeeping.

## Implementation

- `iter_parsimony_molecules` (new, `multimapping.py`) yields `(cell, sorted gene tuple)` exactly as
  `iter_cb_umi_molecules` does. `build_multimap_layers` takes `af_resolution` (`"cb-umi"` default) and picks the
  iterator in one delimited block; `em_cell_af_abundances` is not edited. Downstream layers, the per-cell class counts
  and the EM are unchanged.
- Neighbour search: for each distinct UMI, replace each position by a mask and group (`L` dict operations per UMI) to
  find the Hamming-1 pairs; never all pairs. Overlap is tested per node pair only for UMI pairs found this way.
- Memory is bounded by the largest cell, not the library. No dense `n_genes` vector per cell (see EMC-01).
- Only `em-cell-af` accepts `--multimap-af-resolution parsimony`; other methods raise, because their layers are
  documented over CB-UMI molecules. `--multimap-molecule-assignments` with `parsimony` raises: a merged molecule has no
  single CB-UMI row.
- Plumbing: parser default `None` and no `DEFAULTS` entry, so an unset flag leaves the manifest options and the run
  fingerprint unchanged (pattern of `--strand`). `RunConfig.multimap_af_resolution` defaults to `cb-umi` and is dropped
  from `config.yaml` when default (pattern of `scautoqc`). `rerun multimap` forces the full multimap pass when the
  requested resolution differs from the source's.
- `quantification_unit` stays `bustools-resolved-cb-umi-molecule` (schema `const`); the resolution is recorded in
  `options` and `multimap_diagnostics`.

## Yardstick

1. EBV-2 share of EBV molecules on SRR12682296: `em-cell-af` 4.1 %, simpleaf `parsimony-em` 2.6 %. The port is
   judged by how much of the gap it closes. This is a run on public data and belongs to the reproducibility tracker.
2. Planted truth at G5.

## Cost (800k cells)

Estimated from a synthetic benchmark in `tests/` scale; see the commit message and handback for the measured per-cell
time. The cost is dominated by the BUS text parse already paid by `cb-umi`, plus `L` dict operations per distinct UMI.
