---
orphan: true
---

# ViralScan 3.0 molecule-counting contract

<!-- viralscan-claim:v3-molecule-conservation-synthetic status=validated_v3 -->
Input is the corrected, sorted BUS stream produced by the documented kb/bustools
stage. A molecule key is corrected `(CB, UMI)`. BUS `count` is PCR/read multiplicity
and is audit-only.

For each molecule, every observed EC is projected from transcripts to a set of
distinct genes. The intersection across its EC observations is the compatible gene
set. An empty intersection is an unresolved collision and receives no allocation.
One compatible gene is unique gene evidence, including multi-transcript ECs of the
same gene. More than one is ambiguous evidence.

Allocation conserves one unit: `equal` splits over genes; `host-conservative` sends
mixed host-virus mass only to compatible hosts and otherwise splits normally;
`host-conservative-em-cell-af` (the default) treats mixed host-virus classes the same way and fits every
other ambiguous class with the `em-cell-af` per-cell EM, host-virus classes excluded from the fit;
`unique-weighted` uses cell-local unique support plus a documented pseudocount;
`em-global` uses one sample model; `em-cell` uses cell-local unique support shrunk
toward the sample model. If a cell has no local unique support for any gene
compatible with its ambiguous molecules, `em-cell` retains equal-split ambiguity
instead of letting the positive sample prior force an assignment. Disjoint
molecules are unresolved and receive no allocation.

`em-cell-af` is an opt-in expert value (not listed in `--help`, no alias) that reallocates
ambiguous molecules the way alevin-fry and simpleaf (`parsimony-em`) do. It fits one EM per
cell over all of the cell's multi-gene classes, with unique molecules as fixed mass. It starts at
`(unique + 0.5) * 1e-3` per gene and has no sample prior, no pseudocount and no equal-split
rule: a class with no cell-local unique support is shared by the fitted abundances, so mass moves
to the sibling that has unique evidence. After the loop, abundances below 0.01 molecules are set to
zero, so such a sibling gets no share unless every gene of a molecule falls below 0.01, when that
molecule splits equally. Each cell still conserves one unit per ambiguous molecule. A cell fitted
this way needs no `global_model` entry in `multimap_diagnostics`. `--multimap-em-max-iter` is
alevin-fry's iteration limit (100). `--multimap-em-tol` is its per-gene absolute change limit (alevin-fry
uses 1e-2; ViralScan keeps its own default of 1e-6). Differences from alevin-fry: ViralScan resolves
molecules by intersecting equivalence classes, not by alevin-fry's UMI graph, and it fits every cell,
where alevin-fry resolves cells below its tiny-cell read threshold by winner-take-all. The default
changed on 2026-12-01 (see below). Source: alevin-fry `src/em.rs`
(`SparseCellCounts::em`, `em_update`).

Default change (2026-12-01, PLAN `MULTIMAP-DEFAULT-01`, user decision). The default is
`host-conservative-em-cell-af`; before it was `host-conservative`, and the 2026-11-26 decision had held
the default until G5. Host-virus ambiguous classes keep the `host-conservative` rule (viral genes get no
mass). Every other ambiguous class is allocated by `em_cell_af_abundances`, fitted per cell on those
classes only, with the cell's unique molecules as fixed mass. Reason: on EBV SRR12682296 `host-conservative`
gives EBV-2 16.1 % of EBV molecules against a 396:1 unique-molecule ratio (it splits sibling classes
equally), `em-cell-af` gives 4.1 % but also shares host-virus mass into viral genes, which risks
host-homology false positives on combined host+virus indexes. The hybrid keeps the host exclusion and
fixes the sibling split. G5 still compares the methods on planted truth, so the default is provisional (`defaults_status` stays
`provisional` until the defaults freeze, PLAN `DEF-FREEZE-01`); `--multimap-method conservative`
restores the earlier default. `multimap_diagnostics` records `model_scope: cell` and `cell_models` (cells
with at least one fitted class) and no `global_model`; `counts_host_viral_selected` is zero.

`--multimap-af-small-thresh N` (off by default) mirrors `alevin-fry quant --small-thresh`
(default 100 there; `src/quant.rs`, a cell with `c.reads.len() < tiny_cell_thresh` skips EM). A
cell with fewer than `N` molecules (unique plus ambiguous; ViralScan has no per-cell read count
after CB-UMI resolution, so `N` is not the same unit) is not fitted, and each of its ambiguous
molecules splits equally over its genes. alevin-fry's fast path is winner-take-all and discards a
UMI whose best genes tie; ViralScan keeps one unit per molecule instead. Unset, every cell is
fitted and outputs do not change; the option is not part of the run fingerprint until it is set.
It applies to `em-cell-af` and to the default `host-conservative-em-cell-af`. For the default, the
molecule count is unique molecules plus the classes the EM would fit; host-virus molecules are not
counted, and they still give viral genes no mass in a small cell.

`--multimap-af-resolution parsimony` (PLAN `EMAF-PARSIMONY-01`, explore, `em-cell-af` and the default `host-conservative-em-cell-af`, unset means `cb-umi`)
replaces the CB-UMI intersection with a port of alevin-fry's parsimony resolution
(`quant -r parsimony-em`, v0.19.0 `src/pugutils.rs`; design note
`docs/plans/2026-12-01-emaf-parsimony.md`). Per cell, nodes are (transcript set of an EC, UMI) with the
summed BUS read `count`. Two nodes are linked when their transcript sets overlap and their UMIs are equal or
differ at one position; a one-edit edge points from the UMI with at least twice the reads of the other, else it
runs both ways. Each weakly connected component is covered greedily by the largest arborescence that one
transcript explains. A covered set is one molecule whose genes are the intersection of its transcript sets,
projected to genes. A component above 1000 vertices uses alevin-fry's cr-like rule per UMI. The BUS `count` is
audit-only under `cb-umi` and directs edges under `parsimony`. Differences from `cb-umi`: the `unique` layer and
the audit change as well (one-edit UMIs of one gene merge into one molecule); a CB-UMI whose ECs do not overlap
is two molecules, not a collision, so only a CB-UMI with no gene-bearing EC is unresolved; `input_molecules`
counts post-resolution molecules plus those unresolved CB-UMIs. Differences from alevin-fry: ties between
equal-size arborescences resolve in sorted vertex order (alevin-fry's order depends on a hash), and no cell takes
the tiny-cell winner-take-all path. `multimap_diagnostics.umi_resolution` records the mode, label level and
component counts. `--multimap-molecule-assignments` and other methods are refused with it, and
`quantification_unit` keeps its schema value. `rerun multimap` re-reads the BUS file when the resolution
changes.

The opt-in `sibling-weighted` variant uses cell-local unique gene support plus
the configured pseudocount only when every compatible gene is viral and belongs
to the same non-empty `sibling_group` in the run's Virus Identity table. It
normalizes weights over those compatible genes only. Mixed host-virus sets,
cross-group sets and genes without a curated sibling group retain equal splits.
Absent identity metadata fails closed for this variant. This method does not
change the default allocation or claim to identify an absent
sibling. No sample-wide prior or non-compatible gene receives molecule mass.

Gene-less ECs: an EC with no gene in the transcript-to-gene map (or absent from it, including an
unaligned EC 0 if a map lists one) is skipped when intersecting a molecule's ECs; it is not treated as an
empty set. A molecule seen in one gene-bearing EC plus a gene-less EC stays unique to that gene, and a
molecule with only gene-less ECs is unresolved. A real kb run reaches this only through a t2g/gene-list
mismatch; `tests/test_em_global_residue_pinning.py` pins the convention so a change must be deliberate.

`em-global` is an expert value (it is not the default; the CLI alias `em` is `em-cell`). Its stop rule is a
global relative-L1 change below `--multimap-em-tol` (default 1e-6). At an extreme count ratio this can stop
after two iterations and leave a small allocated residue on a viral gene with zero unique support: with 1e6
unique host molecules and one host/viral EC of 4e6 molecules the residue is 2.56 viral molecules (tol 1e-4 to
1e-6 give the same value; 1e-7 gives 0.67, 1e-8 0.072, 1e-9 0.0077; it scales with `--multimap-pseudocount`).
Realistic cross-map sizes (1e3 molecules) leave under 1e-6. In the audited 5000-cell case the largest
per-cell mass was 5.9e-4, so the sample screen passes but `detected` stays false (candidate only); the
residue does not reach `detected=True`. The residue has not been re-evaluated against a G5 outcome: because
the protocol's `multimap_allocation` grid includes EM (max-iter 100, tol 1e-6) and `defaults.py` makes the
post-G5 default follow the selected engine, re-evaluate it before a G5 selection could make `em-global` the default.

`counts_unique` contains one unit for each resolved singleton. The selected
method's ambiguous mass is in `counts_ambiguous_allocated` (runs before
2026-11-01 also wrote it as `counts_corrected`, no longer written); their sum is `X`. `counts_multimap_sibling_weighted` is
the diagnostic ambiguous-only layer for the opt-in variant. None of these
layers includes unresolved collisions, discarded barcode records or PCR
multiplicity.

The corrected-molecule host-virus boundary is a resolved CB-UMI whose final
intersection contains at least one host and one viral gene, before allocation.
The audit counts each such molecule once, independent of method and candidate
gene count. Per-gene `counts_host_viral_ambiguous` distributes one unit over
its compatible viral genes; it is a diagnostic upper mass, not the selected
allocation. This boundary cannot measure fragments discarded by STAR host
filtering: their viral compatibility is unobserved in the retained BUS stream.
SW-07's prefilter host-virus fragment boundary therefore remains open until a
joint host/viral prefilter observation and fragment identity contract exists.

Gene roles come from the same run Virus Identity table used for viral status
and sibling membership: host genes are `host`, curated viral roles are retained,
and an empty viral role becomes `unknown`. `index_kind` records `host_only`,
`combined` or `virus_only`; legacy runs infer this partition from analysis.txt
and label their metadata source explicitly. Counts per 10,000 quantified
molecules must name this indexed-gene universe. A virus-only matrix cannot
provide host depth or a host-molecule comparable-cell denominator; these require
the matched external host matrix/cell universe. The index kind describes
composition, not proof of biological absence or complete catalogue curation.

Invariants are:

`unique + ambiguous + unresolved = input molecules`

`sum(counts_ambiguous_allocated) = ambiguous molecules`

`X = counts_unique + counts_ambiguous_allocated`

All matrices must be finite and non-negative. Ordering and processing chunk size
must not change the result. The implementation streams sorted molecule records in
bounded buffers; golden/property tests enforce order and buffer-size invariance,
including the synthetic molecule-conservation claim registered for this contract.

`tests/test_multimapping_properties.py` checks all of the invariants above, for every
method, against an independent oracle that re-derives the contract from the raw
records (40 seeded random fixtures with off-list barcodes, UMI collisions and
unresolved molecules). It also checks that mass reaches only compatible genes, that
`sibling-weighted` moves mass only inside one sibling group, and that record order,
read multiplicity and streaming buffer size change nothing.
