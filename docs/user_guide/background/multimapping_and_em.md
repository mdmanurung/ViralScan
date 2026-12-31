# Multimapping & per-cell EM

Viral genomes frequently share short 31-mers with endogenous host elements,
overlapping viral ORFs, or closely related sibling species (such as EBV-1/EBV-2
or HHV-6A/HHV-6B). ViralScan resolves multi-gene molecule equivalence classes
with **host-conservative per-cell expectation–maximisation**
(`--multimap-method conservative-em`, recorded as
`host-conservative-em-cell-af`).

::::{grid} 1 2 2 2
:gutter: 2

:::{grid-item-card} Strengths
:class-card: vs-card-pro

- Keeps mixed host–virus ambiguity out of primary viral counts without discarding host reads before quantification.
- Preserves exact molecule conservation ($X = U + A$) and stores every alternative allocation as an AnnData layer.
- Resolves within-kingdom sibling ambiguity per cell without leaking signal across unrelated cells.
:::

:::{grid-item-card} Limitations
:class-card: vs-card-con

- Allocated ambiguous molecules are a model estimate, not an observation; verify borderline calls in `counts_unique`.
- Cannot separate two siblings when a cell carries zero unique molecules for either genome.
- Defaults remain `provisional` until the planted-truth benchmark (gate G5) closes.
:::
::::

```{topic} Related tutorials:

- {doc}`/vignettes/multimapping_correction` — comparing `conservative-em`, `conservative`, `em`, and `equal` on synthetic mixed classes
- {doc}`/vignettes/herpes_ebv_latency_and_siblings` — EBV-1 vs EBV-2 sibling disambiguation in real B-cell data
```

## Molecule equivalence classes and conservation

For a cell barcode $c$, `bustools` collapses PCR duplicate reads sharing a
corrected `(barcode, UMI)` into a single **molecule** mapped to a compatible
gene set (equivalence class) $e \subseteq \mathcal{G}$, where $\mathcal{G} =
\mathcal{H} \sqcup \mathcal{V}$ partitions host genes $\mathcal{H}$ and viral
genes $\mathcal{V}$. Let $n_{c,e}$ be the number of molecules in cell $c$
assigned to class $e$:

- **Unique support** ($|e| = 1$): directly populates the `counts_unique` layer,
  $U_{c,g} = n_{c,\{g\}}$.
- **Ambiguous support** ($|e| > 1$): allocated across $g \in e$ by weights
  $w_{c,e,g} \ge 0$ satisfying $\sum_{g \in e} w_{c,e,g} = 1$, populating
  `counts_ambiguous_allocated`:

$$
A_{c,g} = \sum_{e:\, |e| > 1,\, g \in e} n_{c,e}\, w_{c,e,g},
\qquad
X_{c,g} = U_{c,g} + A_{c,g}.
$$

Because every resolved molecule sums to exactly $1$ across its compatible genes,
total resolved molecule mass is conserved across all allocation methods and
recorded in `results/count_audit.tsv`.
<!-- viralscan-claim:v3-molecule-conservation-synthetic status=validated_v3 -->

## The host-conservative gate

Every multi-gene class $e$ ($|e| > 1$) falls into one of three regimes:

1. **Host-only** ($e \subseteq \mathcal{H}$): resolved within $\mathcal{H}$.
2. **Virus-only** ($e \subseteq \mathcal{V}$): resolved within $\mathcal{V}$
   (overlapping viral genes or near-identical viral siblings).
3. **Host–virus mixed** ($e \cap \mathcal{H} \ne \emptyset$ and
   $e \cap \mathcal{V} \ne \emptyset$): under `host-conservative` and the
   default `host-conservative-em-cell-af`, viral genes receive **zero** weight:

$$
w_{c,e,g} =
\begin{cases}
0 & g \in e \cap \mathcal{V}, \\
\dfrac{1}{|e \cap \mathcal{H}|} & g \in e \cap \mathcal{H}.
\end{cases}
$$

The discarded mixed viral mass is never hidden: it is retained in the
`counts_host_viral_ambiguous` layer and summarized per virus in
`host_viral_ambig_fraction`.

## Per-cell EM (`host-conservative-em-cell-af`)

For the remaining within-kingdom ambiguous classes (host-only and virus-only)
in cell $c$, ViralScan runs a per-cell EM modelled on `alevin-fry`
`parsimony-em` (`viralscan._internal.multimapping.em_cell_af_abundances`).
Starting from informative per-gene abundances initialized from unique support,

$$
\alpha_g^{(0)} = (U_{c,g} + 0.5) \times 10^{-3},
$$

each E/M round $t = 0, 1, \dots, T_{\max}$ updates every gene $g$ by summing
unique counts with fractional expectations over its compatible ambiguous
classes:

$$
\alpha_g^{(t+1)} = U_{c,g} + \sum_{e:\, |e| > 1,\, g \in e}
n_{c,e}\, \frac{\alpha_g^{(t)}}{\sum_{h \in e} \alpha_h^{(t)}}.
$$

Iteration stops after at least $2$ rounds once the relative change across
active genes ($\alpha_g^{(t+1)} \ge 0.01$) falls below the calibrated internal
tolerance `multimap_em_tol` (`1e-4`, `max_iter = 100`). Any cell reaching the
iteration cap keeps its final iterate and logs a count warning in `summary.txt`.

## Comparing allocation methods post-hoc

To measure how strongly a call depends on ambiguous allocation without
re-running `kb count`, compare methods with `viralscan rerun multimap`:

```bash
viralscan rerun multimap --run-dir output/ --multimap-method equal --cores 6
```

| CLI flag (`--multimap-method`) | Recorded method | Host–virus mixed classes | Within-kingdom classes |
|---|---|---|---|
| `conservative-em` *(default)* | `host-conservative-em-cell-af` | Host-only (0 to virus) | Per-cell EM (`alevin-fry` style) |
| `conservative` | `host-conservative` | Host-only (0 to virus) | Equal split |
| `em` | `em-cell-af` | Shared by per-cell EM | Per-cell EM |
| `equal` | `equal` | Equal split across host + virus | Equal split |

## Key outputs

- `adata.layers["counts_unique"]` — unambiguous molecule counts ($U$).
- `adata.layers["counts_ambiguous_allocated"]` — allocated ambiguous counts ($A$).
- `results/multimap_evidence.tsv` — per-virus breakdown of unique, virus–virus,
  and host–virus ambiguous molecule support.
- `results/count_audit.tsv` — sample-level molecule conservation audit.
