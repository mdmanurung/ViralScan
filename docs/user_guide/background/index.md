# Background & methodology

These conceptual primers connect ViralScan's statistical models directly to the
columns written in `results/` and `posthoc/`. Each page states the mathematical
definition, key strengths and limitations, and the matching tutorials.

::::{grid} 1 2 2 2
:gutter: 2

:::{grid-item-card} Multimapping & per-cell EM {octicon}`git-merge;1em;`
:link: multimapping_and_em
:link-type: doc

Equivalence-class decomposition, the host-conservative gate for mixed
host–virus classes, and per-cell EM updates (`host-conservative-em-cell-af`).
:::

:::{grid-item-card} Denominators, ambient RNA & LOD95 {octicon}`shield-check;1em;`
:link: denominators_and_ambient
:link-type: doc

Host-only EmptyDrops calling, comparable host-depth denominators, the
calibration-free $\rho = 1$ `soup_screen` bound, and Poisson LOD95 floors.
:::

:::{grid-item-card} Principled super-expressor calling {octicon}`flame;1em;`
:link: super_expressors
:link-type: doc

Ambient- and depth-aware 3-gate super-expressor classification (Poisson BH-FDR,
1D GMM BIC split, multi-gene unique breadth) and threshold-free viral Gini.
:::

:::{grid-item-card} Host response & read evidence {octicon}`telescope;1em;`
:link: host_response_and_evidence
:link-type: doc

Coarsened-exact depth matching, VanderWeele & Ding common-outcome E-values with
Wald 95% CIs, competitive host-vs-virus scoring, and canonical splice checks.
:::
::::

```{toctree}
:hidden: true
:maxdepth: 1

multimapping_and_em
denominators_and_ambient
super_expressors
host_response_and_evidence
```
