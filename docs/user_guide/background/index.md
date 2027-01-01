# Background & methodology

These methodological primers link ViralScan's statistical models directly to the
output columns written in `results/` and `posthoc/`. Each page presents the
mathematical formulation, summarizes methodological strengths and limitations,
and points to the corresponding tutorials.

::::{grid} 1 2 2 2
:gutter: 2

:::{grid-item-card} Multimapping & per-cell EM {octicon}`git-merge;1em;`
:link: multimapping_and_em
:link-type: doc

Equivalence-class molecule conservation, host-conservative gating for mixed
host–virus classes, and per-cell expectation–maximization updates
(`host-conservative-em-cell-af`).
:::

:::{grid-item-card} Denominators, ambient RNA & LOD95 {octicon}`shield-check;1em;`
:link: denominators_and_ambient
:link-type: doc

Cell calling on host transcripts via EmptyDrops, comparable host-depth
denominators, the calibration-free $\rho = 1$ ambient bound (`soup_screen`),
and Poisson LOD95 depth floors.
:::

:::{grid-item-card} Principled super-expressor calling {octicon}`flame;1em;`
:link: super_expressors
:link-type: doc

Ambient- and depth-aware three-gate classification (Poisson BH-FDR testing,
adaptive 1D Gaussian mixture BIC splitting, and multi-gene unique support)
paired with threshold-free viral Gini concentration.
:::

:::{grid-item-card} Host response & read evidence {octicon}`telescope;1em;`
:link: host_response_and_evidence
:link-type: doc

Coarsened-exact library-depth matching, VanderWeele–Ding common-outcome
E-values with 95% Wald CIs, competitive host-versus-virus alignment scoring,
and canonical splice-junction checks.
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
