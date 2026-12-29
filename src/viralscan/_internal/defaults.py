"""Centralized runtime defaults for ViralScan configuration."""

from typing import Any

# Host-response multi-seed regression uses a fixed seed list this long (scripts/hostresponse.DEFAULT_SEEDS).
HOSTRESPONSE_MAX_SEEDS = 6
HOST_CONSERVATIVE_EM_CELL_AF = "host-conservative-em-cell-af"
DEFAULT_MULTIMAP_METHOD = HOST_CONSERVATIVE_EM_CELL_AF
MULTIMAP_METHODS = (
    "equal",
    "host-conservative",
    "unique-weighted",
    "sibling-weighted",
    "em-global",
    "em-cell",
    "em-cell-af",
    HOST_CONSERVATIVE_EM_CELL_AF,
)
# Methods that run the EM and so read --multimap-em-max-iter and --multimap-em-tol.
EM_MULTIMAP_METHODS = frozenset(
    {"em-global", "em-cell", "em-cell-af", HOST_CONSERVATIVE_EM_CELL_AF}
)
# CLI-facing names (PLAN Q72-Q74). The parser resolves an alias to its canonical engine name at parse
# time, so configs, manifests, outputs and the protocol grid only ever record canonical names.
# Canonical names (including the expert-only unique-weighted, sibling-weighted, em-global) stay accepted
# but are not listed in --help. `em` = em-cell (Q73: EMC-01 re-measure passed, 2026-10-13). After G5 the
# default follows the engine the frozen protocol rule selects (Q75, documented only; no code change here).
# Caveat (AUD3-07/P9-01): em-global's stop rule can leave a ~2.6-molecule residue on a zero-unique-support
# viral gene at 1e6 unique / 4e6 ambiguous molecules (docs/v3_counting_contract.md); re-evaluate before a
# G5 pick makes it the default.
# `em-cell-af` (PLAN EM-CELL-AF-01) is an expert value like em-global: a per-cell EM that mirrors
# alevin-fry's (simpleaf's) allocation of ambiguous molecules. It has no alias and is not listed in --help.
# `host-conservative-em-cell-af` (PLAN MULTIMAP-DEFAULT-01) is the default since 2026-12-01 (user decision,
# overriding the 2026-11-26 "no default change before G5" decision). Host-virus ambiguous classes follow
# `host-conservative` (viral genes get no mass); every other ambiguous class is allocated by the em-cell-af
# per-cell EM. Alias `conservative-em`. On EBV SRR12682296 host-conservative gave EBV-2 16.1 % of EBV
# molecules against a 396:1 unique ratio (equal sibling split); the hybrid fixes that. The old default
# stays selectable as `--multimap-method conservative`.
MULTIMAP_METHOD_ALIASES = {
    "conservative-em": HOST_CONSERVATIVE_EM_CELL_AF,
    "conservative": "host-conservative",
    "em": "em-cell",
    "equal": "equal",
}
# Methods that act on --multimap-af-small-thresh (they call em_cell_af_abundances).
AF_SMALL_THRESH_METHODS = ("em-cell-af", HOST_CONSERVATIVE_EM_CELL_AF)
MULTIMAP_PRIMARY_CALLS = ("selected-method",)
# Molecule resolution of `em-cell-af` (PLAN EMAF-PARSIMONY-01): `cb-umi` intersects the ECs of one
# corrected CB-UMI (every other method); `parsimony` ports alevin-fry's per-cell UMI graph. Not a
# DEFAULTS entry on purpose: an unset flag stays None and adds no manifest option, so run
# fingerprints do not change (the pattern of --strand).
AF_RESOLUTIONS = ("cb-umi", "parsimony")
DEFAULT_AF_RESOLUTION = "cb-umi"
# Methods whose molecules may be parsimony-resolved.
AF_RESOLUTION_METHODS = ("em-cell-af", HOST_CONSERVATIVE_EM_CELL_AF)

# Cell-calling: which barcodes are real (non-empty-droplet) cells, so viral rates
# are reported over called cells (primary) as well as all barcodes (secondary).
CELL_CALLING_METHODS = ("auto", "emptydrops", "external", "knee", "none")
DEFAULT_CELL_CALLING = "auto"

DEFAULTS: dict[str, Any] = {
    # Detection/reporting thresholds
    "se_threshold": 10,
    "detection_threshold": 1,
    # One "infected" rule for detection, enrichment and the UMAP (AUD-06): a cell is
    # infected for a virus when its summed allocated molecules reach this value.
    # Cells with 0 < weight < this are counted as sub-threshold, never dropped.
    # 2.0 since 2026-11-09 (user decision, PLAN INFECTED-MINMOL-02): one molecule is
    # too weak to call a cell infected. The sample-level `detection_threshold` stays 1.
    "infected_min_molecules": 2.0,
    # Detection gate (AUD-07): distinct called cells that must be infected.
    "detection_min_cells": 1,
    # Calibrated across 10 full-depth public scRNA-seq cohorts (Suite 7A, 2026-12-29):
    # EmptyDrops already removes empty droplets on the host transcriptome; 1000 dropped
    # 95.5% of called CAR-T T cells (HHV-6B) and 22-32% of Drop-seq cells, whereas 500
    # recovers 5.7x more low-RNA T cells and retains >90% across 10x/Drop-seq/HPV16.
    "min_counts": 500,
    "min_genes": 200,
    # UMAP / HVG tuning
    "hvg_min_mean": 0.0125,
    "hvg_max_mean": 3.0,
    "hvg_min_disp": 0.5,
    "umap_n_neighbors": 15,
    # Multimapper ambiguity reporting
    "multimap_method": DEFAULT_MULTIMAP_METHOD,
    "multimap_pseudocount": 1.0,
    "multimap_primary_call": "selected-method",
    # EM multimapper resolution (em-global, em-cell and em-cell-af)
    "multimap_em_max_iter": 100,
    # Calibrated across full-depth EBV, HSV-1 and HHV-6B BUS cohorts (Suite 2, 2026-12-29):
    # 1e-4 matches 1e-6 to 0.000000 called-cell viral L1 error while eliminating thousands
    # of max-iteration warnings and reducing EM wall time by 13-33%.
    "multimap_em_tol": 1e-4,
    # Write results/molecule_assignments.tsv.gz: one row per molecule with its selected-method weights (SW-03)
    "multimap_molecule_assignments": False,
    # Host-response logistic regression
    "hostresponse_n_seeds": 6,
    "hostresponse_n_stab_iter": 100,
    "hostresponse_stab_min_prob": 0.6,
    "hostresponse_top_n_genes": 50,
    # Per-cell positive label (B-16). The sample gate is detection_threshold.
    "hostresponse_min_umi": 10,
    "hostresponse_label": "raw",
    # Calibrated across 5 full-depth cohorts (EBV, HSV-1, KSHV, Ebola, HPV16; Suite 6,
    # 2026-12-29): depth alone reached AUC 0.68-0.79 without matching; coarsened-exact
    # depth matching reduces depth-only AUC to 0.500-0.505 on 5/5 cohorts and increases
    # true excess AUC above depth by 2.4-3.2x.
    "hostresponse_depth_match": True,
    "hostresponse_control_mito": True,
    "hostresponse_differential": False,
    # Evaluation settings for `hostresponse` (were literals in runconfig.py and menu.py).
    "hostresponse_cv_folds": 5,
    "hostresponse_permutations": 0,
    "hostresponse_min_negative_cells": 10,
    "hostresponse_min_groups": 2,
    # Threads for `viralscan run`. Utility subcommands keep their own smaller defaults.
    "cores": 6,
    # `run --kb-params`: off | auto (PLAN KBPARAMS-01). Informational for resume.
    "kb_params": "off",
    # Cell-calling (non-empty-droplet identification for the primary denominator)
    "cell_calling": DEFAULT_CELL_CALLING,
    "emptydrops_fdr": 0.01,
    "emptydrops_lower": 100,
    "emptydrops_niters": 10000,
    # emptyDrops is a Monte-Carlo test: the seed decides which barcodes land on
    # the FDR boundary, so it belongs in the declared configuration and not in a
    # function signature. Runs under a frozen protocol override it.
    "emptydrops_seed": 100,
    "knee_min_umi": 10.0,
    "cell_caller_rscript": "Rscript",
    # Positive control. Default False so existing runs are not broken, but a run
    # that detects nothing is only ever reported as a *negative* unless a
    # control was supplied. See viralscan._internal.sensitivity.
    "require_positive_control": False,
    # Add the expanded anellovirus panel's {accession}_geneN IDs to the viral
    # gene list. Default on: without it 2,021 of 2,041 anellovirus genomes in a
    # build-reference index are countable but never reported as detected.
    "anellovirus_gene_ids": True,
    # Layer 2 (gene-programme inference). Off by default: it is a second layer
    # over viruses layer 1 already detected, and it only has a programme model
    # for nine viruses. min_breadth counts distinct non-overlapping overlap
    # groups; see viralscan._internal.gene_programs for why a gene count is not usable.
    "gene_programs": False,
    # Anellovirus alignment branch (PLAN ANDET-09): STARsolo on host-unmapped
    # reads, merged into viral_summary.tsv as labels. Runs only with
    # --host-filter starsolo and an anello_star/ index next to the kb index.
    #
    # OFF because the ANDET-09e plant acceptance failed criterion 1 on 1 of 8
    # held-out genomes: SRR2037085_NODE_7436, a gamma genome with no detectable
    # homology to any panel genome, gave kallisto 14 molecules and alignment 0.
    # The branch's >=80 %-matched / <=8 %-mismatch filters exclude a genome that
    # divergent. It beat kallisto 3-18x on the other 7 and returned 0 on the
    # negative, so this is a threshold-calibration gap, not a design failure;
    # re-enable once the filters are recalibrated (pre-registered user decision,
    # grill 2026-10-03).
    "anello_align": False,
    # STARsolo confirmation arm on host-filtered reads against a `viralscan build star-index`
    # host+virus index (PLAN STAR-04). Adds star_* columns to viral_summary.tsv; changes no call.
    "star_confirm": False,
    # Read-level host confirmation (viralscan evidence) for each detected
    # anellovirus genus (PLAN ANDET-04). Opt-in, and stays opt-in until
    # ANELLO-PRIOR.3 closes. Needs --host-fasta and a viral-only FASTA.
    "auto_evidence": False,
    "programme_min_breadth": 2,
    # PROG-12: latent needs this many latent overlap groups (today 1), and a marker
    # counts only at >= programme_min_umi (0 = any nonzero value, as before).
    "programme_latent_min_breadth": 1,
    "programme_min_umi": 0.0,
    # PROG-MINMOL-01: molecules a productive marker needs to count toward productive
    # breadth (1 = any nonzero, the earlier rule). Latent markers are unaffected.
    "programme_productive_min_molecules": 1,
    # PROG-MIXED-VETO-01: which mixed veto to use (catalogue = each virus's shipped rule in
    # gene_program_vetoes.tsv, any = one latent molecule vetoes, betabinomial = load-aware
    # test) and that test's per-cell significance level.
    "programme_mixed_veto": "catalogue",
    "programme_mixed_veto_alpha": 0.01,
    # D-DISCOVER: Kraken2 defaults (centralized here so CLI and docs share one source).
    "discover_confidence": 0.05,
    "discover_minimum_hit_groups": 4,
}
