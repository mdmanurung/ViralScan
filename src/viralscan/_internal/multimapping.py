"""Ambiguity-aware multimapper redistribution and evidence summaries."""

from __future__ import annotations

import csv
import gzip
import math
from collections import Counter
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, cast

import numpy as np
import pandas as pd
from scipy import sparse

from viralscan._internal.defaults import (
    AF_RESOLUTION_METHODS,
    AF_RESOLUTIONS,
    AF_SMALL_THRESH_METHODS,
    DEFAULT_AF_RESOLUTION,
    DEFAULT_MULTIMAP_METHOD,
    DEFAULTS,
    HOST_CONSERVATIVE_EM_CELL_AF,
    MULTIMAP_METHODS,
)
from viralscan._internal.runconfig import RunConfig
from viralscan._internal.umi_parsimony import PUG_LARGE_GRAPH_THRESH, iter_parsimony_molecules
from viralscan._internal.utils import get_layer, strip_gem_group

MOLECULE_ASSIGNMENT_COLUMNS = (
    "barcode",
    "umi",
    "ec_ids",
    "status",
    "genes",
    "weights",
    "host_virus_boundary",
)

MULTIMAP_EVIDENCE_COLUMNS = [
    "virus_name",
    "gene_id",
    "viral_molecules_unique",
    "viral_molecules_ambiguous_allocated",
    "host_virus_ambiguous_molecules",
    "viral_molecules_total_est",
    "viral_molecules_upper_bound",
    "n_unique_viral_cells",
    "n_ambiguous_viral_cells",
    "multimap_method",
    "evidence_tier",
    "locus_id",
    "n_unique_positive_cells_called",
]


@dataclass
class MultimapLayers:
    corrected: sparse.csr_matrix
    unique: sparse.csr_matrix
    equal: sparse.csr_matrix
    host_conservative: sparse.csr_matrix
    unique_weighted: sparse.csr_matrix
    sibling_weighted: sparse.csr_matrix
    unique_viral: sparse.csr_matrix
    host_viral_ambiguous: sparse.csr_matrix
    host_viral_selected: sparse.csr_matrix
    host_viral_selected_equal: sparse.csr_matrix
    host_viral_selected_host_conservative: sparse.csr_matrix
    host_viral_selected_unique_weighted: sparse.csr_matrix
    viral_ambiguous_upper: sparse.csr_matrix
    host_virus_ambiguous_molecules: int
    audit: MoleculeAudit
    method_diagnostics: dict[str, Any]
    # (cell, distinct compatible genes) -> molecules, for every molecule touching a viral gene.
    # Method-independent; :func:`viral_group_matrices` sums it per virus, species and genus (TAXO-01).
    viral_molecule_keys: Counter[tuple[int, tuple[int, ...]]] = field(default_factory=Counter)


@dataclass(frozen=True)
class MoleculeAudit:
    """Conservation accounting for corrected CB-UMI molecules."""

    input_molecules: int
    resolved_molecules: int
    unique_molecules: int
    ambiguous_molecules: int
    unresolved_molecules: int
    ignored_read_multiplicity: int
    # CB-UMIs of barcodes absent from the on-list: not molecules of this run, so outside the
    # conservation identity above, but counted so they do not vanish from the audit.
    offlist_barcode_molecules: int = 0

    def validate(self, allocated_mass: float) -> None:
        if self.resolved_molecules != self.unique_molecules + self.ambiguous_molecules:
            raise ValueError("Resolved molecule audit does not equal unique plus ambiguous.")
        if (
            self.unique_molecules + self.ambiguous_molecules + self.unresolved_molecules
            != self.input_molecules
        ):
            raise ValueError("Molecule audit does not conserve input molecules.")
        if not np.isfinite(allocated_mass) or allocated_mass < 0:
            raise ValueError("Allocated molecule mass must be finite and non-negative.")
        if not np.isclose(allocated_mass, self.ambiguous_molecules, rtol=1e-9, atol=1e-9):
            raise ValueError(
                "Allocated ambiguous mass does not equal the number of ambiguous molecules."
            )


@dataclass
class _AuditCounter:
    input_molecules: int = 0
    resolved_molecules: int = 0
    unique_molecules: int = 0
    ambiguous_molecules: int = 0
    unresolved_molecules: int = 0
    ignored_read_multiplicity: int = 0
    offlist_barcode_molecules: int = 0

    def freeze(self) -> MoleculeAudit:
        return MoleculeAudit(**vars(self))


def _resolved_gene_tuple(ec_ids: Iterable[int], ec_map: dict[int, list[int]]) -> tuple[int, ...]:
    gene_sets = [set(ec_map[ec]) for ec in dict.fromkeys(ec_ids) if ec in ec_map and ec_map[ec]]
    if not gene_sets:
        return ()
    return tuple(sorted(set.intersection(*gene_sets)))


def _iter_bus_text_records(path: Path, buffering: int = -1) -> Iterator[tuple[str, str, int, int]]:
    with path.open(encoding="utf-8", buffering=buffering) as handle:
        for line_number, raw in enumerate(handle, 1):
            fields = raw.rstrip("\n").split("\t")
            if len(fields) != 4:
                raise ValueError(f"Malformed BUS text row {line_number}: expected four columns.")
            barcode, umi, ec_raw, count_raw = fields
            yield strip_gem_group(barcode), umi, int(ec_raw), int(count_raw)


def iter_cb_umi_molecules(
    records: Iterable[tuple[str, str, int, int]],
    barcode_to_idx: dict[str, int],
    ec_map: dict[int, list[int]],
    audit: _AuditCounter,
    on_molecule: Callable[[str, str, int, list[int], tuple[int, ...]], None] | None = None,
) -> Iterator[tuple[int, tuple[int, ...]]]:
    """Stream a corrected, CB-UMI-sorted BUS record iterable.

    ``on_molecule(barcode, umi, cell, ec_ids, genes)`` is called once for every molecule of an
    on-list barcode, resolved or not (``genes`` is empty for an unresolved collision). Records of
    barcodes absent from ``barcode_to_idx`` are not molecules of this run and are never reported to ``on_molecule``;
    ``audit.offlist_barcode_molecules`` counts their distinct CB-UMIs.
    """
    current_key: tuple[str, str] | None = None
    current_cell: int | None = None
    ec_ids: list[int] = []

    def resolve_current() -> tuple[int, tuple[int, ...]] | None:
        if current_key is None or current_cell is None:
            return None
        audit.input_molecules += 1
        genes = _resolved_gene_tuple(ec_ids, ec_map)
        if on_molecule is not None:
            on_molecule(current_key[0], current_key[1], current_cell, ec_ids, genes)
        if not genes:
            audit.unresolved_molecules += 1
            return None
        audit.resolved_molecules += 1
        if len(genes) == 1:
            audit.unique_molecules += 1
        else:
            audit.ambiguous_molecules += 1
        return current_cell, genes

    previous_key: tuple[str, str] | None = None
    offlist_key: tuple[str, str] | None = None
    for barcode, umi, ec, count in records:
        if count < 1:
            raise ValueError("BUS record multiplicity must be a positive integer.")
        cell = barcode_to_idx.get(barcode)
        if cell is None:
            if (barcode, umi) != offlist_key:
                audit.offlist_barcode_molecules += 1
                offlist_key = (barcode, umi)
            continue
        key = (barcode, umi)
        if previous_key is not None and key < previous_key:
            raise ValueError("BUS text must be corrected and sorted by barcode and UMI.")
        previous_key = key
        audit.ignored_read_multiplicity += count - 1
        if key != current_key:
            resolved = resolve_current()
            if resolved is not None:
                yield resolved
            current_key = key
            current_cell = cell
            ec_ids = [ec]
        else:
            ec_ids.append(ec)
    resolved = resolve_current()
    if resolved is not None:
        yield resolved


def _empty_matrix(n_cells: int, n_genes: int) -> sparse.csr_matrix:
    return sparse.csr_matrix((n_cells, n_genes), dtype=float)


def _sum_gene(matrix: Any, gene_idx: int) -> float:
    values = matrix[:, gene_idx]
    return float(values.sum())


def _gene_vector(matrix: Any, gene_idx: int) -> Any:
    values = matrix[:, gene_idx]
    if sparse.issparse(values):
        values = values.toarray()
    return np.asarray(values).reshape(-1)


def _csr_from_entries(
    rows: list[int], cols: list[int], data: list[float], n_cells: int, n_genes: int
) -> sparse.csr_matrix:
    if not data:
        return _empty_matrix(n_cells, n_genes)
    return sparse.csr_matrix((data, (rows, cols)), shape=(n_cells, n_genes), dtype=float)


def em_nonconvergence_note(diagnostics: dict[str, Any] | None) -> str | None:
    """One sentence when an EM fit stopped at ``max_iter``; ``None`` for converged or non-EM runs.

    The fit is still used (the last iterate), so the output is valid but not at the tolerance
    asked for. Raising ``--multimap-em-max-iter`` or loosening ``--multimap-em-tol`` is the fix.
    """
    if not diagnostics:
        return None
    parts = []
    global_model = diagnostics.get("global_model")
    if isinstance(global_model, dict) and global_model.get("converged") is False:
        parts.append(f"the global model stopped after {global_model.get('iterations')} iterations")
    cells = diagnostics.get("cell_models")
    if isinstance(cells, dict):
        failed = int(cells.get("n_cells", 0)) - int(cells.get("n_converged", 0))
        if failed > 0:
            parts.append(f"{failed} of {cells.get('n_cells')} cell models stopped at the limit")
    if not parts:
        return None
    return (
        f"EM allocation ({diagnostics.get('method')}) did not reach tolerance "
        f"{diagnostics.get('tolerance')}: " + "; ".join(parts) + f" (--multimap-em-max-iter "
        f"{diagnostics.get('max_iter')}). The last iterate is used; raise --multimap-em-max-iter "
        "or loosen --multimap-em-tol to check the allocation is stable."
    )


def em_gene_abundances(
    ec_counts: dict[tuple[int, ...], float],
    unique_per_gene: np.ndarray,
    pseudocount: float,
    max_iter: int,
    tol: float,
    diagnostics: dict[str, Any] | None = None,
) -> np.ndarray:
    """Estimate global gene abundances by EM over multi-gene equivalence classes.

    This is the standard RSEM/kallisto-style multimapper model: unique-mapping
    reads are fixed assignments, and each multi-gene EC's mass is fractionally
    allocated to its genes in proportion to the current abundance estimate. One
    pass = one E-step (allocate by current theta) + M-step (theta = unique +
    allocated). ``unique-weighted`` is the per-cell analogue of one E-step —
    it weights each EC by *that cell's* unique counts rather than the global
    theta — and EM iterates the global version to a fixed point.

    **Global-pool design:** ``ec_counts`` aggregates multi-gene EC masses across
    *all cells* before EM runs. The returned ``theta`` is therefore a
    transcriptome-wide gene-abundance estimate, not a per-cell one. Caller
    (``build_multimap_layers``) uses this single ``theta`` to allocate
    multi-mapping UMIs in every cell. This differs from per-cell EM
    (alevin-fry, STARsolo) and is significantly faster for large datasets at the
    cost of ignoring cell-to-cell abundance variation when resolving ambiguity.

    Parameters
    ----------
    ec_counts:
        Map from a distinct gene-index tuple (the EC's genes) to the total
        multimapper UMI count pooled across all cells.
    unique_per_gene:
        Global unique-mapping UMI per gene (length n_genes) — the fixed mass.
    pseudocount:
        Added to the initial abundances so genes with zero unique support still
        receive non-zero weight on the first E-step.
    max_iter, tol:
        Stop after ``max_iter`` sweeps or when the L1 change in theta (relative
        to its total) drops below ``tol``.

    Returns
    -------
    theta: np.ndarray
        Converged non-negative abundance estimate per gene.
    """
    unique_per_gene = np.asarray(unique_per_gene, dtype=float).reshape(-1)
    n_genes = unique_per_gene.shape[0]
    theta = unique_per_gene + float(pseudocount)
    if not ec_counts:
        if diagnostics is not None:
            diagnostics.update(
                iterations=0, converged=True, fallback_reason="no_ambiguous_molecules"
            )
        return cast(np.ndarray, theta)

    # Vectorised E/M step: represent the pooled multi-gene ECs as a sparse
    # (n_ec x n_gene) incidence matrix M and a per-EC count vector. Each E-step
    # is then two sparse mat-vecs instead of a Python loop over ECs. This is
    # numerically equivalent to the per-EC allocation `new[genes] += count*w/s`
    # (theta-proportional for well-supported ECs, equal-split for degenerate
    # ones), up to floating-point summation order.
    ec_rows: list[np.ndarray] = []
    ec_cols: list[np.ndarray] = []
    counts = np.empty(len(ec_counts), dtype=float)
    genes_per_ec = np.empty(len(ec_counts), dtype=float)
    for e, (genes, count) in enumerate(ec_counts.items()):
        g = np.asarray(genes, dtype=int)
        ec_rows.append(np.full(g.shape[0], e, dtype=int))
        ec_cols.append(g)
        counts[e] = count
        genes_per_ec[e] = g.shape[0]
    row_idx = np.concatenate(ec_rows)
    col_idx = np.concatenate(ec_cols)
    incidence = sparse.csr_matrix(
        (np.ones(row_idx.shape[0], dtype=float), (row_idx, col_idx)),
        shape=(len(ec_counts), n_genes),
    )
    incidence_t = incidence.T.tocsr()

    converged = False
    iterations = 0
    for iteration in range(1, int(max_iter) + 1):
        iterations = iteration
        s = incidence @ theta  # per-EC denominator = sum of theta over the EC's genes
        good = s > 1e-12
        # theta-weighted allocation for well-supported ECs; equal split otherwise.
        weighted = theta * (incidence_t @ np.where(good, counts / np.where(good, s, 1.0), 0.0))
        equal = incidence_t @ np.where(good, 0.0, counts / genes_per_ec)
        new = unique_per_gene + weighted + equal
        denom = float(theta.sum()) or 1.0
        if float(np.abs(new - theta).sum()) / denom < tol:
            theta = new
            converged = True
            break
        theta = new
    if diagnostics is not None:
        diagnostics.update(
            iterations=iterations,
            converged=converged,
            fallback_reason=None if converged else "max_iterations_reached",
        )
    return cast(np.ndarray, theta)


def unsupported_ecs(
    ec_counts: dict[tuple[int, ...], float], unique_per_gene: np.ndarray
) -> set[tuple[int, ...]]:
    """ECs of one cell whose genes all have zero cell-local unique support."""
    unique = np.asarray(unique_per_gene, dtype=float).reshape(-1)
    return {genes for genes in ec_counts if float(unique[list(genes)].sum()) <= 0.0}


def em_cell_abundances(
    ec_counts: dict[tuple[int, ...], float],
    unique_per_gene: np.ndarray,
    global_theta: np.ndarray,
    prior_strength: float,
    max_iter: int,
    tol: float,
    diagnostics: dict[str, Any] | None = None,
) -> np.ndarray:
    """Fit one cell-local abundance model shrunk toward the sample model."""
    unique = np.asarray(unique_per_gene, dtype=float).reshape(-1)
    global_theta = np.asarray(global_theta, dtype=float).reshape(-1)
    # An EC whose genes have no cell-local unique support stays out of the fit. The caller gives
    # it an equal split (see unsupported_ecs), so a sample prior never decides a molecule.
    unsupported = unsupported_ecs(ec_counts, unique)
    if len(unsupported) == len(ec_counts) and ec_counts:
        if diagnostics is not None:
            diagnostics.update(
                iterations=0,
                converged=True,
                fallback_reason="no_local_compatible_unique_support",
            )
        # Zero weights make the caller keep these molecules as equal-split ambiguity
        # while preserving one unit of molecule mass.
        return np.zeros_like(unique)
    ec_counts = {genes: n for genes, n in ec_counts.items() if genes not in unsupported}
    active = sorted({g for genes in ec_counts for g in genes})
    prior = prior_strength * global_theta / (float(global_theta.sum()) or 1.0)
    theta = unique + prior
    for iteration in range(1, int(max_iter) + 1):
        new = unique + prior
        for genes, count in ec_counts.items():
            gidx = np.asarray(genes, dtype=int)
            weights = theta[gidx]
            denom = float(weights.sum())
            if denom > 0:
                new[gidx] += count * weights / denom
            else:
                new[gidx] += count / len(gidx)
        # Measure relative L1 change over the active ambiguous genes so abundant
        # host unique UMIs do not prematurely terminate viral EM convergence.
        if active:
            denom = float(theta[active].sum()) or 1.0
            delta = float(np.abs(new[active] - theta[active]).sum()) / denom
        else:
            delta = 0.0
        if delta < tol:
            if diagnostics is not None:
                diagnostics.update(iterations=iteration, converged=True, fallback_reason=None)
            return cast(np.ndarray, new)
        theta = new
    if diagnostics is not None:
        diagnostics.update(
            iterations=int(max_iter), converged=False, fallback_reason="max_iterations_reached"
        )
    return cast(np.ndarray, theta)


# alevin-fry constants mirrored by em_cell_af_abundances (COMBINE-lab/alevin-fry src/em.rs, last changed
# in commit 36a7ec3; repo head 1117219 on 2026-10-25).
AF_MIN_ITER = 2  # MIN_ITER: at least two E/M rounds.
AF_ALPHA_CHECK_CUTOFF = (
    0.01  # ALPHA_CHECK_CUTOFF: genes with a new abundance below this skip the stop test.
)
AF_MIN_OUTPUT_ALPHA = 0.01  # MIN_OUTPUT_ALPHA: abundances below this are set to 0 after the loop.
AF_INIT_OFFSET = 0.5  # EmInitType::Informative: alpha0 = (unique + 0.5) * 1e-3.
AF_INIT_SCALE = 1e-3


def _is_host_virus_class(genes: tuple[int, ...], viral_gene_indices: set[int]) -> bool:
    """True when the class mixes viral and host genes (a host-virus ambiguous class)."""
    n_viral = sum(gene in viral_gene_indices for gene in genes)
    return 0 < n_viral < len(genes)


def em_cell_af_abundances(
    ec_counts: dict[tuple[int, ...], float],
    unique_per_gene: np.ndarray,
    max_iter: int,
    tol: float,
    diagnostics: dict[str, Any] | None = None,
    *,
    small_thresh: int | None = None,
) -> np.ndarray:
    """Fit one cell's gene abundances the way alevin-fry's per-cell EM does (``em-cell-af``).

    Mirrors ``SparseCellCounts::em`` and ``em_update`` in alevin-fry ``src/em.rs`` (the path
    ``alevin-fry quant -r parsimony-em`` takes on a gene-level cell; repo COMBINE-lab/alevin-fry,
    ``src/em.rs`` last changed in commit 36a7ec3, repo head 1117219 on 2026-10-25):

    * The cell's gene-level equivalence classes are all fitted together. A unique molecule is a
      size-1 class, so ``unique_per_gene`` is fixed mass re-added in every M-step.
    * Start ("Informative", the default; ``--init-uniform`` is the alternative):
      ``alpha0[g] = (unique[g] + 0.5) * 1e-3`` for every gene in the cell's classes.
    * Update: each multi-gene class sends ``count * alpha[g] / sum(alpha over the class)`` to gene
      ``g``; ``alpha`` is the unique mass plus those shares.
    * No sample-level prior, no pseudocount (``--multimap-pseudocount`` is unused), and no equal-split
      fallback for a class without cell-local unique support: such a class is shared by the fitted
      abundances like any other.
    * On convergence (after ``AF_MIN_ITER`` rounds), abundances below ``AF_MIN_OUTPUT_ALPHA`` (0.01)
      are set to 0 and one more E/M update runs (alevin-fry's last round); they are set to 0 again after.

    How ViralScan's options map to alevin-fry's constants:

    * ``max_iter`` is alevin-fry's ``MAX_ITER`` (100, the same as the ViralScan default).
    * ``tol`` is alevin-fry's ``REL_DIFF_TOLERANCE``: the fit stops once every gene with a new
      abundance above ``AF_ALPHA_CHECK_CUTOFF`` changed by at most ``tol`` molecules (an absolute
      per-gene change, despite the name). alevin-fry uses 1e-2; ViralScan keeps its own default
      (1e-6), so the fit is tighter than alevin-fry's. This is not the relative L1 rule of ``em-cell``.
    * ``AF_MIN_ITER`` (2) holds unless ``max_iter`` is smaller.

    Tiny cells (opt-in, PLAN EMAF-SMALL-01): ``small_thresh=N`` mirrors ``alevin-fry quant
    --small-thresh`` (``src/quant.rs`` ``c.reads.len() < config.tiny_cell_thresh``; alevin-fry's default
    is 100, so the compared simpleaf runs had it on). A cell with fewer than ``N`` molecules (unique plus
    ambiguous; ViralScan has no per-cell read count after CB-UMI resolution) is not fitted: the function
    returns zeros and the caller splits each ambiguous molecule equally. alevin-fry's fast path is
    winner-take-all and discards a UMI whose genes tie; ViralScan keeps one unit per molecule instead.
    ``None`` or ``0`` leaves every cell fitted (the default).

    Deviations from alevin-fry, on purpose:

    * Molecule conservation. alevin-fry drops a class whose abundances sum to 0 and the mass below
      the 0.01 cut-off. ViralScan must keep one unit per molecule, so the caller shares each molecule
      by the returned abundances over its class and splits equally when all of them are 0
      (alevin-fry drops that class; the fit itself has no equal-split rule). This is reachable only
      for classes of more than 100 genes.
    * Float64 here, float32 in alevin-fry.
    * Molecules are the CB-UMI resolution of ViralScan (intersection of equivalence classes), not
      alevin-fry's UMI graph (parsimony) resolution, and every cell is fitted unless ``small_thresh``
      is set: alevin-fry resolves a cell with fewer reads than ``tiny_cell_thresh`` by
      winner-take-all (cr-like) instead of EM.

    Returns a dense vector over all genes, zero outside the cell's ambiguous classes.
    """
    unique = np.asarray(unique_per_gene, dtype=float).reshape(-1)
    fitted = np.zeros_like(unique)
    if not ec_counts:
        if diagnostics is not None:
            diagnostics.update(
                iterations=0, converged=True, fallback_reason="no_ambiguous_molecules"
            )
        return fitted
    if small_thresh and float(unique.sum()) + float(sum(ec_counts.values())) < small_thresh:
        if diagnostics is not None:
            diagnostics.update(
                iterations=0, converged=True, fallback_reason="small_cell_equal_split"
            )
        return fitted
    support = np.fromiter(sorted({g for genes in ec_counts for g in genes}), dtype=np.intp)
    local = {int(g): i for i, g in enumerate(support)}
    classes = [
        (np.fromiter((local[g] for g in genes), dtype=np.intp), float(count))
        for genes, count in ec_counts.items()
    ]
    fixed = unique[support]
    alpha = (fixed + AF_INIT_OFFSET) * AF_INIT_SCALE
    converged = False
    iterations = 0
    last_round = False
    while iterations < int(max_iter) and (iterations < AF_MIN_ITER or not converged):
        new = fixed.copy()
        for idx, count in classes:
            weights = alpha[idx]
            denom = float(weights.sum())
            if denom > 0.0:
                new[idx] += count * weights / denom
        checked = new > AF_ALPHA_CHECK_CUTOFF
        converged = bool(np.all(np.abs(alpha - new)[checked] <= tol))
        alpha = new
        iterations += 1
        if converged and iterations >= AF_MIN_ITER and not last_round:
            # em.rs: on convergence, zero abundances below MIN_OUTPUT_ALPHA and run one more
            # E/M update so their mass moves to the class partners.
            alpha[alpha < AF_MIN_OUTPUT_ALPHA] = 0.0
            last_round = True
            converged = False
        elif last_round:
            converged = True
            break
    alpha[alpha < AF_MIN_OUTPUT_ALPHA] = 0.0
    fitted[support] = alpha
    if diagnostics is not None:
        diagnostics.update(
            iterations=iterations,
            converged=converged,
            fallback_reason=None if converged else "max_iterations_reached",
        )
    return fitted


def _write_molecule_assignments(
    path: Path,
    records: Iterable[tuple[str, str, int, int]],
    barcode_to_idx: dict[str, int],
    ec_map: dict[int, list[int]],
    gene_names: Sequence[str],
    viral_gene_indices: set[int],
    selected_weights: Callable[[int, tuple[int, ...]], np.ndarray],
) -> dict[str, int]:
    """Write ``molecule_assignments.tsv.gz`` (SW-03); returns the molecule count per status."""
    counts = {"unique": 0, "ambiguous": 0, "unresolved": 0}
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(MOLECULE_ASSIGNMENT_COLUMNS)

        def write(
            barcode: str, umi: str, cell: int, ec_ids: list[int], genes: tuple[int, ...]
        ) -> None:
            if not genes:
                status, weights, boundary = "unresolved", np.empty(0), ""
            elif len(genes) == 1:
                status, weights, boundary = "unique", np.ones(1), "false"
            else:
                status, weights = "ambiguous", selected_weights(cell, genes)
                is_viral = [gene in viral_gene_indices for gene in genes]
                boundary = "true" if any(is_viral) and not all(is_viral) else "false"
            counts[status] += 1
            writer.writerow(
                [
                    barcode,
                    umi,
                    ";".join(str(ec) for ec in ec_ids),
                    status,
                    ";".join(gene_names[gene] for gene in genes),
                    ";".join(f"{weight:.9g}" for weight in weights),
                    boundary,
                ]
            )

        for _ in iter_cb_umi_molecules(records, barcode_to_idx, ec_map, _AuditCounter(), write):
            pass
    return counts


def build_multimap_layers(
    bus_df: pd.DataFrame | Path,
    barcode_to_idx: dict[str, int],
    ec_map: dict[int, list[int]],
    n_cells: int,
    n_genes: int,
    viral_gene_indices: set[int],
    original_counts: Any,
    method: str = DEFAULT_MULTIMAP_METHOD,
    pseudocount: float = 1.0,
    em_max_iter: int = 100,
    em_tol: float = DEFAULTS["multimap_em_tol"],
    bus_buffer_size: int = -1,
    sibling_groups: dict[int, str] | None = None,
    molecule_assignments: Path | None = None,
    gene_names: Sequence[str] | None = None,
    af_small_thresh: int | None = None,
    af_resolution: str = DEFAULT_AF_RESOLUTION,
    ec_transcripts: Mapping[int, Sequence[int]] | None = None,
    transcript_gene: Mapping[int, int] | None = None,
) -> MultimapLayers:
    """Build selected and diagnostic multimapper correction layers.

    ``corrected`` carries only the *allocated ambiguous* mass: unique ECs are
    never added to it because the caller recombines the two layers
    (``adata.X = counts_unique + counts_ambiguous_allocated``), and the unique
    mass is tracked in the separate ``unique`` layer parsed from the same BUS
    stream. ``original_counts`` is currently unused by the builder; it is kept
    in the signature for caller-side parity checks. Viral unique ECs are
    tracked separately for confidence reporting.

    ``method="em-global"`` resolves multimappers by an iterated EM over equivalence
    classes (see :func:`em_gene_abundances`): unique reads are fixed and each
    multi-gene EC's mass is allocated to its genes in proportion to the converged
    global abundance estimate. The three deterministic layers are still built so
    the evidence table and diagnostics remain available under any method.

    ``sibling-weighted`` weights compatible genes by cell-local singleton
    support plus pseudocount only within one named all-viral sibling group;
    every other ambiguous molecule retains equal allocation. Membership comes
    from the run identity table, never from gene-name inference. The host-virus
    boundary counts resolved CB-UMIs with both classes before allocation, once
    per molecule; it cannot observe fragments removed by host filtering.

    ``af_small_thresh`` (``em-cell-af`` and methods built on it; PLAN EMAF-SMALL-01) leaves a cell with
    fewer than that many molecules unfitted and splits its ambiguous molecules equally (see
    :func:`em_cell_af_abundances`); ``None`` fits every cell.

    ``molecule_assignments`` (SW-03) writes one gzip TSV row per on-list molecule with its
    ``MOLECULE_ASSIGNMENT_COLUMNS`` and the *selected* method's per-gene weights, in a second pass
    over the same BUS input; it needs ``gene_names`` (one per gene index). The weights of the
    ambiguous molecules sum, per cell and gene, to ``corrected``. It never changes a count layer.

    ``af_resolution="parsimony"`` (PLAN EMAF-PARSIMONY-01, ``em-cell-af`` only) resolves molecules with
    alevin-fry's per-cell UMI graph instead of the CB-UMI intersection (:mod:`viralscan._internal.umi_parsimony`).
    ``ec_transcripts`` (EC -> transcript indices) and ``transcript_gene`` give it alevin-fry's
    transcript-level graph; without them the EC gene sets are the labels (``parsimony-gene-em``).
    """
    if molecule_assignments is not None and gene_names is None:
        raise ValueError("molecule_assignments needs gene_names")
    if method not in MULTIMAP_METHODS:
        raise ValueError(f"Unknown multimap method: {method}")
    # --- EMAF-PARSIMONY-01: opt-in molecule resolution (begin) ---
    if af_resolution not in AF_RESOLUTIONS:
        raise ValueError(f"Unknown multimap_af_resolution: {af_resolution}")
    if af_resolution == "parsimony" and (
        method not in AF_RESOLUTION_METHODS or molecule_assignments is not None
    ):
        raise ValueError(
            "multimap_af_resolution=parsimony applies to --multimap-method "
            f"{'/'.join(AF_RESOLUTION_METHODS)} only and cannot write molecule_assignments "
            "(a merged molecule has no single CB-UMI row)."
        )
    # --- EMAF-PARSIMONY-01 (end) ---
    if not (math.isfinite(pseudocount) and pseudocount > 0):
        raise ValueError(f"multimap_pseudocount must be > 0 and finite, got {pseudocount}.")
    if not (math.isfinite(em_tol) and em_tol > 0):
        raise ValueError(f"multimap_em_tol must be > 0 and finite, got {em_tol}.")
    if method == "sibling-weighted" and sibling_groups is None:
        raise ValueError("sibling-weighted requires the run Virus Identity table.")
    sibling_identity_available = sibling_groups is not None
    sibling_groups = sibling_groups or {}
    if set(sibling_groups) - viral_gene_indices:
        raise ValueError("Sibling membership must refer only to indexed viral genes.")

    # EM-only accumulators (collected during the single pass, resolved afterwards)
    # host-conservative-em-cell-af: host-virus classes follow host-conservative (viral genes get
    # nothing); every other ambiguous class is fitted by the alevin-fry-style per-cell EM.
    hybrid = method == HOST_CONSERVATIVE_EM_CELL_AF
    use_em = method in {"em-global", "em-cell", "em-cell-af", HOST_CONSERVATIVE_EM_CELL_AF}
    cell_model = method in {"em-cell", "em-cell-af", HOST_CONSERVATIVE_EM_CELL_AF}
    ambiguous_records: list[tuple[int, tuple[int, ...], float]] = []
    em_ec_counts: dict[tuple[int, ...], float] = {}

    equal_rows: list[int] = []
    equal_cols: list[int] = []
    equal_data: list[float] = []
    conservative_rows: list[int] = []
    conservative_cols: list[int] = []
    conservative_data: list[float] = []
    weighted_rows: list[int] = []
    weighted_cols: list[int] = []
    weighted_data: list[float] = []
    sibling_rows: list[int] = []
    sibling_cols: list[int] = []
    sibling_data: list[float] = []
    host_virus_ambiguous_molecules = 0
    unique_rows: list[int] = []
    unique_cols: list[int] = []
    unique_data: list[float] = []
    unique_viral_rows: list[int] = []
    unique_viral_cols: list[int] = []
    unique_viral_data: list[float] = []
    host_viral_rows: list[int] = []
    host_viral_cols: list[int] = []
    host_viral_data: list[float] = []
    selected_host_viral_rows: list[int] = []
    selected_host_viral_cols: list[int] = []
    selected_host_viral_data: list[float] = []
    # Per-method host-viral-selected diagnostic layers, collected for every
    # deterministic method regardless of the selected one, so a layer swap
    # (`rerun-multimap`) can swap this diagnostic along with the count layers.
    # The host-conservative variant is identically zero and needs no entries.
    hv_equal_rows: list[int] = []
    hv_equal_cols: list[int] = []
    hv_equal_data: list[float] = []
    hv_weighted_rows: list[int] = []
    hv_weighted_cols: list[int] = []
    hv_weighted_data: list[float] = []
    upper_rows: list[int] = []
    upper_cols: list[int] = []
    upper_data: list[float] = []

    # Per-EC invariants are hoisted out of the per-molecule loop: there are far fewer
    # distinct ECs than BUS records (388k vs ~100M on deep samples), and the gene
    # classification / conservative & selected masks depend only on the EC, not the
    # cell or molecule.
    ec_info: dict[int, Any] = {}
    gene_tuple_info: dict[tuple[int, ...], Any] = {}
    for ec_id, genes in ec_map.items():
        genes_in_ec = sorted(set(genes))
        if not genes_in_ec:
            ec_info[ec_id] = None
            continue
        distinct_genes = genes_in_ec
        viral_genes = [gid for gid in distinct_genes if gid in viral_gene_indices]
        has_both = bool(viral_genes) and len(viral_genes) != len(distinct_genes)
        is_viral_pos = [gid in viral_gene_indices for gid in genes_in_ec]
        # conservative keeps a position unless it is a viral gene in a host+viral EC.
        cons_eligible = [not (has_both and v) for v in is_viral_pos]
        sel_eligible = [has_both and v for v in is_viral_pos]
        ec_info[ec_id] = (
            genes_in_ec,
            len(genes_in_ec),
            tuple(distinct_genes),
            viral_genes,
            has_both,
            is_viral_pos,
            cons_eligible,
            sel_eligible,
            np.asarray(genes_in_ec, dtype=np.intp),
        )
        gene_tuple_info[tuple(distinct_genes)] = ec_info[ec_id]

    audit_counter = _AuditCounter()
    # ponytail: one entry per distinct (cell, gene set) of viral molecules; bounded by viral molecules
    # (~1M on an EBV LCL library), not by the BUS size.
    viral_keys: Counter[tuple[int, tuple[int, ...]]] = Counter()
    if not isinstance(bus_df, Path):
        required = {"barcode", "umi", "ec", "count"}
        missing = required.difference(bus_df.columns)
        if missing:
            raise ValueError(f"BUS molecule resolution requires columns: {sorted(missing)}")

    def bus_records() -> Iterator[tuple[str, str, int, int]]:
        """The sorted, corrected BUS records; callable again for the SW-03 second pass."""
        if isinstance(bus_df, Path):
            return _iter_bus_text_records(bus_df, bus_buffer_size)
        ordered = bus_df.sort_values(["barcode", "umi", "ec"], kind="stable")
        return (
            (strip_gem_group(str(row.barcode)), str(row.umi), int(row.ec), int(row.count))
            for row in ordered.itertuples(index=False)
        )

    # --- EMAF-PARSIMONY-01: opt-in molecule resolution (begin) ---
    umi_resolution_stats: Counter[str] = Counter()
    if af_resolution == "parsimony":
        if ec_transcripts is not None and transcript_gene is not None:
            ec_labels = {
                ec: tuple(sorted(set(ec_transcripts[ec]))) for ec in ec_map if ec in ec_transcripts
            }
            label_gene: Mapping[int, int] | None = transcript_gene
        else:
            ec_labels = {ec: tuple(sorted(set(genes))) for ec, genes in ec_map.items()}
            label_gene = None
        molecule_iter = iter_parsimony_molecules(
            bus_records(),
            barcode_to_idx,
            ec_labels,
            label_gene,
            audit_counter,
            stats=umi_resolution_stats,
        )
    else:
        molecule_iter = iter_cb_umi_molecules(bus_records(), barcode_to_idx, ec_map, audit_counter)
    # --- EMAF-PARSIMONY-01 (end) ---

    for cell_idx, distinct_key in molecule_iter:
        # Molecules are already projected to distinct compatible genes. Reuse the
        # cached EC classification where possible, otherwise classify the tuple.
        info = gene_tuple_info.get(distinct_key)
        if info is None:
            genes_in_ec = list(distinct_key)
            viral_genes = [gid for gid in genes_in_ec if gid in viral_gene_indices]
            has_both = bool(viral_genes) and len(viral_genes) != len(genes_in_ec)
            is_viral_pos = [gid in viral_gene_indices for gid in genes_in_ec]
            info = (
                genes_in_ec,
                len(genes_in_ec),
                distinct_key,
                viral_genes,
                has_both,
                is_viral_pos,
                [not (has_both and v) for v in is_viral_pos],
                [has_both and v for v in is_viral_pos],
                np.asarray(genes_in_ec, dtype=np.intp),
            )
            gene_tuple_info[distinct_key] = info
        (
            genes_in_ec,
            n_genes_in_ec,
            distinct_key,
            viral_genes,
            has_both,
            is_viral_pos,
            cons_eligible,
            sel_eligible,
            genes_arr,
        ) = info
        count = 1.0
        if viral_genes:
            viral_keys[(cell_idx, distinct_key)] += 1

        if n_genes_in_ec == 1:
            unique_rows.append(cell_idx)
            unique_cols.append(genes_in_ec[0])
            unique_data.append(count)
            if is_viral_pos[0]:
                unique_viral_rows.append(cell_idx)
                unique_viral_cols.append(genes_in_ec[0])
                unique_viral_data.append(count)
            continue

        ambiguous_records.append((cell_idx, distinct_key, count))
        if use_em:
            em_ec_counts[distinct_key] = em_ec_counts.get(distinct_key, 0.0) + count

        equal_share = count / n_genes_in_ec

        for i, gid in enumerate(genes_in_ec):
            equal_rows.append(cell_idx)
            equal_cols.append(gid)
            equal_data.append(equal_share)

            if cons_eligible[i]:
                conservative_rows.append(cell_idx)
                conservative_cols.append(gid)
                conservative_data.append(count / sum(cons_eligible))

            if sel_eligible[i]:
                hv_equal_rows.append(cell_idx)
                hv_equal_cols.append(gid)
                hv_equal_data.append(equal_share)
                if not use_em and method != "unique-weighted":
                    selected_host_viral_rows.append(cell_idx)
                    selected_host_viral_cols.append(gid)
                    selected_host_viral_data.append(
                        0.0 if method == "host-conservative" else equal_share
                    )

        if has_both:
            host_virus_ambiguous_molecules += 1
            host_viral_share = count / len(viral_genes)
            for gid in viral_genes:
                host_viral_rows.append(cell_idx)
                host_viral_cols.append(gid)
                host_viral_data.append(host_viral_share)

        if viral_genes:
            upper_share = count / len(viral_genes)
            for gid in viral_genes:
                upper_rows.append(cell_idx)
                upper_cols.append(gid)
                upper_data.append(upper_share)

    unique = _csr_from_entries(unique_rows, unique_cols, unique_data, n_cells, n_genes)
    unique.sort_indices()
    unique_indptr, unique_indices, unique_values = unique.indptr, unique.indices, unique.data
    sibling_gene_tuples = (
        {
            genes
            for genes in gene_tuple_info
            if all(gene in viral_gene_indices for gene in genes)
            and len(groups := {sibling_groups.get(gene, "") for gene in genes}) == 1
            and "" not in groups
        }
        if sibling_groups
        else set()
    )
    for cell_idx, distinct_key, count in ambiguous_records:
        genes_arr = np.asarray(distinct_key, dtype=np.intp)
        start = unique_indptr[cell_idx]
        row_cols = unique_indices[start : unique_indptr[cell_idx + 1]]
        if row_cols.shape[0] == 0:
            weights = np.full(len(genes_arr), pseudocount, dtype=float)
        else:
            pos = np.searchsorted(row_cols, genes_arr)
            safe = np.minimum(pos, row_cols.shape[0] - 1)
            hit = row_cols[safe] == genes_arr
            weights = np.where(hit, unique_values[start + safe], 0.0) + pseudocount
        shares = count * weights / float(weights.sum())
        has_viral = any(int(gene) in viral_gene_indices for gene in genes_arr)
        has_host = any(int(gene) not in viral_gene_indices for gene in genes_arr)
        within_sibling = distinct_key in sibling_gene_tuples
        for gene, share in zip(genes_arr, shares):
            gid = int(gene)
            weighted_rows.append(cell_idx)
            weighted_cols.append(gid)
            weighted_data.append(float(share))
            if within_sibling:
                sibling_rows.append(cell_idx)
                sibling_cols.append(gid)
                sibling_data.append(float(share) - count / len(genes_arr))
            if has_viral and has_host and gid in viral_gene_indices:
                hv_weighted_rows.append(cell_idx)
                hv_weighted_cols.append(gid)
                hv_weighted_data.append(float(share))
            if method == "unique-weighted" and has_viral and has_host and gid in viral_gene_indices:
                selected_host_viral_rows.append(cell_idx)
                selected_host_viral_cols.append(gid)
                selected_host_viral_data.append(float(share))

    equal = _csr_from_entries(equal_rows, equal_cols, equal_data, n_cells, n_genes)
    host_conservative = _csr_from_entries(
        conservative_rows, conservative_cols, conservative_data, n_cells, n_genes
    )
    unique_weighted = _csr_from_entries(
        weighted_rows, weighted_cols, weighted_data, n_cells, n_genes
    )
    # Store only changed within-group shares; reuse equal when no group applies.
    sibling_weighted = (
        equal + _csr_from_entries(sibling_rows, sibling_cols, sibling_data, n_cells, n_genes)
        if sibling_data
        else equal
    )
    host_viral_selected = _csr_from_entries(
        selected_host_viral_rows,
        selected_host_viral_cols,
        selected_host_viral_data,
        n_cells,
        n_genes,
    )
    host_viral_selected_equal = _csr_from_entries(
        hv_equal_rows, hv_equal_cols, hv_equal_data, n_cells, n_genes
    )
    host_viral_selected_host_conservative = _csr_from_entries([], [], [], n_cells, n_genes)
    host_viral_selected_unique_weighted = _csr_from_entries(
        hv_weighted_rows, hv_weighted_cols, hv_weighted_data, n_cells, n_genes
    )

    method_diagnostics: dict[str, Any] = {
        "method": method,
        "model_scope": "cell" if cell_model else ("sample" if use_em else "deterministic"),
        "pseudocount": pseudocount,
        "max_iter": em_max_iter if use_em else None,
        "tolerance": em_tol if use_em else None,
        "sibling_identity_available": sibling_identity_available,
    }
    # --- EMAF-PARSIMONY-01 (begin) ---
    if af_resolution == "parsimony":
        method_diagnostics["umi_resolution"] = {
            "mode": "parsimony",
            "label_level": "gene"
            if ec_transcripts is None or transcript_gene is None
            else "transcript",
            "large_graph_thresh": PUG_LARGE_GRAPH_THRESH,
            "cells": umi_resolution_stats["cells"],
            "cb_umis_with_genes": umi_resolution_stats["cb_umis_with_genes"],
            "nodes": umi_resolution_stats["nodes"],
            "molecules": umi_resolution_stats["molecules"],
            "multi_vertex_components": umi_resolution_stats["multi_vertex_components"],
            "large_components": umi_resolution_stats["large_components"],
        }
    # --- EMAF-PARSIMONY-01 (end) ---
    if use_em:
        # Resolve multimappers by iterated EM over the pooled ECs, then allocate
        # each cell's records by the converged abundances. Also recompute the
        # host-virus-selected diagnostic (viral mass credited from host+viral ECs)
        # from the same allocation so confidence tiers stay consistent.
        unique_per_gene = np.asarray(unique.sum(axis=0)).reshape(-1)
        global_diagnostics: dict[str, Any] = {}
        if method in {"em-cell-af", HOST_CONSERVATIVE_EM_CELL_AF}:
            # alevin-fry's model has no sample-level state: no global fit, no `global_model` entry.
            theta = np.zeros(n_genes)
        else:
            theta = em_gene_abundances(
                em_ec_counts,
                unique_per_gene,
                pseudocount,
                em_max_iter,
                em_tol,
                diagnostics=global_diagnostics,
            )
            method_diagnostics["global_model"] = global_diagnostics
        corr_rows: list[int] = []
        corr_cols: list[int] = []
        corr_data: list[float] = []
        sel_rows: list[int] = []
        sel_cols: list[int] = []
        sel_data: list[float] = []
        # EMC-01: keep each cell's fitted abundance only at the genes its ambiguous molecules are
        # compatible with (sorted genes, values). Those are the only entries the allocation reads;
        # a dense n_genes vector per cell was ~130 GB at 793k cells x 20k genes.
        cell_theta: dict[int, tuple[np.ndarray, np.ndarray, set[tuple[int, ...]]]] = {}
        em_theta, em_cell_theta = theta, cell_theta  # the SW-03 weights read the fitted state
        if cell_model:
            per_cell_ec: dict[int, dict[tuple[int, ...], float]] = {}
            for cell_idx, ec_genes, count in ambiguous_records:
                if hybrid and _is_host_virus_class(ec_genes, viral_gene_indices):
                    continue  # host-virus classes are not fitted: they follow host-conservative
                counts = per_cell_ec.setdefault(cell_idx, {})
                counts[ec_genes] = counts.get(ec_genes, 0.0) + count
            cell_diagnostics: list[dict[str, Any]] = []
            for cell_idx, counts in per_cell_ec.items():
                row = unique.getrow(cell_idx).toarray().reshape(-1)
                diagnostic: dict[str, Any] = {}
                if method in {"em-cell-af", HOST_CONSERVATIVE_EM_CELL_AF}:
                    fitted = em_cell_af_abundances(
                        counts,
                        row,
                        em_max_iter,
                        em_tol,
                        diagnostics=diagnostic,
                        small_thresh=af_small_thresh,
                    )
                else:
                    fitted = em_cell_abundances(
                        counts,
                        row,
                        theta,
                        pseudocount,
                        em_max_iter,
                        em_tol,
                        diagnostics=diagnostic,
                    )
                compatible = np.fromiter(
                    sorted({gene for genes in counts for gene in genes}), dtype=np.intp
                )
                cell_theta[cell_idx] = (
                    compatible,
                    fitted[compatible],
                    # em-cell-af has no equal-split rule: every class is fitted.
                    set()
                    if method in {"em-cell-af", HOST_CONSERVATIVE_EM_CELL_AF}
                    else unsupported_ecs(counts, row),
                )
                cell_diagnostics.append(diagnostic)
            if method in AF_SMALL_THRESH_METHODS and af_small_thresh:
                method_diagnostics["af_small_thresh"] = int(af_small_thresh)
                method_diagnostics["af_small_cells"] = sum(
                    item["fallback_reason"] == "small_cell_equal_split" for item in cell_diagnostics
                )
            method_diagnostics["cell_models"] = {
                "n_cells": len(cell_diagnostics),
                "n_converged": sum(bool(item["converged"]) for item in cell_diagnostics),
                "max_iterations": max(
                    (int(item["iterations"]) for item in cell_diagnostics), default=0
                ),
                "fallback_reasons": sorted(
                    {
                        str(item["fallback_reason"])
                        for item in cell_diagnostics
                        if item["fallback_reason"]
                    }
                ),
            }

        for cell_idx, ec_genes, count in ambiguous_records:
            gidx = np.asarray(ec_genes, dtype=int)
            if hybrid and _is_host_virus_class(ec_genes, viral_gene_indices):
                # host-conservative: equal split over the host genes; viral genes get zero.
                for g in gidx:
                    if int(g) not in viral_gene_indices:
                        corr_rows.append(cell_idx)
                        corr_cols.append(int(g))
                        corr_data.append(
                            count / sum(int(x) not in viral_gene_indices for x in gidx)
                        )
                continue
            if cell_model:
                compatible, fitted, unsupported = cell_theta[cell_idx]
                w = fitted[np.searchsorted(compatible, gidx)]
                if ec_genes in unsupported:
                    w = np.zeros(len(gidx))
            else:
                w = theta[gidx]
            s = float(w.sum())
            shares = (count * w / s) if s > 0.0 else np.full(len(gidx), count / len(gidx))
            has_viral = any(int(g) in viral_gene_indices for g in gidx)
            has_host = any(int(g) not in viral_gene_indices for g in gidx)
            for g, share in zip(gidx, shares):
                gi = int(g)
                corr_rows.append(cell_idx)
                corr_cols.append(gi)
                corr_data.append(float(share))
                if has_viral and has_host and gi in viral_gene_indices:
                    sel_rows.append(cell_idx)
                    sel_cols.append(gi)
                    sel_data.append(float(share))
        selected = _csr_from_entries(corr_rows, corr_cols, corr_data, n_cells, n_genes)
        host_viral_selected = _csr_from_entries(sel_rows, sel_cols, sel_data, n_cells, n_genes)
    else:
        selected = {
            "equal": equal,
            "host-conservative": host_conservative,
            "unique-weighted": unique_weighted,
            "sibling-weighted": sibling_weighted,
        }[method]

    if molecule_assignments is not None:
        assert gene_names is not None

        def equal_weights(genes: tuple[int, ...]) -> np.ndarray:
            return np.full(len(genes), 1.0 / len(genes))

        def unique_weighted_weights(cell: int, genes: tuple[int, ...]) -> np.ndarray:
            genes_arr = np.asarray(genes, dtype=np.intp)
            start = unique_indptr[cell]
            row_cols = unique_indices[start : unique_indptr[cell + 1]]
            if row_cols.shape[0] == 0:
                weights = np.full(len(genes_arr), pseudocount, dtype=float)
            else:
                pos = np.searchsorted(row_cols, genes_arr)
                safe = np.minimum(pos, row_cols.shape[0] - 1)
                hit = row_cols[safe] == genes_arr
                weights = np.where(hit, unique_values[start + safe], 0.0) + pseudocount
            return cast(np.ndarray, weights / float(weights.sum()))

        def fitted_weights(fitted: np.ndarray, genes: tuple[int, ...]) -> np.ndarray:
            total = float(fitted.sum())
            return fitted / total if total > 0.0 else equal_weights(genes)

        def selected_weights(cell: int, genes: tuple[int, ...]) -> np.ndarray:
            if method == "equal":
                return equal_weights(genes)
            if method == HOST_CONSERVATIVE_EM_CELL_AF and not _is_host_virus_class(
                genes, viral_gene_indices
            ):
                compatible, fitted, _ = em_cell_theta[cell]
                return fitted_weights(fitted[np.searchsorted(compatible, genes)], genes)
            if method in {"host-conservative", HOST_CONSERVATIVE_EM_CELL_AF}:
                is_viral = [gene in viral_gene_indices for gene in genes]
                mixed = any(is_viral) and not all(is_viral)
                eligible = np.array([not (mixed and v) for v in is_viral], dtype=float)
                return np.asarray(eligible / eligible.sum())
            if method == "unique-weighted":
                return unique_weighted_weights(cell, genes)
            if method == "sibling-weighted":
                if genes in sibling_gene_tuples:
                    return unique_weighted_weights(cell, genes)
                return equal_weights(genes)
            if method == "em-global":
                return fitted_weights(em_theta[np.asarray(genes, dtype=np.intp)], genes)
            compatible, fitted, unsupported = em_cell_theta[cell]
            if genes in unsupported:
                return equal_weights(genes)
            return fitted_weights(fitted[np.searchsorted(compatible, genes)], genes)

        method_diagnostics["molecule_assignments"] = _write_molecule_assignments(
            molecule_assignments,
            bus_records(),
            barcode_to_idx,
            ec_map,
            gene_names,
            viral_gene_indices,
            selected_weights,
        )

    audit = audit_counter.freeze()
    audit.validate(float(selected.sum()))
    if not np.isclose(float(unique.sum()), audit.unique_molecules, rtol=0.0, atol=1e-9):
        raise ValueError("Unique molecule layer does not equal the audited unique molecules.")
    return MultimapLayers(
        corrected=selected,
        unique=unique,
        equal=equal,
        host_conservative=host_conservative,
        unique_weighted=unique_weighted,
        sibling_weighted=sibling_weighted,
        unique_viral=_csr_from_entries(
            unique_viral_rows, unique_viral_cols, unique_viral_data, n_cells, n_genes
        ),
        host_viral_ambiguous=_csr_from_entries(
            host_viral_rows, host_viral_cols, host_viral_data, n_cells, n_genes
        ),
        host_viral_selected=host_viral_selected,
        host_viral_selected_equal=host_viral_selected_equal,
        host_viral_selected_host_conservative=host_viral_selected_host_conservative,
        host_viral_selected_unique_weighted=host_viral_selected_unique_weighted,
        viral_ambiguous_upper=_csr_from_entries(
            upper_rows, upper_cols, upper_data, n_cells, n_genes
        ),
        host_virus_ambiguous_molecules=host_virus_ambiguous_molecules,
        audit=audit,
        method_diagnostics=method_diagnostics,
        viral_molecule_keys=viral_keys,
    )


def viral_group_matrices(
    viral_molecule_keys: Counter[tuple[int, tuple[int, ...]]],
    gene_group: dict[int, int],
    n_cells: int,
    n_groups: int,
) -> tuple[sparse.csr_matrix, sparse.csr_matrix, sparse.csr_matrix]:
    """Per-cell molecules of each viral group: unique to it, compatible with it, shared with host.

    ``gene_group`` maps each viral gene index to a group column (a virus, species or genus). A molecule
    is *unique* to a group when every gene it is compatible with is a viral gene of that group; it is
    *compatible* with every group it touches (counted whole in each, never divided), and *host-shared*
    for those groups when a host gene is also compatible. These do not depend on the multimap method:
    unique <= any method's total <= compatible for a group (PLAN ``TAXO-01``).
    """
    cols: dict[str, tuple[list[int], list[int], list[float]]] = {
        k: ([], [], []) for k in ("unique", "compatible", "host")
    }

    def add(kind: str, cell: int, group: int, n: int) -> None:
        r, c, d = cols[kind]
        r.append(cell)
        c.append(group)
        d.append(float(n))

    for (cell, genes), n in viral_molecule_keys.items():
        groups = {gene_group[g] for g in genes if g in gene_group}
        has_host = any(g not in gene_group for g in genes)
        for group in groups:
            add("compatible", cell, group, n)
            if has_host:
                add("host", cell, group, n)
        if len(groups) == 1 and not has_host:
            add("unique", cell, next(iter(groups)), n)
    unique, compatible, host = (_csr_from_entries(*cols[k], n_cells, n_groups) for k in cols)
    return unique, compatible, host


def _molecule_evidence_tier(
    unique_umi: float,
    corrected_umi: float,
    host_viral_ambiguous_umi: float,
    selected_host_viral_umi: float,
) -> str:
    """Classify molecule evidence without implying read-level validation."""
    if unique_umi > 0:
        return "candidate_unique"
    non_host_ambiguous_umi = max(corrected_umi - selected_host_viral_umi, 0.0)
    if non_host_ambiguous_umi > 0:
        return "candidate_virus_ambiguous"
    if corrected_umi > 0 or host_viral_ambiguous_umi > 0:
        return "candidate_host_virus_ambiguous"
    return "not_detected"


def summarize_multimap_evidence(
    adata: Any,
    group_by_virus: dict[str, list[str]],
    config: RunConfig,
    called_mask: Any = None,
    locus_by_gene: dict[str, str] | None = None,
) -> pd.DataFrame:
    """Summarize unique and ambiguous viral evidence for each grouped gene.

    ``locus_id`` is the gene's independent locus (``viral_loci``; empty when the run has no annotation).
    ``n_unique_positive_cells_called`` is per virus, repeated on each of its rows: the number of called
    barcodes (``called_mask``; None = every barcode) holding at least one unique-layer molecule at any gene
    of the virus, the union and not the maximum over genes (LOCK-01 D2)."""
    if adata is None or not group_by_virus:
        return pd.DataFrame(columns=MULTIMAP_EVIDENCE_COLUMNS)

    n_cells, n_genes = adata.n_obs, adata.n_vars
    zero = _empty_matrix(n_cells, n_genes)
    unique = adata.layers.get("counts_unique_viral", zero)
    corrected = get_layer(adata, "counts_ambiguous_allocated", zero)
    host_viral = adata.layers.get("counts_host_viral_ambiguous", zero)
    host_viral_selected = adata.layers.get("counts_host_viral_selected", zero)
    upper = adata.layers.get("counts_viral_ambiguous_upper", corrected)
    method = str(config.multimap_method)
    called = (
        np.ones(n_cells, dtype=bool) if called_mask is None else np.asarray(called_mask, dtype=bool)
    )
    locus_by_gene = locus_by_gene or {}

    gene_positions = {}
    matrices = (unique, corrected, host_viral, host_viral_selected, upper)
    if (
        isinstance(adata.var_names, pd.Index)
        and adata.var_names.is_unique
        and all(
            type(matrix) is sparse.csr_matrix and matrix.has_canonical_format for matrix in matrices
        )
        and all(isinstance(genes, list) for genes in group_by_virus.values())
        and all(isinstance(gene, str) for genes in group_by_virus.values() for gene in genes)
    ):
        wanted = {gene for genes in group_by_virus.values() for gene in genes}
        selected = np.flatnonzero(adata.var_names.isin(wanted))
        if 0 < len(selected) < n_genes:
            selected_mask = np.zeros(n_genes, dtype=bool)
            selected_mask[selected] = True
            originals = {id(matrix): matrix for matrix in matrices}
            cache_bytes = sum(
                np.count_nonzero(selected_mask[matrix.indices])
                * (matrix.data.itemsize + matrix.indices.itemsize)
                + (n_cells + 1) * matrix.indptr.itemsize
                for matrix in originals.values()
            )
            # Bound local CSR copies; preserve the original per-column reduction order.
            if cache_bytes <= 32 * 1024**2:
                views = {key: matrix[:, selected] for key, matrix in originals.items()}
                unique, corrected, host_viral, host_viral_selected, upper = (
                    views[id(matrix)] for matrix in matrices
                )
                gene_positions = {gene: i for i, gene in enumerate(adata.var_names[selected])}

    rows = []
    for virus, gene_ids in group_by_virus.items():
        # Same index space as the per-gene access below: the budget-gated view above rewrites
        # which columns the layers carry, so the absolute position is only valid without it.
        # Column-by-column, never as a block: the block form allocates a cell-height submatrix
        # per virus, which is exactly what the cache budget exists to avoid.
        if gene_positions:
            idx = [gene_positions[gene] for gene in gene_ids if gene in gene_positions]
        else:
            idx = [
                int(adata.var_names.get_loc(gene)) for gene in gene_ids if gene in adata.var_names
            ]
        positive_sum = np.zeros(n_cells)
        for column in idx:
            positive_sum += _gene_vector(unique, column)
        positive = positive_sum > 0
        n_positive = int((positive & called).sum())
        for gene_id in gene_ids:
            if gene_id not in adata.var_names:
                continue
            gene_idx = (
                gene_positions[gene_id] if gene_positions else int(adata.var_names.get_loc(gene_id))
            )
            unique_umi = _sum_gene(unique, gene_idx)
            ambiguous_umi = _sum_gene(corrected, gene_idx)
            host_viral_umi = _sum_gene(host_viral, gene_idx)
            selected_host_viral_umi = _sum_gene(host_viral_selected, gene_idx)
            corrected_umi = unique_umi + ambiguous_umi
            upper_bound_umi = unique_umi + _sum_gene(upper, gene_idx)
            unique_vec = _gene_vector(unique, gene_idx)
            ambiguous_vec = _gene_vector(upper, gene_idx)
            rows.append(
                {
                    "virus_name": virus,
                    "gene_id": gene_id,
                    "viral_molecules_unique": round(unique_umi, 6),
                    "viral_molecules_ambiguous_allocated": round(ambiguous_umi, 6),
                    "host_virus_ambiguous_molecules": round(host_viral_umi, 6),
                    "viral_molecules_total_est": round(corrected_umi, 6),
                    "viral_molecules_upper_bound": round(upper_bound_umi, 6),
                    "n_unique_viral_cells": int((unique_vec > 0).sum()),
                    "n_ambiguous_viral_cells": int((ambiguous_vec > 0).sum()),
                    "multimap_method": method,
                    "evidence_tier": _molecule_evidence_tier(
                        unique_umi,
                        ambiguous_umi,
                        host_viral_umi,
                        selected_host_viral_umi,
                    ),
                    "locus_id": locus_by_gene.get(gene_id, ""),
                    "n_unique_positive_cells_called": n_positive,
                }
            )

    return pd.DataFrame(rows, columns=MULTIMAP_EVIDENCE_COLUMNS)


def select_detection_matrix(adata: Any, config: RunConfig) -> Any:
    """Return v3's complete selected-method molecule matrix."""
    return adata.X


def should_write_multimap_evidence(config: RunConfig) -> bool:
    """Return whether multimapper evidence outputs should be produced."""
    return bool(config.multimapping)


def write_multimap_evidence(evidence_df: pd.DataFrame, outputpath: str) -> str:
    """Write results/multimap_evidence.tsv and return its path."""
    import os

    results_dir = os.path.join(outputpath, "results")
    os.makedirs(results_dir, exist_ok=True)
    out_path = os.path.join(results_dir, "multimap_evidence.tsv")
    evidence_df.to_csv(out_path, sep="\t", index=False)
    return out_path
