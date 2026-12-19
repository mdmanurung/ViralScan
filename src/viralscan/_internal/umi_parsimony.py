"""alevin-fry parsimony molecule resolution on sorted BUS text (PLAN EMAF-PARSIMONY-01).

Opt-in alternative to ``multimapping.iter_cb_umi_molecules`` (``--multimap-af-resolution
parsimony``). It follows ``alevin-fry quant -r parsimony-em`` (v0.19.0, ``src/pugutils.rs``):
one cell at a time, a UMI graph over (label, UMI) nodes, weakly connected components, and a
greedy cover of each component by arborescences that one gene (transcript) explains. The
design note, with file:line citations and the deviations, is
``docs/plans/2026-12-01-emaf-parsimony.md``.

The iterator yields ``(cell, gene tuple)`` per molecule, the same item as
``iter_cb_umi_molecules``, so the layers and the EM downstream do not change.

Memory is bounded by the largest cell. No per-cell dense gene vector is built.
"""

from collections import Counter
from collections.abc import Callable, Iterable, Iterator, Mapping
from typing import Any

# alevin-fry --large-graph-thresh default for the parsimony strategies (src/main.rs:748-751).
PUG_LARGE_GRAPH_THRESH = 1000


def hamming1_pairs(umis: Iterable[str]) -> Iterator[tuple[str, str]]:
    """Yield each pair of distinct, equal-length UMIs that differ at exactly one position.

    Masks one position at a time and groups UMIs that agree elsewhere: ``L`` dict operations per
    UMI, never all pairs. A pair differs at one position only, so it is yielded once.
    """
    by_length: dict[int, list[str]] = {}
    for umi in umis:
        by_length.setdefault(len(umi), []).append(umi)
    for length, group in by_length.items():
        if len(group) < 2:
            continue
        for pos in range(length):
            masked: dict[str, list[str]] = {}
            for umi in group:
                masked.setdefault(umi[:pos] + umi[pos + 1 :], []).append(umi)
            for same in masked.values():
                for i, first in enumerate(same):
                    for second in same[i + 1 :]:
                        yield first, second


class _CellResolver:
    """Resolve the molecules of one cell; labels and projections are cached across cells."""

    def __init__(
        self,
        ec_labels: Mapping[int, tuple[int, ...]],
        label_gene: Mapping[int, int] | None,
        large_graph_thresh: int,
    ) -> None:
        self.ec_labels = ec_labels
        self.label_gene = label_gene
        self.large_graph_thresh = large_graph_thresh
        self._label_sets: dict[tuple[int, ...], frozenset[int]] = {}
        self._genes: dict[tuple[int, ...], tuple[int, ...]] = {}

    def label_set(self, label: tuple[int, ...]) -> frozenset[int]:
        found = self._label_sets.get(label)
        if found is None:
            found = self._label_sets[label] = frozenset(label)
        return found

    def genes(self, label: Iterable[int]) -> tuple[int, ...]:
        """Sorted distinct genes of a transcript (or gene) label."""
        key = tuple(label)
        found = self._genes.get(key)
        if found is None:
            mapping = self.label_gene
            found = self._genes[key] = tuple(
                sorted({mapping[t] for t in key} if mapping is not None else set(key))
            )
        return found

    def resolve(
        self, rows: list[tuple[str, int, int]], stats: Counter[str]
    ) -> tuple[list[tuple[str, tuple[int, ...], list[int]]], list[tuple[str, list[int]]]]:
        """Molecules ``(representative UMI, genes, EC ids)`` and unresolved ``(UMI, EC ids)``.

        ``rows`` are one cell's ``(umi, ec, count)`` BUS records. A CB-UMI with no gene-bearing EC
        is unresolved (it has no node).
        """
        node_count: dict[tuple[tuple[int, ...], str], int] = {}
        node_ecs: dict[tuple[tuple[int, ...], str], set[int]] = {}
        gene_less: dict[str, list[int]] = {}
        resolved_umis: set[str] = set()
        for umi, ec, count in rows:
            label = self.ec_labels.get(ec)
            if not label:
                gene_less.setdefault(umi, []).append(ec)
                continue
            key = (label, umi)
            node_count[key] = node_count.get(key, 0) + count
            node_ecs.setdefault(key, set()).add(ec)
            resolved_umis.add(umi)
        unresolved = [
            (umi, sorted(set(ecs))) for umi, ecs in gene_less.items() if umi not in resolved_umis
        ]
        stats["cb_umis_with_genes"] += len(resolved_umis)
        if not node_count:
            return [], unresolved

        keys = sorted(node_count)  # sorted (label, umi): the deterministic vertex order
        n_nodes = len(keys)
        counts = [node_count[k] for k in keys]
        labels = [self.label_set(k[0]) for k in keys]
        by_umi: dict[str, list[int]] = {}
        for i, (_label, umi) in enumerate(keys):
            by_umi.setdefault(umi, []).append(i)
        stats["nodes"] += n_nodes

        out: list[list[int]] = [[] for _ in range(n_nodes)]
        parent = list(range(n_nodes))

        def find(i: int) -> int:
            while parent[i] != i:
                parent[i] = parent[parent[i]]
                i = parent[i]
            return i

        def link(i: int, j: int, forward: bool, backward: bool) -> None:
            if forward:
                out[i].append(j)
            if backward:
                out[j].append(i)
            ri, rj = find(i), find(j)
            if ri != rj:
                parent[max(ri, rj)] = min(ri, rj)

        # Hamming 0: one UMI seen in several classes. Overlapping labels give a bidirected edge.
        for same in by_umi.values():
            for a, i in enumerate(same):
                for j in same[a + 1 :]:
                    if not labels[i].isdisjoint(labels[j]):
                        link(i, j, True, True)
        # Hamming 1: the edge points from the UMI with at least twice the reads (pugutils.rs:63-74).
        for first, second in hamming1_pairs(by_umi):
            for i in by_umi[first]:
                for j in by_umi[second]:
                    if labels[i].isdisjoint(labels[j]):
                        continue
                    forward, backward = counts[i] >= 2 * counts[j], counts[j] >= 2 * counts[i]
                    link(i, j, forward or not backward, backward or not forward)

        components: dict[int, list[int]] = {}
        for i in range(n_nodes):
            components.setdefault(find(i), []).append(i)

        molecules: list[tuple[str, tuple[int, ...], list[int]]] = []
        for members in components.values():
            if len(members) == 1:
                i = members[0]
                molecules.append((keys[i][1], self.genes(keys[i][0]), sorted(node_ecs[keys[i]])))
            elif len(members) > self.large_graph_thresh:
                stats["large_components"] += 1
                molecules.extend(self._resolve_large(members, keys, counts, node_ecs))
            else:
                stats["multi_vertex_components"] += 1
                molecules.extend(self._cover(members, keys, labels, out, node_ecs))
        return molecules, unresolved

    def _cover(
        self,
        members: list[int],
        keys: list[tuple[tuple[int, ...], str]],
        labels: list[frozenset[int]],
        out: list[list[int]],
        node_ecs: dict[tuple[tuple[int, ...], str], set[int]],
    ) -> list[tuple[str, tuple[int, ...], list[int]]]:
        """Greedy cover by the largest monochromatic arborescence (pugutils.rs:1606-1829)."""
        ordered = sorted(members)
        uncovered = set(ordered)
        found: list[tuple[str, tuple[int, ...], list[int]]] = []
        while uncovered:
            n_remaining = len(uncovered)
            best: list[int] = []
            for root in ordered:
                if root not in uncovered:
                    continue
                for transcript in sorted(labels[root]):
                    reached = [root]
                    seen = {root}
                    for current in reached:
                        for nxt in out[current]:
                            if nxt not in uncovered or nxt in seen:
                                continue
                            seen.add(nxt)
                            if transcript in labels[nxt]:
                                reached.append(nxt)
                    if len(reached) > len(best):
                        best = reached
                if len(best) == n_remaining:
                    break
            common = set(labels[best[0]])
            for vertex in best[1:]:
                common &= labels[vertex]
            ecs = sorted({ec for vertex in best for ec in node_ecs[keys[vertex]]})
            found.append((keys[best[0]][1], self.genes(common), ecs))
            uncovered.difference_update(best)
        return found

    def _resolve_large(
        self,
        members: list[int],
        keys: list[tuple[tuple[int, ...], str]],
        counts: list[int],
        node_ecs: dict[tuple[tuple[int, ...], str], set[int]],
    ) -> list[tuple[str, tuple[int, ...], list[int]]]:
        """cr-like rule for a component above the size limit (pugutils.rs:1442-1513, 676-890).

        Per UMI, sum the reads per gene over the component's nodes and keep the gene(s) with the
        maximum; a tie is one multi-gene molecule. No UMI error correction.
        """
        per_umi: dict[str, dict[int, int]] = {}
        umi_ecs: dict[str, set[int]] = {}
        for i in sorted(members):
            label, umi = keys[i]
            reads = per_umi.setdefault(umi, {})
            for gene in self.genes(label):
                reads[gene] = reads.get(gene, 0) + counts[i]
            umi_ecs.setdefault(umi, set()).update(node_ecs[keys[i]])
        found = []
        for umi in sorted(per_umi):
            reads = per_umi[umi]
            top = max(reads.values())
            found.append(
                (umi, tuple(sorted(g for g, n in reads.items() if n == top)), sorted(umi_ecs[umi]))
            )
        return found


def iter_parsimony_molecules(
    records: Iterable[tuple[str, str, int, int]],
    barcode_to_idx: dict[str, int],
    ec_labels: Mapping[int, tuple[int, ...]],
    label_gene: Mapping[int, int] | None,
    audit: Any,
    on_molecule: Callable[[str, str, int, list[int], tuple[int, ...]], None] | None = None,
    stats: Counter[str] | None = None,
    large_graph_thresh: int = PUG_LARGE_GRAPH_THRESH,
) -> Iterator[tuple[int, tuple[int, ...]]]:
    """Stream a corrected, CB-UMI-sorted BUS record iterable as parsimony-resolved molecules.

    Yields ``(cell, sorted gene tuple)`` once per molecule. ``ec_labels`` maps an EC to its sorted
    label (transcript indices, or gene indices when ``label_gene`` is ``None``); ``label_gene``
    maps a transcript index to its gene index. An EC absent from ``ec_labels`` has no gene and is
    ignored; a CB-UMI with only such ECs is unresolved.

    ``audit`` is the ``_AuditCounter`` of ``multimapping``: ``input_molecules`` counts the molecules
    resolved by parsimony plus the unresolved CB-UMIs, so the conservation identity holds.
    Barcodes absent from ``barcode_to_idx`` are counted like ``iter_cb_umi_molecules`` does.
    """
    stats = Counter() if stats is None else stats
    resolver = _CellResolver(ec_labels, label_gene, large_graph_thresh)
    cell_rows: list[tuple[str, int, int]] = []
    current_barcode: str | None = None
    current_cell = -1
    results: list[tuple[int, tuple[int, ...]]] = []

    def flush() -> None:
        if current_barcode is None:
            return
        stats["cells"] += 1
        molecules, unresolved = resolver.resolve(cell_rows, stats)
        for umi, ecs in unresolved:
            audit.input_molecules += 1
            audit.unresolved_molecules += 1
            if on_molecule is not None:
                on_molecule(current_barcode, umi, current_cell, ecs, ())
        for umi, genes, ecs in molecules:
            audit.input_molecules += 1
            audit.resolved_molecules += 1
            if len(genes) == 1:
                audit.unique_molecules += 1
            else:
                audit.ambiguous_molecules += 1
            stats["molecules"] += 1
            if on_molecule is not None:
                on_molecule(current_barcode, umi, current_cell, ecs, genes)
            results.append((current_cell, genes))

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
        if barcode != current_barcode:
            flush()
            yield from results
            results.clear()
            cell_rows = []
            current_barcode, current_cell = barcode, cell
        cell_rows.append((umi, ec, count))
    flush()
    yield from results
