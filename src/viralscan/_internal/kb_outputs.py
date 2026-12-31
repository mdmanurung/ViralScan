"""The on-disk layout that ``kb count`` writes under a Run's output directory.

This module owns the kb-python file convention so it lives in exactly one place
instead of being hand-built as f-strings in ``multimap.py``, ``detection.py``,
``umap.py`` and the ``Snakefile``. It answers "what / where" only — it performs
no I/O (consistent with the passive Run Context). See ``CONTEXT.md``
("Kb Count Outputs").

The Snakefile stages ``kb_count`` products before replacing ``<output>/kb-python/``;
failed counts preserve the previous tree. ``counts_unfiltered/`` holds the matrices.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Union

from viralscan._internal.outputs import intermediate_dir


@dataclass(frozen=True)
class KbCountOutputs:
    """Named paths within one Run's ``kb-python`` output tree.

    ``output`` is the per-sample output directory (the same value the rules read
    as ``config["output"]``); ``kb-python/`` lives directly beneath it.
    """

    output: Path

    @classmethod
    def from_config_output(cls, output: Union[str, Path]) -> KbCountOutputs:
        """Build from a ``config["output"]`` value (which may carry a trailing sep)."""
        return cls(Path(output))

    # ── directories ───────────────────────────────────────────────────────
    @property
    def root(self) -> Path:
        return intermediate_dir(self.output, "kb-python")

    @property
    def counts_dir(self) -> Path:
        return self.root / "counts_unfiltered"

    # ── files under kb-python/ ────────────────────────────────────────────
    @property
    def bus(self) -> Path:
        return self.root / "output.bus"

    @property
    def kb_corrected_bus(self) -> Path:
        """kb's own barcode-corrected, sorted BUS (``output.unfiltered.bus``).

        kb writes it only when it ran ``bustools correct`` (against ``-w`` or its
        packaged on-list), so its presence means the barcodes were corrected.
        """
        return self.root / "output.unfiltered.bus"

    @property
    def resolved_bus(self) -> Path:
        """Corrected when possible and CB–UMI-sorted BUS used by v3 counting."""
        return self.root / "output.resolved.sorted.bus"

    @property
    def resolved_bus_txt(self) -> Path:
        return self.root / "output.resolved.sorted.bus.txt"

    @property
    def corrected_bus(self) -> Path:
        """Whitelist-corrected intermediate, present only for corrected runs."""
        return self.root / "output.corrected.bus"

    @property
    def ec(self) -> Path:
        return self.root / "matrix.ec"

    @property
    def transcripts_txt(self) -> Path:
        """kb-python's ``transcripts.txt`` — distinct from the t2g in config."""
        return self.root / "transcripts.txt"

    # ── files under kb-python/counts_unfiltered/ ──────────────────────────
    @property
    def adata(self) -> Path:
        return self.counts_dir / "adata.h5ad"

    @property
    def adata_multimap(self) -> Path:
        return self.counts_dir / "adata_multimap.h5ad"

    @property
    def barcodes(self) -> Path:
        return self.counts_dir / "cells_x_genes.barcodes.txt"

    @property
    def genes(self) -> Path:
        return self.counts_dir / "cells_x_genes.genes.txt"

    @property
    def gene_names(self) -> Path:
        return self.counts_dir / "cells_x_genes.genes.names.txt"

    # ── resolution ────────────────────────────────────────────────────────
    def current_adata(self, *, multimapping: bool) -> Path:
        """The adata a Run's detection / umap step should read.

        Resolved from the ``multimapping`` flag, **not** file existence: if
        multimapper correction ran it wrote :attr:`adata_multimap`, so that file
        must be present. A missing file then surfaces as a read error rather than
        a silent downgrade to the uncorrected matrix.
        """
        return self.adata_multimap if multimapping else self.adata


def allow_zero_pseudoaligned(config: Mapping[str, Any]) -> bool:
    """True when zero pseudoaligned reads in ``kb count`` is a valid true-negative run.

    Single-step combined (host+virus) runs must fail loudly if zero reads pseudoalign
    (wrong strand, swapped R1/R2, or corrupted index). Two-step host-subtracted runs
    and explicit ``virus_only`` indices legitimately yield zero viral reads on negative
    samples.
    """
    if config.get("host_index"):
        return True
    index_path = str(config.get("index") or "").strip()
    if not index_path:
        return False
    try:
        from viralscan._internal.virus_identity import (
            load_build_manifest,
            manifest_path_for_index,
        )

        manifest = manifest_path_for_index(index_path)
        if manifest is not None and manifest.is_file():
            bm = load_build_manifest(manifest)
            return not bm.host_gene_ids and bool(bm.viral_gene_ids)
    except Exception:
        return False
    return False


def ensure_empty_kb_counts(kb_stage: str | Path, t2g_path: str | Path) -> Path:
    """Materialize a valid 0-cell ``counts_unfiltered/adata.h5ad`` when 0 viral reads align.

    Used only when :func:`allow_zero_pseudoaligned` is True and ``kb count`` exited with
    zero pseudoaligned reads without producing ``counts_unfiltered/adata.h5ad``.
    """
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp

    stage = Path(kb_stage)
    counts_dir = stage / "counts_unfiltered"
    counts_dir.mkdir(parents=True, exist_ok=True)
    adata_path = counts_dir / "adata.h5ad"
    if adata_path.is_file() and adata_path.stat().st_size > 0:
        return adata_path

    gene_ids: list[str] = []
    gene_names: list[str] = []
    seen_genes: set[str] = set()
    t2g = Path(t2g_path)
    if t2g.is_file():
        with t2g.open(encoding="utf-8", errors="replace") as fh:
            for line in fh:
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) < 2 or not parts[1]:
                    continue
                gid = parts[1]
                if gid in seen_genes:
                    continue
                seen_genes.add(gid)
                gene_ids.append(gid)
                gene_names.append(parts[2] if len(parts) >= 3 and parts[2] else gid)

    barcodes_file = counts_dir / "cells_x_genes.barcodes.txt"
    genes_file = counts_dir / "cells_x_genes.genes.txt"
    names_file = counts_dir / "cells_x_genes.genes.names.txt"
    if not barcodes_file.exists():
        barcodes_file.write_text("", encoding="utf-8")
    if not genes_file.exists():
        genes_file.write_text("".join(f"{g}\n" for g in gene_ids), encoding="utf-8")
    if not names_file.exists():
        names_file.write_text("".join(f"{n}\n" for n in gene_names), encoding="utf-8")

    adata = ad.AnnData(
        X=sp.csr_matrix((0, len(gene_ids)), dtype=np.float32),
        obs=pd.DataFrame(index=pd.Index([], dtype=str)),
        var=pd.DataFrame({"gene_name": gene_names}, index=pd.Index(gene_ids, dtype=str)),
    )
    adata.write(str(adata_path))
    return adata_path
