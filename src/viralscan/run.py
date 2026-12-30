"""Read-only access to a finished ViralScan run: ``open_run(path)``.

A thin facade over the existing readers and path names. It resolves a run root (or one
sample directory) and returns pandas and AnnData objects. It never writes into the run
directory and never changes an output. Stable names: ``open_run`` and ``Run``.
"""

from __future__ import annotations

import json
import re
from collections.abc import Iterable
from pathlib import Path
from typing import TYPE_CHECKING, Any

from viralscan.errors import RunOpenError

if TYPE_CHECKING:
    import anndata
    import pandas

    from viralscan._internal.reads import VirusReads

__all__ = ["Run", "list_samples", "open_run", "open_runs"]

PER_CELL_TSV = Path("results") / "per_cell_viral.tsv"
_DISCOVERY_TABLES = {
    "candidates": "candidates.tsv",
    "states": "candidate_states.tsv",
    "taxonomy": "taxonomy.tsv",
    "evidence": "evidence.tsv",
}


def _safe_hostresponse_name(name: str) -> str:
    """Match ``hostresponse._safe_name`` without importing optional ML dependencies."""
    return "".join(c if c.isalnum() or c in "_-" else "_" for c in name)


def _read_json(path: Path) -> dict[str, Any]:
    if not path.is_file():
        raise FileNotFoundError(f"{path} is missing; the run did not write it.")
    data: dict[str, Any] = json.loads(path.read_text(encoding="utf-8"))
    return data


class Run:
    """One sample of a finished run. Build it with :func:`open_run`.

    ``root`` is the run root (holds ``run_manifest.json``), ``sample_dir`` is the sample
    directory, and ``sample`` is its name.
    """

    def __init__(self, root: Path, sample_dir: Path) -> None:
        self.root = Path(root)
        self.sample_dir = Path(sample_dir)
        self.sample = self.sample_dir.name

    def __repr__(self) -> str:
        return f"Run(root={str(self.root)!r}, sample={self.sample!r})"

    @property
    def report_path(self) -> Path:
        """Path to the sample's interactive ``report.html``."""
        return self.sample_dir / "report.html"

    def manifest(self) -> dict[str, Any]:
        """The run's ``run_manifest.json`` as a dict (options, versions, fingerprint)."""
        from viralscan._internal.run_safety import RUN_MANIFEST

        manifest: dict[str, Any] = json.loads(
            (self.root / RUN_MANIFEST).read_text(encoding="utf-8")
        )
        return manifest

    def summary(self, *, core: bool = False) -> pandas.DataFrame:
        """``results/viral_summary.tsv``: one row per candidate virus, as a DataFrame.

        ``core=True`` reads the 12-column ``results/viral_summary_core.tsv`` instead.
        """
        from viralscan._internal.outputs import V3Outputs  # lazy: keeps `import viralscan` light

        outputs = V3Outputs(self.sample_dir)
        return self._read_tsv(outputs.viral_summary_core if core else outputs.viral_summary)

    def detected(self, *, core: bool = True) -> pandas.DataFrame:
        """Rows of :meth:`summary` marked ``detected == True``."""
        df = self.summary(core=core)
        if "detected" not in df.columns:
            return df.iloc[0:0].copy()
        value = df["detected"].fillna("").astype(str).str.strip().str.lower()
        # A blank cell marks an alignment-only row (anello_align); the CLI counts it as
        # detected. The core view has no detection_source, and only those rows are blank.
        blank = value == ""
        if "detection_source" in df.columns:
            blank &= df["detection_source"].astype(str) == "alignment_only"
        return df[(value == "true") | blank].reset_index(drop=True)

    def status(self) -> list[dict[str, Any]]:
        """Recorded post-hoc step attempts for this sample (oldest first)."""
        from viralscan._internal.posthoc_record import read_records, records_dir

        rec_dir = records_dir(self.root, None)
        if rec_dir is None:
            return []
        return [rec for rec in read_records(rec_dir) if rec.get("sample") in (None, self.sample)]

    @property
    def modality(self) -> str:
        """Run modality: ``'bulk'`` or ``'scrna'`` (default for single-cell runs)."""
        from viralscan._internal.run_safety import RUN_MANIFEST

        mpath = self.root / RUN_MANIFEST
        if mpath.is_file():
            try:
                data = json.loads(mpath.read_text(encoding="utf-8"))
                mod = str(data.get("modality", "")).strip().lower()
                if mod:
                    return mod
            except Exception:
                pass
        return "scrna"

    def _require_scrna(self, method: str) -> None:
        if self.modality == "bulk":
            raise RunOpenError(
                f"Run.{method}() is only available for single-cell runs, not bulk RNA-seq runs."
            )

    def viral_genes(self) -> pandas.DataFrame:
        """``results/viral_genes.tsv``: expressed viral gene counts/TPM (bulk runs)."""
        return self._read_tsv(self.sample_dir / "results" / "viral_genes.tsv")

    def cells(self, *, called_only: bool = False) -> pandas.DataFrame:
        """``results/per_cell_viral.tsv``: one row per infected cell and virus.

        ``called_only=True`` keeps rows whose ``is_called_cell`` is true, the
        denominator the headline numbers use.
        """
        self._require_scrna("cells")
        table = self._read_tsv(self.sample_dir / PER_CELL_TSV)
        if called_only:
            flag = table["is_called_cell"].astype(str).str.lower() == "true"
            table = table[flag].reset_index(drop=True)
        return table

    def adata(self) -> anndata.AnnData:
        """The selected-method count matrix, ``adata_multimap.h5ad``.

        Falls back to the uncorrected ``adata.h5ad`` when no multimapping step wrote one.
        """
        self._require_scrna("adata")
        import anndata

        from viralscan._internal.kb_outputs import KbCountOutputs

        kb = KbCountOutputs(self.sample_dir)
        path = kb.adata_multimap if kb.adata_multimap.is_file() else kb.adata
        if not path.is_file():
            raise FileNotFoundError(f"No count matrix under {kb.counts_dir}")
        return anndata.read_h5ad(path)

    def sensitivity(self) -> pandas.DataFrame:
        """``results/sensitivity.tsv``: per-virus detection sensitivity and LOD estimates."""
        return self._read_tsv(self.sample_dir / "results" / "sensitivity.tsv")

    def multimap_evidence(self) -> pandas.DataFrame:
        """``results/multimap_evidence.tsv``: unique vs allocated molecule breakdown."""
        self._require_scrna("multimap_evidence")
        return self._read_tsv(self.sample_dir / "results" / "multimap_evidence.tsv")

    def count_audit(self) -> pandas.DataFrame:
        """``results/count_audit.tsv``: molecule conservation and resolution audit."""
        self._require_scrna("count_audit")
        return self._read_tsv(self.sample_dir / "results" / "count_audit.tsv")

    def virus_identity(self) -> pandas.DataFrame:
        """``results/virus_identity.tsv``: gene-to-virus identity and taxonomy table."""
        return self._read_tsv(self.sample_dir / "results" / "virus_identity.tsv")

    def called_cells(self) -> pandas.DataFrame:
        """``results/called_cells.tsv``: barcodes called as real cells."""
        self._require_scrna("called_cells")
        return self._read_tsv(self.sample_dir / "results" / "called_cells.tsv")

    def programs(
        self,
        *,
        per_cell: bool = False,
        output: str | Path | None = None,
    ) -> pandas.DataFrame:
        """Viral gene-programme summary or per-cell table.

        Checks ``output`` when given, else ``<sample>/posthoc/programs/``, falling back to
        legacy v3 ``<sample>/posthoc/programs/results/`` and inline ``<sample>/results/``.
        """
        self._require_scrna("programs")
        from viralscan._internal.outputs import posthoc_dir

        fname = "gene_program_cells.tsv" if per_cell else "gene_program_summary.tsv"
        candidates: tuple[Path, ...]
        if output is not None:
            base = Path(output)
            candidates = (base / fname, base / "results" / fname)
        else:
            ph = posthoc_dir(self.sample_dir, "programs")
            candidates = (
                ph / fname,
                ph / "results" / fname,
                self.sample_dir / "results" / fname,
            )
        for path in candidates:
            if path.is_file():
                return self._read_tsv(path)
        searched = ", ".join(str(p) for p in candidates)
        raise FileNotFoundError(f"{fname} not found (searched: {searched}).")

    def host_response(
        self,
        *,
        virus: str | None = None,
        kind: str = "status",
        output: str | Path | None = None,
    ) -> pandas.DataFrame | dict[str, Any]:
        """Read host-response outputs (``status``, ``manifest``, ``cv_summary``, ``differential``).

        Checks ``output`` when given, else ``<sample>/posthoc/hostresponse/`` falling back to
        inline ``<sample>/results/hostresponse/``.
        """
        self._require_scrna("host_response")
        import pandas as pd

        from viralscan._internal.outputs import posthoc_dir

        if kind not in {"status", "manifest", "cv_summary", "differential"}:
            raise ValueError(
                f"Unknown host_response kind {kind!r}; expected one of "
                "'status', 'manifest', 'cv_summary', 'differential'."
            )
        if kind in {"cv_summary", "differential"} and not virus:
            raise ValueError(f"virus= is required for host_response(kind={kind!r}).")

        if output is not None:
            base = Path(output)
        else:
            ph = posthoc_dir(self.sample_dir, "hostresponse")
            inline = self.sample_dir / "results" / "hostresponse"
            base = ph if ph.is_dir() or not inline.is_dir() else inline

        if kind == "status":
            return self._read_tsv(base / "hostresponse_status.tsv")
        if kind == "manifest":
            return _read_json(base / "hostresponse_manifest.json")
        assert virus is not None
        safe = _safe_hostresponse_name(virus)
        if kind == "cv_summary":
            return self._read_tsv(base / f"{safe}_cv_summary.tsv")
        path = base / f"{safe}_differential.csv"
        if not path.is_file():
            raise FileNotFoundError(f"{path} is missing; the run did not write it.")
        return pd.read_csv(path)

    def discovery(
        self,
        *,
        kind: str = "candidates",
        output: str | Path | None = None,
    ) -> pandas.DataFrame:
        """Read taxonomic discovery tables from ``posthoc/discovery/`` (or ``output``)."""
        self._require_scrna("discovery")
        from viralscan._internal.outputs import posthoc_dir

        fname = _DISCOVERY_TABLES.get(kind)
        if fname is None:
            raise ValueError(
                f"Unknown discovery kind {kind!r}; expected one of {sorted(_DISCOVERY_TABLES)}."
            )
        base = Path(output) if output is not None else posthoc_dir(self.sample_dir, "discovery")
        return self._read_tsv(base / fname)

    def translated(
        self,
        *,
        called_only: bool = True,
        output: str | Path | None = None,
    ) -> dict[str, Any]:
        """Read translated-search summary JSON from ``posthoc/translated/`` (or ``output``)."""
        self._require_scrna("translated")
        from viralscan._internal.outputs import posthoc_dir

        fname = "summary.cells.json" if called_only else "summary.all.json"
        base = Path(output) if output is not None else posthoc_dir(self.sample_dir, "translated")
        return _read_json(base / fname)

    def evidence(
        self,
        virus: str,
        *,
        output: str | Path | None = None,
    ) -> pandas.DataFrame:
        """Read ``interpretation_flags.tsv`` from ``posthoc/evidence/<virus>/`` (or ``output``)."""
        from viralscan._internal.outputs import posthoc_dir

        candidates: tuple[Path, ...]
        if output is not None:
            candidates = (Path(output) / "interpretation_flags.tsv",)
        else:
            ev_root = posthoc_dir(self.sample_dir, "evidence").resolve()
            virus_path = Path(virus)
            if virus_path.is_absolute() or ".." in virus_path.parts:
                raise ValueError(
                    f"Virus label {virus!r} resolves outside {ev_root}; pass output= explicitly."
                )
            slug = re.sub(r"[^\w.-]+", "_", virus).replace("..", "_") or "target"
            stripped = slug.strip("_.") or "target"
            raw_candidates = (
                posthoc_dir(self.sample_dir, "evidence", virus) / "interpretation_flags.tsv",
                posthoc_dir(self.sample_dir, "evidence", slug) / "interpretation_flags.tsv",
                posthoc_dir(self.sample_dir, "evidence", stripped) / "interpretation_flags.tsv",
            )
            # API-1: confine implicit virus-name lookup inside posthoc/evidence/.
            confined = tuple(
                p for p in raw_candidates if p.resolve().is_relative_to(ev_root)
            )
            if not confined:
                raise ValueError(
                    f"Virus label {virus!r} resolves outside {ev_root}; pass output= explicitly."
                )
            candidates = confined
        for path in candidates:
            if path.is_file():
                return self._read_tsv(path)
        searched = ", ".join(str(p) for p in dict.fromkeys(candidates))
        raise FileNotFoundError(f"interpretation_flags.tsv not found (searched: {searched}).")

    def enrichment(
        self,
        cell_types: str | Path,
        *,
        viruses: str | Iterable[str] | None = None,
        min_molecules: float | None = None,
        write: bool = False,
    ) -> pandas.DataFrame:
        """Compute per-virus cell-type enrichment (one-sided Fisher exact + BH FDR).

        Uses the run's ``adata`` and ``results/virus_identity.tsv`` gene grouping by default,
        and tests the viruses that ``results/viral_summary.tsv`` marks as detected, as
        ``results/cell_type_enrichment.tsv`` does. Naming ``viruses`` replaces that default.
        ``write=True`` writes ``posthoc/enrichment/cell_type_enrichment.tsv``; ``results/``
        is never changed.
        """
        self._require_scrna("enrichment")
        from viralscan._internal.defaults import DEFAULTS
        from viralscan._internal.enrichment import cell_type_enrichment, write_cell_type_enrichment
        from viralscan._internal.outputs import posthoc_dir
        from viralscan._internal.runconfig import RunConfig
        from viralscan._internal.virus_catalog import merged_name_map
        from viralscan._internal.virus_grouping import (
            detected_summary_rows,
            group_genes_by_identity,
            group_genes_by_virus,
        )
        from viralscan._internal.virus_identity import TABLE_FILENAME, VirusIdentityTable

        cell_types_path = Path(cell_types)
        if not cell_types_path.is_file():
            raise FileNotFoundError(f"Cell-types file not found: {cell_types_path}")

        adata = self.adata()
        identity_path = self.sample_dir / "results" / TABLE_FILENAME
        if identity_path.is_file():
            table = VirusIdentityTable.read_tsv(identity_path)
            groups, _ = group_genes_by_identity(list(adata.var_names), table)
        else:
            groups, _ = group_genes_by_virus(list(adata.var_names), merged_name_map())

        if viruses is not None:
            wanted = {viruses} if isinstance(viruses, str) else set(viruses)
            groups = {v: genes for v, genes in groups.items() if v in wanted}
        else:
            summary = self.summary().fillna("").astype(str).to_dict("records")
            detected = {row["virus_name"] for row in detected_summary_rows(summary)}
            groups = {v: genes for v, genes in groups.items() if v in detected}

        if min_molecules is None:
            opts = (
                self.manifest().get("options", {})
                if (self.root / "run_manifest.json").is_file()
                else {}
            )
            min_molecules = float(
                opts.get("infected_min_molecules", DEFAULTS["infected_min_molecules"])
            )

        from viralscan._internal.scripts.cellcalling import read_called_barcodes

        host_called_path = self.sample_dir / "results" / "host_called_cells.tsv"
        host_called = read_called_barcodes(host_called_path) if host_called_path.is_file() else None
        cfg = RunConfig(cell_types=str(cell_types), infected_min_molecules=float(min_molecules))
        df = cell_type_enrichment(adata, groups, cfg, host_called_barcodes=host_called)
        if write:
            write_cell_type_enrichment(
                df,
                str(self.sample_dir),
                results_dir=str(posthoc_dir(self.sample_dir, "enrichment")),
            )
        return df

    def coinfection(
        self,
        *,
        kind: str = "pairs",
        called_only: bool = True,
        detected_only: bool = True,
        exclude_contaminants: bool = True,
        exclude_bleed: bool = True,
        viruses: str | Iterable[str] | None = None,
        min_viruses: int = 2,
        write: bool = False,
    ) -> pandas.DataFrame:
        """Summarise single-cell viral coinfection from ``results/per_cell_viral.tsv``.

        ``kind="pairs"`` (default) returns pairwise virus overlap counts, Jaccard
        similarity, expected co-occurrence under independence, two-sided Fisher exact
        OR/p-value, BH FDR (``padj``), ``sibling_bleed_warning``, ``same_genus``, and
        ``same_family``.
        ``kind="cells"`` returns one row per barcode carrying ``>= min_viruses``
        distinct viruses.

        By default restricts to called cells (``called_only=True``) and detected
        non-contaminant, non-bleed-flagged viruses from ``results/viral_summary.tsv``.
        Passing ``viruses=`` overrides the summary filters. ``write=True`` writes
        ``posthoc/coinfection/coinfection_{pairs,cells}.tsv`` and never modifies
        ``results/``.
        """
        self._require_scrna("coinfection")
        if kind not in {"pairs", "cells"}:
            raise ValueError(f"Unknown coinfection kind {kind!r}; expected 'pairs' or 'cells'.")

        import pandas as pd

        from viralscan._internal.coinfection import (
            coinfection_cells,
            coinfection_pairs,
            select_coinfection_viruses,
            sibling_groups_by_virus,
            taxonomy_by_virus,
            write_coinfection_table,
        )
        from viralscan._internal.outputs import posthoc_dir
        from viralscan._internal.scripts.cellcalling import CALLED_CELLS_TSV, read_called_barcodes
        from viralscan._internal.virus_identity import TABLE_FILENAME

        summary_df = self.summary(core=False)
        selected, bleed_flagged = select_coinfection_viruses(
            summary_df,
            detected_only=detected_only,
            exclude_contaminants=exclude_contaminants,
            exclude_bleed=exclude_bleed,
            viruses=viruses,
        )
        cells_df = self.cells(called_only=called_only)

        if kind == "pairs":
            n_total: int | None = None
            if called_only:
                # Two-step runs write all host-called cells to host_called_cells.tsv
                # while called_cells.tsv only holds the viral-matrix overlap.
                host_called_path = self.sample_dir / "results" / "host_called_cells.tsv"
                called_path = self.sample_dir / CALLED_CELLS_TSV
                if host_called_path.is_file():
                    n_total = len(read_called_barcodes(host_called_path))
                elif called_path.is_file():
                    n_total = len(read_called_barcodes(called_path))
                elif "n_called_cells" in summary_df.columns:
                    vals = pd.to_numeric(summary_df["n_called_cells"], errors="coerce").dropna()
                    if not vals.empty:
                        n_total = int(vals.iloc[0])
            elif "n_barcodes" in summary_df.columns:
                vals = pd.to_numeric(summary_df["n_barcodes"], errors="coerce").dropna()
                if not vals.empty:
                    n_total = int(vals.iloc[0])

            id_path = self.sample_dir / "results" / TABLE_FILENAME
            id_df = (
                pd.read_csv(id_path, sep="\t", dtype=str, low_memory=False)
                if id_path.is_file()
                else None
            )
            df = coinfection_pairs(
                cells_df,
                n_total_cells=n_total,
                selected_viruses=selected,
                bleed_viruses=bleed_flagged,
                taxonomy=taxonomy_by_virus(id_df),
                sibling_groups=sibling_groups_by_virus(id_df),
            )
            out_name = "coinfection_pairs.tsv"
        else:
            df = coinfection_cells(
                cells_df,
                min_viruses=min_viruses,
                selected_viruses=selected,
            )
            out_name = "coinfection_cells.tsv"

        if write:
            write_coinfection_table(df, posthoc_dir(self.sample_dir, "coinfection") / out_name)
        return df

    def extract_reads(
        self,
        viruses: str | Iterable[str],
        out_dir: str | Path | None = None,
        *,
        cores: int = 4,
        viral_fasta: str | Path | None = None,
        host_fasta: str | Path | None = None,
    ) -> dict[str, VirusReads]:
        """Extract reads supporting one or more detected viruses.

        Defaults to ``<sample>/posthoc/evidence/`` unless ``out_dir`` is given.
        """
        self._require_scrna("extract_reads")
        from viralscan._internal.outputs import posthoc_dir
        from viralscan._internal.reads import extract_virus_reads

        resolved_out = out_dir if out_dir is not None else posthoc_dir(self.sample_dir, "evidence")
        return extract_virus_reads(
            self.sample_dir,
            viruses,
            resolved_out,
            cores=cores,
            viral_fasta=viral_fasta,
            host_fasta=host_fasta,
        )

    def _read_tsv(self, path: Path) -> pandas.DataFrame:
        import pandas as pd

        if not path.is_file():
            raise FileNotFoundError(f"{path} is missing; the run did not write it.")
        return pd.read_csv(path, sep="\t")


def list_samples(path: str | Path) -> list[str]:
    """List sorted sample names in a finished run root (or single sample directory).

    Raises :class:`RunOpenError` when ``path`` is missing, incomplete, or holds no samples.
    """
    from viralscan._internal.discovery import DiscoveryError, resolve_sample_dir
    from viralscan._internal.run_safety import RUN_COMPLETE, RUN_MANIFEST

    target = Path(path).resolve()
    if (target / "config.yaml").is_file():
        run = open_run(target)
        return [run.sample]
    if not target.is_dir():
        raise RunOpenError(f"Run directory does not exist: {target}")
    for marker in (RUN_MANIFEST, RUN_COMPLETE):
        if not (target / marker).is_file():
            raise RunOpenError(
                f"{target} is not a completed ViralScan run ({marker} missing). "
                "Point path= at the run root and let the run finish first."
            )
    samples = sorted(p.parent.name for p in target.glob("*/config.yaml"))
    if not samples:
        try:
            resolve_sample_dir(target, None, allow_bulk=True)
        except DiscoveryError as err:
            raise RunOpenError(
                str(err).replace("--sample", "sample=").replace("--run-dir", "path")
            ) from err
    return samples


def open_runs(path: str | Path) -> dict[str, Run]:
    """Open every sample in a finished run root read-only, keyed by sample name."""
    return {name: open_run(path, sample=name) for name in list_samples(path)}


def open_run(path: str | Path, sample: str | None = None) -> Run:
    """Open a finished run read-only.

    ``path`` is the run root (the ``-o`` directory) or one sample directory. ``sample``
    names the sample when the root holds several. Raises :class:`RunOpenError` (a
    ``ValueError``) when the path is not a finished run or the sample is ambiguous.
    """
    from viralscan._internal.discovery import DiscoveryError, resolve_sample_dir

    path = Path(path).resolve()  # "." has no name and is its own parent
    if (path / "config.yaml").is_file() and sample in (None, path.name):
        root = path.parent  # a sample directory
        sample = path.name
    else:
        root = path
    try:
        sample_dir = resolve_sample_dir(root, sample, allow_bulk=True)
    except DiscoveryError as err:
        raise RunOpenError(
            str(err).replace("--sample", "sample=").replace("--run-dir", "path")
        ) from err
    return Run(root, sample_dir)
