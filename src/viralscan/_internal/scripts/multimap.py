# Importing packages
import json
import logging
import os
import subprocess
import tempfile
from pathlib import Path
from typing import Optional, Union

if "snakemake" in globals():
    # Snakemake exports OMP etc = rule threads. Only bustools gets those; numerical
    # libraries stay at one worker (total_budget_v1), pinned before numpy loads.
    for _name in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
    ):
        os.environ[_name] = "1"

import anndata as ad
import pandas as pd
from scipy import sparse

from viralscan._internal import star_run
from viralscan._internal.kb_outputs import KbCountOutputs
from viralscan._internal.contract import COUNT_SCHEMA_VERSION
from viralscan._internal.multimapping import (
    build_multimap_layers,
    em_nonconvergence_note,
    viral_group_matrices,
)
from viralscan._internal.outputs import V3Outputs, analysis_genes_path
from viralscan._internal.run_context import RunContext
from viralscan._internal.runconfig import RunConfig
from viralscan._internal.utils import strip_gem_group
from viralscan._internal.validation import require_schema_valid, tool_path
from viralscan._internal.virus_grouping import (
    identity_path,
    load_run_identity,
    reconcile_identity_to_matrix,
)
from viralscan._internal.virus_identity import VirusIdentityTable

log = logging.getLogger("viralscan")

# Run-level state, populated by run() from the Run Context. Declared here so the
# helper functions can reference them as module globals; the module imports
# cleanly without Snakemake because nothing reads these at import time.


def _bustools() -> str:
    """The resolved ``bustools`` binary; fail clearly rather than run ``None``."""
    path = tool_path("bustools")
    if path is None:
        raise RuntimeError("bustools was not found on PATH or next to kb-python.")
    return path


def viral_gene_partition(run_output: str) -> set[str]:
    """The Run's viral gene IDs: the rest of the index is host.

    Read from the Virus Identity table's ``viral`` column (PLAN ``MECH-A``).
    A run directory with no table (made before it existed) falls back to
    ``results/analysis_genes.txt`` (v1/v2: ``log/analysis.txt``), the GTF gene set. With neither there is no partition
    and every gene is treated as host, as before, but loudly.
    """
    table = load_run_identity(run_output)
    if table is not None:
        return set(table.viral_gene_ids())
    legacy = str(analysis_genes_path(run_output))
    if os.path.exists(legacy):
        log.warning("No results/virus_identity.tsv in %s: using %s.", run_output, legacy)
        with open(legacy) as handle:
            return {line.strip() for line in handle}
    log.warning("No virus identity table or analysis_genes.txt in %s: no viral genes.", run_output)
    return set()


def define_paths(
    config: RunConfig, kb: KbCountOutputs
) -> tuple[str, str, str, str, str, str, str, str, str]:
    """
    Define the paths to read for the rest of the code
    ---------------------------------------------------------------------
    Returns:
        str: all paths are in the form of a string

    The kb-python layout is owned by :class:`viralscan._internal.kb_outputs.KbCountOutputs`;
    this just unpacks it (as strings) for the existing call sites. ``t2g_file``
    is the config-supplied t2g, not a kb-python product.
    """
    return (
        str(kb.adata),
        str(kb.bus),
        str(kb.ec),
        str(kb.transcripts_txt),
        str(kb.barcodes),
        str(kb.resolved_bus_txt),
        str(kb.genes),
        str(kb.gene_names),
        config.transcripts,
    )


def select_bus_input(
    raw_bus: Union[str, Path], kb_corrected_bus: Union[str, Path], whitelist: Optional[str]
) -> tuple[Path, str]:
    """Pick the BUS that molecule resolution starts from (SW-20).

    Returns ``(path, correction)``, where *correction* names who corrects the
    barcodes: ``"viralscan"`` when a user on-list is given (``prepare_resolved_bus``
    re-runs ``bustools correct``), ``"kb"`` when kb already corrected against its
    packaged on-list, and ``"none"`` when neither happened.

    Without a user on-list this used to return the raw ``output.bus``, so the
    multimap matrix -- the one detection reports -- kept every sequencing-error
    barcode even after kb itself had corrected its own matrix.
    """
    if whitelist:
        return Path(raw_bus), "viralscan"
    corrected = Path(kb_corrected_bus)
    if corrected.is_file():
        return corrected, "kb"
    return Path(raw_bus), "none"


def bus_totals(bus: Union[str, Path]) -> tuple[int, int]:
    """``(records, reads)`` of a BUS file, from ``bustools inspect``'s JSON."""
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "inspect.json"
        subprocess.run([_bustools(), "inspect", "-o", str(out), str(bus)], check=True)
        doc = json.loads(out.read_text())
    return int(doc["numRecords"]), int(doc["numReads"])


def correction_audit(
    raw_bus: Union[str, Path], corrected_bus: Union[str, Path], correction: str
) -> dict:
    """Raw vs barcode-corrected BUS totals, so off-list drops are visible (MECH-F).

    ``bustools correct`` (ours, or kb's) discards records whose barcode is not on
    the on-list or has no unique one-mismatch neighbour. The molecule audit only
    sees post-correction text, so without this the loss is invisible.
    """
    if correction == "none":
        # No None values: this dict goes into adata.uns, which h5ad cannot store.
        return {
            "barcode_correction": "none",
            "offlist_dropped_records": 0,
            "offlist_dropped_reads": 0,
            "bus_totals_source": "not_corrected",
        }
    raw_records, raw_reads = bus_totals(raw_bus)
    records, reads = bus_totals(corrected_bus)
    return {
        "barcode_correction": correction,
        "bus_records_raw": raw_records,
        "bus_records_after_correction": records,
        "offlist_dropped_records": raw_records - records,
        "bus_reads_raw": raw_reads,
        "bus_reads_after_correction": reads,
        "offlist_dropped_reads": raw_reads - reads,
        "bus_totals_source": "bustools_inspect",
    }


def prepare_resolved_bus(
    raw_bus: Union[str, Path],
    resolved_bus: Union[str, Path],
    resolved_text: Union[str, Path],
    *,
    whitelist: Optional[str],
    threads: int,
    corrected_bus: Optional[Union[str, Path]] = None,
) -> None:
    """Create the retained corrected/sorted BUS boundary required by v3.

    Kallisto's ``output.bus`` is raw and unsorted. If the run supplied an
    on-list, correction is repeated explicitly so the exact corrected BUS used
    for molecule resolution is retained. Sorting is mandatory in both cases.
    Every tool writes to a staging path before the public artifact is replaced.
    """
    raw_path = Path(raw_bus)
    sorted_path = Path(resolved_bus)
    text_path = Path(resolved_text)
    corrected_path = (
        Path(corrected_bus) if corrected_bus else raw_path.with_name("output.corrected.bus")
    )
    sorted_path.parent.mkdir(parents=True, exist_ok=True)
    sort_input = raw_path
    plain_whitelist: Optional[Path] = None

    try:
        if whitelist:
            whitelist_path = Path(whitelist)
            tool_whitelist = whitelist_path
            if whitelist_path.suffix == ".gz":
                plain_whitelist = Path(
                    star_run.plain_whitelist(
                        str(whitelist_path), sorted_path.parent, name="v3_whitelist.txt"
                    )
                    or whitelist_path
                )
                tool_whitelist = plain_whitelist
            corrected_stage = corrected_path.with_suffix(corrected_path.suffix + ".tmp")
            subprocess.run(
                [
                    _bustools(),
                    "correct",
                    "-w",
                    str(tool_whitelist),
                    "-o",
                    str(corrected_stage),
                    str(raw_path),
                ],
                check=True,
            )
            corrected_stage.replace(corrected_path)
            sort_input = corrected_path

        sorted_stage = sorted_path.with_suffix(sorted_path.suffix + ".tmp")
        subprocess.run(
            [
                _bustools(),
                "sort",
                "-t",
                str(max(1, int(threads))),
                "-o",
                str(sorted_stage),
                str(sort_input),
            ],
            check=True,
        )
        sorted_stage.replace(sorted_path)

        text_stage = text_path.with_suffix(text_path.suffix + ".tmp")
        subprocess.run(
            [_bustools(), "text", "-o", str(text_stage), str(sorted_path)],
            check=True,
        )
        text_stage.replace(text_path)
    finally:
        if plain_whitelist is not None:
            plain_whitelist.unlink(missing_ok=True)


def load_barcodes(barcodes_file):
    """
    Load the file which contain the barcodes
    ---------------------------------------------------------------------
    Returns:
        barcode_to_idx (dict): dictionary containing information about
            barcodes
        n_cells (int): the amount of barcodes in the file
    """
    with open(barcodes_file) as f:
        barcodes = [line.strip() for line in f]
    barcodes = [strip_gem_group(bc) for bc in barcodes]
    if len(set(barcodes)) != len(barcodes):
        dupes = sorted({bc for bc in barcodes if barcodes.count(bc) > 1})
        raise ValueError(
            f"{barcodes_file}: barcodes collide after stripping the -1 suffix: {dupes[:5]}"
        )
    barcode_to_idx = {bc: i for i, bc in enumerate(barcodes)}
    n_cells = len(barcodes)
    return barcode_to_idx, n_cells


def load_adata(adata_file):
    """
    Load the adata file and get the amount of genes.
    ---------------------------------------------------------------------
    Params:
        adata_file (str): path to the adata file
    ---------------------------------------------------------------------
    Returns:
        adata_orig (anndata.AnnData): the 'original' h5ad (unaltered)
        genes_from_matrix (list): list of genes from h5ad file
        n_genes (int): the total amount of genes
    """
    adata_orig = ad.read_h5ad(adata_file)
    genes_from_matrix = list(adata_orig.var_names)
    n_genes = len(genes_from_matrix)
    return adata_orig, genes_from_matrix, n_genes


def load_genes(genes_file, gene_names_file, n_genes):
    """
    Getting gene IDs and names from the genes file.
    ---------------------------------------------------------------------
    Params:
        genes_file (str): path to the genes file
        gene_names_file (str): path to the gene names file from kb-python
        n_genes (int): the total amount of genes
    ---------------------------------------------------------------------
    Returns:
        gene_ids (list): list containing gene IDs
        gene_names (list): list containing gene names
    """
    with open(genes_file) as f:
        gene_ids = [line.strip() for line in f]
    with open(gene_names_file) as f:
        gene_names = [line.strip() for line in f]
    if len(gene_ids) != n_genes or len(gene_names) != n_genes:
        raise ValueError(
            f"Expected {n_genes} genes, found {len(gene_ids)} gene ids and "
            f"{len(gene_names)} gene names."
        )
    return gene_ids, gene_names


def load_transcripts(transcript_file, t2g_file):
    """
    Load the transcripts file and the transcripts to genes files.
    ---------------------------------------------------------------------
    Params:
        transcripts_file (str): path to the transcripts file (from kb count)
        t2g_file (str): path to transcripts to genes file (from kb ref)
    ---------------------------------------------------------------------
    Returns:
        transcripts (list): list containing transcripts
        t2g_map (dict): dictionary containing transcripts as key and gene as value
    """
    with open(transcript_file) as f:
        transcripts = [line.strip() for line in f]

    # Load t2g mapping
    t2g = pd.read_csv(
        t2g_file, sep=r"\s+", header=None, usecols=[0, 1], names=["transcript", "gene"]
    )
    n_genes_per_transcript = t2g.groupby("transcript")["gene"].nunique()
    conflicts = n_genes_per_transcript[n_genes_per_transcript > 1]
    if len(conflicts):
        raise ValueError(
            f"t2g maps {len(conflicts)} transcripts to more than one gene, "
            f"for example {conflicts.index[0]}."
        )
    t2g_map = dict(zip(t2g["transcript"], t2g["gene"]))
    return transcripts, t2g_map


def read_ec_transcripts(
    ec_file: str, transcripts: list, t2g_map: dict, gene_ids: list
) -> tuple[dict[int, tuple[int, ...]], dict[int, int]]:
    """Transcript labels of each EC, and the transcript -> gene index map (EMAF-PARSIMONY-01).

    Only for ``--multimap-af-resolution parsimony``, which builds alevin-fry's transcript-level
    graph. ``read_ec`` has already rejected any transcript that cannot be mapped to a gene.
    """
    gene_id_to_idx = {gid: i for i, gid in enumerate(gene_ids)}
    ec_transcripts: dict[int, tuple[int, ...]] = {}
    transcript_gene: dict[int, int] = {}
    with open(ec_file) as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) < 2:
                continue
            members = sorted({int(x) for x in parts[1].split(",") if x.isdigit()})
            for j in members:
                transcript_gene[j] = gene_id_to_idx[t2g_map[transcripts[j]]]
            ec_transcripts[int(parts[0])] = tuple(members)
    return ec_transcripts, transcript_gene


def read_ec(ec_file, transcripts, t2g_map, gene_ids):
    """
    Read the EC file (from kb count) and create a mapping.
    ---------------------------------------------------------------------
    Params:
        ec_file (str): read the matrix file (from kb count)
        transcripts (list): list containing the transcripts (from kb count)
        t2g_map (dict): dictionary containing transcripts as key and gene as value
        gene_ids (list): list containing gene IDs
    ---------------------------------------------------------------------
    Returns:
        ec_map (dict): dictionary containing EC IDs as key and gene indices as key
    """
    ec_map = {}
    gene_id_to_idx: dict = {gid: i for i, gid in enumerate(gene_ids)}
    out_of_range: set[int] = set()
    no_gene_row: set[str] = set()
    gene_not_indexed: set[str] = set()
    empty_ecs = 0
    with open(ec_file) as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) < 2:
                continue
            ec_id = int(parts[0])
            gene_indices = []
            for j in (int(x) for x in parts[1].split(",") if x.isdigit()):
                if j >= len(transcripts):
                    out_of_range.add(j)
                elif transcripts[j] not in t2g_map:
                    no_gene_row.add(transcripts[j])
                elif t2g_map[transcripts[j]] not in gene_id_to_idx:
                    gene_not_indexed.add(t2g_map[transcripts[j]])
                else:
                    gene_indices.append(gene_id_to_idx[t2g_map[transcripts[j]]])
            if gene_indices:
                ec_map[ec_id] = gene_indices
            else:
                empty_ecs += 1
    # A dropped transcript shrinks an EC's gene set, so a host+viral molecule can read as
    # unique viral. Stop and name what is missing instead of counting on the shrunken set.
    if out_of_range or no_gene_row or gene_not_indexed:
        raise ValueError(
            f"{ec_file}: ECs reference transcripts that cannot be mapped to a gene in this run. "
            f"{len(out_of_range)} transcript indices beyond transcripts.txt "
            f"(e.g. {sorted(out_of_range)[:3]}); "
            f"{len(no_gene_row)} transcripts missing from the t2g "
            f"(e.g. {sorted(no_gene_row)[:3]}); "
            f"{len(gene_not_indexed)} t2g genes missing from genes.txt "
            f"(e.g. {sorted(gene_not_indexed)[:3]}). "
            "Use the t2g and genes.txt of the same kb ref and kb count."
        )
    if empty_ecs:
        log.warning(
            "%s of %s ECs list no transcripts; the molecule intersection skips them (P1-01)",
            empty_ecs,
            empty_ecs + len(ec_map),
        )
    return ec_map


def align_adata_to_text_files(adata_orig, barcode_to_idx, gene_ids):
    """
    Reorder the kb h5ad to the barcodes.txt / genes.txt order the BUS text uses.
    ---------------------------------------------------------------------
    The count layers are indexed by the text-file rows and columns, so the h5ad
    obs and var must be in that order. Names must match as sets (barcodes after
    the -1 strip); a different order is fixed by name, a different set raises.
    ---------------------------------------------------------------------
    Returns:
        adata_orig (anndata.AnnData): rows follow barcodes.txt, columns genes.txt
    """
    obs_stripped = [strip_gem_group(bc) for bc in adata_orig.obs_names]
    barcodes = list(barcode_to_idx)
    var_names = list(adata_orig.var_names)
    problems = []
    if len(set(obs_stripped)) != len(obs_stripped) or set(obs_stripped) != set(barcodes):
        only_h5ad = sorted(set(obs_stripped) - set(barcodes))
        only_txt = sorted(set(barcodes) - set(obs_stripped))
        problems.append(
            f"barcodes: {len(only_h5ad)} only in the h5ad (e.g. {only_h5ad[:3]}), "
            f"{len(only_txt)} only in barcodes.txt (e.g. {only_txt[:3]})"
        )
    if len(set(var_names)) != len(var_names) or set(var_names) != set(gene_ids):
        only_h5ad = sorted(set(var_names) - set(gene_ids))
        only_txt = sorted(set(gene_ids) - set(var_names))
        problems.append(
            f"genes: {len(only_h5ad)} only in the h5ad (e.g. {only_h5ad[:3]}), "
            f"{len(only_txt)} only in genes.txt (e.g. {only_txt[:3]})"
        )
    if problems:
        raise ValueError(
            "kb h5ad does not match the text files of the same run: " + "; ".join(problems)
        )
    if obs_stripped == barcodes and var_names == list(gene_ids):
        return adata_orig
    log.warning(
        "kb h5ad order differs from barcodes.txt / genes.txt; reordered by name "
        "(%s of %s barcodes, %s of %s genes moved)",
        sum(a != b for a, b in zip(obs_stripped, barcodes, strict=True)),
        len(barcodes),
        sum(a != b for a, b in zip(var_names, gene_ids, strict=True)),
        len(gene_ids),
    )
    row_of = {bc: i for i, bc in enumerate(obs_stripped)}
    col_of = {g: i for i, g in enumerate(var_names)}
    return adata_orig[[row_of[bc] for bc in barcodes], [col_of[g] for g in gene_ids]].copy()


def create_new_h5ad(
    corrected_matrix,
    adata_orig,
    gene_ids,
    gene_names,
    genes_from_matrix,
    viral_gene_indices,
    n_genes,
):
    """
    Creating the new h5ad from the corrected matrix.
    """
    adata = ad.AnnData(
        X=corrected_matrix,
        obs=adata_orig.obs.copy(),
        var=pd.DataFrame({"gene_id": gene_ids, "gene_name": gene_names}, index=genes_from_matrix),
    )

    # Mark viral genes
    is_viral = [i in viral_gene_indices for i in range(n_genes)]
    adata.var["is_viral"] = is_viral

    viral_counts = adata[:, adata.var["is_viral"]].X.sum(axis=1).A1
    return adata, viral_counts


def stamp_gene_identity(adata, gene_ids, table: Optional[VirusIdentityTable], output: str) -> None:
    """Publish index composition and roles from the single run identity source.

    Viral roles are curated reference roles, never inferred biological claims.
    Uncurated viral genes retain ``unknown``; hosts are ``host``. The matrix's
    index composition names the quantified-molecule denominator, which cannot
    supply external host depth when the index contains only viral genes.
    """
    if table is not None:
        by_gene = table.by_gene()
        missing = set(gene_ids) - set(by_gene)
        if missing:
            raise ValueError(f"Indexed genes missing from Virus Identity table: {sorted(missing)}")
        viral = [by_gene[gene].viral for gene in gene_ids]
        if viral != list(adata.var["is_viral"]):
            raise ValueError("Matrix viral partition disagrees with Virus Identity table.")
        adata.var["gene_role"] = [
            (by_gene[gene].role or "unknown") if by_gene[gene].viral else "host"
            for gene in gene_ids
        ]
        source = "virus_identity"
    else:
        viral = list(adata.var["is_viral"])
        adata.var["gene_role"] = ["unknown" if is_viral else "host" for is_viral in viral]
        source = "legacy_analysis" if analysis_genes_path(output).is_file() else "unavailable"
    adata.uns["gene_identity_source"] = source
    adata.uns["index_kind"] = (
        "combined" if any(viral) and not all(viral) else "virus_only" if any(viral) else "host_only"
    )
    adata.uns["molecule_denominator"] = "all_indexed_genes"


#: Levels a viral molecule is summed at (PLAN ``TAXO-01``); see ``GeneIdentity.group_key``.
VIRAL_GROUP_LEVELS = ("virus", "species", "genus")


def stamp_viral_groups(adata, gene_ids, table: Optional[VirusIdentityTable], layers) -> None:
    """Store per-cell unique / compatible / host-shared molecules of each virus, species and genus.

    ``obsm["viral_groups_{unique,compatible,host_shared}"]`` are cells x groups; ``uns["viral_groups"]``
    names the columns (level, key, name). Detection turns them into ``viral_summary_by_species.tsv``,
    ``viral_summary_by_genus.tsv`` and the per-virus ``unique_fraction``. They are method-independent,
    so ``rerun-multimap`` (a layer swap) keeps them valid. No table, no grouping: nothing is stamped.
    """
    if table is None:
        return
    by_gene = table.by_gene()
    viral = [(i, by_gene[g]) for i, g in enumerate(gene_ids) if g in by_gene and by_gene[g].viral]
    meta: dict[str, list[str]] = {"level": [], "key": [], "name": []}
    blocks = []
    for level in VIRAL_GROUP_LEVELS:
        index: dict[str, int] = {}
        gene_group = {}
        for i, row in viral:
            key = row.group_key(level)
            if key not in index:
                index[key] = len(index)
                meta["level"].append(level)
                meta["key"].append(key)
                meta["name"].append(row.group_name(level))
            gene_group[i] = index[key]
        blocks.append(
            viral_group_matrices(layers.viral_molecule_keys, gene_group, adata.n_obs, len(index))
        )
    for j, kind in enumerate(("unique", "compatible", "host_shared")):
        adata.obsm[f"viral_groups_{kind}"] = sparse.hstack([b[j] for b in blocks], format="csr")
    adata.uns["viral_groups"] = meta


def final_results(
    viral_counts,
    adata_orig,
    viral_gene_indices,
    adata,
    n_cells,
    layers,
    config: RunConfig,
    kb: KbCountOutputs,
    drop_audit=None,
):
    """
    Adding the final data to the adata file and write conclusions to the summary file.
    """
    cells_with_virus = (viral_counts > 0).sum()
    total_viral_molecules = viral_counts.sum()

    # V3 count contract: X is the complete selected-method molecule matrix and
    # these two non-overlapping layers sum to it. The old alias layers
    # (counts_corrected, counts_original, counts_combined and
    # counts_host_viral_selected_sibling_weighted) are no longer written.
    adata.layers["counts_unique"] = layers.unique
    adata.layers["counts_ambiguous_allocated"] = layers.corrected
    adata.X = adata.layers["counts_unique"] + adata.layers["counts_ambiguous_allocated"]

    # The `layers` object is not used after this function,
    # so assign its sparse matrices directly instead of duplicating each one with
    # .copy() (8 extra full-size sparse copies = a major peak-RSS spike on deep
    # samples). adata.var_names is, by construction, adata_orig.var_names in the
    # same order, so the v3 molecule layers need no reindex/copy.
    adata.layers["counts_multimap_equal"] = layers.equal
    adata.layers["counts_multimap_host_conservative"] = layers.host_conservative
    adata.layers["counts_multimap_unique_weighted"] = layers.unique_weighted
    adata.layers["counts_multimap_sibling_weighted"] = layers.sibling_weighted
    adata.layers["counts_unique_viral"] = layers.unique_viral
    adata.layers["counts_host_viral_ambiguous"] = layers.host_viral_ambiguous
    adata.layers["counts_host_viral_selected"] = layers.host_viral_selected
    # Per-method variants of the host-viral-selected diagnostic, so a
    # `rerun-multimap` layer swap can keep the evidence tiers consistent with
    # the newly selected method instead of leaving the stale layer behind.
    adata.layers["counts_host_viral_selected_equal"] = layers.host_viral_selected_equal
    adata.layers["counts_host_viral_selected_host_conservative"] = (
        layers.host_viral_selected_host_conservative
    )
    adata.layers["counts_host_viral_selected_unique_weighted"] = (
        layers.host_viral_selected_unique_weighted
    )
    adata.layers["counts_viral_ambiguous_upper"] = layers.viral_ambiguous_upper
    adata.uns["multimap_method"] = config.multimap_method
    adata.uns["multimap_pseudocount"] = config.multimap_pseudocount
    adata.uns["count_schema_version"] = COUNT_SCHEMA_VERSION
    adata.uns["quantification_unit"] = "bustools-resolved-cb-umi-molecule"
    adata.uns["molecule_audit"] = {
        "input_molecules": layers.audit.input_molecules,
        "resolved_molecules": layers.audit.resolved_molecules,
        "unique_molecules": layers.audit.unique_molecules,
        "ambiguous_molecules": layers.audit.ambiguous_molecules,
        "unresolved_molecules": layers.audit.unresolved_molecules,
        "ignored_read_multiplicity": layers.audit.ignored_read_multiplicity,
        "offlist_barcode_molecules": layers.audit.offlist_barcode_molecules,
        "allocated_ambiguous_mass": float(layers.corrected.sum()),
        "host_virus_ambiguous_molecules": layers.host_virus_ambiguous_molecules,
        **(drop_audit or {}),
    }
    adata.uns["multimap_diagnostics"] = layers.method_diagnostics
    note = em_nonconvergence_note(layers.method_diagnostics)
    if note:
        log.warning(note)

    audit = adata.uns["molecule_audit"]
    # The count audit is a published artifact with a shipped schema, and until
    # this call the schema had no document to validate. Check before the H5AD is
    # written so a violating record never reaches disk in either form.
    count_audit = V3Outputs.from_config_output(config.output).count_audit
    require_schema_valid(audit, "count_audit.schema.json", str(count_audit))

    output_file = str(kb.adata_multimap)
    adata.write(output_file)

    count_audit.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([audit]).to_csv(str(count_audit), sep="\t", index=False)

    # summary.txt is written by detection, which runs after this rule and opened
    # the same path with mode "w". Writing the totals here destroyed them on every
    # run, so they were computed and never published. detection now recomputes
    # them from the H5AD, which also keeps them correct when `rerun-multimap`
    # swaps the selected layer without re-running this rule (SW-04).
    log.info(
        "viral molecules: %s unique, %s selected-method, in %s/%s cells",
        layers.unique[:, list(viral_gene_indices)].sum(),
        total_viral_molecules,
        cells_with_virus,
        n_cells,
    )


def run(ctx, done_file):
    """Entry point: build multimapper layers for one Run, then touch done_file."""
    config = ctx.config
    output = config.output
    kb = ctx.outputs

    if config.multimapping:
        (
            adata_file,
            bus_file,
            ec_file,
            transcript_file,
            barcodes_file,
            txt_file,
            genes_file,
            gene_names_file,
            t2g_file,
        ) = define_paths(config, kb)

        # Materialize the exact corrected/sorted BUS boundary. Raw output.bus
        # is neither corrected nor sorted and is never a valid v3 count input.
        bus_input, barcode_correction = select_bus_input(
            bus_file, kb.kb_corrected_bus, config.whitelist
        )
        if barcode_correction == "none":
            log.warning(
                "kb wrote no corrected BUS (%s) and no on-list was given: barcodes "
                "are NOT error-corrected, so sequencing-error barcodes stay separate.",
                kb.kb_corrected_bus.name,
            )
        else:
            log.info("Barcode correction by %s; BUS input %s", barcode_correction, bus_input)
        prepare_resolved_bus(
            bus_input,
            kb.resolved_bus,
            txt_file,
            whitelist=config.whitelist,
            threads=config.cores,
            corrected_bus=kb.corrected_bus,
        )

        drop_audit = correction_audit(
            bus_file,
            kb.corrected_bus if barcode_correction == "viralscan" else bus_input,
            barcode_correction,
        )
        if drop_audit["offlist_dropped_reads"]:
            log.info(
                "barcode correction dropped %s of %s reads (%s records)",
                drop_audit["offlist_dropped_reads"],
                drop_audit["bus_reads_raw"],
                drop_audit["offlist_dropped_records"],
            )

        # Load all data
        adata_orig, genes_from_matrix, n_genes = load_adata(adata_file)
        barcode_to_idx, n_cells = load_barcodes(barcodes_file)
        gene_ids, gene_names = load_genes(genes_file, gene_names_file, n_genes)
        adata_orig = align_adata_to_text_files(adata_orig, barcode_to_idx, gene_ids)
        genes_from_matrix = list(adata_orig.var_names)
        transcripts, t2g_map = load_transcripts(transcript_file, t2g_file)

        # Continue with workflow
        ec_map = read_ec(ec_file, transcripts, t2g_map, gene_ids)
        # Stream corrected, sorted BUS text. Retaining the UMI is the v3 count
        # boundary; the read-multiplicity column is audit-only.
        viral_gene_ids = viral_gene_partition(output)
        viral_gene_indices = {i for i, gid in enumerate(gene_ids) if gid in viral_gene_ids}
        identity = load_run_identity(output)
        if identity is not None:
            reconcile_identity_to_matrix(identity, gene_ids, identity_path(output))
        identities = identity.by_gene() if identity is not None else {}
        sibling_groups = (
            {
                i: row.sibling_group
                for i, gid in enumerate(gene_ids)
                if (row := identities.get(gid)) is not None and row.viral and row.sibling_group
            }
            if identity is not None
            else None
        )
        parsimony = config.multimap_af_resolution == "parsimony"
        ec_transcripts, transcript_gene = (
            read_ec_transcripts(ec_file, transcripts, t2g_map, gene_ids)
            if parsimony
            else (None, None)
        )
        layers = build_multimap_layers(
            bus_df=Path(txt_file),
            barcode_to_idx=barcode_to_idx,
            ec_map=ec_map,
            n_cells=n_cells,
            n_genes=n_genes,
            viral_gene_indices=viral_gene_indices,
            original_counts=adata_orig.X,
            method=config.multimap_method,
            pseudocount=config.multimap_pseudocount,
            em_max_iter=config.multimap_em_max_iter,
            em_tol=config.multimap_em_tol,
            af_small_thresh=config.multimap_af_small_thresh,
            sibling_groups=sibling_groups,
            molecule_assignments=(
                Path(output) / "results" / "molecule_assignments.tsv.gz"
                if config.multimap_molecule_assignments
                else None
            ),
            gene_names=gene_ids if config.multimap_molecule_assignments else None,
            af_resolution=config.multimap_af_resolution,
            ec_transcripts=ec_transcripts,
            transcript_gene=transcript_gene,
        )
        corrected_matrix = layers.unique + layers.corrected
        adata, viral_counts = create_new_h5ad(
            corrected_matrix,
            adata_orig,
            gene_ids,
            gene_names,
            genes_from_matrix,
            viral_gene_indices,
            n_genes,
        )
        stamp_gene_identity(adata, gene_ids, identity, output)
        stamp_viral_groups(adata, gene_ids, identity, layers)
        final_results(
            viral_counts,
            adata_orig,
            viral_gene_indices,
            adata,
            n_cells,
            layers,
            config,
            kb,
            drop_audit,
        )

    with open(done_file, "w") as f:
        f.write("done\n")


if "snakemake" in globals():
    run(
        RunContext.from_yaml(snakemake.params.configfile).with_cores(snakemake.threads),  # noqa: F821 (snakemake magic global)
        snakemake.output[0],  # noqa: F821
    )
