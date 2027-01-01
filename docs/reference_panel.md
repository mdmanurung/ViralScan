# Reference Panel

ViralScan distributes **393 curated viral GTF annotation files** as a cached
reference panel (`~/.cache/viralscan/data/`). This cache is needed only for an
index lacking `<index>.build_manifest.json`; any index created with
`viralscan build ref` embeds its own viral gene list.

Running `viralscan data fetch` downloads the panel archive from GitHub Releases
(`mdmanurung/ViralScan`, tag `viral-panel-v3.0`), verifies its SHA-256
checksum, and unpacks it into `~/.cache/viralscan/data/`. To work with custom
annotations, build a self-contained combined host + virus index directly with
`viralscan build ref` or supply `--gtf`.

Annotations were generated from RefSeq GenBank records using
`Viral_GTF_maker.py`. Gene models vary across entries: some contain a single
whole-genome feature per replicon, whereas others define named open reading
frames (such as the HPV entries below). `curation/panel/gtf_corpus_manifest.tsv`
records all 393 GTF files alongside their SHA-256 digests. By contrast,
`virus_catalog.tsv` (4,437 rows) catalogs reference accessions with their
assigned role and risk class and is distinct from the 393 panel annotations.

```{topic} Related tutorials:

- {doc}`/vignettes/building_a_reference` — fetching the 393-virus panel or building a custom combined host + virus index
- {doc}`/vignettes/herpes_ebv_latency_and_siblings` — catalog roles, sibling groups, and EBV-1/EBV-2 disambiguation
```

---

## When you need this panel

Populate the cached panel (`viralscan data fetch`) when using ViralScan's
curated viral annotations, helper utilities that expect the cache, or a
prebuilt index without `<index>.build_manifest.json` (in which case
quantification reads the viral gene list from the cache). The cache is
unnecessary in three workflows:

- the index contains a build manifest (true for every index built with
  `viralscan build ref`),
- every run supplies custom annotations via `--reference --gtf ...`, or
- runs retrieve reference sequences on demand with `--ncbi-accession`.

Download and inspect the default cache directory:

```bash
viralscan data fetch
ls ~/.cache/viralscan/data/
```

Use a different cache root when running on a shared filesystem:

```bash
viralscan data fetch --cache-dir /shared/viralscan-cache
```

The GTF files are written to `/shared/viralscan-cache/data/`. Quantification
reads the same cache with either:

```bash
viralscan run --cache-dir /shared/viralscan-cache ...
```

or by setting `VIRALSCAN_CACHE=/shared/viralscan-cache` for both fetch and run
commands.

---

## Included viruses

The panel covers the following virus families and genera (non-exhaustive):

- **Adenoviridae** — Human adenovirus
- **Anelloviridae** — *Alphatorquevirus*, *Betatorquevirus*, *Gammatorquevirus*,
  *Memtorquevirus*, *Samektorquevirus* (Torque teno virus spp.); ~2,000 accessions
  via `viralscan build ref --anellovirus`; 20 RefSeq genomes in the GitHub Release panel
- **Arenaviridae** — Lassa virus, Lymphocytic choriomeningitis virus
- **Bunyaviridae / Hantaviridae** — Hantaan virus, Seoul virus, Bunyamwera virus, La Crosse virus
- **Caliciviridae** — Norwalk virus, Sapporo virus
- **Coronaviridae** — SARS-CoV, MERS-CoV, Human coronavirus 229E / HKU1 / NL63 / OC43
- **Filoviridae** — Ebolavirus, Lake Victoria marburgvirus
- **Flaviviridae** — Dengue virus, Hepatitis C virus, West Nile virus, Yellow fever virus, Zika virus
- **Herpesviridae** — EBV, CMV, HSV-1/2, HHV-6/7/8, VZV
- **Orthomyxoviridae** — Influenza A, B, C
- **Papillomaviridae** — Human papillomavirus (110 of the 393 GTFs)
- **Paramyxoviridae** — Measles virus, Mumps virus, Nipah virus, Hendra virus
- **Parvoviridae** — Human parvovirus B19
- **Picornaviridae** — Poliovirus, Rhinovirus, Coxsackievirus, Echovirus, Enterovirus 68/70
- **Polyomaviridae** — BK polyomavirus, JC polyomavirus, Merkel cell polyomavirus
- **Poxviridae** — Vaccinia virus, Cowpox virus, Monkeypox virus, Variola virus
- **Reoviridae** — Rotavirus A/B/C, Banna virus
- **Rhabdoviridae** — Rabies virus, Australian bat lyssavirus
- **Togaviridae** — Chikungunya virus, Rubella virus, Alphavirus spp.
- **Other** — Hepatitis A/B/D/E, Adeno-associated virus (AAV), and more

---

(host-control)=
## Host control and reference strategies

Host transcripts can generate spurious viral counts through shared k-mers.
ViralScan supports three host-control strategies with distinct trade-offs. For
routine host-aware quantification, use a combined host + virus index with the
default `--multimap-method conservative-em`.

### Combined host + virus index (recommended)

Build a single kallisto index combining the host transcriptome and target viral
accessions:

```bash
viralscan build ref \
  --host human \
  --virus-accessions NC_045512.2 NC_002021.3 \
  --output ref_human_virus/ \
  --ncbi-email you@example.org
```

Because host and viral transcripts compete within one k-mer index, fragments
compatible with both remain visible as host–virus ambiguous molecules rather
than being silently discarded. Ambiguous support is recorded in
`multimap_evidence.tsv` and in the count layers (`counts_host_viral_ambiguous`
and `counts_host_viral_selected`), while the default
`host-conservative-em-cell-af` method assigns mixed host–virus weight solely to
host genes and keeps it out of primary viral counts. The trade-off is that true
viral molecules sharing k-mers with host transcripts are reported as ambiguous
rather than unique.

### STARsolo pre-subtraction (two-step)

Passing `--host-filter starsolo --host-index PATH` aligns reads to the full
host genome before viral quantification and forwards only unmapped fragments to
`kb count`. This step removes genome-wide host reads—including intronic and
intergenic sequences—but irreversibly discards host-homologous and ambiguous
fragments prior to viral quantification. Consequently, the viral-only pass
cannot observe or report host–virus ambiguity, and the called-cell denominator
shifts (motivating `pct_infected_comparable`). Choose this option only when
strict pre-filtering justifies losing ambiguity diagnostics and supplying a
prebuilt STAR genome index with substantial RAM and disk overhead.
Kallisto-based host subtraction is not provided because BUS records lack
original read identifiers; filtering every fragment that shares a host-mapped
CB–UMI could inadvertently remove unrelated viral reads.

### Genome D-list masking

Supplying a full host genome FASTA to `kb ref` as a D-list masks shared k-mers
strictly by **exact match**. It therefore misses even slightly diverged host
sequences—the primary source of host-homologous viral signal.

In three-arm comparisons (no filter versus genome D-list versus
`--host-filter starsolo`) on deep human PBMC libraries, genome D-list masking
retained most poly-G and divergent host-homologous artifacts while yielding the
lowest `p_unique` of the three arms, discarding uniquely placed molecules
without matching STARsolo's removal of divergent host reads.

Prefer `--host-filter starsolo` over genome D-list masking when host
subtraction is required. When `--genome-dlist` is supplied to
`viralscan build ref`, `host_homology_annotations.tsv` records maximum sequence
identity, query coverage, aligned bases, and best host target for each viral
sequence, and the host genome path and SHA-256 digest are recorded in the
manifest.

### Choosing

| Goal | Recommended option |
|---|---|
| Routine host-aware quantification | Combined host + virus index with default `host-conservative-em-cell-af` allocation |
| Conservative removal of genome-wide host reads, accepting irreversible information loss | `--host-filter starsolo` with a prebuilt STAR genome index |
| Unfiltered host-homology measurements for reference auditing | `viralscan build ref --genome-dlist` (interpret as sequence observations, not as host-control performance) |

---

## Papillomaviridae: what the HPV panel supports

Because the HPV entries annotate named open reading frames (ORFs), ViralScan
supports detecting HPV transcript presence and comparing early-region
oncogenes (E6/E7) against late-region capsid genes (L1/L2, associated with
productive infection). However, the panel does **not** support genotype
attribution from L1 or other late-region reads: L1 is the most conserved coding
region across the genus (and the target of pan-HPV PCR primers), so L1 reads
cross-map across genotypes and a genotype label on an L1 count does not provide
independent evidence of that type. Low-level counts on an off-type HPV
similarly reflect cross-mapping or the library noise floor rather than
coinfection. Although E6 and E7 are more type-divergent, cross-mapped counts
remain model allocations rather than unambiguous transcript measurements.
Finally, because this assay measures RNA transcripts, a transcriptionally
silent integrated HPV genome is undetectable rather than demonstrably absent.

---

## Known limitations

- **HSV-1 latency-associated transcript (LAT).** HSV-1 LAT is modeled as the
  two-exon 6,391 nt transcript (660 nt + 5,731 nt). Because the stable major
  LAT intron is not polyadenylated, sensitivity to latent HSV-1 in
  poly(A)-selected 3′ or 5′ 10x libraries has not been established in either
  direction; `panel_completeness` for HSV-1 remains `partial`.
- **`kmer_twin_of` exclusions.** Candidates excluded as
  `kmer_twin_of:<panel id>` (fewer than 5% of their 31-mers fall outside the
  panel) are filtered using a genomic redundancy heuristic. This does not prove
  transcriptomic equivalence, because a small divergent region could dominate
  captured RNA. Additions made only to `virus_catalog.tsv` do not alter the
  sensitivity of the shipped index.
- **Blank `risk_class`.** An empty `risk_class` in the virus identity table
  indicates an unassessed risk class, not "no risk" (see
  `docs/output_reference.md`).

---

## Adding custom references

Supplement the cached panel with custom annotation files by passing `--gtf`
(comma-separated) alongside `--reference`:

```bash
viralscan run --reference \
  --fasta custom_virus.fasta \
  --gtf   custom_virus.gtf \
  -o output/ --strand auto \
  --r1 R1.fastq.gz --r2 R2.fastq.gz
```

Alternatively, pass `--ncbi-accession` (comma-separated for multiple entries)
to fetch and index any RefSeq nucleotide accession on demand:

```bash
viralscan run --ncbi-accession NC_002021.3 -o output/ --strand auto \
  --r1 R1.fastq.gz --r2 R2.fastq.gz --ncbi-email you@example.org
```

NCBI requires a contact email whenever sequences are downloaded; supply
`--ncbi-email` or set `NCBI_EMAIL`. Accessions already cached under
`~/.cache/viralscan/ncbi/` are reused locally without contacting NCBI.

For competitive host-aware mapping, build a combined index with
`viralscan build ref` containing both the host transcriptome and target viral
accessions. Under the default `--multimap-method conservative-em`, mixed
host–virus signal is excluded from primary viral counts:

```bash
viralscan build ref \
  --host human \
  --virus-accessions NC_045512.2 NC_002021.3 \
  --output ref_human_virus/ \
  --ncbi-email you@example.org
```

---

## GTF format

Panel GTF files follow the RefSeq GTF structure:

```
NC_001477.1  RefSeq  gene  1  10735  .  +  .  gene_id "DENV_DV1_gp1"; ...
```

During quantification, `detection.py` maps the `gene_id` prefix (for example,
`DENV`) to a human-readable virus name using `VIRUS_NAME_MAP` in
`constants.py`.

Anellovirus GTFs generated by `viralscan build ref --anellovirus` assign
accession-based `gene_id` values (such as `NC_002076.2_gene1`), which resolve
to genus labels through the bundled `anellovirus_accessions.tsv` and
`merged_name_map()`.

Custom GTFs should use stable, descriptive `gene_id` prefixes. If a prefix is
absent from `VIRUS_NAME_MAP`, ViralScan reports the raw prefix rather than a
curated virus name.

---

(anellovirus-reference)=
## Optional: extended Anelloviridae reference

The general 393-virus panel is sufficient for routine runs; use the extended
reference below only when dedicated anellovirus screening is required.

Anelloviridae coverage in the GitHub Release panel is intentionally minimal
(20 RefSeq genomes). ViralScan also supports building a **~2,000-accession
Anelloviridae reference** derived from complete human anellovirus genomes in
NCBI GenBank and reconciled with the accession list from the Clareau lab's
[clareaulab/human\_anellovirus\_pangenome](https://github.com/clareaulab/human_anellovirus_pangenome)
repository (formerly `anellovirus_reference`; commit `3ed77e1`, 2026-09-18).
That repository clusters complete human Anelloviridae genomes from NCBI
(taxon 687329, 3,545 genomes) into 2,023 representatives spanning the current
genera (*Alpha-*, *Beta-*, *Gamma-*, *Mem-*, *Samektorquevirus*, …); 2,020 of
these accessions appear in ViralScan's table. ViralScan fetches the raw GenBank
sequences and CDS annotations directly from NCBI rather than redistributing the
upstream FASTA or GTF, because the upstream FASTA is pre-masked, its GTF
defines only one whole-genome feature per genome, and the repository publishes
no license.

### Building the anellovirus reference

```bash
viralscan build ref --reference-panel anellovirus \
    --output anellovirus_ref/ \
    --ncbi-email you@example.org
```

This command reuses the cached anellovirus FASTA when available or downloads
the packaged accession list from NCBI (cached under `~/.cache/viralscan/ncbi/`).
It hard-masks low-complexity regions with `dustmasker` (windows 64 and 30,
level 30), masks any residual low-complexity k-mer windows, emits GTF features
from the packaged CDS/exon catalog where available (assigning a whole-genome
placeholder `{accession}_geneN` to unannotated genomes), and runs `kb ref`
unless `--no-kb-ref` is passed.

Both native reference builders share the same masking gate, GTF emission logic,
and index receipt format. `reference_manifest.json` logs `source_adapters`
(`ensembl_cdna`, `ncbi_genbank`, or `local_fasta`) and records whether genome
D-list masking was applied (`build_receipt.genome_dlist_applied`). These
provenance receipts document build inputs only and do not establish analytical
performance or third-party license clearance.

| Flag | Effect |
|------|--------|
| `--no-mask` | Skip `dustmasker` hard-masking of viral sequences across all build paths; the k-mer gate then permits a small number of low-complexity k-mers rather than none |
| `--no-kb-ref` | Skip `kb ref` and emit only the FASTA and GTF files |
| `--ncbi-api-key KEY` | Supply an NCBI API key to increase download throughput |
| `--cache-dir PATH` | Override the NCBI download cache root (default `~/.cache/viralscan/`) |

### Prerequisites

| Tool | Version | Purpose |
|------|---------|---------|
| `dustmasker` | any (NCBI BLAST+) | Hard-masking of low-complexity regions |
| `kb` (kb-python) | ≥ 0.27 | kallisto index construction |

Missing dependencies halt the requested masking or indexing step; pass
`--no-mask` or `--no-kb-ref` to omit those stages. Install `dustmasker` via
conda:

```bash
conda install -c bioconda blast
```

### Virus naming

Detected genes (for example, `NC_002076.2_gene1`) resolve to genus-level labels
(*Alphatorquevirus*, *Betatorquevirus*, *Gammatorquevirus*, …) through
`anellovirus_accessions.tsv` and `merged_name_map()`. Legacy `TTV`-prefix
`gene_id` entries from the GitHub Release panel continue to resolve cleanly.

### Citation / provenance

The accession list derives from
[clareaulab/human\_anellovirus\_pangenome](https://github.com/clareaulab/human_anellovirus_pangenome)
at commit `3ed77e1`. Because that repository publishes no license, preprint, or
DOI, cite the repository URL and commit hash and note that ViralScan stores
only accession identifiers and redistributes none of its sequences or
annotations.

---

## Translated protein index (exploratory)

`viralscan build translated-index` builds a kallisto translated-search index
from the panel's annotated viral proteins (`scripts/prepare_viral_proteins.py`,
GenBank CDS translations) together with the PalmDB RdRP collection (Edgar et
al. 2022; CC0; downloaded from the kallisto tutorial with a pinned SHA-256
checksum), following Luebbert et al. 2025. Host transcripts are masked with a
nucleotide D-list; the builder rejects `kallisto` versions below 0.51.1 because
earlier releases do not translate D-list sequences.
`viralscan discover translated` searches reads from a completed run across all
six reading frames and summarizes UMI counts per virus and protein across both
all barcodes and called cells. This arm is exploratory: it never modifies
`detected` flags or evidence tiers, its thresholds are uncalibrated, and any
protein-level candidate requires read-level verification before reporting.

---

## Maintenance, integrity, and third-party licences

- **Immutable frozen references:** Never edit a built reference directory in
  place; reference integrity is verified against SHA-256 checksums stored in
  `reference_manifest.json` and `<index>.build_manifest.json`.
- **Integrity checks:** `viralscan build ref` checks for missing accessions,
  duplicate identifiers or sequences, and near-duplicate records on either
  strand (logging a warning when near-duplicates are detected).
- **Third-party licenses (Status: reviewed):** External sequence and annotation
  resources are downloaded at build or fetch time under their upstream terms and
  are not redistributed inside the Python wheel:
  - `NCBI nuccore`: NCBI places no restrictions on GenBank/RefSeq data;
    per-record redistribution is not independently cleared.
  - `Ensembl cDNA`: Ensembl data are freely available under the EMBL-EBI terms
    of use; cite the Ensembl release used.
  - `local_input`: User-supplied FASTA and GTF files; license compliance
    remains the user's responsibility.

---

## Cache location

By default, `viralscan data fetch` unpacks the panel into
`~/.cache/viralscan/data/`. To use an alternative root, set `VIRALSCAN_CACHE`
or pass `viralscan data fetch --cache-dir PATH`, and supply the same
`--cache-dir PATH` or `VIRALSCAN_CACHE` value during quantification.
