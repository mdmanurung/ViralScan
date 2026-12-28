# Benchmarks & Public Data Showcase

This page reports **measured runtime/memory benchmarks** and **descriptive real-public-data showcase runs**
across single-cell RNA-seq (`viralscan run`) and bulk RNA-seq (`viralscan bulk`), spanning multiple viral
Baltimore classes (dsDNA Herpesviridae and Papillomaviridae, negative-sense ssRNA Filoviridae, segmented
negative-sense RNA Orthomyxoviridae, and positive-sense ssRNA Coronaviridae) and sequencing chemistries
(10x 3′ v2/v3, 10x 5′ v1/v2, Drop-seq/Seq-Well, and paired/single-end bulk RNA-seq).

> **Validation status:** These runs illustrate real-world runtime, memory, and output behavior on public
> libraries. They are **descriptive**, not a validated benchmark of sensitivity or specificity, and make no
> superiority claim over comparator tools. The planted-truth validation (gate G5) remains open and
> `defaults_status` in `run_manifest.json` stays `provisional`; see [Scope and limits](scope.md).

---

## Runtime and Peak-Memory Benchmarks

All rows below come from direct measured executions (never interpolated). The `1.0.0rc1` rows ran
sequentially on a single Linux x86-64 node under `/usr/bin/time -v` against the 393-virus + human Ensembl
116 combined index (`472,481` targets, `506 MB` index, `kallisto 0.52.0`).

| Workload | Command / modality | Input & depth | Cores | Wall time | Peak RSS | Build / commit |
|---|---|---|---:|---:|---:|---|
| Combined reference build | `viralscan build ref` | Human Ensembl 116 + 393 viral GTFs | 8 | 9 h 50 min | 45.8 GiB | `552df863` |
| Bundled synthetic self-check | `viralscan demo` | Synthetic FASTQs + `kb ref` + 16/16 SHA-256 digests | 4 | 2 min 26 sec | 4.00 GiB | `1.0.0rc1` (`c9dfe102`) |
| Bulk quant only (paired-end) | `viralscan bulk` | Influenza A `SRR25779462` (1.0 M pairs) | 8 | 1 min 02 sec | 2.58 GiB | `1.0.0rc1` (`c9dfe102`) |
| Bulk multi-sample + competitive evidence | `viralscan bulk --samplesheet --evidence` | Influenza A `SRR25779462` + mock `SRR25779450` (2 × 1.0 M pairs) + `minimap2` vs GRCh38 cDNA | 8 | 2 min 43 sec | 6.77 GiB | `1.0.0rc1` (`c9dfe102`) |
| scRNA Drop-seq / Seq-Well (1 M pairs) | `viralscan run` | Ebolavirus `SRR12698509` (1.0 M pairs, EmptyDrops) | 8 | 3 min 08 sec | 4.01 GiB | `1.0.0rc1` (`c9dfe102`) |
| scRNA 10x 5′ v2 (1 M pairs) | `viralscan run` | BALF `SRR11181955` (1.0 M pairs, `--strand reverse`, EmptyDrops) | 8 | 3 min 20 sec | 4.02 GiB | `1.0.0rc1` (`c9dfe102`) |
| scRNA 10x 3′ v2 (full library) | `viralscan run --kb-params auto` | EBV LCL `SRR12682296` (68.4 M BUS records, 2,720 called cells) | 8 | 1 h 00 min | 10.5 GiB | `552df863` |

### Read-filter multi-core scaling (`--read-filter artefact`)

Measured on 1.0 M EBV read pairs (5 paired repeats per worker count on one 16-core Linux node,
decompressed outputs byte-identical across core counts):

| Cores (`--cores`) | 1 | 4 | 6 | 16 |
|---|---:|---:|---:|---:|
| Median wall time (`--read-filter artefact`) | 67.0 s | 17.4 s | 13.3 s | 9.0 s |

---

## Real Public Data Showcase

### Single-cell RNA-seq (`viralscan run`)

All runs used ViralScan's combined host + virus index (`--multimap-method conservative-em`, default
`--infected-min-molecules` `2.0`, EmptyDrops called cells on the host transcriptome only) and passed
`viralscan check run`.

| Dataset (SRA / GEO) | Viral class & chemistry | Input pairs | Primary viral detection | Molecules (unique) | Called-cell rate (`infected_called_cells` / `n_called_cells`) | Key diagnostic / arm takeaway |
|---|---|---:|---|---:|---:|---|
| EBV LCL (`SRR12682296`) | dsDNA Herpesviridae · 10x 3′ v2 | 17.5 M | Epstein-Barr virus (`detected=True`) | 659,666 (307,334) | 2,281 / 2,867 (79.6%) | Complete gene programmes: 673 latent, 186 reactivating, 71 productive, 133 mixed; sibling EBV-2 separated by `conservative-em` |
| HHV-6B CAR-T (`SRR20710641`) | dsDNA Herpesviridae · 10x 5′ v1 | 48.7 M | Human herpesvirus 6b (`detected=True`) | 3,069 (3,051) | 5 / 348 (1.44%) | Rare super-expressor cells; competitive evidence `host_homology` 0.06% (499/500 BLAST hits) |
| KSHV latent (`SRR17180398`, GSE190558) | dsDNA Herpesviridae · 10x 3′ | 8.1 M | Human herpesvirus 8 (`detected=True`) | 15,573 (15,573) | 1,865 / 5,361 (34.8%) | Latent programme dominant (61 latent, 13 reactivating, 2 productive, 0 mixed); 0.0% host-dominated evidence |
| KSHV lytic (`SRR17180394`, GSE190558) | dsDNA Herpesviridae · 10x 3′ | 20.7 M | Human herpesvirus 8 (`detected=True`) | 6,307,960 (6,307,960) | 7,288 / 7,297 (99.9%) | Productive programme dominant (3,676 productive, 85 latent, **0 mixed** under `--program-mixed-veto betabinomial`) |
| Ebolavirus (`SRR12698509`) | −ssRNA Filoviridae · Drop-seq / Seq-Well | 1.0 M | Ebolavirus (`detected=True`) | 1,990 (1,990) | 22 / 314 (7.01%) | **100% unique** (`host_viral_ambig_fraction = 0.0`), **7/7 genes** expressed (`GP` 758, `NP` 455, `VP35` 236, `VP40` 226, `VP30` 125, `VP24` 120, `L` 70); comparable rate 15 / 114 (13.2%) vs all-barcode 0.29% |
| Cervical HPV16 (`SRR13927092`) | dsDNA Papillomaviridae · 10x 3′ v3 | 1.0 M | Human papillomavirus 16 (`detected=False`, subthreshold) | 63 (63) | 0 / 122 (0.0%; 6 subthreshold called) | Illustrates low-depth subthreshold reporting: 63 unique HPV16 molecules (`accession_breadth = 0.375`), 0 clearing the 2-molecule called-cell gate at 1 M subsample depth |
| COVID-19 BALF (`SRR11181955`, GSE145926) | +ssRNA Coronaviridae · 10x 5′ v2 | 1.0 M | None detected (`0` viral rows) | 0 | 0 / 1,603 (0.0%) | Strand-pilot showcase: `viralscan check chemistry` recovers **22×** pseudoalignment (`forward` 2.7% → `reverse` 60.6%, `unstranded` 62.8%) |
| Uninfected PBMC (`neg_pbmc`) | Negative control · 10x 3′ | 8.3 M | None detected (`0` detected) | 0 detected (1 ambient rejected) | 0 / 1,205 (0.0%) | Single ambient molecule kept in `background_molecules` and rejected by the called-cell gate |

### Bulk RNA-seq (`viralscan bulk`)

All bulk runs executed on `1.0.0rc1` (`c9dfe102`) against the same 393-virus + human combined index,
reusing `VirusIdentityTable`, fragment-level Poisson `lod95_rpm`, and zero-copy competitive `minimap2`
`--evidence` against GRCh38 cDNA. Every run passed `viralscan check run`.

| Dataset (SRA) | Viral class & layout | Input reads | Primary viral detection | `est_counts` | `tpm` | `rpm` | Genes expressed | `lod95_rpm` | Competitive `minimap2` `--evidence` |
|---|---|---:|---|---:|---:|---:|---:|---:|---|
| Influenza A NHBE (`SRR25779462`) | Segmented −ssRNA Orthomyxoviridae · paired-end | 1.0 M pairs | Influenza A virus (`detected=True`) | 2,325.0 | 9,085.5 | 6,105.0 | 9 / 12 (7 segments) | 7.87 | `supported`: **2,962** virus-best / **0** host-best / **0** tie (100%), breadth 36.2%, mean depth 48.1× |
| Influenza A NHBE (`SRR25779462`, R1) | Segmented −ssRNA Orthomyxoviridae · `--single` | 1.0 M reads | Influenza A virus (`detected=True`) | 1,551.0 | 6,366.8 | 4,108.7 | 8 / 12 | 7.94 | Not run (`--single` quantification check) |
| Matched uninfected NHBE mock (`SRR25779450`) | Negative control · paired-end | 1.0 M pairs | None detected (`0` detected) | 0 detected (two 1.0-count background rows rejected) | — | — | — | 7.87 | Not run (no detected viruses) |

`viralscan check chemistry` automatically identifies both `SRR25779462` and `SRR25779450` as bulk
libraries (no cell barcodes) and directs users to `viralscan bulk`.

---

## Reproducing the Showcase Commands

### Multi-sample bulk RNA-seq with competitive read evidence

```bash
# Check chemistry first (identifies bulk libraries automatically)
viralscan check chemistry --r1 sample_R1.fastq.gz --r2 sample_R2.fastq.gz

# Quantify paired-end bulk RNA-seq with competitive minimap2 read evidence
viralscan bulk \
  -i ref_human_virus/index.idx \
  -t ref_human_virus/t2g.txt \
  --r1 sample_R1.fastq.gz \
  --r2 sample_R2.fastq.gz \
  --cores 8 \
  --evidence \
  --viral-fasta ref_human_virus/viral.fa \
  --host-fasta GRCh38.fa \
  -o bulk_out/

viralscan check run --run-dir bulk_out/
```

### Non-herpesvirus scRNA-seq (Drop-seq / Seq-Well and 10x 5′)

```bash
# Drop-seq / Seq-Well (e.g. Ebolavirus SRR12698509)
viralscan run \
  -i ref_human_virus/index.idx \
  -t ref_human_virus/t2g.txt \
  --r1 sample_R1.fastq.gz \
  --r2 sample_R2.fastq.gz \
  -x dropseq --strand unstranded \
  --cores 8 \
  -o ebola_out/

# 10x 5' library (e.g. BALF SRR11181955; always pass --strand reverse or --kb-params auto)
viralscan run \
  -i ref_human_virus/index.idx \
  -t ref_human_virus/t2g.txt \
  --r1 sample_R1.fastq.gz \
  --r2 sample_R2.fastq.gz \
  -x 10xv2 --strand reverse \
  --cores 8 \
  -o balf_out/
```

For interactive worked plots on these public datasets, see the Tier-D notebooks in
[Examples](vignettes/README.md), including the
[Bulk RNA-seq & non-herpesvirus showcase](vignettes/bulk_rnaseq_and_nonherpes_showcase.ipynb)
and the four herpesvirus case studies (EBV, HHV-6B, KSHV, and HSV-1).
