# Benchmarks & Public Data Showcase

This page summarizes **measured runtime and peak-memory benchmarks**, **16
full-depth public-dataset showcase runs** (`1.81 B` read pairs in total), and
an **8-suite empirical default calibration** for ViralScan `1.0.0rc1`. The
public showcase spans single-cell RNA-seq (`viralscan run`) and experimental
bulk RNA-seq (`viralscan bulk`) across six viral families (dsDNA
*Herpesviridae*, *Papillomaviridae*, and *Polyomaviridae*; negative-sense
ssRNA *Filoviridae*; segmented negative-sense RNA *Orthomyxoviridae*; and
positive-sense ssRNA *Coronaviridae*) and five sequencing chemistries
(10x 3′ v2/v3, 10x 5′ v1/v2, Drop-seq/Seq-Well, paired-end bulk, and
single-end bulk).

:::{note}
**Validation status:** These runs document empirical runtime, memory use, and
quantification outputs on public libraries. They are **descriptive**—not a
validated benchmark of analytical sensitivity or specificity—and make no
superiority claim over comparator tools. Planted-truth validation remains
ongoing, and `defaults_status` in `run_manifest.json` remains `provisional`;
see [Scope and limits](scope.md).
:::

```{topic} Related tutorials:

- {doc}`/vignettes/bulk_rnaseq_and_nonherpes_showcase` — bulk Influenza A (`viralscan bulk --evidence`) and Drop-seq Ebolavirus walkthrough
- {doc}`/tutorials/herpesviruses` — full EBV, HHV-6B, KSHV, and HSV-1 public-cohort notebooks
```

---

## Runtime and Peak-Memory Benchmarks

All `1.0.0rc1` benchmarks below ran against the unified **393-virus + human
Ensembl 116** combined kallisto index (`472,481` targets, `506 MB` index,
`kallisto 0.52.0`) on a single Linux x86-64 node measured directly with
`/usr/bin/time -v` (no values interpolated). Every run passed
`viralscan check run` (`ok: true`, `0` issues).

| Workload | Command / modality | Input & full depth | Cores | Wall time | Peak RSS |
|---|---|---|---:|---:|---:|
| Combined reference build | `viralscan build ref` | Human Ensembl 116 + 393 viral GTFs (commit `552df863`, prior to index-build speed optimization; re-benchmarking pending) | 8 | 9 h 50 min | 45.8 GiB |
| Bundled synthetic self-check | `viralscan demo` | Synthetic FASTQs + `kb ref` + 16/16 SHA-256 digests | 4 | 2 min 26 sec | 4.00 GiB |
| Bulk multi-sample + `--evidence` | `viralscan bulk --samplesheet --evidence` | SARS-CoV-2 `SRR11550043` (15.7 M) + mock `SRR11550035` (13.1 M) + `minimap2` | 8 | 19 min 18 sec | 14.35 GiB |
| Bulk multi-sample + `--evidence` | `viralscan bulk --samplesheet --evidence` | Influenza A `SRR25779462` (26.7 M) + mock `SRR25779471` (25.6 M) + `minimap2` | 8 | 23 min 54 sec | 6.72 GiB |
| Deep paired-end bulk + `--evidence` | `viralscan bulk --evidence` | Deep 101 bp PE cDNA `SRR12287753` (138.0 M pairs) + `minimap2` | 8 | 46 min 31 sec | 7.06 GiB |
| scRNA 10x 3′ v3 negative control | `viralscan run` | PBMC 1k v3 (66.6 M pairs, 1,183 called cells) | 8 | 24 min 15 sec | 4.04 GiB |
| scRNA 10x 5′ v1 | `viralscan run` | HHV-6B CAR-T `SRR20710641` (115.5 M pairs, `--strand reverse`, 5,270 cells) | 8 | 25 min 50 sec | 4.04 GiB |
| scRNA Drop-seq mock | `viralscan run` | Calu-3 mock `SRR11550068` (56.6 M pairs, 973 called cells) | 8 | 28 min 41 sec | 8.71 GiB |
| scRNA 10x 3′ v3 | `viralscan run` | KSHV latent `SRR17180398` (46.3 M pairs, 4,925 called cells) | 8 | 46 min 37 sec | 7.44 GiB |
| scRNA Drop-seq | `viralscan run` | HSV-1 `SRR8315713` (99.9 M pairs, 3,996 called cells) | 8 | 54 min 05 sec | 6.92 GiB |
| scRNA Drop-seq | `viralscan run` | SARS-CoV-2 Calu-3 `SRR11550081` (101.9 M pairs, 1,867 called cells) | 8 | 54 min 15 sec | 14.48 GiB |
| scRNA 10x 3′ v2 | `viralscan run` | EBV LCL `SRR12682296` (127.0 M pairs, 2,662 called cells) | 8 | 1 h 04 min | 10.78 GiB |
| scRNA 10x 3′ v3 (high viral load) | `viralscan run` | KSHV lytic `SRR17180394` (72.4 M pairs, 6,720 called cells, 6.34 M viral mol) | 8 | 1 h 12 min | 13.79 GiB |
| scRNA Drop-seq / Seq-Well | `viralscan run` | Ebolavirus `SRR12698509` (273.9 M pairs, 2,402 called cells) | 8 | 1 h 29 min | 23.51 GiB |
| scRNA 10x 3′ v2 dual coinfection | `viralscan run` | BC-1 PEL `SRR12287751` (325.0 M pairs, 3,229 called cells) | 8 | 2 h 16 min | 24.07 GiB |
| scRNA 10x 3′ v3 (deep tumor) | `viralscan run` | Cervical HPV16 `SRR13927092` (310.5 M pairs, 13,896 called cells) | 8 | 2 h 24 min | 11.01 GiB |

### Read-filter multi-core scaling (`--read-filter artefact`)

Measured on 1.0 M EBV read pairs (5 paired replicates per worker count on one
16-core Linux node; decompressed outputs were byte-identical across core
counts):

| Cores (`--cores`) | 1 | 4 | 6 | 16 |
|---|---:|---:|---:|---:|
| Median wall time (`--read-filter artefact`) | 67.0 s | 17.4 s | 13.3 s | 9.0 s |

---

## Real Public Data Showcase (16 Full-Depth Libraries)

### Single-cell RNA-seq (`viralscan run`, 11 full-depth cohorts)

All 11 cohorts ran at full sequencing depth against the unified 393-virus + Ensembl 116 combined
index (`--multimap-method conservative-em`, `--infected-min-molecules` `2.0`, EmptyDrops called
cells on the host transcriptome only) and passed `viralscan check run`.

| Dataset (SRA / GEO) | Viral class & chemistry | Full input pairs (pseudo %) | Primary viral detection | Molecules (unique) | Called-cell rate (`infected_called_cells` / `n_called_cells`) | Key biological & diagnostic takeaway |
|---|---|---:|---|---:|---:|---|
| BC-1 PEL (`SRR12287751`) | Dual dsDNA *Herpesviridae* · 10x 3′ v2 (28 bp R1, 94.9% on-list) | 325.0 M (81.3%) | **HHV-8 (KSHV)** + **EBV** dual coinfection (`detected=True` for both) | HHV-8: 421,428 (100%); EBV: 1,139 (1,071) | HHV-8: 3,120 / 3,229 (96.6%); EBV: 186 / 3,229 (5.8%) | **True biological coinfection:** **186 / 186 (100.0%)** EBV+ called cells are simultaneously KSHV+ (`82/98` KSHV genes, `15/96` EBV genes); sibling EBV-2 flagged (`possible_em_bleed`, 214:1) |
| Cervical HPV16 (`SRR13927092`) | dsDNA *Papillomaviridae* · 10x 3′ v3 | 310.5 M (52.8%) | Human papillomavirus 16 (`detected=True`) | 15,917 (15,917) | 2,949 / 13,896 (21.2%) | **100% unique**, `3/8` integrated oncogenes (`gp3` 10,465, `E7` 4,589, `E6` 863; `L1`/`L2` = 0), `ambient_assessment = soup_rejected_rho1`, **0 false positives** (10 background rows rejected) |
| Ebolavirus (`SRR12698509`) | −ssRNA *Filoviridae* · Drop-seq / Seq-Well (*M. mulatta* PBMC vs human+virus index) | 273.9 M (27.5%) | Ebolavirus (`detected=True`) | 72,225 (72,225) | 428 / 2,402 (17.8%) | **100% unique**, **all 7/7 genes** expressed (`GP` 25,635, `NP` 15,701, `VP35` 9,152, `VP40` 9,147, `VP30` 5,215, `VP24` 5,059, `L` 2,316), comparable 390 / 2,070 (18.8%), **0 false positives** |
| EBV LCL (`SRR12682296`) | dsDNA *Herpesviridae* · 10x 3′ v2 | 127.0 M (71.3%) | Epstein-Barr virus (`detected=True`) | 864,091 (474,242) | 2,286 / 2,662 (85.9%) | `94/96` genes; complete programs (`449` latent, `85` productive, `7` reactivating, `152` mixed); sibling EBV-2 flagged (`possible_em_bleed`, 352:1) |
| HHV-6B CAR-T (`SRR20710641`) | dsDNA *Herpesviridae* · 10x 5′ v1 (`--strand reverse`) | 115.5 M (45.8%) | Human herpesvirus 6b (`detected=True`) | 3,211 (3,195) | 25 / 5,270 (0.47%) | Rare reactivation super-expressors (`49/97` genes, 4 productive); 1-cell sibling HHV-6A flagged (`possible_em_bleed`, 290:1) |
| SARS-CoV-2 Calu-3 (`SRR11550081`) | +ssRNA *Coronaviridae* · Drop-seq | 101.9 M (32.4%) | SARS coronavirus 2 (`detected=True`) | 1,555,840 (1,552,835) | 1,860 / 1,867 (99.6%) | **All 12/12 genes**, `99.8%` unique, comparable 1,835 / 1,835 (100.0%); sibling SARS-CoV-1 rejected (`0` called cells) |
| HSV-1 (`SRR8315713`) | dsDNA *Herpesviridae* · Drop-seq | 99.9 M (63.1%) | Human herpesvirus 1 (`detected=True`) | 33,853 (33,809) | 425 / 3,996 (10.6%) | `75/76` genes, `99.9%` unique (`10` unique / `114` allocated productive; `LAT` polyA caveat); 1-cell sibling `Macacine alphaherpesvirus 1` (`1/3,996`) |
| KSHV lytic (`SRR17180394`, GSE190558) | dsDNA *Herpesviridae* · 10x 3′ v3 | 72.4 M (55.1%) | Human herpesvirus 8 (`detected=True`) | 6,342,812 (6,342,812) | 6,703 / 6,720 (99.7%) | `88/98` genes; under shipped `betabinomial` veto: **2,835 productive, 18 mixed** (`-96%` spurious mixed vs 448 under `any`), 2,793 latent; SV40 vector (`79,956`) auto-tagged `role=contaminant` |
| KSHV latent (`SRR17180398`, GSE190558) | dsDNA *Herpesviridae* · 10x 3′ v3 | 46.3 M (52.0%) | Human herpesvirus 8 (`detected=True`) | 15,906 (15,906) | 1,812 / 4,925 (36.8%) | `44/98` genes; **1,679 latent, 7 reactivating, 0 productive, 0 mixed**; SV40 vector (`Betapolyomavirus macacae`, `1,182`) auto-tagged `role=contaminant` |
| Calu-3 mock (`SRR11550068`) | Co-sequenced mock · Drop-seq | 56.6 M (34.0%) | SARS-CoV-2 index hopping (`0.22%` of infected load) | 3,487 (3,481) | 6 / 973 (0.62%) | Patterned-flow-cell (NovaSeq 6000) cross-sample index hopping: 446× lower than `SRR11550081`, 92.8% ambient, `ambient_assessment = soup_sufficient`; all other 392 viruses = `0` |
| Uninfected PBMC (`pbmc_1k_v3`) | Clean negative control · 10x 3′ v3 | 66.6 M (49.0%) | **None detected (`0` detected)** | 0 detected (4 single-molecule hits rejected) | 0 / 1,183 (0.0%) | Clean negative: all 4 subthreshold background molecules rejected by the called-cell gate |

*Strand-pilot check (`SRR11181955`, COVID-19 BALF 10x 5′ v2, 1.0 M pairs):*
`viralscan check chemistry` illustrates why 10x 5′ libraries require
`--strand reverse` or `--kb-params auto`, recovering a **22×** increase in
pseudoalignment rate (`forward` 2.7% → `reverse` 60.6%, `unstranded` 62.8%;
`0` viral rows, `0 / 1,603` cells).

### Bulk RNA-seq (`viralscan bulk --evidence`, experimental, 5 full-depth libraries)

`viralscan bulk` is an **experimental arm** (provisional thresholds,
unconstrained kallisto EM, not yet validated on held-out bulk truth cohorts).
All 5 libraries ran at full sequencing depth under `1.0.0rc1` against the same
393-virus + Ensembl 116 combined index with competitive `minimap2` `--evidence`
against GRCh38, and every run passed `viralscan check run`. *(Note: the
`lod95_rpm` values below reflect the 1-fragment Poisson depth floor logged
during the initial `1.0.0rc1` showcase runs; current `viralscan bulk` reports a
gate-consistent Poisson `lod95_rpm` and `lod95_is_floor` and never certifies
viral absence.)*

| Dataset (SRA) | Viral class & layout | Full pairs (pseudo %) | Primary viral detection | `est_counts` | `tpm` | `rpm` | Genes expressed | `lod95_rpm` | Competitive `minimap2` `--evidence` |
|---|---|---:|---|---:|---:|---:|---:|---:|---|
| SARS-CoV-2 Calu-3 (`SRR11550043`) | +ssRNA *Coronaviridae* · paired-end | 15.7 M (72.7%) | SARS coronavirus 2 (`detected=True`) | 7,694,503.8 | 907,253.9 | 676,538.1 | 12 / 12 | 0.263 | `supported`: **8,563,408** virus-best / 3,837 host / 21,928 tie (99.7%), breadth 99.92%, depth 43,221× |
| Influenza A NHBE (`SRR25779462`) | Segmented −ssRNA *Orthomyxoviridae* · paired-end | 26.7 M (38.0%) | Influenza A virus (`detected=True`) | 58,483.0 | 8,732.4 | 5,761.2 | 11 / 12 (all 8 segments) | 0.295 | `supported`: **79,582** virus-best / **0** host / 2 tie (100.0%), breadth 48.6%, depth 1,290× |
| Matched NHBE mock (`SRR25779471`) | Clean negative control · paired-end | 25.6 M (47.9%) | **None detected (`0` detected)** | 0 detected (max background 8.0 rejected) | — | — | — | 0.244 | Not run (no detected viruses) |
| Co-sequenced Calu-3 mock (`SRR11550035`) | HiSeq 4000 index-hopping mock · paired-end | 13.1 M (59.7%) | SARS coronavirus 2 (0.018% cross-sample hopping) | 967.7 | 461.1 | 124.1 | 11 / 12 | 0.384 | `supported`: 1,158 virus / 6 host / 10 tie (98.6%), breadth 92.1%, depth 5.5× (8,000× below `SRR11550043`) |
| Deep PE cDNA (`SRR12287753`) | Deep 101 bp PE cDNA · negative diagnostic | 138.0 M (51.8%) | **Rejected by `--min-rpm` `0.5`** (was 2 low-RPM `host_dominated` rows) | HHV-8: 30.0 (0.42 RPM); CeHV-2: 12.0 (0.17 RPM) | 0.1 / 0.1 | 0.42 / 0.17 | 1/98 & 5/75 | 0.042 | Both flagged **`host_dominated`**: 87.4% & 71.3% host-best, `<0.9%` breadth (illustrating why `--min-rpm` `0.5` is required on libraries exceeding 100 M pairs) |

In a single-end (`--single`) check on Influenza A `SRR25779462` R1 (1.0 M
reads), ViralScan recovers Influenza A virus (`1,551.0` counts, `TPM=6,366.8`,
`RPM=4,108.7`, `8/12` genes). `viralscan check chemistry` automatically
identifies bulk paired-end libraries (including GEO-mislabeled 101 bp PE
`SRR12287753`) as lacking cell barcodes and directs users to `viralscan bulk`.

---

## Public Dataset Provenance & Citations

Every public library above is drawn from an independent public repository (NCBI SRA / GEO or
10x Genomics). Exact BioProject, GEO Series/Sample, platform, and primary literature citations
verified against ENA and NCBI Entrez:

| Run / dataset | BioProject & GEO | Biological system & platform | Primary publication |
|---|---|---|---|
| `SRR12287751` (scRNA), `SRR12287753` (101 bp PE cDNA) | `PRJNA647855` / `GSE154900` (`GSM4682311`, `GSM4682312`) | BC-1 primary effusion lymphoma (KSHV + EBV coinfection); Illumina NovaSeq 6000 (`SRR12287753` deposited on SRA as 101 bp PE reads without a 28 bp barcode R1) | Rondeau NC et al. (2020) *Microbiol Resour Announc* `doi:10.1128/MRA.00851-20` (PMID:33154001) |
| `SRR13927092` | `PRJNA713334` / `GSE168652` (`GSM5155196`) | Human cervical cancer tissue (HPV16+); 10x 3′ v3, Illumina NovaSeq 6000 | Li C et al. (2021) *Mol Ther Nucleic Acids* `doi:10.1016/j.omtn.2021.03.017` (PMID:33996252) |
| `SRR12698509` | `PRJNA665230` / `GSE158440` (`GSM4800315`) | Ex vivo *Macaca mulatta* PBMC infected with Ebola virus (mapped against human + virus index); Seq-Well / Drop-seq, Illumina NovaSeq 6000 | Kotliar D et al. (2020) *Cell* `doi:10.1016/j.cell.2020.10.002` (PMID:33159858) |
| `SRR12682296` | `PRJNA664714` / `GSE158275` (`GSM4796271`) | EBV B95-8 lymphoblastoid cell line (`LCL_777_B958`); 10x 3′ v2, Illumina HiSeq 4000 | SoRelle ED et al. (2021) *eLife* `doi:10.7554/eLife.62586` (PMID:33501914) |
| `SRR20710641` | `PRJNA863599` / `GSE210063` (`GSM6416035`) | Human CAR-T cells with latent HHV-6B reactivation (`D98-Day19-TCRs`); 10x 5′ v1, Illumina NovaSeq 6000 | Lareau CA et al. (2023) *Nature* `doi:10.1038/s41586-023-06704-2` (PMID:37938768) |
| `SRR11550081`, `SRR11550068` (scRNA); `SRR11550043`, `SRR11550035` (bulk) | `PRJNA625518` / `GSE148729` (`GSM4477994`, `GSM4477984`, `GSM4477960`, `GSM4477952`) | Human Calu-3 cells, SARS-CoV-2 infected and mock controls; Drop-seq on Illumina NovaSeq 6000 (scRNA) and total RNA-seq on Illumina HiSeq 4000 (bulk) | Wyler E et al. (2021) *iScience* `doi:10.1016/j.isci.2021.102151` (PMID:33585804) |
| `SRR8315713` | `PRJNA509906` / `GSE123782` (`GSM3511326`) | Primary human dermal fibroblasts (NHDF), HSV-1 synchronous 5 hpi; Drop-seq, Illumina NextSeq 500 | Wyler E et al. (2019) *Nat Commun* `doi:10.1038/s41467-019-12894-z` (PMID:31653857) |
| `SRR17180394`, `SRR17180398` | `PRJNA787544` / `GSE190558` (`GSM5725696`, `GSM5725695`) | KSHV-infected iSLK.219 cells (lytic vs latent); 10x 3′ v3, Illumina NextSeq 550 | Tabtieng T et al. (2022) *mBio* `doi:10.1128/mbio.02446-22` (PMID:36255240) |
| `SRR11181955` | `PRJNA608742` / `GSE145926` (`GSM4339770`) | COVID-19 bronchoalveolar lavage fluid (`C142`, strand-pilot check); 10x 5′ v2, BGISEQ-500 | Liao M et al. (2020) *Nat Med* `doi:10.1038/s41591-020-0901-9` (PMID:32398875) |
| `SRR25779462`, `SRR25779471` | `PRJNA1010235` / `GSE263356` | FACS-sorted primary human bronchial epithelial (NHBE) secretory cells, Influenza A (Cal/07/09, 12 hpi) and matched uninfected mock; PE bulk RNA-seq, Illumina NovaSeq 6000 | Roach SN et al. (2024) *Proc Natl Acad Sci U S A* `doi:10.1073/pnas.2320303121` (PMID:39008691) |
| `pbmc_1k_v3` | 10x Genomics public dataset | Healthy donor human PBMCs (negative control); 10x 3′ v3, Illumina NovaSeq 6000 | 10x Genomics ("1k PBMCs from a Healthy Donor (v3 chemistry)", Cell Ranger 3.0.0) |

---

## Empirical Default Calibration (8 Sweeps Across Full-Depth Cohorts)

All major algorithmic defaults were evaluated across the 16 full-depth public
cohorts together with synthetic rare-cell power simulations. Five defaults were
updated where the public cohorts demonstrated measurable improvements in
quantification fidelity, cell retention, or specificity, and the remaining
defaults were retained as consistent with the parameter sweeps (all defaults
remain marked `defaults_status: "provisional"` pending planted-truth
validation):

| Subsystem / parameter | Old → New default | Empirical finding across full-depth public cohorts |
|---|---|---|
| Multimap EM tolerance (`multimap_em_tol`) | `1e-6` → **`1e-4`** | **0.000000 called-cell L1 error** versus `1e-6` on EBV, HSV-1, and HHV-6B while eliminating max-iteration non-convergence warnings and reducing EM wall time by 13–33%. |
| `--min-counts` (UMAP QC) | `1000` → **`500`** | Retains **5.7× more T cells** in low-UMI 10x 5′ CAR-T (`SRR20710641`: 1,354 versus 236 cells; `1000` discarded 95.5%) while retaining 90.9–99.1% of cells in EBV, KSHV, PBMC, and SARS-CoV-2 (`--min-genes` kept at `200`). |
| `--depth-match` (host-response) | off → **enabled** (`--no-depth-match` on `rerun hostresponse` to disable) | Removes depth-only classification signal (`depth_alone_auc_mean` = 0.68–0.79 before matching versus 0.500–0.505 after matching across **5/5 cohorts**) and increases AUC excess over depth alone 2.4–3.2× (+0.28 to +0.40; permuted null 0.46–0.51), whereas unmatched `--label cpm` over-corrects to 0.31–0.44. |
| `gene_program_vetoes.tsv` (KSHV) | `any` → **`betabinomial`** | Reduces viral-load-driven spurious `mixed` calls in lytic KSHV (`SRR17180394`) by **96%** (448 → 18; +430 `productive`) while leaving latent KSHV (`1,679` latent, `0` mixed) and BC-1 PEL (`2,926` latent, `176` mixed) unchanged. |
| `viralscan bulk` `--min-rpm` | *(none)* → **`0.5`** (with `--min-counts` `10.0`, `--min-genes` `1`) | Rejects 100% of host-homologous deep-library false positives (`SRR12287753` at 138 M pairs: 0.17–0.42 RPM, verified `host_dominated` by `minimap2`) while maintaining `>10,000×` headroom below Influenza A and SARS-CoV-2 infections. |
| Retained defaults | `--infected-min-molecules` `2.0`, `--detection-min-cells` `1`, `--detection-threshold` `1`, `--multimap-method` `conservative-em`, `--emptydrops-fdr` `0.01` (internal lower `100`, niters `10000`), chemistry/whitelist sampling (`100000` reads, `0.5` min match rate) | Supported across 8 parameter sweeps: 1.000 rare-cell super-expressor power with 0.0000–0.0025 ambient false-positive rate (versus 39–99% at `1.0`); 6.2× lower sibling cross-mapping than `conservative`; 0 Monte Carlo–limited missed cells across 6 cohorts (Jaccard 0.978–1.000 versus 50,000 iterations); 360× chemistry match-rate separation. |

---

## Reproducing the Showcase Commands

### Multi-sample bulk RNA-seq with competitive read evidence

```bash
# Check chemistry first (identifies bulk libraries automatically)
viralscan check chemistry --r1 sample_R1.fastq.gz --r2 sample_R2.fastq.gz

# Quantify paired-end bulk RNA-seq with competitive minimap2 read evidence
# (`--viral-fasta` auto-discovers `viral/viral.masked.fa` from `build ref` or `viral.fa`)
viralscan bulk \
  -i ref_human_virus/index.idx \
  -t ref_human_virus/t2g.txt \
  --r1 sample_R1.fastq.gz \
  --r2 sample_R2.fastq.gz \
  --cores 8 \
  --evidence \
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

# 10x 5' library (e.g. HHV-6B SRR20710641 or BALF SRR11181955)
viralscan run \
  -i ref_human_virus/index.idx \
  -t ref_human_virus/t2g.txt \
  --r1 sample_R1.fastq.gz \
  --r2 sample_R2.fastq.gz \
  -x 10xv2 --strand reverse \
  --cores 8 \
  -o hhv6b_out/
```

For interactive analyses and plots from these public datasets, see the worked
notebooks in [Examples](vignettes/README.md), including the
[Bulk RNA-seq & non-herpesvirus showcase](vignettes/bulk_rnaseq_and_nonherpes_showcase.ipynb)
and the four herpesvirus case studies (EBV, HHV-6B, KSHV, and HSV-1).
