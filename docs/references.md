# References

Key methodological, software, and virology references underlying ViralScan's
quantification pipeline, statistical models, and public benchmark cohorts.

## Core quantification & alignment tools

- **kallisto:** Bray, N. L., Pimentel, H., Melsted, P., & Pachter, L. (2016).
  Near-optimal probabilistic RNA-seq quantification. *Nature Biotechnology*,
  34(5), 525–527. <https://doi.org/10.1038/nbt.3519>
- **bustools & kb-python:** Melsted, P., Ntranos, V., & Pachter, L. (2019). The
  barcode, UMI, set format and BUStools. *Bioinformatics*, 35(21), 4472–4473.
  <https://doi.org/10.1093/bioinformatics/btz279>; Melsted, P., Booeshaghi, A.
  S., Liu, L., et al. (2021). Modular, efficient and constant-memory single-cell
  RNA-seq preprocessing. *Nature Biotechnology*, 39(7), 813–818.
  <https://doi.org/10.1038/s41587-021-00870-2>
- **alevin-fry (per-cell EM):** He, D., Zakeri, M., Sarkar, H., et al. (2022).
  Alevin-fry unlocks rapid, accurate and memory-frugal quantification of
  single-cell RNA-seq data. *Nature Methods*, 19(3), 316–322.
  <https://doi.org/10.1038/s41592-022-01408-3>
- **EmptyDrops:** Lun, A. T. L., Riesenfeld, S., Andrews, T., et al. (2019).
  EmptyDrops: distinguishing cells from empty droplets in droplet-based
  single-cell RNA sequencing data. *Genome Biology*, 20, 63.
  <https://doi.org/10.1186/s13059-019-1662-y>
- **STAR & STARsolo:** Dobin, A., Davis, C. A., Schlesinger, F., et al. (2013).
  STAR: ultrafast universal RNA-seq aligner. *Bioinformatics*, 29(1), 15–21.
  <https://doi.org/10.1093/bioinformatics/bts635>; Kaminow, B., Yunusov, D., &
  Dobin, A. (2021). STARsolo: accurate, fast and versatile mapping/quantification
  of single-cell and single-nucleus RNA-seq data. *bioRxiv*.
  <https://doi.org/10.1101/2021.05.05.442755>
- **minimap2:** Li, H. (2018). Minimap2: pairwise alignment for nucleotide
  sequences. *Bioinformatics*, 34(18), 3094–3100.
  <https://doi.org/10.1093/bioinformatics/bty191>
- **Kraken2:** Wood, D. E., Lu, J., & Langmead, B. (2019). Improved metagenomic
  analysis with Kraken 2. *Genome Biology*, 20, 257.
  <https://doi.org/10.1186/s13059-019-1891-0>
- **Snakemake:** Mölder, F., Jablonski, K. P., Letcher, B., et al. (2021).
  Sustainable data analysis with Snakemake. *F1000Research*, 10, 33.
  <https://doi.org/10.12688/f1000research.29032.2>

## Statistical sensitivity & confounding diagnostics

- **E-values for unmeasured confounding:** VanderWeele, T. J., & Ding, P.
  (2017). Sensitivity analysis in observational research: introducing the
  E-value. *Annals of Internal Medicine*, 167(4), 268–274.
  <https://doi.org/10.7326/M16-2607>
- **Translated viral RdRP / PalmDB discovery:** Edgar, R. C., Taylor, J., Lin,
  V., et al. (2022). Petabase-scale sequence alignment catalyses viral
  discovery. *Nature*, 602(7895), 142–147.
  <https://doi.org/10.1038/s41586-021-04332-2>; Luebbert, L., Sullivan, D. K.,
  Carilli, M., et al. (2025). Fast and scalable querying of eukaryotic linear
  motifs and viral RNA-dependent RNA polymerases with kallisto. *Nature
  Biotechnology*. <https://doi.org/10.1038/s41587-025-02614-y>

## Viral single-cell biology & package disambiguation

- **HHV-6B reactivation in CAR-T therapy:** Lareau, C. A., Yin, Y., Maurer, K.,
  et al. (2023). Latent human herpesvirus 6 is reactivated in CAR T cells.
  *Nature*, 623(7987), 608–615. <https://doi.org/10.1038/s41586-023-06704-2>
- **Commensal human anellovirus virome:** Kane, M. G., et al. (2025).
  Anellovirus prevalence and diversity in human plasma. *Frontiers in
  Microbiology*, 16, 1716110. <https://doi.org/10.3389/fmicb.2025.1716110>
- **Disambiguation (`huangyh09/ViralScan`):** Ban, Y., et al. (2024). ViralScan
  (distinct earlier pipeline unrelated to this LUMC software package). *Brain*.
  <https://doi.org/10.1093/brain/awad304>

See {doc}`/benchmarks_and_showcase` for complete BioProject, GEO, SRA, and
primary publication citations for all 16 full-depth public benchmark libraries.
