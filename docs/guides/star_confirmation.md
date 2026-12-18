# STARsolo Host+Virus Confirmation

`--star-confirm` runs an orthogonal STARsolo alignment alongside the primary
kallisto quantification, using a combined host+virus STAR index. It answers a
narrow question: do spliced, genome-level alignments confirm the viral signal
that kallisto pseudoalignment reports?

For exact output column definitions, see the
[optional arms output reference](../reference/outputs/optional_arms.md) and the
[CLI reference](../cli_reference.md).

## When to use it

- Confirming rare-cell or low-molecule viral calls where pseudoalignment alone
  could be questioned.
- Comparing gene-level molecule support (`star_molecules`) against read-level
  alignments (`star_reads_any`) and host-competing alignments
  (`star_host_competing`).

Skip `--star-confirm` on routine first-pass screens when you want faster
turnaround; STARsolo genome alignment requires substantially more RAM and disk
than kallisto alone.

## Step 1 — Build a combined host+virus STAR index

Use `viralscan build star-index` with the host genome FASTA/GTF and viral
genome FASTA/GTF:

```bash
viralscan build star-index \
  --host-fasta GRCh38.fa \
  --host-gtf GRCh38.gtf \
  --viral-fasta viral.fa \
  --viral-gtf viral.gtf \
  -t ref_human_virus/t2g.txt \
  --cores 4 \
  -o star_hostvirus_index/
```

Passing `-t` (`--transcripts`) checks the synthesized STAR gene set against
the kallisto `t2g.txt` gene list and fails closed if viral genes diverge.

### Why ViralScan synthesizes viral `exon` features

STAR builds splice-aware gene annotations exclusively from `exon` lines in a
GTF, whereas many viral GenBank/RefSeq GTF files annotate coding regions with
`CDS` features and omit `exon` lines. Without `exon` entries, STAR drops those
viral genes silently and undercounts viral molecules.

`viralscan build star-index` runs `viralscan.references` / `prepare_viral_gtf`
automatically on the viral GTF to synthesize `exon` records from `CDS` or
`gene` rows (preserving repeat-copy suffixes) while leaving the host GTF
untouched. Use `--prepare-only` to write only the normalized viral GTF and
manifest without running `STAR --runMode genomeGenerate`.

## Step 2 — Run ViralScan with `--star-confirm`

Pass `--star-confirm` and `--star-hostvirus-index` to `viralscan run`:

```bash
viralscan run \
  -t ref_human_virus/t2g.txt \
  -i ref_human_virus/index.idx \
  -o output/ \
  --r1 sample_R1.fastq.gz \
  --r2 sample_R2.fastq.gz \
  --kb-params auto \
  --star-confirm \
  --star-hostvirus-index star_hostvirus_index/
```

`--star-hostvirus-index` accepts either the `-o` directory written by
`viralscan build star-index` or its `index/` subdirectory.

## Reading `results/star_support_by_virus.tsv`

Each row summarizes STARsolo confirmation for one viral target:

- `star_molecules` — STARsolo Unique-mode UMI-collapsed molecules assigned to
  that virus.
- `star_reads_any` — total reads aligning to the viral genome, including reads
  overlapping direct repeats or multimapping regions that STARsolo Unique mode
  excludes from `star_molecules`.
- `star_host_competing` — viral-aligning reads that also align to host
  sequences.

### Why `star_molecules` can be lower than kallisto counts

In viruses with terminal direct repeats or multi-copy genes (for example
HHV-6B DR1/DR6/DR7 or herpesvirus repeat regions), STARsolo's default Unique
gene counting discards reads that map equally well to multiple genomic copies,
whereas `kallisto` + ViralScan's `--multimap-method` (default
`host-conservative-em-cell-af`) allocates virus-virus multimapping mass. When a
virus is driven by repeat-region reads, `star_reads_any` remains high even when
`star_molecules` is lower than `viral_molecules_total_est`. Check
`star_host_competing` alongside `star_reads_any` to verify that reads are not
preferentially explained by host homology.
