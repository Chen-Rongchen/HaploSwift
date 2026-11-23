# Reproduce the SNU-601 benchmark

This benchmark measures inference wall time, CPU time and process-tree
proportional set size (PSS) for the same SNU-601 inputs under three backend
configurations. Run the arms sequentially with 16 cores and enough RAM for
the approximately 51 GiB peak PSS observed in the reference arm. The two
compressed FASTQs total approximately 40 GB. Reserve additional disk space
for the reference, sorted BAM, intermediates and STAR sorting.

## Install annotation data

Some Pixi installations skip Conda post-link scripts. If
`GenomeInfoDbData` is missing, install the data version used by the lock file:

```bash
curl -fL -o GenomeInfoDbData_1.2.13.tar.gz \
  https://bioconductor.org/packages/3.20/data/annotation/src/contrib/GenomeInfoDbData_1.2.13.tar.gz
echo '8798e58b89d84d9fa6a85f2191704668  GenomeInfoDbData_1.2.13.tar.gz' | md5sum -c -
pixi run --locked R CMD INSTALL GenomeInfoDbData_1.2.13.tar.gz
```

## Prepare input

Use the paired FASTQs for [ENA run SRR10805153](https://www.ebi.ac.uk/ena/browser/view/SRR10805153)
(GEO sample GSM4238687). Place them under `data/SNU601/`:

- [SRR10805153_1.fastq.gz](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR108/053/SRR10805153/SRR10805153_1.fastq.gz) (8,365,412,527 bytes).
- [SRR10805153_2.fastq.gz](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR108/053/SRR10805153/SRR10805153_2.fastq.gz) (31,603,773,114 bytes).

Use the FASTA and GTF from the [10x Genomics GRCh38-2024-A gene-expression reference](https://www.10xgenomics.com/support/software/cell-ranger/9.0/release-notes/cr-reference-release-notes).
Keep the GTF uncompressed as `data/reference/genes.gtf`. Use the
`737K-august-2016.txt` barcode whitelist from Cell Ranger for 10x 3′ v2.
Extract the GRCh38 genetic map from the
[Eagle 2.4.1 archive](https://storage.googleapis.com/broad-alkesgroup-public/Eagle/downloads/Eagle_v2.4.1.tar.gz)
and the matching `1000G_hg38` panel from the
[Numbat reference resources](https://kharchenkolab.github.io/numbat/articles/numbat.html).
Keep the `chr*.genotypes.bcf.csi` indices with the BCFs. The example expects
the map, whitelist and panel under `data/reference/`.

Build the STAR 2.7.11b index from that FASTA and GTF. In the following commands,
set `fasta` to the extracted 10x FASTA.

```bash
fasta=data/reference/genome.fa
ref=data/reference
mkdir -p "$ref/star"
pixi run --locked STAR --runMode genomeGenerate --runThreadN 16 \
  --genomeDir "$ref/star" --genomeFastaFiles "$fasta" \
  --sjdbGTFfile "$ref/genes.gtf" --sjdbOverhang 100 \
  --genomeSAindexNbases 14 --genomeChrBinNbits 18 --genomeSAsparseD 3 \
  --limitGenomeGenerateRAM 48000000000
```

Create the autosomal pileup SNP sites from the Eagle panel. The source panel
and FASTA must have matching reference alleles. The frozen site set has
7,073,941 rows.

```bash
pixi run --locked samtools faidx "$fasta"
mkdir -p "$ref/snps"
for chr in {1..22}; do
  pixi run --locked bcftools view --no-version -G \
    -i 'INFO/AF>=0.05 && INFO/AF<=0.95' \
    -Ou "$ref/1000G_hg38/chr${chr}.genotypes.bcf" |
    pixi run --locked bcftools annotate --no-version -x '^INFO/AF' \
      -Oz -o "$ref/snps/chr${chr}.vcf.gz"
done
pixi run --locked bcftools concat --no-version -Oz -o "$ref/snps/sites.vcf.gz" \
  "$ref/snps"/chr{1..22}.vcf.gz
pixi run --locked bcftools reheader -f "$fasta.fai" \
  -o "$ref/sites.vcf.gz" "$ref/snps/sites.vcf.gz"
pixi run --locked bcftools index -t "$ref/sites.vcf.gz"
```

## Run and compare

```bash
pixi run --locked haploswift run --config configs/examples/snu601.yaml
run=results/snu601
benchmark=results/snu601-benchmark
for arm in A B C; do
  bash analysis/scripts/g4a_run_arm.sh "$arm" "$run" "$benchmark" || exit
  pixi run --locked python analysis/scripts/g4a_verify_arm.py \
    "$arm" "$benchmark/g4a_$arm" || exit
done
pixi run --locked Rscript analysis/scripts/g4a_compare.R "$benchmark"
```

Each arm writes `time_v.txt`, a five-second `pss.tsv` trace, inference output
and provenance with input and software hashes. When comparing independently
regenerated RDS inputs, check dimensions, cells and variant keys. Compression
or record order can change file hashes with identical underlying inputs.

| Arm | HMM | Likelihood | Wall time (s) | Peak PSS (GiB) |
| --- | --- | --- | ---: | ---: |
| A | Numbat reference | Reference | 2,376 | 50.39 |
| B | C1 | Reference | 2,272 | 50.86 |
| C | C1 | AGH40 | 1,872 | 43.09 |

In the original 16-core run, the count matrix had 24,618 genes and 5,854
filtered cells. The phased allele table had 1,557,001 rows across 86,605 SNPs
and 5,851 cells. All three arms agreed on the 41 consensus intervals and
their states, the per-cell malignancy assignments, and clone membership
after matching labels (5,854 of 5,854 cells).

Relative to arm A, arm C took 21.2% less wall time (1.269× speedup). C1
accounted for 104 seconds of the sequential reduction, and adding AGH40 with
C1 already enabled accounted for 400 seconds. These are single-run estimates
on one sample. An independent reference-HMM/AGH40 arm would be needed to
estimate an interaction. Treat performance figures as machine-specific. The
43.09 GiB figure is for uninstrumented inference and uses whole-process-tree
PSS. It is not the peak for the complete FASTQ workflow.
