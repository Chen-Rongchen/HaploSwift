# FASTQ and BAM workflows

Install the standalone core once on Linux x86-64. All three input paths use it by default.

```bash
pixi run --locked install-core
```

For explicit historical backends, see [Installation](installation.md#replaying-older-configurations).

## Prepare shared references

Both workflows use GRCh38. Place the FASTA and GTF from the [10x GRCh38-2024-A reference bundle](https://www.10xgenomics.com/support/software/cell-ranger/9.0/release-notes/cr-reference-release-notes) at `data/reference/genome.fa` and `data/reference/genes.gtf`. In `data/reference/`, place the `1000G_hg38` panel with its chromosome-level BCF indexes from the [Numbat reference resources](https://kharchenkolab.github.io/numbat/articles/numbat.html) and `genetic_map_hg38_withX.txt.gz` from [Eagle 2.4.1](https://storage.googleapis.com/broad-alkesgroup-public/Eagle/downloads/Eagle_v2.4.1.tar.gz). The sites VCF and BAM must agree on autosomal contig names, coordinates and reference bases.

Generate one sites VCF from the Eagle panel for both workflows. Filtering allele frequencies to 0.05–0.95 retained 7,073,941 records in the frozen example.

```bash
fasta=data/reference/genome.fa
ref=data/reference
pixi run samtools faidx "$fasta"
mkdir -p "$ref/snps"
for chr in {1..22}; do
  pixi run bcftools view --no-version -G \
    -i 'INFO/AF>=0.05 && INFO/AF<=0.95' \
    -Ou "$ref/1000G_hg38/chr${chr}.genotypes.bcf" |
    pixi run bcftools annotate --no-version -x '^INFO/AF' \
      -Oz -o "$ref/snps/chr${chr}.vcf.gz"
done
pixi run bcftools concat --no-version -Oz -o "$ref/snps/sites.vcf.gz" \
  "$ref/snps"/chr{1..22}.vcf.gz
pixi run bcftools reheader -f "$fasta.fai" \
  -o "$ref/sites.vcf.gz" "$ref/snps/sites.vcf.gz"
pixi run bcftools index -t "$ref/sites.vcf.gz"
```

## Start from FASTQ

The [example configuration](../configs/examples/snu601.yaml) uses 10x Chromium 3′ v2 paired-end reads from [ENA SRR10805153](https://www.ebi.ac.uk/ena/browser/view/SRR10805153) (GSM4238687). Put `SRR10805153_1.fastq.gz` and `SRR10805153_2.fastq.gz` in `data/SNU601/`. Together they take about 40 GB. Put the 10x v2 whitelist `737K-august-2016.txt` in `data/reference/`. Allow extra disk space for the BAM, temporary sorting files and intermediate tables.

Set `input.chemistry` to the layout of the **Gene Expression** library. Supply both R1 and R2 for every layout. The table lists the eight supported chemistry and transcript-read configurations.

| Library | `input.chemistry` | Cell Ranger 5′ mode | Transcript reads | UMI bases | Barcode whitelist (.txt) |
| --- | --- | --- | --- | ---: | --- |
| Chromium 3′ v2 | `10x_3pv2` | — | R2 | 10 | 737K-august-2016 |
| Chromium 3′ v3 / v3.1 | `10x_3pv3` / `10x_3pv3.1` | — | R2 | 12 | 3M-february-2018 |
| Singleplex GEM-X 3′ v4 | `10x_3pv4` | — | R2 | 12 | 3M-3pgex-may-2023_TRU |
| Chromium 5′ v2 | `10x_5pv2_r2` | SC5P-R2 | R2 | 10 | 737K-august-2016 |
| Chromium 5′ v2 | `10x_5pv2_pe` | SC5P-PE | R1 after base 39 and R2 | 10 | 737K-august-2016 |
| GEM-X 5′ v3 | `10x_5pv3_r2` | SC5P-R2-v3 | R2 | 12 | 3M-5pgex-jan-2023 |
| GEM-X 5′ v3 | `10x_5pv3_pe` | SC5P-PE-v3 | R1 after base 41 and R2 | 12 | 3M-5pgex-jan-2023 |

R1 starts with the 16-base cell barcode followed by the UMI. Set `barcodes.whitelist` to the matching plain-text whitelist, one barcode per line. Alternatively, set `barcodes.directory` to the directory containing the named file. An explicit whitelist takes precedence, including when using the older 3′ v4 whitelist naming convention. [GEM-X 3′ v4 whitelist versions](https://broadinstitute.github.io/warp/docs/Pipelines/Optimus_Pipeline/v4_chemistry)

For 5′ libraries with short R1, select the R2-only mode. STARsolo receives R2 then R1 and uses reverse strandedness. Paired-end mode requires transcript sequence beyond the R1 prefix in each lane. STARsolo receives R1 then R2, extracts the barcode from mate 1, clips the prefix and aligns both mates with forward strandedness. The development tests check overlapping mates against known REF and ALT molecule counts for both 5′ generations. [10x chemistry definitions](https://github.com/10XGenomics/cellranger/blob/main/lib/python/cellranger/chemistry_defs.json) · [STARsolo barcode-mate settings](https://github.com/alexdobin/STAR/blob/master/docs/STARsolo.md) · [CellGenI STARsolo configurations](https://github.com/cellgeni/STARsolo)

The full 3′ v3 PBMC run (66,601,887 read pairs) and the 3′ v3.1 Hodgkin run both reached the workflow’s `NO_CNV` endpoint. Of the 1,222 filtered barcodes published for the 3′ v3 PBMC sample, 1,221 were among the 1,230 recovered by STARsolo. [10x 3′ v3 PBMC dataset](https://www.10xgenomics.com/datasets/1-k-pbm-cs-from-a-healthy-donor-v-3-chemistry-3-standard-3-0-0)

The table reports phased allele counts from public human GEX libraries. The 5′ v2 R2-only test used both complete gene-expression lanes and reached `NO_CNV` with 971 expression barcodes. The other rows cover FASTQ prefixes through phased counts. Each exported cell–site record matched its pileup depths and Eagle2 genotype.

| Layout | Public library | Read pairs tested | Phased cell–site records |
| --- | --- | ---: | ---: |
| 3′ v4 R2 | [SRR33305134](https://www.ncbi.nlm.nih.gov/sra/SRR33305134) | 1,000,000 | 6,304 |
| 5′ v2 R2-only | [10x PBMC, both GEX lanes](https://www.10xgenomics.com/datasets/human-pbmc-from-a-healthy-donor-1-k-cells-v-2-2-standard-4-0-0) | 79,556,908 | 190,433 |
| 5′ v2 paired-end | [SRR24302860](https://www.ncbi.nlm.nih.gov/sra/SRR24302860) | 100,000 | 3,734 |
| 5′ v3 R2-only | [SRR34078795](https://www.ncbi.nlm.nih.gov/sra/SRR34078795) | 1,000,000 | 5,745 |
| 5′ v3 paired-end | [SRR34278621, PC9](https://www.ebi.ac.uk/ena/browser/view/SRR34278621) | 1,000,000 | 17,479 |

In the 5′ v2 paired-end sample, both mates covered the same SNP in 1,824 molecule–site observations. An independent BAM recount agreed with the REF and ALT UMI counts at all 1,810 affected cell–site combinations. In the GEM-X 5′ v3 PC9 library, both reads were 150 bases long. The paired-end test found 38,535 overlapping molecule–site observations across 6,256 SNPs. The independent recount matched AD and DP at all 38,067 affected cell–site combinations with assigned UMIs. Full-library inference for this layout remains open. [PC9 library preparation](https://doi.org/10.1126/science.adz9353)

Build the STAR index with the FASTA and GTF from the previous section.

```bash
fasta=data/reference/genome.fa
ref=data/reference
mkdir -p "$ref/star"
pixi run STAR --runMode genomeGenerate --runThreadN 16 \
  --genomeDir "$ref/star" --genomeFastaFiles "$fasta" \
  --sjdbGTFfile "$ref/genes.gtf" --sjdbOverhang 100 \
  --genomeSAindexNbases 14 --genomeChrBinNbits 18 --genomeSAsparseD 3 \
  --limitGenomeGenerateRAM 48000000000
```

```bash
pixi run haploswift run --config configs/examples/snu601.yaml
```

## Start from BAM

Use the [BAM configuration](../configs/examples/bam.yaml) as a template. Supply the same sample's coordinate-sorted BAM, gene-by-cell raw counts RDS and headerless cell list with one barcode per line. The matrix may be sparse. Barcodes must match the BAM's `CB` tags and the matrix column names exactly, including suffixes such as `-1`. The BAM requires `UB` tags and a BAI or CSI index in the same directory. To index a sorted BAM, run `pixi run samtools index data/sample/sorted.bam`.

If Cell Ranger has produced compressed MEX files, use them to generate the counts RDS and barcode list. The following commands retain `Gene Expression` rows and append the Ensembl ID to duplicate gene names.

```bash
pixi run Rscript --vanilla - <<'RS'
folder <- "data/sample/filtered_feature_bc_matrix"
files <- function(name) file.path(folder, paste0(name, ".gz"))
features <- read.delim(files("features.tsv"), header = FALSE, colClasses = "character")
cells <- readLines(gzfile(files("barcodes.tsv")))
matrix <- Matrix::readMM(gzfile(files("matrix.mtx")))
keep <- features[[3]] == "Gene Expression"
genes <- features[[2]][keep]
duplicated_names <- duplicated(genes) | duplicated(genes, fromLast = TRUE)
genes[duplicated_names] <- paste0(genes[duplicated_names], "_", features[[1]][keep][duplicated_names])
counts <- methods::as(matrix[keep, , drop = FALSE], "CsparseMatrix")
dimnames(counts) <- list(genes, cells)
saveRDS(counts, "data/sample/counts.rds")
writeLines(cells, "data/sample/cells.tsv")
RS
```

```bash
pixi run haploswift run --config configs/examples/bam.yaml
```

The BAM workflow selects columns from the counts RDS by barcode. It runs cellsnp-lite to obtain per-cell AD and DP, phases with Eagle2, then runs inference, export and plotting. The example BAM, counts and barcode paths can also point to a completed SNU601 FASTQ preparation.

## Start from phased inputs

Use the [inference configuration](../configs/examples/infer.yaml) to specify the expression and phased allele count RDS files and the barcode list. Use `run` with the same configuration for inference, export and plotting.

```bash
pixi run haploswift infer --config configs/examples/infer.yaml
```

## Check the results

The example saves two inference rounds in `numbat/` and writes CNV intervals, classifications, clones, trees and figures to `package/`. Check `package/run/manifest.json` for run status, evaluated cell counts and delivery completeness. Keep the same configuration and output directory to resume. Set a new output directory for a fresh inference run.

## SNU668 with a 28 GiB job limit

Use the paired FASTQ files for SRR10805155 (GSM4238689), a prebuilt GRCh38 2024-A index, matching annotations, whitelist and phasing resources. Edit the paths in configs/examples/snu668_28GiB.yaml. The measured run used about 155 GiB of working storage. Allow additional space for inputs and reference files.

    pixi run --locked haploswift run --config configs/examples/snu668_28GiB.yaml

Set the scheduler to 4 physical cores, 8 hardware threads, 28 GiB and zero swap. The YAML configures up to 8 application workers, four concurrent two-thread Eagle jobs and per-stage inference limits. The optional FASTQ-only resources.bamsort_ram field accepts a positive integer in bytes. Its default is 60000000000. The example passes 8589934592 (8 GiB) to STAR via --limitBAMsortRAM. Check Log.out for the effective limit. The setting covers BAM sorting only. Other allocations, file cache and the largest sorting bin also affect whether the job fits.
