# FASTQ and BAM workflows

Use [Pixi](https://pixi.sh/) on Linux x86-64. The examples select `engine: optimized`. Before the first run with this backend, install the dependencies and build the backend from the repository root.

```bash
pixi install
pixi run bash analysis/scripts/install_optimized.sh
```

The installer verifies the SHA-256 of the upstream source and program archives, then builds and registers the local backend. Run records identify `optimized` as its internal implementation, `fixed_v02`. Configurations that omit `engine` use `standard`. If the standard engine needs `GenomeInfoDbData`, follow the [annotation data instructions](../paper/benchmarks/legacy_snu601.md#annotation-data).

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

The v0.2.9 release supports the v2 FASTQ layout. On this development branch, for paired 10x Chromium 3′ v3 or v3.1 Gene Expression libraries, set `input.chemistry` to `10x_3pv3` or `10x_3pv3.1` and provide the matching `3M-february-2018.txt` whitelist. Read 1 carries the 16-base cell barcode followed by the 12-base UMI (10 bases for v2). Read 2 carries the transcript sequence.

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

The example saves two inference rounds in `numbat/` and writes CNV intervals, classifications, clones, trees and figures to `package/`. Check `package/run/manifest.json` for run status, evaluated cell counts and delivery completeness. Keep the same configuration and output directory to resume. Set a new output directory for a fresh optimized inference run.

The formal paper benchmark starts from frozen expression and phased allele counts. The [legacy benchmark](../paper/benchmarks/legacy_snu601.md) describes the earlier three-arm SNU601 comparison.
