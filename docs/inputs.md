# Input formats

Use an explicit `input.mode` in the YAML configuration. Run the examples from the repository root, where their relative paths are resolved. Configuration comments go on their own lines.

| Mode | Required inputs | First stage |
| --- | --- | --- |
| `infer` | Gene-by-cell count RDS, phased allele-count RDS, and cell list | CNV inference |
| `bam` | Coordinate-sorted indexed BAM, gene-by-cell count RDS, cell list and GRCh38 references | cellsnp-lite pileup |
| `fastq` | Paired-end 10x Gene Expression FASTQs with an explicit [chemistry and transcript-read mode](fastq_workflow.md#start-from-fastq), barcode whitelist and GRCh38 references with a STAR index | STARsolo |

## Counts and cell identifiers

The expression RDS contains a genes × cells R matrix or sparse Matrix object with raw expression counts. Use gene symbols as row names and cell barcodes as column names. The cell list is a plain-text file with one unique barcode per line and no header. In BAM mode, those barcodes must also match the BAM's `CB` tags exactly, including any `-1` suffix. The BAM needs `UB` tags and a BAI or CSI alongside it. [BAM configuration](../configs/examples/bam.yaml) · [Converting Cell Ranger matrix files](fastq_workflow.md#start-from-bam)

## Allele counts and reference

The phased allele RDS stores a data frame with single-cell SNP records. The example has `cell`, `snp_id`, `CHROM`, `POS`, `REF`, `ALT`, `AD`, `DP`, phased `GT` and the genetic position `cM`. `AD` counts alternate observations and `DP` is total depth at that site. See [ATC2 input preparation](../examples/ATC2/prepare.R) for an example.

Use GRCh38/hg38 throughout. For FASTQ or BAM, use a SNP VCF with matching contig names and a compatible Eagle panel and genetic map. For FASTQ, build the STAR index from the corresponding FASTA and gene annotation. [Reference and preprocessing commands](fastq_workflow.md) · [SNU601 FASTQ configuration](../configs/examples/snu601.yaml)

The Eagle panel directory contains indexed `chr1.genotypes.bcf` through `chr22.genotypes.bcf` files with `chr`-prefixed contigs. The BAM and SNP VCF use the same naming convention as each other for pileup. Set `binaries.samtools`, `binaries.bcftools`, `binaries.cellsnp`, `binaries.eagle` or `binaries.rscript` to use an executable outside the default Pixi environment.

Some expression barcodes can lack usable phased evidence. The export tracks those cells separately as `NOT_EVALUATED`.
