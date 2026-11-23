# FASTQ 与 BAM 工作流

使用 [Pixi](https://pixi.sh/) 在 Linux x86-64 执行。仓库示例显式选择 `engine: optimized`。首次使用该后端时，在仓库根目录安装依赖和优化后端。

```bash
pixi install
pixi run bash analysis/scripts/install_optimized.sh
```

安装脚本核对上游源码与程序包的 SHA-256，构建并登记本地后端。`optimized` 会在运行记录中解析为科学基线使用的 `fixed_v02`。配置省略 `engine` 时沿用 `standard`，可显式选择该引擎运行旧配置。标准引擎如缺少 `GenomeInfoDbData`，可按[历史安装步骤](../paper/benchmarks/legacy_snu601.md#注释数据)补齐。

## 配置共同参考

FASTQ 和 BAM 均使用同一 GRCh38 参考体系。以下示例把 [10x GRCh38-2024-A 参考包](https://www.10xgenomics.com/support/software/cell-ranger/9.0/release-notes/cr-reference-release-notes) 中的 FASTA 和 GTF 放在 `data/reference/genome.fa`、`data/reference/genes.gtf`。从 [Numbat 参考资源](https://kharchenkolab.github.io/numbat/articles/numbat.html) 获取 `1000G_hg38` 面板及各染色体的 BCF 索引，从 [Eagle 2.4.1 发行包](https://storage.googleapis.com/broad-alkesgroup-public/Eagle/downloads/Eagle_v2.4.1.tar.gz) 取出 `genetic_map_hg38_withX.txt.gz`。两者放在 `data/reference/` 下。位点 VCF 与 BAM 在常染色体上须使用相同命名、坐标和参考碱基。

可从 Eagle 面板生成两种入口共用的位点 VCF。冻结示例按等位频率 0.05–0.95 筛出 7,073,941 条记录。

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

## 从 FASTQ 开始

[示例配置](../configs/examples/snu601.yaml)使用 [ENA SRR10805153](https://www.ebi.ac.uk/ena/browser/view/SRR10805153)（GSM4238687）的 10x Chromium 3′ v2 双端 reads。将 `SRR10805153_1.fastq.gz` 和 `SRR10805153_2.fastq.gz` 放入 `data/SNU601/`，合计约 40 GB。将 10x v2 的 `737K-august-2016.txt` 白名单放入 `data/reference/`。为 BAM、排序临时文件及中间表预留额外磁盘空间。

使用上节 FASTA 和 GTF 建立 STAR 索引。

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

## 从 BAM 继续

使用 [BAM 配置](../configs/examples/bam.yaml)作为模板。填入同一样本的坐标排序 BAM、基因 × 细胞原始计数 RDS，以及无表头且每行一个细胞的条码清单。矩阵可为稀疏矩阵。条码须与 BAM 的 `CB` 标签和 RDS 列名准确匹配，且保留 `-1` 等实际后缀。BAM 中需有 `UB` 标签，并在同目录提供 BAI 或 CSI。需要为已有排序 BAM 新建索引时，可运行 `pixi run samtools index data/sample/sorted.bam`。

如果已有 Cell Ranger 的压缩 MEX 文件，可在其样本目录下生成配置所需的计数 RDS 和条码清单。下面保留 `Gene Expression` 行，基因名重复时附加 Ensembl ID。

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

BAM 入口使用输入 RDS 的表达计数，并按条码清单选列。从 cellsnp-lite 开始生成逐细胞 AD/DP，接着由 Eagle2 分相，再运行完整推断、导出和绘图。示例中的 BAM、计数和条码路径也可直接指向一次已完成的 SNU601 FASTQ 准备结果。

## 从已分相输入继续

使用 [推断配置](../configs/examples/infer.yaml)指定表达及分相等位计数 RDS 和条码清单。需要推断、导出和绘图时，可对同一配置使用 `run`。

```bash
pixi run haploswift infer --config configs/examples/infer.yaml
```

## 核对结果

完整流程把两轮推断保存到输出目录的 `numbat/`，把 CNV 区段、分类、克隆、树和图件写入 `package/`。在 `package/run/manifest.json` 核对样本状态、已评价细胞数和交付完整性。继续同一运行时沿用原配置和输出目录。需要用优化引擎重新推断时，指定新的输出目录。

正式论文性能比较从冻结的表达和分相计数开始。早期 SNU601 三臂数据另见[历史 Benchmark](../paper/benchmarks/legacy_snu601.md)。
