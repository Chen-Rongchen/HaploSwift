#!/usr/bin/env Rscript
#
#   count_mat  <- STARsolo Gene/filtered/{matrix.mtx,features.tsv,barcodes.tsv}
#
a <- commandArgs(trailingOnly = TRUE)
label <- a[1]; outdir <- a[2]; solo_dir <- a[3]; allele_tsv <- a[4]
count_out <- a[5]; allele_out <- a[6]
gtf_path <- if (length(a) >= 7 && nzchar(a[7])) a[7] else ""
expression_rds <- if (length(a) >= 8) a[8] else ""
bam_cells <- if (length(a) >= 9) a[9] else ""

suppressPackageStartupMessages({
  library(Matrix); library(data.table)
})

if (nzchar(expression_rds)) {
  m <- readRDS(expression_rds)
  if (nzchar(bam_cells)) {
    cells <- readLines(bam_cells)
    if (!length(cells) || any(!nzchar(cells)) || anyDuplicated(cells) ||
        anyDuplicated(colnames(m)) || !all(cells %in% colnames(m))) {
      stop("The BAM cell list must have unique, headerless barcodes matching the expression matrix column names")
    }
    m <- m[, cells, drop = FALSE]
  }
  cat(sprintf("Using the provided expression matrix: %s (%d genes x %d cells)\n", expression_rds, nrow(m), ncol(m)))
} else {
cand_dirs <- c(file.path(solo_dir, "Gene", "filtered"),
               file.path(solo_dir, "Solo.out", "Gene", "filtered"))
d <- cand_dirs[file.exists(file.path(cand_dirs, "matrix.mtx"))][1]
if (is.na(d) || !length(d)) {
  cat("ERROR: matrix.mtx not found in either directory:\n  ",
      paste(cand_dirs, collapse = "\n  "), "\n")
  quit(status = 1)
}
cat("STARsolo directory:", d, "\n")
f_mtx <- file.path(d, "matrix.mtx")
f_feat <- file.path(d, "features.tsv")
f_bar <- file.path(d, "barcodes.tsv")
for (f in c(f_mtx, f_feat, f_bar, allele_tsv)) {
  if (!file.exists(f)) { cat("ERROR: missing input:", f, "\n"); quit(status = 1) }
}

cat("Reading STARsolo matrix:", f_mtx, "\n")
m <- readMM(f_mtx)
m <- as(m, "CsparseMatrix")
feat <- fread(f_feat, header = FALSE, sep = "\t", quote = "")
bar <- fread(f_bar, header = FALSE, sep = "\t", quote = "")[[1]]
if (nrow(m) != nrow(feat) || ncol(m) != length(bar)) {
  cat(sprintf("ERROR: Dimension mismatch matrix=%dx%d features=%d barcodes=%d\n",
              nrow(m), ncol(m), nrow(feat), length(bar))); quit(status = 1)
}
## Use the gene symbol and fall back to the Ensembl gene ID.
sym <- as.character(feat[[2]])
ens <- as.character(feat[[1]])
sym[is.na(sym) | !nzchar(sym)] <- ens[is.na(sym) | !nzchar(sym)]
## Make gene row names unique for Numbat.
dup <- duplicated(sym) | duplicated(sym, fromLast = TRUE)
if (any(dup)) {
  cat(sprintf("Appended Ensembl identifiers to %d duplicate gene names\n", sum(dup)))
  sym[dup] <- paste0(sym[dup], "_", ens[dup])
}
rownames(m) <- sym
colnames(m) <- bar
## Remove all-zero rows before writing the count matrix.
nz <- Matrix::rowSums(m) > 0
m <- m[nz, , drop = FALSE]
cat(sprintf("count_mat: %d genes x %d cells after removal of all-zero rows\n", nrow(m), ncol(m)))
}

## ---------- 2) allele ----------
cat("Reading phased alleles:", allele_tsv, "\n")
ad <- fread(allele_tsv, sep = "\t", quote = "")
need <- c("cell", "snp_id", "CHROM", "POS", "REF", "ALT", "AD", "DP", "GT")
miss <- setdiff(need, names(ad))
if (length(miss)) { cat("ERROR: Missing allele columns:", paste(miss, collapse=","), "\n"); quit(status = 1) }

if (nzchar(expression_rds) && !nzchar(bam_cells)) {
  prefix <- paste0(label, "_")
  stopifnot(all(startsWith(colnames(m), prefix)))
  raw_cells <- substring(colnames(m), nchar(prefix) + 1L)
  stopifnot(!anyDuplicated(raw_cells), all(ad$cell %in% raw_cells))
  cell_map <- setNames(colnames(m), raw_cells)
  ad[, cell := unname(cell_map[as.character(cell)])]
}
## Keep allele rows for cells present in the expression matrix.
cell_overlap <- intersect(unique(as.character(ad$cell)), colnames(m))
cat(sprintf("Allele cells: %d, expression cells: %d, overlap: %d\n",
            length(unique(ad$cell)), ncol(m), length(cell_overlap)))
if (!length(cell_overlap)) { cat("ERROR: No overlapping barcodes between allele and count inputs\n"); quit(status = 1) }
ad <- ad[as.character(ad$cell) %in% cell_overlap]

## Normalize CHROM to unprefixed chromosome names used by Numbat.
ad[, CHROM := gsub("^chr", "", as.character(CHROM))]
ad[, POS := as.integer(POS)]
ad[, AD := as.integer(AD)]
ad[, DP := as.integer(DP)]

## Add SNP and cell index columns
ad[, snp_index := as.integer(factor(snp_id))]
ad[, cell_index := as.integer(factor(cell))]
ad[, sample := label]
if (!"cM" %in% names(ad)) { ad[, cM := 0]; cat("No cM column supplied; using zeros\n") }
if (!"gene" %in% names(ad)) { ad[, gene := NA_character_] }

if (!"gene_start" %in% names(ad)) {
  if (nzchar(gtf_path) && file.exists(gtf_path)) {
    cat("Annotating gene coordinates from GTF:", gtf_path, "\n")
    gtf <- fread(gtf_path, sep = "\t", header = FALSE, quote = "",
                 select = c(1, 3, 4, 5, 9), col.names = c("CHROM","feature","start","end","attr"))
    gtf <- gtf[feature %in% c("gene", "transcript")]
    gtf[, CHROM := gsub("^chr", "", as.character(CHROM))]
    gtf[, gene_name := sub('.*gene_name "([^"]+)".*', "\\1", attr)]
    gtf <- gtf[nzchar(gene_name) & gene_name != attr]
    gtf <- unique(gtf[, .(CHROM, gene_name, gene_start = start, gene_end = end)],
                  by = c("CHROM", "gene_name"))
    ad <- merge(ad, gtf, by.x = c("CHROM", "gene"), by.y = c("CHROM", "gene_name"),
                all.x = TRUE, sort = FALSE)
  } else {
    ad[, gene_start := NA_integer_]
    ad[, gene_end := NA_integer_]
  }
}

cat(sprintf("df_allele: %d rows x %d columns (%d rows with a gene assignment)\n",
            nrow(ad), ncol(ad), sum(!is.na(ad$gene) & nzchar(as.character(ad$gene)))))

dir.create(dirname(count_out), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(allele_out), recursive = TRUE, showWarnings = FALSE)
saveRDS(m, count_out)
saveRDS(as.data.frame(ad), allele_out)
cat(sprintf("CONVERT_OK=TRUE count_rds=%s (%.1f MB) allele_rds=%s (%.1f MB)\n",
            count_out, file.size(count_out)/1048576,
            allele_out, file.size(allele_out)/1048576))
