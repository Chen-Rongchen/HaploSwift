# Rebuild inputs from two Numbat objects and assign genetic positions from left endpoints of the hg38 map.
suppressPackageStartupMessages({library(data.table); library(Matrix)})
setDTthreads(1)
d <- "data/ATC2_example"
load(file.path(d,"count_mat_ATC2.rda"))
load(file.path(d,"df_allele_ATC2.rda"))
counts <- as(Matrix(count_mat_ATC2, sparse=TRUE),"dgCMatrix")
map <- fread(file.path(d,"Eagle_v2.4.1/tables/genetic_map_hg38_withX.txt.gz"))
setnames(map,c("chrom","pos","rate","cm"))
a <- df_allele_ATC2
a$cM <- NA_real_
chrom <- sub("^chr","",as.character(a$CHROM))
for (ch in unique(chrom)) {
  rows <- which(chrom==ch)
  m <- map[as.character(chrom)==ch]
  if (!nrow(m)) next
  pos <- a$POS[rows]
  at <- findInterval(pos,m$pos)
  ok <- at>0L & pos<=max(m$pos)
  a$cM[rows[ok]] <- m$cm[at[ok]]
}
cells <- colnames(counts)
stopifnot(length(cells)==173L, !anyDuplicated(cells), setequal(cells,a$cell))
saveRDS(counts,file.path(d,"counts.rds"))
saveRDS(a,file.path(d,"alleles.rds"))
writeLines(cells,file.path(d,"cells.tsv"))
