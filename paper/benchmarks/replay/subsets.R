# Use the frozen permutation and subset cells while retaining gene, barcode and allele-record order.
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(TRUE)
mother <- args[1]; out <- args[2]
cells <- readLines(file.path(mother,"cells.tsv"))
counts <- readRDS(file.path(mother,"count_mat.rds"))
alleles <- readRDS(file.path(mother,"df_allele.rds"))
stopifnot(length(cells)==10000L,!anyDuplicated(cells),setequal(cells,colnames(counts)),setequal(cells,as.character(alleles$cell)))
for (n in c(2500L,5000L,7500L)) {
  path <- file.path(out,paste0("Melanoma_",n)); dir.create(path,recursive=TRUE,showWarnings=FALSE)
  chosen <- cells[seq_len(n)]
  subcounts <- counts[,chosen,drop=FALSE]
  suballeles <- alleles[as.character(alleles$cell) %in% chosen,,drop=FALSE]
  stopifnot(identical(colnames(subcounts),chosen),setequal(as.character(suballeles$cell),chosen))
  writeLines(chosen,file.path(path,"cells.tsv"))
  saveRDS(subcounts,file.path(path,"count_mat.rds"))
  saveRDS(suballeles,file.path(path,"df_allele.rds"))
}
