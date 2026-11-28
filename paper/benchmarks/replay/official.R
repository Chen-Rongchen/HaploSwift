# Run upstream inference in a fresh R session with the same cell order and output scope.
a <- commandArgs(TRUE)
expected <- read.delim(a[1], stringsAsFactors = FALSE)
profile <- file.path(a[5], "profile")
out <- file.path(a[5], "numbat")
dir.create(profile); dir.create(out)
suppressPackageStartupMessages({library(Matrix); library(data.table); library(numbat)})
for (i in seq_len(nrow(expected))) {
  row <- expected[i,]
  ns <- asNamespace(row$package)
  fun <- get(row$function_name, ns, inherits = FALSE)
  h <- digest::digest(paste(deparse(fun, width.cutoff = 500L, control = "keepInteger"), collapse = "\n"), algo = "sha256", serialize = FALSE)
  path <- getLoadedDLLs()[[row$package]][["path"]]
  stopifnot(getNamespaceInfo(ns, "path") == row$path, h == row$loaded_sha256,
            digest::digest(file = path, algo = "sha256") == row$dll_sha256)
  expected$loaded_dll[i] <- path
}
fwrite(expected, file.path(profile, "actual_signatures.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(profile, "sessionInfo.txt"))
ref <- numbat::ref_hca
cells <- readLines(a[2]); cells <- cells[nzchar(cells)]
counts <- readRDS(a[3]); alleles <- readRDS(a[4])
if (is.data.table(alleles)) alleles <- as.data.frame(alleles)
stopifnot(all(cells %in% colnames(counts)))
counts <- counts[, cells, drop = FALSE]
alleles <- alleles[as.character(alleles$cell) %in% cells,,drop = FALSE]
fwrite(data.frame(n_cells=ncol(counts),n_genes=nrow(counts),n_allele_rows=nrow(alleles),
                  n_overlap=length(intersect(cells,alleles$cell))), file.path(profile,"input_qc.tsv"),sep="\t")
set.seed(1)
start <- proc.time()
nb <- numbat::run_numbat(count_mat=counts, lambdas_ref=ref, df_allele=alleles, genome="hg38",
                         t=1e-5,ncores=16,ncores_nni=16,plot=FALSE,out_dir=out)
t <- (proc.time()-start)[["elapsed"]]
saveRDS(nb, file.path(out,"numbat_result.rds"))
fwrite(data.frame(elapsed_sec=t),file.path(profile,"proc_time.tsv"),sep="\t")
