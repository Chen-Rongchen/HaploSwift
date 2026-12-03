# Check barcodes, classifications, clone partitions and complete trees from both rounds.
suppressPackageStartupMessages({library(data.table); library(digest); library(jsonlite)})
root <- "results/ATC2_example"
n <- file.path(root,"numbat")
source("examples/ATC2/verify_inference.R")
verify_atc2_inference(n)
m <- read_json(file.path(root,"package/run/manifest.json"),simplifyVector=TRUE)
stopifnot(m$sample_status=="SUCCESS",isTRUE(m$table_export_complete),m$n_evaluated_cells==173L,
          isTRUE(m$delivery_complete),m$plot_status=="success")
if (!is.null(m$inference)) {
  stopifnot(m$inference$engine=="optimized",m$inference$implementation=="fixed_v02",
            nzchar(m$inference$haploswift_version),m$inference$numbat_version=="1.5.2")
}
ff <- m$artifacts$files[startsWith(m$artifacts$files$path,"figures/"),]
stopifnot(nrow(ff)==6, all(vapply(file.path(root,"package",ff$path),digest,"",file=TRUE,algo="sha256")==ff$sha256))
cat("Verified 173 cells, both rounds of classifications and clone partitions, tree tips, chr1 loss, the manifest and six figures.\n")
