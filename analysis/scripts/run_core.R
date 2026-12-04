#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(haploswiftCore))
a <- commandArgs(trailingOnly = TRUE)
counts <- readRDS(a[1])
alleles <- as.data.frame(readRDS(a[2]))
cells <- readLines(a[3])
cells <- cells[nzchar(cells)]
out <- a[4]
workers <- as.integer(a[5])
seed <- as.integer(a[6])
version <- as.character(packageVersion("haploswiftCore"))
if (version != a[7]) stop("Expected haploswiftCore ", a[7], ", found ", version)
missing <- setdiff(cells, colnames(counts))
if (length(missing)) stop("Cell barcodes missing from the count matrix: ", paste(head(missing), collapse = ", "))

profile <- file.path(out, "profile")
dir.create(profile, showWarnings = FALSE, recursive = TRUE)
source(file.path(Sys.getenv("HAPLOSWIFT_ROOT"), "analysis/scripts/inference_status.R"))
stage_workers <- if (length(a) >= 8L) jsonlite::fromJSON(a[8], simplifyVector = FALSE) else list()
counts <- counts[, cells, drop = FALSE]
alleles <- alleles[alleles$cell %in% cells, , drop = FALSE]
set.seed(seed)
result <- haploswiftCore::run_haploswift(
  count_mat = counts, df_allele = alleles, stage_workers = stage_workers,
  lambdas_ref = haploswiftCore::ref_hca, genome = "hg38", max_iter = 2,
  check_convergence = FALSE, ncores = workers, plot = FALSE,
  out_dir = file.path(out, "numbat")
)
status <- inference_status(result, completed_round = 2L)
status$core_version <- version
if (length(stage_workers)) status$stage_workers <- stage_workers
writeLines(capture.output(sessionInfo()), file.path(profile, "sessionInfo.txt"))
if (Sys.getenv("HAPLOSWIFT_BENCHMARK") == "1") check_benchmark_outcome(status)
tmp <- tempfile(".inference_status-", tmpdir = profile)
jsonlite::write_json(status, tmp, auto_unbox = TRUE)
stopifnot(file.rename(tmp, file.path(profile, "inference_status.json")))
