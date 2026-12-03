suppressPackageStartupMessages({library(haploswiftCore); library(data.table); library(digest)})
stopifnot(!requireNamespace("numbat", quietly = TRUE))
source("examples/ATC2/verify_inference.R")
out <- "results/ATC2_standalone"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(1)
haploswiftCore::run_haploswift(
  readRDS("data/ATC2_example/counts.rds"), lambdas_ref = haploswiftCore::ref_hca,
  df_allele = as.data.frame(readRDS("data/ATC2_example/alleles.rds")),
  genome = "hg38", t = 1e-5, ncores = 2, ncores_hmm = 1, plot = FALSE, out_dir = out
)
verify_atc2_inference(out)
