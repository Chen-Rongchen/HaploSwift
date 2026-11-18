#!/usr/bin/env Rscript
a <- commandArgs(trailingOnly = TRUE)
patched <- a[1]; outdir <- a[2]; label <- a[3]; genome <- a[4]

L <- readLines(patched, warn = FALSE)
i0 <- grep("^## Generate allele count data", L); i1 <- grep("^cat\\('All done!", L)
stopifnot(length(i0) == 1, length(i1) == 1, i1 > i0)
blk <- L[(i0 + 1):(i1 - 1)]

suppressPackageStartupMessages({
  library(glue); library(stringr); library(data.table); library(dplyr)
  library(Matrix); library(numbat)
})

env <- new.env(parent = globalenv())
env$outdir <- outdir; env$label <- label; env$genome <- genome
env$samples <- label
env$gmap <- a[5]
env$gtf_hg38 <- numbat::gtf_hg38
env$gtf_hg19 <- if (exists("gtf_hg19", where = asNamespace("numbat")))
  numbat::gtf_hg19 else NULL

t0 <- Sys.time()
ok <- tryCatch({ eval(parse(text = paste(blk, collapse = "\n")), envir = env); TRUE },
               error = function(e) { cat("ERROR:", conditionMessage(e), "\n"); FALSE })
el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
cat(sprintf("ALLELE_OK=%s ALLELE_ELAPSED=%.2f\n", ok, el))
if (!ok) quit(status = 1)
