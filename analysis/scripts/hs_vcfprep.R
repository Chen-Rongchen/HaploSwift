#!/usr/bin/env Rscript
a <- commandArgs(trailingOnly = TRUE)
patched <- a[1]; outdir <- a[2]; label <- a[3]

L <- readLines(patched, warn = FALSE)
i0 <- grep("^## VCF creation$", L)
i1 <- grep("^## phasing$", L)
stopifnot(length(i0) == 1, length(i1) == 1, i1 > i0)
blk <- L[(i0 + 1):(i1 - 1)]

package <- if (length(a) >= 4L) a[4] else "numbat"
suppressPackageStartupMessages({
  library(package, character.only = TRUE)
  library(glue); library(stringr); library(data.table); library(dplyr)
  library(vcfR)
})

env <- new.env(parent = globalenv())
env$genotype <- getFromNamespace("genotype", package)
env$outdir <- outdir
env$label <- label
env$samples <- label

t0 <- Sys.time()
ok <- tryCatch({
  eval(parse(text = paste(blk, collapse = "\n")), envir = env); TRUE
}, error = function(e) { cat("ERROR:", conditionMessage(e), "\n"); FALSE })
el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
cat(sprintf("VCFPREP_OK=%s VCFPREP_ELAPSED=%.2f\n", ok, el))
if (!ok) quit(status = 1)
