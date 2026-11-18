#!/usr/bin/env Rscript
a <- commandArgs(trailingOnly = TRUE)
patched <- a[1]; outdir <- a[2]; label <- a[3]; paneldir <- a[4]
gmap <- a[5]; eagle <- a[6]; ncores <- as.integer(a[7])
conc <- as.integer(a[8]); thr <- as.integer(a[9])

L <- readLines(patched, warn = FALSE)
i0 <- grep("^## phasing$", L); i1 <- grep("^## Generate allele count data", L)
stopifnot(length(i0) == 1, length(i1) == 1, i1 > i0)
blk <- L[(i0 + 1):(i1 - 1)]

suppressPackageStartupMessages({
  library(glue); library(stringr); library(data.table); library(dplyr)
})

env <- new.env(parent = globalenv())
for (k in c("outdir","label","paneldir","gmap","eagle")) assign(k, get(k), envir = env)
env$ncores <- ncores; env$eagle_concurrency <- conc; env$eagle_threads <- thr

cat(sprintf("[p4] mode=%s conc=%d threads=%d outdir=%s\n",
            if (conc <= 1) "serial" else "concurrent", conc, thr, outdir))
t0 <- Sys.time()
ok <- tryCatch({ eval(parse(text = paste(blk, collapse = "\n")), envir = env); TRUE },
               error = function(e) { cat("ERROR:", conditionMessage(e), "\n"); FALSE })
el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
cat(sprintf("PHASING_OK=%s PHASING_ELAPSED=%.2f\n", ok, el))
if (!ok) quit(status = 1)
