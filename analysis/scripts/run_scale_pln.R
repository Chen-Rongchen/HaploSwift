#!/usr/bin/env Rscript
suppressPackageStartupMessages({ library(hahmmr); library(numbat) })

root <- Sys.getenv("HAPLOSWIFT_ROOT", unset = "")
if (!nzchar(root)) root <- normalizePath(getwd())

if (!nzchar(Sys.getenv("HAPLOSWIFT_PLN_BACKEND", unset = ""))) {
  Sys.setenv(HAPLOSWIFT_PLN_BACKEND = "agh40")
}

source(file.path(root, "analysis/patches/p2_pln_agh/attach_p2_pln.R"), local = FALSE)

filter_path <- file.path(root, "analysis/patches/final_clone_filter/attach.R")
if (!file.exists(filter_path)) stop("[final_clone_filter] missing: ", filter_path)
source(filter_path, local = FALSE)
if (!isTRUE(get0(".hs_final_clone_filter", envir = .GlobalEnv, inherits = FALSE))) {
  stop("[final_clone_filter] required patch did not load")
}
message("[final_clone_filter] loaded sha256=", system(sprintf("sha256sum %s", shQuote(filter_path)), intern=TRUE)[1])

be <- get(".p2_pln", envir = .GlobalEnv)$backend
if (!identical(be, "reference")) {
  ok <- isTRUE(attr(get("l_lnpois", envir = asNamespace("hahmmr"), inherits = FALSE), "pln_patch"))
  if (!ok) stop("[p2_pln] Failed to replace l_lnpois in the hahmmr namespace")
  message("[p2_pln] kernel check passed: hahmmr::l_lnpois uses ", be)
}

source(file.path(root, "analysis/scripts/run_scale.R"), local = FALSE)
