# Internal Rscript entry point. The calling process owns the temporary directory.
dir <- commandArgs(trailingOnly = TRUE)[[1L]]
session <- readRDS(file.path(dir, "session.rds"))
.libPaths(session$paths)
suppressPackageStartupMessages(library(haploswiftCore, lib.loc = dirname(session$package)))
logger::log_appender(logger::appender_file(session$logfile))
params <- readRDS(file.path(dir, "input.rds"))
do.call(RNGkind, as.list(session$kind))
if (!is.null(session$seed)) assign(".Random.seed", session$seed, envir = .GlobalEnv)
value <- do.call(asNamespace("haploswiftCore")$get_exp_post, params)
saveRDS(list(value = value, seed = get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)),
        file.path(dir, "result.rds"), compress = FALSE)
