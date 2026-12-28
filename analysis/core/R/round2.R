# Each forked worker inherits the parent's R heap. Start a clean R process
# for round two and transfer only the arguments of get_exp_post.
round2_expression <- function(logfile, ...) {
    params <- list(...)
    package <- find.package("haploswiftCore")
    script <- file.path(package, "scripts", "round2.R")
    dir <- tempfile(".round2-", tmpdir = dirname(normalizePath(logfile)))
    if (!dir.create(dir, mode = "0700")) stop("Cannot create round-two workspace")
    on.exit(unlink(dir, recursive = TRUE), add = TRUE)

    log_message(sprintf("Starting round-two expression session with %d workers", params$ncores))
    saveRDS(list(paths = .libPaths(), package = package, logfile = normalizePath(logfile),
                 kind = RNGkind(), seed = get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)),
            file.path(dir, "session.rds"))
    # RDS preserves chromosome factors, sparse matrices and the order of references.
    saveRDS(params, file.path(dir, "input.rds"), compress = FALSE)
    status <- system2(file.path(R.home("bin"), "Rscript"),
                      c("--vanilla", shQuote(script), shQuote(dir)))
    if (status != 0L) stop("Round-two expression session failed with exit code ", status)
    result <- readRDS(file.path(dir, "result.rds"))
    if (!setequal(result$value$cell, names(params$sc_refs))) {
        stop("Round-two expression posteriors do not cover the requested cells")
    }
    if (!is.null(result$seed)) assign(".Random.seed", result$seed, envir = .GlobalEnv)
    log_message("Round-two expression session completed")
    result$value
}
