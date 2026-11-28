# Run in the locked environment, optionally with frozen per-cell fit inputs as an RDS.
source("analysis/patches/pln_fit_reuse/attach.R")
attach_pln_reuse(getwd())
fit <- environment(numbat:::get_exp_likelihoods)$fit_lnpois_cpp
original <- hahmmr::fit_lnpois_cpp
ordinary <- list(c(0L, 2L, 0L, 2L, 2L), c(.25, .5, .25, .5, .5 + 2^-53), 17L)

observe <- function(f, x) {
  warnings <- character()
  value <- withCallingHandlers(
    tryCatch(do.call(f, x), error = function(e) list(error = conditionMessage(e))),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  list(value = value, warnings = warnings)
}

# Check that previously observed edge cases retain their original return values, warnings and errors.
invalid <- list(list(c(0L, 0L), c(.1, .1), 10L),
                list(c(1L, NA_integer_), c(.1, .2), 10L),
                list(c(1L, 0L), c(.1, Inf), 10L), list(integer(), numeric(), 0L))
calls <- 0L
audit <- tempfile("pln_fit_")
dir.create(audit)
failing <- make_pln_reuse(function(...) {
  calls <<- calls + 1L
  stop("Injected failure")
}, audit_dir = audit)
for (x in invalid) stopifnot(identical(observe(failing, x), observe(original, x)))
stopifnot(calls == 0L)
stopifnot(identical(observe(failing, ordinary), observe(original, ordinary)), calls == 1L)
stopifnot(identical(observe(fit, ordinary), observe(original, ordinary)))
stopifnot(inherits(try(fit(1:2, .1, 10L), silent = TRUE), "try-error"))

# Five inputs give three bitwise keys, with the third differing by one floating-point unit.
native <- environment(fit)$kernel
for (d in c(1.5, .Machine$integer.max + 1)) {
  stopifnot(grepl("Depth must be", observe(fit, list(1:2, c(.1, .2), d))$value$error),
            grepl("Depth must be", observe(native, list(1:2, c(.1, .2), d))$value$error))
}
stopifnot(grepl("Depth must be", observe(native, list(1:2, c(.1, .2), 0))$value$error))
test_fit <- do.call(native, ordinary)
seen <- test_fit$evaluations
stopifnot(identical(test_fit$fit, do.call(original, ordinary)), seen > 1L,
          test_fit$integrals == seen * 3)
logged <- make_pln_reuse(native, audit_dir = audit)
stopifnot(identical(do.call(logged, ordinary), test_fit$fit))
summarize_pln_reuse(audit)
summary <- read.delim(file.path(dirname(audit), "pln_fit_summary.tsv"))
stopifnot(summary$reference_input_attempts == length(invalid), summary$reference_error_attempts == 1,
          summary$reuse_fits == 1, summary$reuse_integrals == 3 * seen,
          summary$avoided_integrals == 2 * seen, all.equal(summary$reuse_fraction, 0.4))
args <- commandArgs(TRUE)
if (length(args)) {
  inputs <- readRDS(args[1])
  for (x in inputs) stopifnot(identical(fit(x$y, x$rate, x$depth), original(x$y, x$rate, x$depth)))
  cat("Frozen fits matched entry by entry", length(inputs), "\n")
}
cat("Input routing, fault injection, bitwise keys and repeated objective evaluation tests passed\n")
