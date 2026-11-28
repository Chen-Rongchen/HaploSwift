# Preserve the original handling of empty, all-zero and other inputs ineligible for reuse.
make_pln_reuse <- function(kernel, original = hahmmr::fit_lnpois_cpp, audit_dir = NULL) {
  force(kernel)
  force(original)
  force(audit_dir)
  record <- function(route, evaluations = NA_integer_, calls = NA_real_, avoided = NA_real_) {
    if (is.null(audit_dir)) return(invisible(NULL))
    path <- file.path(audit_dir, paste0("worker_", Sys.getpid(), ".tsv"))
    if (!file.exists(path)) cat("route\tevaluations\tintegrals\tavoided\n", file = path)
    cat(paste(route, evaluations, calls, avoided, sep = "\t"), "\n", sep = "", file = path, append = TRUE)
  }
  function(Y_obs, lambda_ref, d) {
    if (length(lambda_ref) < length(Y_obs))
      stop("The reference expression vector is shorter than the count vector") # Native quadrature indexes both by count.
    if (length(d) == 1L && is.finite(d) && (d != trunc(d) || abs(d) > .Machine$integer.max))
      stop("Depth must be an integer within the R integer range")
    eligible <- length(Y_obs) > 0L && length(Y_obs) == length(lambda_ref) &&
      length(d) == 1L && is.finite(d) && d > 0 && all(is.finite(Y_obs)) &&
      all(is.finite(lambda_ref)) && all(lambda_ref > 0) && all(Y_obs >= 0) &&
      all(Y_obs == trunc(Y_obs)) && any(Y_obs > 0)
    if (!eligible) {
      record("reference_input")
      return(original(Y_obs, lambda_ref, d))
    }
    result <- tryCatch(kernel(Y_obs, lambda_ref, d), error = identity)
    if (inherits(result, "error")) {
      record("reference_error")
      message("[pln_fit] Reuse fit failed. Falling back to the original fit: ", conditionMessage(result))
      return(original(Y_obs, lambda_ref, d))
    }
    total <- as.double(length(Y_obs)) * result$evaluations
    record("reuse", result$evaluations, result$integrals, total - result$integrals)
    result$fit
  }
}

build_pln_reuse <- function(root) {
  dir <- file.path(root, "analysis/patches/pln_fit_reuse")
  env <- new.env(parent = baseenv())
  installed <- getOption("haploswift.native.root")
  cache <- file.path(if (is.null(installed)) tempdir() else installed, "pln_fit_reuse/src_cache")
  if (!is.null(installed) && !isTRUE(getOption("haploswift.sealing"))) {
    sys.source(file.path(cache, "load.R"), envir = env)
    return(env$fit_pln_reuse)
  }
  # Use the validated compiler for this optional kernel build.
  compiler <- system2("pixi", c("run", "--locked", "--manifest-path",
    shQuote(file.path(dir, "toolchain/pixi.toml")), "sh", "-c",
    shQuote("command -v x86_64-conda-linux-gnu-c++")), stdout = TRUE)
  if (!is.null(attr(compiler, "status")) || length(compiler) != 1L || !file.exists(compiler))
    stop("Could not find the locked compiler for the PLN reuse backend")
  makevars <- tempfile()
  old <- Sys.getenv("R_MAKEVARS_USER", unset = NA_character_)
  on.exit({
    if (is.na(old)) Sys.unsetenv("R_MAKEVARS_USER") else Sys.setenv(R_MAKEVARS_USER = old)
    unlink(makevars)
  })
  writeLines(paste(c("CXX =", "CXX17 ="), shQuote(compiler)), makevars)
  Sys.setenv(R_MAKEVARS_USER = makevars)
  Rcpp::sourceCpp(file.path(dir, "fit.cpp"), env = env, cacheDir = cache)
  env$fit_pln_reuse
}

attach_pln_reuse <- function(root, audit_dir = NULL) {
  kernel <- build_pln_reuse(root)
  # Replace only the expression likelihood's fit dependency. Other hahmmr calls keep their environments.
  ns <- asNamespace("numbat")
  likelihood <- get("get_exp_likelihoods", ns)
  scope <- new.env(parent = environment(likelihood))
  scope$fit_lnpois_cpp <- make_pln_reuse(kernel, audit_dir = audit_dir)
  environment(likelihood) <- scope
  assignInNamespace("get_exp_likelihoods", likelihood, ns = "numbat")
}

summarize_pln_reuse <- function(dir) {
  files <- list.files(dir, pattern = "^worker_[0-9]+\\.tsv$", full.names = TRUE)
  attempts <- data.table::rbindlist(lapply(files, data.table::fread))
  used <- attempts$route == "reuse"
  calls <- sum(as.double(attempts$integrals[used]))
  avoided <- sum(as.double(attempts$avoided[used]))
  data.table::fwrite(data.frame(
    audit_directory = basename(dir), reuse_fits = sum(used),
    reference_input_attempts = sum(attempts$route == "reference_input"),
    reference_error_attempts = sum(attempts$route == "reference_error"),
    reuse_objective_evaluations = sum(as.double(attempts$evaluations[used])),
    reuse_integrals = calls, avoided_integrals = avoided,
    reuse_fraction = if (calls + avoided > 0) avoided / (calls + avoided) else NA_real_
  ), file.path(dirname(dir), "pln_fit_summary.tsv"), sep = "\t")
}
