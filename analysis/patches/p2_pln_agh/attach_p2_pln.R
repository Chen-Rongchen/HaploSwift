#
#
#

pln_patch_version <- "p2_pln_agh.1"

pln_patch_dir <- (function() {
  if (sys.nframe() >= 1) {
    for (i in sys.nframe():1) {
      f <- sys.frame(i)
      if (!is.null(f$ofile)) return(dirname(normalizePath(f$ofile)))
    }
  }
  file.path(Sys.getenv("HAPLOSWIFT_ROOT", unset = "."), "analysis/patches/p2_pln_agh")
})()

pln_unlock_assign <- function(env, name, value) {
  if (bindingIsLocked(name, env)) unlockBinding(name, env)
  assign(name, value, envir = env)
  lockBinding(name, env)
}

pln_rebind <- function(pkg, name, new_fun) {
  ns <- asNamespace(pkg)
  envs <- list()
  if (exists(name, envir = ns, inherits = FALSE)) envs[[length(envs) + 1L]] <- ns
  imp <- parent.env(ns)
  if (exists(name, envir = imp, inherits = FALSE)) envs[[length(envs) + 1L]] <- imp
  exp_name <- paste0("package:", pkg)
  if (exp_name %in% search()) {
    ex <- as.environment(exp_name)
    if (exists(name, envir = ex, inherits = FALSE)) envs[[length(envs) + 1L]] <- ex
  }
  if (!length(envs)) return(0L)
  for (e in envs) pln_unlock_assign(e, name, new_fun)
  length(envs)
}

pln_load_kernel <- function() {
  env <- new.env(parent = baseenv())
  installed <- getOption("haploswift.native.root")
  cache <- file.path(if (is.null(installed)) tempdir() else installed, "p2_pln_agh/src_cache")
  if (!is.null(installed) && !isTRUE(getOption("haploswift.sealing"))) {
    sys.source(file.path(cache, "load.R"), envir = env)
  } else {
    Rcpp::sourceCpp(file.path(pln_patch_dir, "pln_kernel_b1_v4.cpp"), env = env, cacheDir = cache)
  }
  env
}

# Cache the probabilists' Gauss–Hermite nodes.
pln_nodes <- function(kern, n) {
  key <- paste0(".pln_nodes_", n)
  if (exists(key, envir = .GlobalEnv, inherits = FALSE)) return(get(key, envir = .GlobalEnv))
  nd <- kern$gh_nodes_prob(n)
  assign(key, nd, envir = .GlobalEnv)
  nd
}

# Construct the l_lnpois replacement.
pln_make_lnpois <- function(kern, nd, logdir, backend) {
  force(kern); force(nd); force(logdir); force(backend)
  logw <- log(nd$w); nx <- nd$x
  function(Y_obs, lambda_ref, d, mu, sig, phi = 1) {
    if (any(sig <= 0, na.rm = TRUE)) {
      stop(sprintf("negative sigma. value: %s", paste(unique(sig[sig <= 0]), collapse = ",")))
    }
    my <- mu + log(phi * d * lambda_ref)
    if (anyNA(Y_obs) || anyNA(my) || any(!is.finite(my)) || anyNA(sig)) {
      stop("dpoilog: Parameters cannot be NA")
    }
    if (!nzchar(logdir)) {
      lp <- kern$pln_logp_b1_fast(as.integer(Y_obs), as.numeric(my), as.numeric(sig), nx, logw)
      if (anyNA(lp)) stop("dpoilog: all parameters should be finite")
      return(sum(lp))
    }
    t0 <- proc.time()[["elapsed"]]
    lp <- kern$pln_logp_b1_fast(as.integer(Y_obs), as.numeric(my), as.numeric(sig), nx, logw)
    dt <- proc.time()[["elapsed"]] - t0
    path <- file.path(logdir, sprintf("pln_calls_%s.tsv", Sys.getpid()))
    if (!file.exists(path)) cat("backend\tversion\tpid\telapsed_sec\tn\n", file = path, sep = "")
    cat(sprintf("%s\t%s\t%d\t%.6f\t%d\n", backend, pln_patch_version, Sys.getpid(), dt, length(Y_obs)),
        file = path, append = TRUE)
    if (anyNA(lp)) stop("dpoilog: all parameters should be finite")
    sum(lp)
  }
}

pln_attach <- function(backend = NULL, logdir = NULL) {
  if (is.null(backend)) backend <- Sys.getenv("HAPLOSWIFT_PLN_BACKEND", unset = "reference")
  if (is.null(logdir))  logdir  <- Sys.getenv("HAPLOSWIFT_PLN_LOGDIR", unset = "")
  backend <- tolower(trimws(backend))
  if (backend %in% c("", "reference", "ref", "0", "false")) {
    message("[p2_pln] backend=reference: using the original l_lnpois")
    assign(".p2_pln", list(backend = "reference", version = pln_patch_version), envir = .GlobalEnv)
    return(invisible(FALSE))
  }
  k <- switch(backend, agh20 = 20L, agh40 = 40L, agh60 = 60L, agh80 = 80L, NA_integer_)
  if (is.na(k)) stop("Unknown backend: ", backend, " (expected agh20, agh40, agh60, agh80 or reference)")
  if (!requireNamespace("Rcpp", quietly = TRUE)) stop("Rcpp is required")
  loadNamespace("hahmmr"); loadNamespace("numbat")

  kern <- pln_load_kernel()
  nd <- pln_nodes(kern, k)
  new_fun <- pln_make_lnpois(kern, nd, logdir, backend)
  attr(new_fun, "pln_patch") <- TRUE

  envs_h <- pln_rebind("hahmmr", "l_lnpois", new_fun)
  envs_n <- pln_rebind("numbat", "l_lnpois", new_fun)

  ok <- isTRUE(attr(get("l_lnpois", envir = asNamespace("hahmmr"), inherits = FALSE), "pln_patch"))
  if (!ok) stop("Failed to bind the AGH likelihood")

  assign(".p2_pln", list(backend = backend, k = k, version = pln_patch_version,
                         envs_h = envs_h, envs_n = envs_n, logdir = logdir),
         envir = .GlobalEnv)
  if (nzchar(logdir)) {
    writeLines(c(
      paste("version", pln_patch_version),
      paste("backend", backend),
      paste("nodes", k),
      paste("parent_pid", Sys.getpid()),
      paste("logdir", logdir),
      paste("rebound_hahmmr", envs_h),
      paste("rebound_numbat", envs_n),
      paste("verified_in_hahmmr_ns", ok),
      paste("hahmmr", as.character(utils::packageVersion("hahmmr"))),
      paste("numbat", as.character(utils::packageVersion("numbat"))),
      paste("r_version", R.version.string),
      paste("fork_safe", "rebind happens before any mclapply")
    ), file.path(logdir, "pln_attach.txt"))
  }
  message(sprintf("[p2_pln] backend=%s (%d nodes); hahmmr bindings: %d, Numbat bindings: %d",
                  backend, k, envs_h, envs_n))
  invisible(TRUE)
}

if (!identical(Sys.getenv("HAPLOSWIFT_PLN_AUTOSOURCE", unset = "1"), "0")) {
  pln_attach()
}
