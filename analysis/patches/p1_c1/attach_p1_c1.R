
p1_c1_this_dir <- (function() {
  if (sys.nframe() >= 1) {
    for (i in sys.nframe():1) {
      f <- sys.frame(i)
      if (!is.null(f$ofile)) {
        return(dirname(normalizePath(f$ofile)))
      }
    }
  }
  file.path(Sys.getenv("HAPLOSWIFT_ROOT", unset = "."), "analysis/patches/p1_c1")
})()

p1_c1_unlock_assign <- function(env, name, wrapped) {
  if (bindingIsLocked(name, env)) {
    unlockBinding(name, env)
  }
  assign(name, wrapped, envir = env)
  lockBinding(name, env)
}

p1_c1_target_envs <- function(pkg, name) {
  ns <- asNamespace(pkg)
  envs <- list()
  if (exists(name, envir = ns, inherits = FALSE)) {
    envs[[length(envs) + 1]] <- ns
  }
  imp <- parent.env(ns)
  if (exists(name, envir = imp, inherits = FALSE)) {
    envs[[length(envs) + 1]] <- imp
  }
  exp_name <- paste0("package:", pkg)
  if (exp_name %in% search()) {
    exp <- as.environment(exp_name)
    if (exists(name, envir = exp, inherits = FALSE)) {
      envs[[length(envs) + 1]] <- exp
    }
  }
  envs
}

p1_c1_rebind <- function(pkg, name, new_fun) {
  envs <- p1_c1_target_envs(pkg, name)
  if (length(envs) == 0) {
    stop(sprintf("%s namespace and imports do not contain %s", pkg, name))
  }
  orig <- get(name, envir = envs[[1]], inherits = FALSE)
  for (env in envs) {
    p1_c1_unlock_assign(env, name, new_fun)
  }
  orig
}

p1_c1_load_cpp <- function(patch_dir) {
  env <- new.env(parent = baseenv())
  installed <- getOption("haploswift.native.root")
  cache <- file.path(if (is.null(installed)) tempdir() else installed, "p1_c1/src_cache")
  if (!is.null(installed) && !isTRUE(getOption("haploswift.sealing"))) {
    sys.source(file.path(cache, "load.R"), envir = env)
  } else {
    Rcpp::sourceCpp(file.path(patch_dir, "allele_likelihood.cpp"), env = env, cacheDir = cache)
  }
  env
}

p1_c1_log_path <- function(logdir, kind) {
  file.path(logdir, sprintf("p1c1_%s_%s.tsv", kind, Sys.getpid()))
}

p1_c1_log_ensure <- function(path, header) {
  if (!file.exists(path)) {
    cat(header, file = path, sep = "\n")
  }
}

p1_c1_log_row <- function(path, values) {
  cat(paste(values, collapse = "\t"), "\n", file = path, sep = "", append = TRUE)
}

p1_c1_attach <- function(patch_dir, logdir = "", backend = NULL) {
  if (!requireNamespace("numbat", quietly = TRUE)) {
    stop("Numbat is required")
  }
  if (!requireNamespace("Rcpp", quietly = TRUE)) {
    stop("Rcpp is required")
  }
  loadNamespace("numbat")
  if (is.null(backend) || !nzchar(backend)) {
    backend <- Sys.getenv("HAPLOSWIFT_P1_BACKEND", unset = "native")
  }
  if (!backend %in% c("native", "reference")) {
    stop(sprintf("Unknown HAPLOSWIFT_P1_BACKEND=%s; expected native or reference", backend))
  }
  cpp <- p1_c1_load_cpp(patch_dir)
  if (is.null(logdir) || !nzchar(logdir)) {
    logdir <- Sys.getenv("HAPLOSWIFT_P1_C1_LOGDIR", unset = "")
  }
  if (nzchar(logdir)) {
    dir.create(logdir, showWarnings = FALSE, recursive = TRUE)
  }

  patch_env <- new.env(parent = asNamespace("numbat"))
  patch_env$make_allele_lik_ctx_cpp <- cpp$make_allele_lik_ctx_cpp
  patch_env$allele_loglik_cpp <- cpp$allele_loglik_cpp
  patch_env$backend <- backend
  patch_env$logdir <- logdir
  patch_env$p1_c1_log_path <- p1_c1_log_path
  patch_env$p1_c1_log_ensure <- p1_c1_log_ensure
  patch_env$p1_c1_log_row <- p1_c1_log_row

  orig_approx <- get("approx_theta_post", envir = asNamespace("numbat"), inherits = FALSE)
  orig_retest <- get("retest_cnv", envir = asNamespace("numbat"), inherits = FALSE)
  patch_env$orig_approx <- orig_approx
  patch_env$orig_retest <- orig_retest

  approx_fun <- eval(quote({
    function(pAD, DP, p_s, lower = 0.001, upper = 0.499, start = 0.25, gamma = 20) {
      t0 <- proc.time()[["elapsed"]]
      t0_wall <- Sys.time()
      gamma <- unique(gamma)
      if (length(gamma) > 1) {
        stop("gamma has to be a single value")
      }
      if (length(pAD) <= 10) {
        out <- tibble(theta_mle = 0, theta_sigma = 0)
        if (nzchar(logdir)) {
          path <- p1_c1_log_path(logdir, "approx_theta")
          p1_c1_log_ensure(path, "ts_start\tts_end\tpid\telapsed_sec\tn_snp\tbackend\tearly_return")
          ts_end <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
          p1_c1_log_row(path, c(format(t0_wall, "%Y-%m-%d %H:%M:%S"), ts_end, Sys.getpid(), proc.time()[["elapsed"]] - t0, length(pAD), backend, 1))
        }
        return(out)
      }
      if (identical(backend, "native")) {
        ctx <- make_allele_lik_ctx_cpp(pAD, DP, p_s, gamma)
        fit <- optim(
          start,
          function(theta) {
            -allele_loglik_cpp(ctx, theta)
          },
          method = "L-BFGS-B",
          lower = lower,
          upper = upper,
          hessian = TRUE
        )
      } else {
        fit <- optim(
          start,
          function(theta) {
            -calc_allele_lik(pAD, DP, p_s, theta, gamma)
          },
          method = "L-BFGS-B",
          lower = lower,
          upper = upper,
          hessian = TRUE
        )
      }
      mu <- fit$par
      sigma <- sqrt(as.numeric(1 / (fit$hessian)))
      if (is.na(sigma)) {
        sigma <- 0
      }
      out <- tibble(theta_mle = mu, theta_sigma = sigma)
      if (nzchar(logdir)) {
        path <- p1_c1_log_path(logdir, "approx_theta")
        p1_c1_log_ensure(path, "ts_start\tts_end\tpid\telapsed_sec\tn_snp\tbackend\tearly_return")
        ts_end <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
        p1_c1_log_row(path, c(format(t0_wall, "%Y-%m-%d %H:%M:%S"), ts_end, Sys.getpid(), proc.time()[["elapsed"]] - t0, length(pAD), backend, 0))
      }
      out
    }
  }), envir = patch_env)

  retest_fun <- eval(quote({
    function(...) {
      t0 <- proc.time()[["elapsed"]]
      t0_wall <- Sys.time()
      out <- orig_retest(...)
      if (nzchar(logdir)) {
        path <- p1_c1_log_path(logdir, "retest_cnv")
        p1_c1_log_ensure(path, "ts_start\tts_end\tpid\telapsed_sec")
        ts_end <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
        p1_c1_log_row(path, c(format(t0_wall, "%Y-%m-%d %H:%M:%S"), ts_end, Sys.getpid(), proc.time()[["elapsed"]] - t0))
      }
      out
    }
  }), envir = patch_env)

  p1_c1_rebind("numbat", "approx_theta_post", approx_fun)
  p1_c1_rebind("numbat", "retest_cnv", retest_fun)

  assign(".p1_c1_env", patch_env, envir = .GlobalEnv)
  if (nzchar(logdir)) {
    writeLines(c(
      paste("pid", Sys.getpid()),
      paste("logdir", logdir),
      paste("backend", backend),
      paste("numbat", as.character(utils::packageVersion("numbat"))),
      paste("hahmmr", as.character(utils::packageVersion("hahmmr"))),
      paste("Rcpp", as.character(utils::packageVersion("Rcpp")))
    ), file.path(logdir, "p1c1_attach.txt"))
  }
  message("Loaded HaploSwift C1 (backend=", backend, ") in this R session")
  invisible(patch_env)
}

p1_c1_logdir <- Sys.getenv("HAPLOSWIFT_P1_C1_LOGDIR", unset = "")
if (isTRUE(getOption("haploswift.p1_c1.autosource", TRUE))) {
  p1_c1_attach(p1_c1_this_dir, p1_c1_logdir)
}
