# Reconstruct one cell's counts from the sparse matrix and shared segment annotation.
sparse_annotation <- function(make_sc, segs_consensus, count_mat, gtf, segs_loh) {
  first <- count_mat[, 1L, drop = FALSE]
  value <- make_sc(segs_consensus, first, gtf, segs_loh)
  value[[colnames(first)]] <- NULL
  attr(value, "count_rows") <- match(value$gene, rownames(count_mat))
  stopifnot(!anyNA(attr(value, "count_rows")))
  value
}


select_sparse_cell <- function(annotation, count_mat, cell) {
    cols <- c("gene", "seg", "CHROM", "cnv_state", "loh", "seg_start", "seg_end")
    value <- annotation[, cols]
    attr(value, "count_rows") <- NULL
    value$Y_obs <- as.numeric(count_mat[attr(annotation, "count_rows"), cell])
    value
  }

core_nj <- function(D, ncores) {
  packed <- Sys.getenv("HS_CORE_CCPHYLO_PACKED")
  text <- Sys.getenv("HS_CORE_CCPHYLO")
  ccphylo <- text
  if (!nzchar(ccphylo)) {
    ccphylo <- if (nzchar(packed)) file.path(dirname(packed), "ccphylo") else Sys.which("ccphylo")
  }
  path <- tempfile(fileext = ".phy")
  nwk <- tempfile(fileext = ".nwk")
  on.exit(unlink(c(path, nwk)))
  n <- attr(D, "Size")
  labels <- attr(D, "Labels")
  write_distance <- function() {
    con <- file(path, "w")
    on.exit(close(con))
    writeLines(as.character(n), con)
    for (j in seq_len(n)) {
      k <- seq_len(j - 1L)
      ids <- as.double(n) * (k - 1) - k * (k - 1) / 2 + j - k
      writeLines(paste(c(sprintf("t%05d", j), sprintf("%.17g", D[ids])), collapse = "\t"), con)
    }
    TRUE
  }
  input <- path
  env <- character()
  if (nzchar(packed) && !nzchar(text) && n >= 3L) {
    con <- file(path, "wb")
    tryCatch({
      writeBin(as.integer(n), con)
      writeBin(as.double(D), con)
    }, finally = close(con))
    ccphylo <- packed
    input <- "/dev/null"
    env <- paste0("HS_PACKED_DIST=", shQuote(path))
  } else {
    job <- parallel::mcparallel(write_distance(), mc.set.seed = FALSE, silent = TRUE)
    result <- parallel::mccollect(job)
    if (length(result) != 1L || !identical(result[[1L]], TRUE)) stop("The distance export subprocess failed")
  }
  status <- system2(ccphylo, c("tree", "-m", "dnj", "-f", "2", "-t", ncores,
                              "-x", "9", "-i", shQuote(input), "-o", shQuote(nwk)), env = env)
  stopifnot(status == 0L)
  tr <- ape::read.tree(nwk)
  idx <- as.integer(sub("^t", "", tr$tip.label))
  stopifnot(identical(sort(idx), seq_len(n)))
  tips <- tr$edge <= n
  tr$edge[tips] <- idx[tr$edge[tips]]
  tr$tip.label <- labels
  tr
}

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


core_fit <- make_pln_reuse(fit_pln_reuse)
core_numeric <- new.env(parent=emptyenv())
l_lnpois <- function(Y_obs, lambda_ref, d, mu, sig, phi=1) {
    core_numeric$score(Y_obs, lambda_ref, d, mu, sig, phi)
}

cell_core_fit <- make_pln_reuse(function(y,ref,d){ z<-fit_moments(y,ref,d); if(!z$converged) stop('Baseline optimization did not converge'); z }, original=core_fit)
