# Load the separately installed branch-length patch before loading Numbat.
root <- normalizePath(Sys.getenv("HAPLOSWIFT_ROOT"))
fixed_dir <- file.path(root, "analysis/patches/fixed_v02")
fixed_lib <- file.path(R.home(), "haploswift-fixed")
options(haploswift.native.root = file.path(fixed_lib, "native"))
.libPaths(c(fixed_lib, .libPaths()))
sc <- loadNamespace("scistreer", lib.loc = fixed_lib)
fn_hash <- function(f) {
  text <- paste(deparse(f, width.cutoff = 500L, control = "keepInteger"), collapse = "\n")
  digest::digest(text, algo = "sha256", serialize = FALSE)
}
expected_nni <- "bf6e50a989552c0640e21ca1b91a77d160a49726ec680c458bb300d5e74d38a7"
stopifnot(normalizePath(getNamespaceInfo(sc, "path")) == normalizePath(file.path(fixed_lib, "scistreer")),
          fn_hash(sc$perform_nni) == expected_nni)
ns <- loadNamespace("numbat")
stopifnot(getRversion() == "4.4.3", packageVersion("numbat") == "1.5.2",
          identical(get("perform_nni", environment(ns$run_numbat)), sc$perform_nni))
ccphylo <- file.path(dirname(dirname(R.home())), "libexec/haploswift/ccphylo")
stopifnot(digest::digest(file = ccphylo, algo = "sha256") ==
            "eb269f5020efd601cac9b0972df421b0dc77708ce434c914250715da213f13cc")
source(file.path(fixed_dir, "sparse_exp_post.R"))
scope <- new.env(parent = ns)
scope$get_exp_sc <- function(segs_consensus, count_mat, gtf, segs_loh = NULL) {
  sparse_annotation(ns$get_exp_sc, segs_consensus, count_mat, gtf, segs_loh)
}
sparse_post <- compiler::cmpfun(sparse_exp_post(ns$get_exp_post, scope))
assignInNamespace("get_exp_post", sparse_post, ns = "numbat")

# Replace the seed-tree NJ call while retaining rooting, scoring and candidate selection.
fixed_nj <- function(D) {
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
  begin <- Sys.time()
  job <- parallel::mcparallel(write_distance(), mc.set.seed = FALSE, silent = TRUE)
  result <- parallel::mccollect(job)
  if (length(result) != 1L || !identical(result[[1L]], TRUE)) stop("The distance export subprocess failed")
  ready <- Sys.time()
  status <- system2(ccphylo, c("tree", "-m", "dnj", "-f", "2", "-t", args$ncores,
                              "-x", "9", "-i", shQuote(path), "-o", shQuote(nwk)))
  stopifnot(status == 0L)
  tr <- ape::read.tree(nwk)
  idx <- as.integer(sub("^t", "", tr$tip.label))
  stopifnot(identical(sort(idx), seq_len(n)))
  tips <- tr$edge <= n
  tr$edge[tips] <- idx[tr$edge[tips]]
  tr$tip.label <- labels
  rec <- data.frame(parent_pid = Sys.getpid(), export_pid = job$pid, tips = n,
                    export_begin = as.numeric(begin), export_end = as.numeric(ready),
                    read_end = as.numeric(Sys.time()), export_result = "success", dnj_exit = status)
  file <- file.path(args$profdir, "fixed_handoff.tsv")
  data.table::fwrite(rec, file, sep = "\t", append = file.exists(file))
  tr
}
original_nj <- ape::nj
dispatch_nj <- function(X) {
  if (identical(sys.call(), quote(ape::nj(dist_mat)))) return(fixed_nj(X))
  original_nj(X)
}
assignInNamespace("nj", dispatch_nj, ns = "ape")
Sys.setenv(HAPLOSWIFT_PLN_BACKEND = "agh40")
source(file.path(root, "analysis/scripts/run_scale_pln.R"))
