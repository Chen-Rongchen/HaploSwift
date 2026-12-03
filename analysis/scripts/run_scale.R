#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(Matrix)
  library(data.table)
  library(numbat)
})
ref_hca <- numbat::ref_hca
opt <- OptionParser()
opt <- add_option(opt, "--cells", type = "character")
opt <- add_option(opt, "--count_rds", type = "character")
opt <- add_option(opt, "--allele_rds", type = "character")
opt <- add_option(opt, "--outdir", type = "character")
opt <- add_option(opt, "--profdir", type = "character")
opt <- add_option(opt, "--ncores", type = "integer", default = 16)
opt <- add_option(opt, "--seed", type = "integer", default = 1)
opt <- add_option(opt, "--plot", type = "character", default = "FALSE")
opt <- add_option(opt, "--backend", type = "character", default = "c1")
opt <- add_option(opt, "--c1_call_log", type = "character", default = "FALSE")
opt <- add_option(opt, "--pln_fit", type = "character", default = "reference")
args <- parse_args(opt)
parse_bool <- function(x) toupper(as.character(x)) %in% c("TRUE", "T", "1", "YES")
do_plot <- parse_bool(args$plot)
c1_call_log <- parse_bool(args$c1_call_log)
benchmark <- identical(Sys.getenv("HAPLOSWIFT_BENCHMARK"), "1")
dir.create(args$outdir, showWarnings = FALSE, recursive = TRUE)
dir.create(args$profdir, showWarnings = FALSE, recursive = TRUE)
status_path <- file.path(args$profdir, "inference_status.json")
unlink(status_path)

root <- Sys.getenv("HAPLOSWIFT_ROOT", unset = "")
if (!nzchar(root)) root <- normalizePath(file.path(getwd()))
source(file.path(root, "analysis/scripts/inference_status.R"), local = TRUE)
# Both CLI backends use the pinned upstream functions. Scope the checked
# collector to their two HMM maps, leaving all other parallel calls alone.
hmm_namespace <- environment(run_numbat)
hmm_scope <- new.env(parent = hmm_namespace)
sys.source(file.path(root, "analysis/core/R/group_hmm_apply.R"), envir = hmm_scope)
hmm_scope$mclapply <- hmm_scope$group_hmm_apply
for (hmm_name in c("run_group_hmms", "find_common_diploid")) {
  hmm_function <- get(hmm_name, envir = hmm_namespace)
  environment(hmm_function) <- hmm_scope
  utils::assignInNamespace(hmm_name, hmm_function, ns = hmm_namespace)
}

source(file.path(root, "analysis/patches/final_clone_filter/attach.R"), local = FALSE)
if (identical(args$backend, "c1")) {
  if (isTRUE(c1_call_log)) {
    Sys.setenv(HAPLOSWIFT_P1_C1_LOGDIR = args$profdir)
  } else {
    Sys.unsetenv("HAPLOSWIFT_P1_C1_LOGDIR")
  }
  Sys.setenv(HAPLOSWIFT_P1_BACKEND = "native")
  Sys.setenv(HAPLOSWIFT_P1_C2_LLR = "reference")
  source(file.path(root, "analysis/patches/p1_c1/attach_p1_c1.R"), local = FALSE)
} else if (!identical(args$backend, "e1")) {
  stop("The HMM backend must be e1 or c1")
}

# Clear a stale summary when switching to the original fit in the same output directory. Keep per-process records.
fit_summary <- file.path(args$profdir, "pln_fit_summary.tsv")
if (file.exists(fit_summary)) unlink(fit_summary)
if (identical(args$pln_fit, "reuse")) {
  source(file.path(root, "analysis/patches/pln_fit_reuse/attach.R"), local = TRUE)
  fit_audit <- tempfile("pln_fit_", tmpdir = args$profdir)
  dir.create(fit_audit)
  attach_pln_reuse(root, fit_audit)
} else if (!identical(args$pln_fit, "reference")) {
  stop("pln_fit must be reference or reuse")
}
message("[pln_fit] ", args$pln_fit)

# Record object sizes at get_exp_sc and get_exp_post.
scale_log <- file.path(args$profdir, "stage.tsv")
write_stage <- function(stage, extra = "") {
  rec <- data.frame(
    unix_ts = sprintf("%.6f", as.numeric(Sys.time())),
    pid = Sys.getpid(),
    stage = stage,
    extra = as.character(extra),
    stringsAsFactors = FALSE
  )
  write.table(rec, scale_log, sep = "\t", quote = FALSE, row.names = FALSE,
              col.names = !file.exists(scale_log), append = file.exists(scale_log))
}
ns <- asNamespace("numbat")
if (exists("get_exp_sc", ns, inherits = FALSE)) {
  orig_sc <- get("get_exp_sc", ns)
  sc_wrap <- function(...) {
    write_stage("get_exp_sc_enter")
    ans <- orig_sc(...)
    bytes <- as.numeric(object.size(ans))
    write_stage("get_exp_sc_end", sprintf("nrow=%s;ncol=%s;bytes=%s", nrow(ans), ncol(ans), bytes))
    ans
  }
  unlockBinding("get_exp_sc", ns); assign("get_exp_sc", sc_wrap, ns); lockBinding("get_exp_sc", ns)
}
round_evaluated <- 0L
if (exists("get_exp_post", ns, inherits = FALSE)) {
  orig_post <- get("get_exp_post", ns)
  post_wrap <- function(...) {
    write_stage("get_exp_post_enter")
    ans <- orig_post(...)
    # Numbat 1.5.2 calls get_exp_post in each round. Record the last observed round
    # as completed when run_numbat returns Success.
    round_evaluated <<- get("i", envir = parent.frame(), inherits = FALSE)
    write_stage("get_exp_post_end", if (!is.null(ans)) as.character(NROW(ans)) else "NULL")
    ans
  }
  unlockBinding("get_exp_post", ns); assign("get_exp_post", post_wrap, ns); lockBinding("get_exp_post", ns)
}

if (exists("expected_nni", inherits = FALSE)) {
  fit <- get("fit_lnpois_cpp", environment(ns$get_exp_likelihoods), inherits = FALSE)
  stopifnot(identical(args$backend, "c1"), .p1_c1_env$backend == "native",
            identical(.p2_pln$k, 40L), identical(args$pln_fit, "reuse"),
            identical(orig_post, sparse_post), identical(ape::nj, dispatch_nj),
            identical(body(fit), body(make_pln_reuse(NULL))))
  dlls <- vapply(getLoadedDLLs(), function(x) x[["path"]], "")
  numeric_dll <- dlls[grepl("src_cache", dlls, fixed = TRUE)]
  stopifnot(all(vapply(c("p1_c1", "p2_pln_agh", "pln_fit_reuse"), function(p)
    any(grepl(file.path(p, "src_cache"), numeric_dll, fixed = TRUE)), logical(1))))
  dll_paths <- c(scistreer = dlls[["scistreer"]], numeric_dll, ccphylo = ccphylo)
  bin_key <- function(p) {
    if (grepl("/src_cache/", p, fixed = TRUE)) return(basename(sub("/src_cache/.*", "", p)))
    basename(p)
  }
  bins <- data.frame(component = unname(vapply(dll_paths, bin_key, "")), path = unname(dll_paths),
                     sha256 = unname(vapply(dll_paths, function(p) digest::digest(file = p, algo = "sha256"), "")))
  fwrite(bins, file.path(args$profdir, "fixed_binaries.tsv"), sep = "\t")
  verify <- function(actual, expected) {
    expected <- fread(expected)
    stopifnot(!anyDuplicated(actual$component), !anyDuplicated(expected$component),
              setequal(actual$component, expected$component),
              identical(actual$sha256, expected$sha256[match(actual$component, expected$component)]))
  }
  verify(bins, file.path(dirname(ccphylo), "binaries.tsv"))
  funcs <- list(perform_nni = sc$perform_nni, sparse_post = orig_post, nj = ape::nj,
                c1 = ns$approx_theta_post, agh40 = hahmmr::l_lnpois, reuse = fit)
  signatures <- data.frame(component = names(funcs), sha256 = unname(vapply(funcs, fn_hash, "")),
                           namespace_nni = getNamespaceInfo(sc, "path"))
  fwrite(signatures, file.path(args$profdir, "fixed_functions.tsv"), sep = "\t")
  verify(signatures, file.path(fixed_dir, "functions.tsv"))
}
cells <- readLines(args$cells)
cells <- cells[nzchar(cells)]
count_mat <- readRDS(args$count_rds)
df_allele <- readRDS(args$allele_rds)
if (is.data.table(df_allele)) df_allele <- as.data.frame(df_allele)
missing <- setdiff(cells, colnames(count_mat))
if (length(missing)) stop("Cell barcodes missing from the count matrix: ", paste(head(missing, 5), collapse = ","))
count_mat <- count_mat[, cells, drop = FALSE]
df_allele <- df_allele[as.character(df_allele$cell) %in% cells, , drop = FALSE]
overlap <- length(intersect(colnames(count_mat), unique(as.character(df_allele$cell))))
qc <- data.frame(
  n_cells = ncol(count_mat),
  n_genes = nrow(count_mat),
  n_allele_rows = nrow(df_allele),
  n_allele_cells = length(unique(df_allele$cell)),
  n_overlap = overlap,
  has_cM = "cM" %in% names(df_allele),
  backend = args$backend,
  pln_fit = args$pln_fit,
  plot = do_plot,
  ncores = args$ncores,
  seed = args$seed,
  stringsAsFactors = FALSE
)
fwrite(qc, file.path(args$profdir, "input_qc.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(args$profdir, "sessionInfo.txt"))
set.seed(args$seed)
rng_kind <- RNGkind()
writeLines(c(
  paste("seed", args$seed),
  paste("RNGkind", rng_kind[[1]]),
  paste("normal.kind", rng_kind[[2]]),
  paste("sample.kind", rng_kind[[3]])
), file.path(args$profdir, "rng.txt"))
message("Inference input: cells=", qc$n_cells, " genes=", qc$n_genes,
        " allele_rows=", qc$n_allele_rows, " overlapping_cells=", qc$n_overlap,
        " backend=", args$backend, " plot=", do_plot,
        " seed=", args$seed, " RNGkind=", paste(rng_kind, collapse = ","))

write_stage("run_numbat_enter", paste0("n_cells=", qc$n_cells))
t0 <- proc.time()
nb <- run_numbat(
  count_mat = count_mat,
  lambdas_ref = ref_hca,
  df_allele = df_allele,
  genome = "hg38",
  t = 1e-5,
  ncores = args$ncores,
  ncores_nni = args$ncores,
  plot = do_plot,
  out_dir = args$outdir
)
elapsed <- proc.time() - t0
write_stage("run_numbat_end")
outcome <- inference_status(nb, round_evaluated)
if (identical(args$pln_fit, "reuse")) {
  summarize_pln_reuse(fit_audit)
  counts <- fread(fit_summary)
  outcome$pln_fallbacks <- list(reference_input = counts$reference_input_attempts,
                               reference_error = counts$reference_error_attempts)
}
if (benchmark) {
  if (exists("expected_nni", inherits = FALSE)) {
    handoff <- fread(file.path(args$profdir, "fixed_handoff.tsv"))
    check_benchmark_outcome(outcome, handoff, counts)
  } else {
    check_benchmark_outcome(outcome)
  }
}
saveRDS(nb, file.path(args$outdir, "numbat_result.rds"))
fwrite(data.frame(
  user_sec = unname(elapsed[["user.self"]]),
  sys_sec = unname(elapsed[["sys.self"]]),
  elapsed_sec = unname(elapsed[["elapsed"]]),
  child_user_sec = unname(elapsed[["user.child"]]),
  child_sys_sec = unname(elapsed[["sys.child"]]),
  ncores = args$ncores,
  plot = do_plot,
  seed = args$seed,
  backend = args$backend,
  pln_fit = args$pln_fit,
  n_cells = qc$n_cells
), file.path(args$profdir, "proc_time.tsv"), sep = "\t")
writeLines(list.files(args$outdir, recursive = TRUE), file.path(args$profdir, "output_files.txt"))
status_tmp <- tempfile(".inference_status-", tmpdir = args$profdir)
jsonlite::write_json(outcome, status_tmp, auto_unbox = TRUE)
stopifnot(file.rename(status_tmp, status_path))
message(if (outcome$status == "SUCCESS") "Inference finished: " else "Inference NO_CNV: ", args$outdir)
message("elapsed(s): ", unname(elapsed[["elapsed"]]))
