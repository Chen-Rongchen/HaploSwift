#!/usr/bin/env Rscript
# G4-A inference consistency across arms A/B/C.
# Compares the objects named in the frozen D6 record: consensus segments,
# malignancy classification, clone membership (label-matched), pseudobulk shape.
suppressPackageStartupMessages({ library(data.table) })

base <- commandArgs(trailingOnly = TRUE)[[1]]
arms <- c("A", "B", "C")
nd <- function(a, f) file.path(base, paste0("g4a_", a), "numbat", f)

read_segs <- function(a) {
  d <- fread(nd(a, "segs_consensus_2.tsv"))
  d[, .(seg = paste0(CHROM, ":", seg_start, "-", seg_end),
        state = cnv_state_post)]
}

read_clone <- function(a) fread(nd(a, "clone_post_2.tsv"))

read_bulk <- function(a) {
  f <- nd(a, "bulk_clones_final.tsv.gz")
  if (!file.exists(f)) return(NULL)
  fread(f)
}

cat("===== per-arm object sizes =====\n")
for (a in arms) {
  s <- read_segs(a); cl <- read_clone(a); b <- read_bulk(a)
  cat(sprintf("arm %s: segs=%d clone_labels=%d cells=%d bulk_rows=%s\n",
              a, nrow(s), length(unique(cl$clone_opt)), nrow(cl),
              if (is.null(b)) "NA" else format(nrow(b), big.mark = ",")))
}

cat("\n===== consensus segments =====\n")
sA <- read_segs("A"); sB <- read_segs("B"); sC <- read_segs("C")
cmp_seg <- function(x, y, nx, ny) {
  common <- intersect(x$seg, y$seg)
  only_x <- setdiff(x$seg, y$seg); only_y <- setdiff(y$seg, x$seg)
  m <- merge(x, y, by = "seg", suffixes = c(".x", ".y"))
  diff_state <- sum(m$state.x != m$state.y)
  cat(sprintf("%s vs %s: n=%d/%d common=%d only_%s=%d only_%s=%d state_diff=%d\n",
              nx, ny, nrow(x), nrow(y), length(common),
              nx, length(only_x), ny, length(only_y), diff_state))
  if (length(only_x)) cat("   only in", nx, ":", paste(head(only_x, 3), collapse=" | "), "\n")
  if (length(only_y)) cat("   only in", ny, ":", paste(head(only_y, 3), collapse=" | "), "\n")
}
cmp_seg(sA, sB, "A", "B")
cmp_seg(sA, sC, "A", "C")
cmp_seg(sB, sC, "B", "C")

cat("\n===== malignancy classification (compartment_opt) =====\n")
for (a in arms) {
  cl <- read_clone(a)
  tb <- table(cl$compartment_opt, useNA = "ifany")
  cat(sprintf("arm %s: %s\n", a,
              paste(sprintf("%s=%d", names(tb), as.integer(tb)), collapse = " ")))
}

cat("\n===== per-cell malignancy concordance =====\n")
compare_malignancy <- function(x, y, nx, ny) {
  calls <- merge(x[, .(cell, compartment_opt)], y[, .(cell, compartment_opt)],
                 by = "cell", all = TRUE)
  same <- with(calls, !is.na(compartment_opt.x) & !is.na(compartment_opt.y) &
                       compartment_opt.x == compartment_opt.y)
  cat(sprintf("%s vs %s: agree=%d/%d\n", nx, ny, sum(same), nrow(calls)))
}
compare_malignancy(read_clone("A"), read_clone("B"), "A", "B")
compare_malignancy(read_clone("A"), read_clone("C"), "A", "C")
compare_malignancy(read_clone("B"), read_clone("C"), "B", "C")

cat("\n===== clone membership, label-matched =====\n")
match_clones <- function(x, y, nx, ny) {
  cells <- intersect(x$cell, y$cell)
  a <- x$clone_opt[match(cells, x$cell)]
  b <- y$clone_opt[match(cells, y$cell)]
  tb <- table(a, b)
  map <- c(); used <- character(0)
  vals <- as.vector(tb); idx <- order(-vals)
  for (k in idx) {
    if (vals[k] == 0) break
    ia <- rownames(tb)[((k - 1) %% nrow(tb)) + 1]
    ib <- colnames(tb)[((k - 1) %/% nrow(tb)) + 1]
    if (!(ia %in% names(map)) && !(ib %in% used)) {
      map[ia] <- ib; used <- c(used, ib)
    }
  }
  mapped <- unname(map[as.character(a)])
  ok <- !is.na(mapped) & !is.na(b)
  agree <- sum(mapped[ok] == b[ok])
  cat(sprintf("   %s vs %s: cells=%d labels_matched=%d agree=%d/%d (%.4f%%)\n",
              nx, ny, length(cells), length(map), agree, sum(ok),
              100 * agree / max(1, sum(ok))))
}
clA <- read_clone("A"); clB <- read_clone("B"); clC <- read_clone("C")
match_clones(clA, clB, "A", "B")
match_clones(clA, clC, "A", "C")
match_clones(clB, clC, "B", "C")

cat("\n===== clone sizes per arm =====\n")
for (a in arms) {
  cl <- read_clone(a)
  sz <- sort(table(cl$clone_opt), decreasing = TRUE)
  cat(sprintf("arm %s: %s\n", a,
              paste(sprintf("%s=%d", names(sz), as.integer(sz)), collapse = " ")))
}

cat("\n===== pseudobulk clone composition =====\n")
for (a in arms) {
  b <- read_bulk(a)
  if (is.null(b)) { cat(sprintf("arm %s: no bulk\n", a)); next }
  cat(sprintf("arm %s: rows=%s clones_present=%s\n", a,
              format(nrow(b), big.mark = ","),
              paste(sort(unique(b$state)), collapse = ",")))
  cat(sprintf("   clone ids: %s\n",
              paste(sort(unique(b$seg_cons)), collapse = ",")))
}
