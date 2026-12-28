# Use the original gene annotations and extract one column of counts per cell.
sparse_annotation <- function(make_sc, segs_consensus, count_mat, gtf, segs_loh) {
  first <- count_mat[, 1L, drop = FALSE]
  value <- make_sc(segs_consensus, first, gtf, segs_loh)
  value[[colnames(first)]] <- NULL
  attr(value, "count_rows") <- match(value$gene, rownames(count_mat))
  stopifnot(!anyNA(attr(value, "count_rows")))
  value
}

sparse_exp_post <- function(post, replay) {
  # Only count extraction changes. Filtering, scoring and posterior calculations are unchanged.
  original <- quote(exp_sc[, c("gene", "seg", "CHROM", "cnv_state", "loh",
                               "seg_start", "seg_end", cell)] %>% rename(Y_obs = ncol(.)))
  replacement <- quote(select_sparse_cell(exp_sc, count_mat, cell))
  replacements <- 0L
  replace <- function(node) {
    if (identical(node, original)) {
      replacements <<- replacements + 1L
      return(replacement)
    }
    if (is.call(node)) return(as.call(lapply(as.list(node), replace)))
    node
  }
  body(post) <- replace(body(post))
  stopifnot(replacements == 1L)
  replay$select_sparse_cell <- function(annotation, count_mat, cell) {
    cols <- c("gene", "seg", "CHROM", "cnv_state", "loh", "seg_start", "seg_end")
    value <- annotation[, cols]
    attr(value, "count_rows") <- NULL
    value$Y_obs <- as.numeric(count_mat[attr(annotation, "count_rows"), cell])
    value
  }
  environment(post) <- replay
  post
}
