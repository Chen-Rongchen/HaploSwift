# A killed fork can leave NULL in a named mclapply slot. bind_rows silently
# drops that slot, so check every eligible group before merging any results.
group_hmm_apply <- function(X, FUN, mc.cores) {
    markers <- lapply(X, function(group) group$snp_index)
    results <- parallel::mclapply(X, FUN, mc.cores = mc.cores)
    expected <- names(markers)
    if (!identical(names(results), expected) || anyDuplicated(expected)) {
        stop("Grouped HMM task IDs do not match the submitted groups", call. = FALSE)
    }
    for (id in expected) {
        tab <- results[[id]]
        if (inherits(tab, "try-error")) {
            stop("Grouped HMM failed for group ", id, ": ", as.character(tab), call. = FALSE)
        }
        if (!is.data.frame(tab) || !nrow(tab)) {
            stop("Grouped HMM returned no records for group ", id, call. = FALSE)
        }
        if (!all(c("sample", "snp_index", "seg", "cnv_state") %in% names(tab)) ||
            !identical(as.character(unique(tab$sample)), id)) {
            stop("Invalid grouped HMM result for group ", id, call. = FALSE)
        }
        before <- markers[[id]]
        after <- tab$snp_index
        if (!identical(before, after) &&
            !identical(sort(before, na.last = TRUE), sort(after, na.last = TRUE))) {
            stop("Grouped HMM marker coverage differs for group ", id, call. = FALSE)
        }
    }
    results
}
