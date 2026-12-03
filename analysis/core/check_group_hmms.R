# A grouped HMM can reorder markers, but must return every submitted record.
collect <- haploswiftCore:::group_hmm_apply
groups <- list(A = data.frame(sample = "A", snp_index = 1:4, seg = 1L, cnv_state = "neu"),
               B = data.frame(sample = "B", snp_index = 2:5, seg = 2L, cnv_state = "amp"))
for (cores in 1:2) {
    reversed <- collect(groups, function(tab) tab[4:1, ], mc.cores = cores)
    stopifnot(identical(reversed, lapply(groups, function(tab) tab[4:1, ])))
}
check_failure <- function(change, message) {
    handler <- function(tab) if (tab$sample[1] == "B") change(tab) else tab
    error <- tryCatch({collect(groups, handler, mc.cores = 2L); ""}, error = conditionMessage)
    stopifnot(grepl(message, error, fixed = TRUE))
}
check_failure(function(tab) NULL, "no records for group B")
check_failure(function(tab) stop("simulation"), "failed for group B")
check_failure(function(tab) transform(tab, sample = "A"), "Invalid grouped HMM result for group B")
check_failure(function(tab) tab[, -1], "Invalid grouped HMM result for group B")
check_failure(function(tab) tab[c(1, 2, 3, 3), ], "marker coverage differs for group B")
