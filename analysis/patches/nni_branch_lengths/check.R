# Verify the loaded implementation in a fresh R session using the bundled scistreer data.
library(scistreer)
stopifnot(packageVersion("scistreer") == "1.2.0")
if (requireNamespace("haploswiftCore", quietly = TRUE)) {
    ns <- asNamespace("haploswiftCore")
    ns$check_nni_patch()
    fit <- get("perform_nni", ns)
} else {
    fit <- get("perform_nni", environment(numbat::run_numbat))
}
seed <- scistreer::tree_upgma
seed$edge.length <- as.numeric(seq_len(nrow(seed$edge)))
P <- scistreer::P_small
search <- function(tree) fit(tree, P, max_iter = 2L, ncores = 1L, verbose = FALSE)
trees <- search(seed)
stopifnot(length(trees) >= 2L, !identical(trees[[2]]$edge, seed$edge))
for (tree in trees) {
    expected <- seed$edge.length[match(tree$edge[, 2], seed$edge[, 2])]
    stopifnot(identical(tree$edge.length, expected))
}

unweighted <- seed
unweighted$edge.length <- NULL
without_lengths <- search(unweighted)
stopifnot(identical(lapply(without_lengths, "[[", "edge"), lapply(trees, "[[", "edge")),
          identical(lapply(without_lengths, "[[", "likelihood"), lapply(trees, "[[", "likelihood")),
          all(vapply(without_lengths, function(tree) is.null(tree$edge.length), logical(1))))

short <- seed
short$edge.length <- short$edge.length[-1]
duplicate <- seed
duplicate$edge[2, 2] <- duplicate$edge[1, 2]
stopifnot(inherits(try(search(short), silent = TRUE), "try-error"),
          inherits(try(search(duplicate), silent = TRUE), "try-error"))
