# Shared Numbat 1.5.2 compatibility fix.
# The iteration loop drops clones with size <= min_cells before make_group_bulks.
# The post-loop final call does not. The in-loop calls are already filtered,
# so applying the same predicate here changes only that final call.
ns <- asNamespace("numbat")
if (!isTRUE(get0(".hs_final_clone_filter", envir = .GlobalEnv, inherits = FALSE))) {
  orig <- get("make_group_bulks", envir = ns)
  wrapped <- function(groups, ...) {
    mc <- 50
    pf <- parent.frame()
    if (exists("min_cells", envir = pf, inherits = FALSE)) {
      mc <- get("min_cells", envir = pf)
    }
    if (is.list(groups) && !is.data.frame(groups)) {
      groups <- Filter(function(x) {
        is.null(x$size) || length(x$size) != 1 || isTRUE(x$size > mc)
      }, groups)
    }
    orig(groups, ...)
  }
  unlockBinding("make_group_bulks", ns)
  assign("make_group_bulks", wrapped, envir = ns)
  lockBinding("make_group_bulks", ns)
  assign(".hs_final_clone_filter", TRUE, envir = .GlobalEnv)
}
