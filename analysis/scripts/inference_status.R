# Recognize the two explicit no-CNV returns from Numbat 1.5.2.
inference_status <- function(result, completed_round = 0L) {
  reasons <- c(
    "No CNV remains after filtering by LLR in pseudobulks. Consider reducing min_LLR." = "llr",
    "No CNV remains after filtering by entropy in single cells. Consider increasing max_entropy." = "entropy"
  )
  if (identical(result, "Success")) {
    if (!(completed_round %in% 1:2)) stop("Numbat returned success without a completed round")
    return(list(status = "SUCCESS", completed_round = completed_round))
  }
  if (is.character(result) && length(result) == 1L && result %in% names(reasons)) {
    return(list(status = "NO_CNV", reason = unname(reasons[result]), message = result))
  }
  stop("Numbat did not complete inference: ", paste(result, collapse = " "))
}

check_benchmark_outcome <- function(outcome, handoff = NULL, counts = NULL) {
  stopifnot(outcome$status == "SUCCESS", outcome$completed_round == 2L)
  if (!is.null(handoff)) {
    stopifnot(nrow(handoff) == 2L, all(handoff$parent_pid != handoff$export_pid),
              all(handoff$dnj_exit == 0L), counts$reuse_integrals > 0,
              counts$reference_error_attempts == 0, counts$reference_input_attempts == 0)
  }
}
