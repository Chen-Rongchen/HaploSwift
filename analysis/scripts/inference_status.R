# Numbat 1.5.2 的正常返回值。仅承认两条明确的无 CNV 路径。
inference_status <- function(result) {
  reasons <- c(
    "No CNV remains after filtering by LLR in pseudobulks. Consider reducing min_LLR." = "llr",
    "No CNV remains after filtering by entropy in single cells. Consider increasing max_entropy." = "entropy"
  )
  if (identical(result, "Success")) return(list(status = "SUCCESS"))
  if (is.character(result) && length(result) == 1L && result %in% names(reasons)) {
    return(list(status = "NO_CNV", reason = unname(reasons[result]), message = result))
  }
  stop("Numbat did not complete inference: ", paste(result, collapse = " "))
}
