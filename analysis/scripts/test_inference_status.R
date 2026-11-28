source("analysis/scripts/inference_status.R")
upstream <- deparse(body(numbat::run_numbat), width.cutoff = 500L)
messages <- unique(sub('^.*"(No CNV remains after filtering by [^"]+)".*$', '\\1',
                       grep('msg = "No CNV remains after filtering by ', upstream, value = TRUE, fixed = TRUE)))
stopifnot(length(messages) == 2L)
outcomes <- lapply(messages, inference_status)
stopifnot(all(vapply(outcomes, function(x) x$status == "NO_CNV", logical(1))),
          setequal(vapply(outcomes, function(x) x$reason, ""), c("llr", "entropy")),
          identical(inference_status("Success", 1L), list(status = "SUCCESS", completed_round = 1L)),
          identical(inference_status("Success", 2L), list(status = "SUCCESS", completed_round = 2L)),
          inherits(try(inference_status("Success"), silent = TRUE), "try-error"),
          inherits(try(inference_status("unexpected return"), silent = TRUE), "try-error"))
handoff <- data.frame(parent_pid = c(1L, 1L), export_pid = c(2L, 3L), dnj_exit = c(0L, 0L))
counts <- list(reuse_integrals = 1, reference_error_attempts = 0L, reference_input_attempts = 0L)
success <- inference_status("Success", 2L)
check_benchmark_outcome(success, handoff, counts)
counts$reference_input_attempts <- 1L
stopifnot(inherits(try(check_benchmark_outcome(success, handoff, counts), silent = TRUE), "try-error"),
          inherits(try(check_benchmark_outcome(inference_status("Success", 1L)), silent = TRUE), "try-error"))
cat("Numbat termination and benchmark validation tests passed\n")
