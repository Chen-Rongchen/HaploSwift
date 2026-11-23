source("analysis/scripts/inference_status.R")
upstream <- deparse(body(numbat::run_numbat), width.cutoff = 500L)
messages <- unique(sub('^.*"(No CNV remains after filtering by [^"]+)".*$', '\\1',
                       grep('msg = "No CNV remains after filtering by ', upstream, value = TRUE, fixed = TRUE)))
stopifnot(length(messages) == 2L)
outcomes <- lapply(messages, inference_status)
stopifnot(all(vapply(outcomes, function(x) x$status == "NO_CNV", logical(1))),
          setequal(vapply(outcomes, function(x) x$reason, ""), c("llr", "entropy")),
          identical(inference_status("Success"), list(status = "SUCCESS")),
          inherits(try(inference_status("unexpected return"), silent = TRUE), "try-error"))
cat("Numbat 两类无 CNV 返回、完整结果和未知返回均通过检查\n")
