# Test empty inputs, infeasible states and propagation of NaN.
native <- new.env()
kernel_file <- "analysis/patches/p1_c1/allele_likelihood.cpp"
Rcpp::sourceCpp(kernel_file, env = native)
for (counts in list(list(numeric(), 4), list(1, numeric()))) {
  failed <- try(do.call(native$make_allele_lik_ctx_cpp, c(counts, list(.05, 20))), silent = TRUE)
  stopifnot(inherits(failed, "try-error"),
            grepl("Allele and depth counts are required", failed, fixed = TRUE))
}
loglik <- function(k, d, p, engine = native) {
  engine$allele_loglik_cpp(engine$make_allele_lik_ctx_cpp(k, d, p, 20), .15)
}
stopifnot(identical(loglik(numeric(), numeric(), numeric()), 0),
          identical(loglik(c(5, 1), c(4, 4), c(0, .05)), -Inf),
          is.nan(loglik(c(1, 1), c(4, 4), c(0, NaN))),
          is.finite(loglik(c(1, NA_real_, 3), c(4, 4, 4), c(0, .03, .05))))
cat("Allele likelihood boundary tests passed\n")
