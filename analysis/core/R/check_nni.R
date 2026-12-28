# Check the actual imported function. The upstream and patched packages share a version.
check_nni_patch <- function() {
    code <- paste(deparse(perform_nni, width.cutoff = 500L, control = "keepInteger"), collapse = "\n")
    if (!identical(digest::digest(code, algo = "sha256", serialize = FALSE),
                   "bf6e50a989552c0640e21ca1b91a77d160a49726ec680c458bb300d5e74d38a7")) {
        stop("HaploSwift requires scistreer 1.2.0 with the branch-length patch. ",
             "Run 'pixi run --locked install-core' and restart R.", call. = FALSE)
    }
    invisible(TRUE)
}
