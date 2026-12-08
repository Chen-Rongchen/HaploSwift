initial_clustering <- function(count_mat,lambdas_ref,gtf,sc_refs=NULL,window=101,ncores=1,verbose=TRUE) {
    counts <- haploswiftCore:::check_matrix(count_mat)
    if (is.null(sc_refs)) sc_refs <- haploswiftCore:::choose_ref_cor(counts,lambdas_ref,gtf)
    ref <- haploswiftCore:::get_lambdas_bar(lambdas_ref,sc_refs,FALSE)
    smooth <- smooth_sparse_columns(counts,ref,gtf,window=window,verbose=verbose)
    original_threads <- RhpcBLASctl::blas_get_num_procs()
    on.exit(RhpcBLASctl::blas_set_num_threads(original_threads))
    RhpcBLASctl::blas_set_num_threads(min(8,ncores))
    d <- blocked_distance(smooth)
    if (anyNA(d)) d[is.na(d)] <- 0
    list(gexp_roll_wide=t(smooth),hc=stats::hclust(d,method="ward.D2"))
}
utils::assignInNamespace("exp_hclust",initial_clustering,"haploswiftCore")
