
.onLoad <- function(libname, pkgname){
    RhpcBLASctl::blas_set_num_threads(1)
    RhpcBLASctl::omp_set_num_threads(1)
    data.table::setDTthreads(1)
    core_numeric$score <- pln_make_lnpois(list(pln_logp_b1_fast=pln_logp_b1_fast), gh_nodes_prob(40L), "", "agh40")
}
