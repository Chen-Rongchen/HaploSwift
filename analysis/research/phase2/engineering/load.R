# 在独立研发进程中接入已验证的组件，沿用冻结核心的原生接口。
suppressPackageStartupMessages(library(haploswiftCore))
phase2_dir <- file.path(Sys.getenv("HAPLOSWIFT_ROOT"), "analysis/research/phase2/engineering")
source(file.path(phase2_dir, "distance.R"))
source(file.path(phase2_dir, "smooth.R"))
source(file.path(phase2_dir, "initial_clustering.R"))
Rcpp::sourceCpp(file.path(phase2_dir, "nni.cpp"))
scorer <- function(tree, P) incremental_scores(tree$edge, P, scistreer:::get_logQ(tree$edge, P))
utils::assignInNamespace("nni_cpp_parallel", scorer, "scistreer")
profile <- match.arg(Sys.getenv("HS_RESEARCH_PROFILE", "joint"), c("joint", "indexed"))
if (profile == "indexed") {
    suppressPackageStartupMessages(library(data.table))
    Rcpp::sourceCpp(file.path(phase2_dir, "column_totals.cpp"))
    Rcpp::sourceCpp(file.path(phase2_dir, "site_totals.cpp"))
    source(file.path(phase2_dir, "indexed_final.R"))
    source(file.path(phase2_dir, "install_final_hook.R"))
}
