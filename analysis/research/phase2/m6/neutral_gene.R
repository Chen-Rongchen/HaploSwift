# 在独立进程中只替换单细胞表达状态的打分。其余调用使用冻结核心。
suppressPackageStartupMessages(library(haploswiftCore))
args <- commandArgs(TRUE)
if (args[1] == "候选") {
    ns <- asNamespace("haploswiftCore")
    score_scope <- new.env(parent = ns)
    score_scope$nodes <- haploswiftCore:::gh_nodes_prob(40L)
    score_scope$l_lnpois <- function(Y_obs, lambda_ref, d, mu, sig, phi = 1) {
        location <- mu + log(d * lambda_ref)
        log_weights <- log(nodes$w)
        point_score <- function(scale) {
            pln_logp_b1_fast(as.integer(Y_obs), location + log(scale), sig, nodes$x, log_weights)
        }
        base <- point_score(1)
        if (phi == 1) return(sum(base))
        state <- point_score(phi)
        # 一半质量给全段共同剂量，一半给一个均匀选取的基因按基线表达。
        delta <- base - state
        terms <- c(0, delta - log(length(delta)))
        peak <- max(terms)
        sum(state) + peak + log(sum(exp(terms - peak))) - log(2)
    }
    environment(score_scope$l_lnpois) <- score_scope
    score <- get("get_exp_likelihoods", ns)
    environment(score) <- score_scope
    utils::assignInNamespace("get_exp_likelihoods", score, "haploswiftCore")
}
# 使用同一冻结 A 入口组装 RNA 输入与运行两轮；两个中文臂名均走原生主流程。
source(file.path(Sys.getenv("HAPLOSWIFT_ROOT"), "analysis/research/phase2/m6/gain_loh/推断.R"))
