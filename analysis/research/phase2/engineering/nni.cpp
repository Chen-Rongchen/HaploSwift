// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <array>
#include <limits>

// 使用 scistreer 原始后序 logQ。按原边顺序给两个邻居打分，保留最大值并列。
// [[Rcpp::export]]
Rcpp::NumericVector incremental_scores(const Rcpp::IntegerMatrix& edges,
                                       const arma::mat& probabilities,
                                       const Rcpp::NumericMatrix& logq) {
    const int tips = probabilities.n_rows;
    std::vector<std::array<int, 2>> children(logq.nrow());
    std::vector<int> degree(logq.nrow(), 0);
    for (int e = 0; e < edges.nrow(); ++e) {
        const int parent = edges(e, 0) - 1;
        if (degree[parent] == 2) Rcpp::stop("NNI 输入需要二叉树");
        children[parent][degree[parent]++] = edges(e, 1) - 1;
    }
    std::vector<double> maximum(logq.ncol()), second(logq.ncol());
    std::vector<int> best(logq.ncol());
    for (int j = 0; j < logq.ncol(); ++j) {
        maximum[j] = second[j] = -std::numeric_limits<double>::infinity();
        for (int r = 0; r < logq.nrow(); ++r) {
            const double x = logq(r, j);
            if (x > maximum[j]) {
                second[j] = maximum[j];
                maximum[j] = x;
                best[j] = r;
            } else if (x > second[j]) second[j] = x;
        }
    }
    const double base = arma::accu(arma::log(1-probabilities));
    Rcpp::NumericVector scores(2*(tips-2),base);
    int move = 0;
    for (int e = 0; e < edges.nrow(); ++e) {
        const int changed = edges(e, 1) - 1;
        if (changed < tips) continue;
        const auto& pair = children[edges(e,0)-1];
        const int sibling = pair[pair[0] == changed ? 1 : 0];
        const auto& child = children[changed];
        for (int j = 0; j < logq.ncol(); ++j) {
            const double other = best[j] == changed ? second[j] : maximum[j];
            scores[move] += std::max(other,logq(sibling,j)+logq(child[1],j));
            scores[move+1] += std::max(other,logq(sibling,j)+logq(child[0],j));
        }
        move += 2;
    }
    return scores;
}
