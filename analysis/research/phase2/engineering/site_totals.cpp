#include <Rcpp.h>

// 每个位点仅保留两项和以及是否出现过，零深度的已观测位点仍进入原生后处理。
// [[Rcpp::export]]
Rcpp::DataFrame site_totals(Rcpp::IntegerVector rows, Rcpp::IntegerVector site,
                            Rcpp::IntegerVector ad, Rcpp::IntegerVector dp, int nsites) {
    Rcpp::IntegerVector a(nsites), d(nsites);
    std::vector<bool> seen(nsites);
    std::vector<int> ids;
    for (int row : rows) {
        int i = row - 1, j = site[i] - 1;
        if (!seen[j]) {
            seen[j] = true;
            ids.push_back(j + 1);
        }
        a[j] += ad[i];
        d[j] += dp[i];
    }
    Rcpp::IntegerVector key(ids.begin(), ids.end());
    return Rcpp::DataFrame::create(Rcpp::_["site"] = key, Rcpp::_["AD"] = a[key-1],
                                   Rcpp::_["DP"] = d[key-1]);
}
