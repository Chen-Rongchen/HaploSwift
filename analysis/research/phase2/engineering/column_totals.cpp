#include <Rcpp.h>

// 只遍历本组所选列，直接累计至每个基因的总数。
// [[Rcpp::export]]
Rcpp::NumericVector sum_group_columns(Rcpp::S4 counts, Rcpp::IntegerVector columns) {
    Rcpp::IntegerVector pointers = counts.slot("p");
    Rcpp::IntegerVector rows = counts.slot("i");
    Rcpp::NumericVector values = counts.slot("x");
    Rcpp::IntegerVector dimensions = counts.slot("Dim");
    Rcpp::NumericVector totals(dimensions[0]);
    for (int column : columns) {
        for (int k = pointers[column - 1]; k < pointers[column]; ++k)
            totals[rows[k]] += values[k];
    }
    return totals;
}
