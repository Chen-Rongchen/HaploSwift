#include <Rcpp.h>
#include <vector>

// 仅归约给定细胞块内实测的模态记录，每条记录在各克隆中选择对应的事件或基线分数。
// [[Rcpp::export]]
Rcpp::NumericMatrix clone_block(Rcpp::IntegerVector cells, Rcpp::IntegerVector events,
                                Rcpp::NumericVector abnormal, Rcpp::NumericVector normal,
                                Rcpp::LogicalMatrix carries, int block_size) {
    const int clones = carries.ncol();
    std::vector<long double> sums(static_cast<size_t>(block_size) * clones, 0.0L);
    for (R_xlen_t row = 0; row < cells.size(); ++row) {
        const int cell = cells[row] - 1;
        const int event = events[row] - 1;
        for (int k = 0; k < clones; ++k) {
            sums[k * block_size + cell] += carries(event, k) ? abnormal[row] : normal[row];
        }
    }
    Rcpp::NumericMatrix out(block_size, clones);
    for (size_t i = 0; i < sums.size(); ++i) out[i] = static_cast<double>(sums[i]);
    return out;
}
