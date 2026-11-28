// [[Rcpp::depends(RcppArmadillo, roptim)]]
#include <RcppArmadillo.h>
#include <roptim.h>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <map>
#include "poilog.hpp"

class ReuseObjective : public roptim::Functor {
    const std::vector<int>& counts;
    const std::vector<double>& rates;
    const int depth;
    std::vector<size_t> first;
    std::vector<double> log_prob;

public:
    unsigned int evaluations = 0;
    double integrals = 0;

    ReuseObjective(const std::vector<int>& y, const std::vector<double>& ref, int d) :
        counts(y), rates(ref), depth(d), first(y.size()), log_prob(y.size()) {
        std::map<std::pair<int, std::uint64_t>, size_t> seen;
        for (size_t i = 0; i < y.size(); ++i) {
            std::uint64_t bits;
            static_assert(sizeof(bits) == sizeof(double), "Requires 64-bit doubles");
            std::memcpy(&bits, &ref[i], sizeof(bits));
            first[i] = seen.emplace(std::make_pair(y[i], bits), i).first->second;
        }
    }

    double operator()(const arma::vec& x) override {
        ++evaluations;
        double likelihood = 0;
        for (size_t i = 0; i < counts.size(); ++i) {
            if (first[i] == i) {
                ++integrals;
                double p = hs_pln::poilog(counts[i], x[0] + log(1.0 * depth * rates[i]), std::pow(x[1], 2));
                log_prob[i] = log(p == 0 ? 1e-15 : p);
            }
            // At each objective evaluation, fill one integral per key, then sum in gene order.
            likelihood += log_prob[first[i]];
        }
        return -likelihood;
    }
};

// [[Rcpp::export]]
Rcpp::List fit_pln_reuse(std::vector<int> y, std::vector<double> ref, double depth) {
    if (!std::isfinite(depth) || depth <= 0 || depth != std::trunc(depth) ||
        depth > std::numeric_limits<int>::max()) {
        Rcpp::stop("Depth must be a positive integer within the R integer range");
    }
    ReuseObjective objective(y, ref, static_cast<int>(depth));
    roptim::Roptim<ReuseObjective> opt("L-BFGS-B");
    opt.control.trace = 0;
    opt.set_hessian(false);
    opt.set_lower(arma::vec({-arma::datum::inf, 0.01}));
    arma::vec x = {0, 1};
    opt.minimize(objective, x);
    arma::rowvec fit = opt.par().t();
    return Rcpp::List::create(Rcpp::Named("fit") = fit,
                              Rcpp::Named("evaluations") = objective.evaluations,
                              Rcpp::Named("integrals") = objective.integrals);
}
