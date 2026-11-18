// Poisson-lognormal log density using adaptive Gauss–Hermite quadrature.
// Let z* be the mode of g, lambda = exp(z*) and kappa = lambda + 1/s^2.
// The Newton residual r* = x - lambda - (z* - mu)/s^2 vanishes at the mode.
//
//     g(z) = x z - e^z - (z-mu)^2/(2 s^2)
//
//   g(z*+u) - g(z*) = r* u - lam [expm1(u) - u] - u^2/(2 s^2)
//
//   log P = dpois_log(x; lam) - (z*-mu)^2/(2 s^2) - 0.5 log kappa - log s
//           - 0.5 log(2 pi) + logsumexp_k( log w_k + Δg(t_k/sqrt(kappa)) + t_k^2/2 )
//
//
#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>
#include <limits>
using namespace Rcpp;

namespace b1 {

constexpr double HALF_LOG_2PI = 0.918938533204672741780329736406;  // 0.5*log(2*pi)

inline double expm1_minus_u(double u) {
    if (std::fabs(u) > 1.0e-3) return std::expm1(u) - u;
    return u * u * (0.5 + u * (1.0 / 6.0 + u * (1.0 / 24.0 + u * (1.0 / 120.0 +
                  u * (1.0 / 720.0 + u * (1.0 / 5040.0))))));
}

inline double gprime(double z, double x, double mu, double s2) {
    return x - std::exp(z) - (z - mu) / s2;
}

struct Mode { double z; double lam; double rstar; int iters; bool ok; };

// Bracketed Newton iteration with a bisection fallback.
inline Mode solve_mode(double x, double mu, double s2) {
    Mode R{mu, 0.0, 0.0, 0, false};

    double lo, hi, z0;
    if (x >= 1.0) {
        const double lx = std::log(x);
        lo = std::min(mu, lx);
        hi = std::max(mu, lx);
        if (!(hi - lo > 1e-12)) { lo -= 1.0; hi += 1.0; }
        z0 = lx;
    } else {
        lo = mu - 1.0;
        hi = mu;
        z0 = mu - 1.0;
    }

    double flo = gprime(lo, x, mu, s2);
    double fhi = gprime(hi, x, mu, s2);
    int guard = 0;
    while (flo < 0.0 && guard++ < 400) {           // Expand left until g'(lo) >= 0.
        lo -= std::max(1.0, std::fabs(lo) * 0.5);
        flo = gprime(lo, x, mu, s2);
    }
    guard = 0;
    while (fhi > 0.0 && guard++ < 400) {           // Expand right until g'(hi) <= 0.
        hi += std::max(1.0, std::fabs(hi) * 0.5);
        fhi = gprime(hi, x, mu, s2);
    }
    if (!(flo >= 0.0) || !(fhi <= 0.0) || !std::isfinite(flo) || !std::isfinite(fhi))
        return R;                                   // Invalid bracket or NaN.

    double z = std::min(std::max(z0, lo), hi);
    int it = 0;
    for (; it < 200; ++it) {
        const double fz = gprime(z, x, mu, s2);
        if (fz == 0.0) break;
        if (fz > 0.0) lo = z; else hi = z;
        const double gp2 = -std::exp(z) - 1.0 / s2;      // g''(z) < 0
        double zn = z - fz / gp2;
        if (!(zn > lo && zn < hi)) zn = 0.5 * (lo + hi);
        if (std::fabs(zn - z) <= 1.0e-11 * (1.0 + std::fabs(z))) { z = zn; break; }
        z = zn;
    }
    R.iters = it + 1;
    if (!std::isfinite(z)) return R;

    R.z = z;
    R.lam = std::exp(z);
    R.rstar = x - R.lam - (z - mu) / s2;
    R.ok = std::isfinite(R.lam);
    return R;
}

inline double logp_one(double x, double mu, double s, const double* nodes,
                       const double* logw, int K, double* h) {
    const double s2 = s * s;
    const Mode m = solve_mode(x, mu, s2);
    if (!m.ok) return NA_REAL;

    const double lam = m.lam;
    const double kappa = lam + 1.0 / s2;
    if (!(kappa > 0.0) || !std::isfinite(kappa)) return NA_REAL;
    const double sq = std::sqrt(kappa);

    const double pois = R::dpois(x, lam, 1);
    if (!std::isfinite(pois)) return NA_REAL;
    const double dm = m.z - mu;
    const double base = pois - 0.5 * dm * dm / s2
                        - 0.5 * std::log(kappa) - std::log(s) - HALF_LOG_2PI;

    double mx = -std::numeric_limits<double>::infinity();
    for (int k = 0; k < K; ++k) {
        const double t = nodes[k];
        const double u = t / sq;
        const double d = m.rstar * u - lam * expm1_minus_u(u) - 0.5 * u * u / s2;
        h[k] = d + 0.5 * t * t + logw[k];
        if (h[k] > mx) mx = h[k];
    }
    if (!std::isfinite(mx)) return NA_REAL;
    double acc = 0.0;
    for (int k = 0; k < K; ++k) acc += std::exp(h[k] - mx);
    if (!(acc > 0.0) || !std::isfinite(acc)) return NA_REAL;

    return base + mx + std::log(acc);
}

inline bool valid_input(int yi, double mu, double s) {
    return !IntegerVector::is_na(yi) && yi >= 0 &&
           std::isfinite(mu) && std::isfinite(s) && s > 0.0;
}

inline void check_bcast(int n, int nm, int ns) {
    if (!(nm == n || nm == 1) || !(ns == n || ns == 1)) {
        Rcpp::stop("my and sig must be scalars or have length(y) (y=%d, my=%d, sig=%d)", n, nm, ns);
    }
}

}  // namespace b1

// Return only the log density on the normal inference path.
// [[Rcpp::export]]
NumericVector pln_logp_b1_fast(const IntegerVector& y, const NumericVector& my,
                               const NumericVector& sig, const NumericVector& nodes,
                               const NumericVector& logw) {
    const int n = y.size();
    const int K = nodes.size();
    b1::check_bcast(n, my.size(), sig.size());
    const bool br_mu = (my.size() == 1 && n > 1);
    const bool br_s  = (sig.size() == 1 && n > 1);

    NumericVector out(n, NA_REAL);
    std::vector<double> h(K);
    for (int i = 0; i < n; ++i) {
        const double mu_i = br_mu ? my[0] : my[i];
        const double s_i  = br_s  ? sig[0] : sig[i];
        if (!b1::valid_input(y[i], mu_i, s_i)) continue;
        out[i] = b1::logp_one(static_cast<double>(y[i]), mu_i, s_i,
                              nodes.begin(), logw.begin(), K, h.data());
    }
    return out;
}

// Also return the mode, curvature, residual and iteration count.
// [[Rcpp::export]]
List pln_logp_b1(const IntegerVector& y, const NumericVector& my, const NumericVector& sig,
                 const NumericVector& nodes, const NumericVector& logw) {
    const int n = y.size();
    const int K = nodes.size();
    b1::check_bcast(n, my.size(), sig.size());
    const bool br_mu = (my.size() == 1 && n > 1);
    const bool br_s  = (sig.size() == 1 && n > 1);

    NumericVector logp(n, NA_REAL), zmode(n, NA_REAL), kap(n, NA_REAL), rstar(n, NA_REAL);
    IntegerVector iters(n, NA_INTEGER);
    std::vector<double> h(K);
    for (int i = 0; i < n; ++i) {
        const double mu = br_mu ? my[0] : my[i];
        const double s  = br_s  ? sig[0] : sig[i];
        if (!b1::valid_input(y[i], mu, s)) continue;
        const double x = static_cast<double>(y[i]);
        const double s2 = s * s;
        const b1::Mode m = b1::solve_mode(x, mu, s2);
        if (!m.ok) continue;
        iters[i] = m.iters;
        zmode[i] = m.z;
        kap[i] = m.lam + 1.0 / s2;
        rstar[i] = m.rstar;
        logp[i] = b1::logp_one(x, mu, s, nodes.begin(), logw.begin(), K, h.data());
    }
    return List::create(_["logp"] = logp, _["z_mode"] = zmode, _["kappa"] = kap,
                        _["rstar"] = rstar, _["iters"] = iters);
}

// Segment log likelihood.
// [[Rcpp::export]]
double pln_loglik_b1(const IntegerVector& y, const NumericVector& my,
                     const NumericVector& sig, const NumericVector& nodes,
                     const NumericVector& logw) {
    NumericVector lp = pln_logp_b1_fast(y, my, sig, nodes, logw);
    double ll = 0.0;
    for (int i = 0; i < lp.size(); ++i) {
        if (NumericVector::is_na(lp[i])) return NA_REAL;
        ll += lp[i];
    }
    return ll;
}

// [[Rcpp::export]]
List gh_nodes_prob(int n) {
    NumericMatrix J(n, n);
    for (int i = 0; i < n; ++i) J(i, i) = 0.0;
    for (int i = 0; i < n - 1; ++i) {
        const double off = std::sqrt(static_cast<double>(i + 1));
        J(i, i + 1) = off;
        J(i + 1, i) = off;
    }
    Environment base = Environment::namespace_env("base");
    Function eigen_fun = base["eigen"];
    List e = eigen_fun(J, Named("symmetric") = true);
    NumericVector val = e["values"];
    NumericMatrix vec = e["vectors"];
    std::vector<int> idx(n);
    for (int i = 0; i < n; ++i) idx[i] = i;
    std::sort(idx.begin(), idx.end(), [&](int a, int b) { return val[a] < val[b]; });
    NumericVector x(n), w(n);
    for (int i = 0; i < n; ++i) {
        x[i] = val[idx[i]];
        const double v = vec(0, idx[i]);
        w[i] = std::sqrt(2.0 * M_PI) * v * v;
    }
    return List::create(_["x"] = x, _["w"] = w);
}
