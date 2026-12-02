// Two-state allele HMM likelihood aligned with the normalized forward pass
// in hahmmr 1.0.0 and Numbat 1.5.2. The fixed SNP data are prepared once.
// Each theta evaluation recomputes emissions and the forward recurrence.
// Zero-probability transitions stay at negative infinity in log space.

#include <Rcpp.h>
#include <Rconfig.h>
#include <cmath>
#include <vector>
#include <limits>
#include <cstdio>

#ifdef HAVE_LONG_DOUBLE
#  define LDOUBLE long double
#  define EXPL expl
#else
#  define LDOUBLE double
#  define EXPL exp
#endif

#ifndef IEEE_754
#if defined(IEEE754) || defined(_IEEE754) || defined(__STDC_IEC_559__)
#define IEEE_754 1
#endif
#endif

using Rcpp::NumericVector;
using Rcpp::IntegerVector;
using Rcpp::List;

static const double NEG_INF = -std::numeric_limits<double>::infinity();

static bool is_integer_value(double x, bool warn) {
  if (ISNAN(x))
    return false;
  if (((x < 0.0) ? std::ceil(x) : std::floor(x)) != x) {
    if (warn) {
      char msg[55];
      std::snprintf(msg, sizeof(msg), "non-integer: %f", x);
      Rcpp::warning(msg);
    }
    return false;
  }
  return true;
}

static double log_sum_exp2(double a, double b) {
  if (ISNAN(a) || ISNAN(b)) {
    return R_NaN;
  }
  unsigned int maxi = (b > a) ? 1u : 0u;
  LDOUBLE maxv = (maxi == 0u) ? a : b;
  if (!(maxv > -INFINITY)) {
    return NEG_INF;
  }
  LDOUBLE cumsum = 0.0;
  if ((0u != maxi) & (a > -INFINITY)) {
    cumsum += EXPL(static_cast<LDOUBLE>(a) - maxv);
  }
  if ((1u != maxi) & (b > -INFINITY)) {
    cumsum += EXPL(static_cast<LDOUBLE>(b) - maxv);
  }
  return static_cast<double>(maxv + log1p(cumsum));
}

// [[Rcpp::export]]
List make_allele_lik_ctx_cpp(NumericVector pAD, NumericVector DP,
                             NumericVector p_s, double gamma) {
  const int n = p_s.length();
  const int n_ad = pAD.length();
  const int n_dp = DP.length();
  if (n > 0 && (n_ad == 0 || n_dp == 0)) {
    Rcpp::stop("Allele and depth counts are required for nonempty transitions");
  }
  NumericVector k(n), d(n), lchoose(n), log_stay(n), log_switch(n);
  IntegerVector emit_code(n);

  for (int i = 0; i < n; i++) {
    const double pi = p_s[i];
    if (pi == 0.0) {
      log_stay[i] = 0.0;
      log_switch[i] = NEG_INF;
    } else if (pi == 1.0) {
      log_stay[i] = NEG_INF;
      log_switch[i] = 0.0;
    } else {
      log_stay[i] = std::log(1.0 - pi);
      log_switch[i] = std::log(pi);
    }

    const double ki = pAD[i % n_ad];
    const double di = DP[i % n_dp];
    k[i] = ki;
    d[i] = di;
    lchoose[i] = NA_REAL;

    if (ISNAN(ki) || ISNAN(di)) {
      emit_code[i] = 0;
      continue;
    }
    if (di < 0.0 || !is_integer_value(di, false)) {
      emit_code[i] = 0;
      continue;
    }
    if (!is_integer_value(ki, true) || ki < 0.0 || ki > di) {
      emit_code[i] = 2;
      continue;
    }
    emit_code[i] = 1;
    lchoose[i] = R::lchoose(di, ki);
  }

  return List::create(
    Rcpp::Named("n") = n,
    Rcpp::Named("k") = k,
    Rcpp::Named("d") = d,
    Rcpp::Named("lchoose") = lchoose,
    Rcpp::Named("emit_code") = emit_code,
    Rcpp::Named("log_stay") = log_stay,
    Rcpp::Named("log_switch") = log_switch,
    Rcpp::Named("gamma") = gamma
  );
}

// [[Rcpp::export]]
double allele_loglik_cpp(List ctx, double theta) {
  const int n = Rcpp::as<int>(ctx["n"]);
  const NumericVector k = ctx["k"];
  const NumericVector d = ctx["d"];
  const NumericVector lchoose = ctx["lchoose"];
  const IntegerVector emit_code = ctx["emit_code"];
  const NumericVector log_stay = ctx["log_stay"];
  const NumericVector log_switch = ctx["log_switch"];
  const double gamma = Rcpp::as<double>(ctx["gamma"]);

  const double alpha_up = (0.5 + theta) * gamma;
  const double beta_up = (0.5 - theta) * gamma;
  const bool ab_bad = (alpha_up < 0.0 || beta_up < 0.0);
  const double lbeta_ab = ab_bad ? R_NaN : R::lbeta(alpha_up, beta_up);

  double phi0 = std::log(0.5);
  double phi1 = std::log(0.5);
  double LL = 0.0;

  for (int i = 0; i < n; i++) {
    if (i > 0) {
      const double stay = log_stay[i];
      const double sw = log_switch[i];
      const double new0 = log_sum_exp2(phi0 + stay, phi1 + sw);
      const double new1 = log_sum_exp2(phi0 + sw, phi1 + stay);
      phi0 = new0;
      phi1 = new1;
    }

    double e0, e1;
    const int code = emit_code[i];
    if (code == 0) {
      e0 = 0.0;
      e1 = 0.0;
    } else if (code == 2 || ab_bad) {
      if (ab_bad) {
        e0 = 0.0;
        e1 = 0.0;
      } else {
        e0 = NEG_INF;
        e1 = NEG_INF;
      }
    } else {
      const double ki = k[i];
      const double di = d[i];
      const double lc = lchoose[i];
      e0 = lc + R::lbeta(ki + alpha_up, di - ki + beta_up) - lbeta_ab;
      e1 = lc + R::lbeta(ki + beta_up, di - ki + alpha_up) - lbeta_ab;
    }

    phi0 += e0;
    phi1 += e1;
    const double log_sum = log_sum_exp2(phi0, phi1);
    if (log_sum == NEG_INF || ISNAN(log_sum)) {
      return log_sum;
    }
    phi0 -= log_sum;
    phi1 -= log_sum;
    LL += log_sum;
  }

  return LL;
}
