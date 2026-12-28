// Fast linear quantile interpolation with constant-shift tail extrapolation, matching
// stats::approx(qb, qa, xout = v, ties = mean, rule = 2) + constant tail shift.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

// [[Rcpp::export(rng = false)]]
Rcpp::List bn_quantile_interp(
    const Rcpp::NumericVector& v,
    const Rcpp::NumericVector& qb,
    const Rcpp::NumericVector& qa) {
  const R_xlen_t n_q = qb.size();
  const R_xlen_t n_v = v.size();
  if (n_q != qa.size() || n_q < 2) {
    Rcpp::stop("bn_quantile_interp(): qb and qa must have equal length >= 2.");
  }
  for (R_xlen_t idx = 0; idx < n_q; ++idx) {
    if (!std::isfinite(qb[idx]) || !std::isfinite(qa[idx])) {
      Rcpp::stop("bn_quantile_interp(): qb and qa must be finite.");
    }
    if (idx > 0 && !(qb[idx] >= qb[idx - 1])) {
      Rcpp::stop("bn_quantile_interp(): qb must be non-decreasing.");
    }
  }

  // Collapse tied qb knots by averaging corresponding qa values (matches ties = mean).
  std::vector<double> ux;
  std::vector<double> uy;
  ux.reserve(n_q);
  uy.reserve(n_q);
  R_xlen_t i = 0;
  while (i < n_q) {
    const double x_cur = qb[i];
    double y_sum = qa[i];
    R_xlen_t cnt = 1;
    while (i + cnt < n_q && qb[i + cnt] == x_cur) {
      y_sum += qa[i + cnt];
      ++cnt;
    }
    ux.push_back(x_cur);
    uy.push_back(y_sum / static_cast<double>(cnt));
    i += cnt;
  }

  const size_t m = ux.size();
  if (m < 2) {
    Rcpp::stop("bn_quantile_interp(): qb must contain at least 2 distinct values.");
  }

  Rcpp::NumericVector out(n_v);
  const double x_lo = ux.front();
  const double x_hi = ux.back();
  const double shift_lo = uy.front() - x_lo;
  const double shift_hi = uy.back() - x_hi;
  R_xlen_t n_tail = 0;
  R_xlen_t n_valid = 0;

  for (R_xlen_t k = 0; k < n_v; ++k) {
    const double x = v[k];
    if (std::isnan(x)) {
      out[k] = NA_REAL;
      continue;
    }
    ++n_valid;
    if (x < x_lo) {
      out[k] = x + shift_lo;
      ++n_tail;
    } else if (x > x_hi) {
      out[k] = x + shift_hi;
      ++n_tail;
    } else if (x == x_hi) {
      out[k] = uy.back();
    } else {
      auto it = std::upper_bound(ux.begin(), ux.end(), x);
      const size_t hi = static_cast<size_t>(it - ux.begin());
      const size_t lo = hi - 1;
      const double t = (x - ux[lo]) / (ux[hi] - ux[lo]);
      out[k] = uy[lo] + t * (uy[hi] - uy[lo]);
    }
  }

  return Rcpp::List::create(
      Rcpp::Named("y") = out,
      Rcpp::Named("n_tail") = static_cast<double>(n_tail),
      Rcpp::Named("n_valid") = static_cast<double>(n_valid));
}
