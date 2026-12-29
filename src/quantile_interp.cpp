// Fast linear or Fritsch-Carlson monotonic cubic Hermite (PCHIP) quantile interpolation
// with constant-shift tail extrapolation.
// Linear mode (spline = false) matches stats::approx(qb, qa, xout = v, ties = mean, rule = 2)
// + constant tail shift.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

// [[Rcpp::export(rng = false)]]
Rcpp::List bn_quantile_interp(
    const Rcpp::NumericVector& v,
    const Rcpp::NumericVector& qb,
    const Rcpp::NumericVector& qa,
    const bool spline = false) {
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

  // Optional Fritsch-Carlson monotonic cubic Hermite (PCHIP) tangents.
  std::vector<double> tangents;
  if (spline && m >= 3) {
    std::vector<double> h(m - 1), delta(m - 1);
    for (size_t j = 0; j < m - 1; ++j) {
      h[j] = ux[j + 1] - ux[j];
      delta[j] = (uy[j + 1] - uy[j]) / h[j];
    }
    tangents.assign(m, 0.0);
    for (size_t j = 1; j < m - 1; ++j) {
      if (delta[j - 1] * delta[j] > 0.0) {
        const double w1 = 2.0 * h[j] + h[j - 1];
        const double w2 = h[j] + 2.0 * h[j - 1];
        tangents[j] = (w1 + w2) / (w1 / delta[j - 1] + w2 / delta[j]);
      } else {
        tangents[j] = 0.0;
      }
    }
    // Endpoint slopes (non-centered three-point shape-preserving formula)
    auto end_slope = [](double h0, double h1, double d0, double d1) {
      double s = ((2.0 * h0 + h1) * d0 - h0 * d1) / (h0 + h1);
      if (s * d0 <= 0.0) {
        s = 0.0;
      } else if (d0 * d1 <= 0.0 && std::abs(s) > 3.0 * std::abs(d0)) {
        s = 3.0 * d0;
      }
      return s;
    };
    tangents[0] = end_slope(h[0], h[1], delta[0], delta[1]);
    tangents[m - 1] = end_slope(h[m - 2], h[m - 3], delta[m - 2], delta[m - 3]);
  }

  Rcpp::NumericVector out(n_v);
  const double x_lo = ux.front();
  const double x_hi = ux.back();
  const double shift_lo = uy.front() - x_lo;
  const double shift_hi = uy.back() - x_hi;
  R_xlen_t n_tail = 0;
  R_xlen_t n_valid = 0;
  const bool use_pchip = spline && m >= 3;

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
      const double dx = ux[hi] - ux[lo];
      const double t = (x - ux[lo]) / dx;
      if (!use_pchip) {
        out[k] = uy[lo] + t * (uy[hi] - uy[lo]);
      } else {
        const double t2 = t * t;
        const double t3 = t2 * t;
        const double h00 = 2.0 * t3 - 3.0 * t2 + 1.0;
        const double h10 = t3 - 2.0 * t2 + t;
        const double h01 = -2.0 * t3 + 3.0 * t2;
        const double h11 = t3 - t2;
        out[k] = h00 * uy[lo] + h10 * dx * tangents[lo] + h01 * uy[hi] + h11 * dx * tangents[hi];
      }
    }
  }

  return Rcpp::List::create(
      Rcpp::Named("y") = out,
      Rcpp::Named("n_tail") = static_cast<double>(n_tail),
      Rcpp::Named("n_valid") = static_cast<double>(n_valid));
}
