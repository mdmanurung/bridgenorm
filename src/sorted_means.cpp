// Mean of the sorted values of each marker over each group of rows, as R's mean(sort(v)) computes it.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>

namespace {

// Groups shorter than this are sorted with std::sort: the radix histograms cost more than they save. Both
// paths return the same sorted values (equal doubles differ at most in the sign of a zero, which a sum ignores).
const R_xlen_t kRadixMin = 1024;
const int kDigitBits = 11;
const int kDigits = 6;  // 6 x 11 bits cover the 64 bits of a double
const uint32_t kBuckets = 1u << kDigitBits;

// A double as an unsigned key that orders like the double: flip all bits of a negative, the sign bit of the rest.
inline uint64_t to_key(double a) {
  uint64_t b;
  std::memcpy(&b, &a, sizeof b);
  return b ^ ((b >> 63) ? ~static_cast<uint64_t>(0) : (static_cast<uint64_t>(1) << 63));
}

inline double from_key(uint64_t k) {
  const uint64_t b = k ^ ((k >> 63) ? (static_cast<uint64_t>(1) << 63) : ~static_cast<uint64_t>(0));
  double a;
  std::memcpy(&a, &b, sizeof a);
  return a;
}

// Sort the keys ascending by least-significant-digit radix; a digit shared by every key is skipped.
// Returns the pointer that holds the sorted keys (a or b).
uint64_t* radix_sort(uint64_t* a, uint64_t* b, R_xlen_t n) {
  std::vector<uint32_t> count(static_cast<size_t>(kDigits) * kBuckets, 0);
  for (R_xlen_t i = 0; i < n; ++i) {
    const uint64_t k = a[i];
    for (int d = 0; d < kDigits; ++d) ++count[d * kBuckets + ((k >> (d * kDigitBits)) & (kBuckets - 1))];
  }
  for (int d = 0; d < kDigits; ++d) {
    uint32_t* c = &count[static_cast<size_t>(d) * kBuckets];
    if (static_cast<R_xlen_t>(c[(a[0] >> (d * kDigitBits)) & (kBuckets - 1)]) == n) continue;
    uint32_t sum = 0;
    for (uint32_t j = 0; j < kBuckets; ++j) {
      const uint32_t cj = c[j];
      c[j] = sum;
      sum += cj;
    }
    for (R_xlen_t i = 0; i < n; ++i) {
      const uint64_t k = a[i];
      b[c[(k >> (d * kDigitBits)) & (kBuckets - 1)]++] = k;
    }
    std::swap(a, b);
  }
  return a;
}

}  // namespace

// For each group (1-based row indices) and each column of x: drop NA/NaN, sort ascending, then take the mean
// the way R's mean() does for doubles: a long double sum divided by n, then one correction pass.
// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix bn_sorted_means(const Rcpp::NumericMatrix& x, const Rcpp::List& groups) {
  const R_xlen_t n_groups = groups.size();
  const int n_col = x.ncol();
  const R_xlen_t n_row = x.nrow();
  Rcpp::NumericMatrix out(n_groups, n_col);
  std::vector<double> v;
  std::vector<uint64_t> key, spare;
  for (R_xlen_t g = 0; g < n_groups; ++g) {
    const Rcpp::IntegerVector rows = groups[g];
    for (int j = 0; j < n_col; ++j) {
      const double* col = x.begin() + static_cast<R_xlen_t>(j) * n_row;
      v.clear();
      for (R_xlen_t k = 0; k < rows.size(); ++k) {
        const int idx = rows[k];
        if (idx == NA_INTEGER || idx < 1 || idx > n_row) {
          Rcpp::stop("bn_sorted_means(): row index out of bounds or NA.");
        }
        const double a = col[idx - 1];
        if (!std::isnan(a)) v.push_back(a);
      }
      const R_xlen_t n = v.size();
      if (n == 0) {
        out(g, j) = R_NaN;
        continue;
      }
      if (n < kRadixMin) {
        std::sort(v.begin(), v.end());
      } else {
        key.resize(n);
        spare.resize(n);
        for (R_xlen_t k = 0; k < n; ++k) key[k] = to_key(v[k]);
        const uint64_t* sorted = radix_sort(key.data(), spare.data(), n);
        for (R_xlen_t k = 0; k < n; ++k) v[k] = from_key(sorted[k]);
      }
      long double s = 0.0;
      for (R_xlen_t k = 0; k < n; ++k) s += v[k];
      s /= n;
      if (std::isfinite(static_cast<double>(s))) {
        long double t = 0.0;
        for (R_xlen_t k = 0; k < n; ++k) t += (v[k] - s);
        s += t / n;
      }
      out(g, j) = static_cast<double>(s);
    }
  }
  return out;
}
