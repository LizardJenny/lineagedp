// Cell sums for item_mix(): the values of each cell added in data order with a
// long double accumulator, as R's sum() adds them (rsum in R's summary.c), so
// each cell is the double tapply(x, cells, sum) gives.

#include <Rcpp.h>
#include <cfloat>
using namespace Rcpp;

// cell: 1-based cell of each value (NA: left out). Returns ncell sums; cells
// with no value are 0.
// [[Rcpp::export(rng = false)]]
NumericVector cell_sums_cpp(IntegerVector cell, NumericVector x, double ncell) {
  const R_xlen_t n = x.size();
  const R_xlen_t K = static_cast<R_xlen_t>(ncell);
  std::vector<long double> s(K, 0.0L);
  for (R_xlen_t i = 0; i < n; i++) {
    const int c = cell[i];
    if (c == NA_INTEGER) continue;
    s[c - 1] += x[i];
  }
  NumericVector out(K);
  for (R_xlen_t k = 0; k < K; k++) {
    const long double v = s[k];
    // As R's sum(): out of range is infinite, then added to a double 0.
    const double d = v > DBL_MAX
                         ? R_PosInf
                         : (v < -DBL_MAX ? R_NegInf : static_cast<double>(v));
    out[k] = 0.0 + d;
  }
  return out;
}
