// Distances for tree_consensus(): 1 - co-association between patterns, as the
// lower triangle that stats::as.dist() would give (column by column), built
// without any full matrix.

#include <Rcpp.h>
using namespace Rcpp;

// codes: patterns x runs integer matrix, the node each pattern has in each run
// (any coding, equal = same node). Returns the p(p-1)/2 distances 1 - (runs
// that agree) / runs, in dist order.
// [[Rcpp::export(rng = false)]]
NumericVector consensus_dist_cpp(IntegerMatrix codes) {
  const R_xlen_t p = codes.nrow();
  const int R = codes.ncol();
  NumericVector out(p * (p - 1) / 2);
  R_xlen_t at = 0;
  for (R_xlen_t i = 0; i < p; i++) {
    for (R_xlen_t j = i + 1; j < p; j++) {
      int same = 0;
      for (int r = 0; r < R; r++) same += codes(i, r) == codes(j, r);
      // As the R code computed it: the agreeing runs summed as doubles, divided
      // by runs, from 1.
      out[at++] = 1 - static_cast<double>(same) / R;
    }
    if ((i & 255) == 0) Rcpp::checkUserInterrupt();
  }
  return out;
}
