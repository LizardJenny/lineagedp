// The weekly baseline's bookkeeping (R/baseline.R): each observation's item
// mix, a cluster's mix, the Hellinger costs between clusters and lineages, and
// the Hungarian algorithm. These are exact ports of the R code they replace:
// every sum adds the same numbers in the same order in long double, as R's
// sum() does, and every other step is the same double arithmetic, so the links
// come out bit for bit as before.
//
// A mix is a pair of vectors: `tok`, the ranks of its (part, item) tokens,
// increasing (the ranks are the order R's sort() puts the tokens in, which is
// the order tapply() gave them), and `val`, the shares.

#include <Rcpp.h>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>

using namespace Rcpp;

// Mixes of all observations, from rows sorted by observation then token rank
// (ties in the data's order): rows of one (observation, token) are summed in
// order, sums of 0 or less dropped, and the rest divided by their total.
// Returns the mixes packed: observation i's are entries start[i] to start[i +
// 1] - 1 (0-based).
// [[Rcpp::export(rng = false)]]
List weekly_obs_mixes_cpp(IntegerVector obs, IntegerVector tok, NumericVector x,
                          int n_obs) {
  const R_xlen_t n = obs.size();
  std::vector<int> start(n_obs + 1, 0);
  std::vector<int> out_tok;
  std::vector<double> out_val;
  out_tok.reserve(n);
  out_val.reserve(n);
  R_xlen_t i = 0;
  while (i < n) {
    const int o = obs[i];
    const std::size_t first = out_val.size();
    while (i < n && obs[i] == o) {
      const int t = tok[i];
      long double s = 0.0L;
      while (i < n && obs[i] == o && tok[i] == t) s += x[i++];
      const double sd = static_cast<double>(s);
      if (sd > 0) {
        out_tok.push_back(t);
        out_val.push_back(sd);
      }
    }
    long double total = 0.0L;
    for (std::size_t k = first; k < out_val.size(); ++k) total += out_val[k];
    const double td = static_cast<double>(total);
    for (std::size_t k = first; k < out_val.size(); ++k)
      out_val[k] = out_val[k] / td;
    // o is 1-based: start[o] ends observation o
    start[o] = static_cast<int>(out_val.size());
  }
  // Observations with no rows (or none kept) end where the one before them
  // ended.
  for (int k = 1; k <= n_obs; ++k) start[k] = std::max(start[k], start[k - 1]);
  return List::create(_["start"] = wrap(start), _["tok"] = wrap(out_tok),
                      _["val"] = wrap(out_val));
}

// The mix of each cluster: its observations' mixes (in the order given) added
// up per token, in that order, then divided by their total. `members`: a list
// of 1-based observation numbers per cluster.
// [[Rcpp::export(rng = false)]]
List weekly_centres_cpp(List members, IntegerVector start, IntegerVector tok,
                        NumericVector val) {
  const int n_clusters = members.size();
  List out(n_clusters);
  std::vector<int> t_all;
  std::vector<double> v_all;
  std::vector<int> idx;
  for (int c = 0; c < n_clusters; ++c) {
    IntegerVector m = members[c];
    t_all.clear();
    v_all.clear();
    for (R_xlen_t k = 0; k < m.size(); ++k) {
      const int o = m[k];
      for (int e = start[o - 1]; e < start[o]; ++e) {
        t_all.push_back(tok[e]);
        v_all.push_back(val[e]);
      }
    }
    idx.resize(t_all.size());
    std::iota(idx.begin(), idx.end(), 0);
    std::stable_sort(idx.begin(), idx.end(),
                     [&](int a, int b) { return t_all[a] < t_all[b]; });
    std::vector<int> ct;
    std::vector<double> cv;
    std::size_t i = 0;
    while (i < idx.size()) {
      const int t = t_all[idx[i]];
      long double s = 0.0L;
      while (i < idx.size() && t_all[idx[i]] == t) s += v_all[idx[i++]];
      ct.push_back(t);
      cv.push_back(static_cast<double>(s));
    }
    long double total = 0.0L;
    for (double v : cv) total += v;
    const double td = static_cast<double>(total);
    for (double &v : cv) v = v / td;
    out[c] = List::create(_["tok"] = wrap(ct), _["val"] = wrap(cv));
  }
  return out;
}

// Hellinger distances between each mix in `rows` and each in `cols` (1 if
// either is empty).
// [[Rcpp::export(rng = false)]]
NumericMatrix weekly_costs_cpp(List rows, List cols) {
  const int nr = rows.size(), nc = cols.size();
  NumericMatrix cost(nr, nc);
  std::vector<IntegerVector> ct(nc);
  std::vector<NumericVector> cv(nc);
  for (int j = 0; j < nc; ++j) {
    List q = cols[j];
    ct[j] = q["tok"];
    cv[j] = q["val"];
  }
  for (int i = 0; i < nr; ++i) {
    List p = rows[i];
    IntegerVector pt = p["tok"];
    NumericVector pv = p["val"];
    for (int j = 0; j < nc; ++j) {
      const IntegerVector &qt = ct[j];
      const NumericVector &qv = cv[j];
      if (pt.size() == 0 || qt.size() == 0) {
        cost(i, j) = 1;
        continue;
      }
      long double s = 0.0L;
      R_xlen_t a = 0, b = 0;
      while (a < pt.size() && b < qt.size()) {
        if (pt[a] < qt[b]) {
          ++a;
        } else if (qt[b] < pt[a]) {
          ++b;
        } else {
          const double prod = pv[a] * qv[b];
          s += std::sqrt(prod);
          ++a;
          ++b;
        }
      }
      const double bc = static_cast<double>(s);
      cost(i, j) = std::sqrt(std::max(0.0, 1 - std::min(1.0, bc)));
    }
  }
  return cost;
}

// Hungarian algorithm (Kuhn-Munkres) on a rectangular cost matrix: for each
// row, the column it is assigned (0 if none). Step for step the R version
// (hungarian_r() in R/baseline.R).
// [[Rcpp::export(rng = false)]]
IntegerVector weekly_hungarian_cpp(NumericMatrix cost) {
  const int n = cost.nrow(), m = cost.ncol();
  IntegerVector out(n);
  if (n == 0 || m == 0) return out;
  const int N = std::max(n, m);
  // a[(i - 1) + (j - 1) * N], 1-based i, j
  std::vector<double> a(static_cast<std::size_t>(N) * N, 1e9 / 2);
  for (int j = 0; j < m; ++j)
    for (int i = 0; i < n; ++i)
      a[i + static_cast<std::size_t>(j) * N] = cost(i, j);
  std::vector<double> u(N + 1, 0.0), v(N + 1, 0.0), minv(N + 1);
  std::vector<int> p(N + 1, 0), way(N + 1, 0);
  std::vector<char> used(N + 1);
  const double inf = R_PosInf;
  for (int i = 1; i <= N; ++i) {
    p[0] = i;
    int j0 = 0;
    std::fill(minv.begin(), minv.end(), inf);
    std::fill(used.begin(), used.end(), 0);
    while (true) {
      used[j0] = 1;
      const int i0 = p[j0];
      double d = inf;
      int j1 = 0;
      for (int j = 1; j <= N; ++j) {
        if (!used[j]) {
          const double cur =
              a[(i0 - 1) + static_cast<std::size_t>(j - 1) * N] - u[i0] - v[j];
          if (cur < minv[j]) {
            minv[j] = cur;
            way[j] = j0;
          }
          if (minv[j] < d) {
            d = minv[j];
            j1 = j;
          }
        }
      }
      for (int j = 0; j <= N; ++j) {
        if (used[j]) {
          u[p[j]] = u[p[j]] + d;
          v[j] = v[j] - d;
        } else {
          minv[j] = minv[j] - d;
        }
      }
      j0 = j1;
      if (p[j0] == 0) break;
    }
    while (true) {
      const int j1 = way[j0];
      p[j0] = p[j1];
      j0 = j1;
      if (j0 == 0) break;
    }
  }
  for (int j = 1; j <= m; ++j)
    if (p[j] >= 1 && p[j] <= n) out[p[j] - 1] = j;
  return out;
}
