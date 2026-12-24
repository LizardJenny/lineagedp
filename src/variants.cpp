// Variants: a second Dirichlet process run inside each lineage, pooled over
// time.
//
// Port of splitBuilds in the JavaScript (dpcluster.js), kept literal for the
// same reason as the temporal sampler: same lgamma, same order of operations
// and, with rng = "mulberry32", same generator, so that a seed then gives the
// JavaScript's variants.
//
// Within one lineage, each variant's item mix has prior Dirichlet(c * m), where
// m is the lineage's own pooled item mix (smoothed with eps). So variants are
// variations on the lineage rather than free clusters: an item the lineage
// never plays is unlikely in any of its variants, and c (`tight`) sets how far
// a variant may stray from the lineage. The lineages themselves are fixed;
// observations only move between variants.

#include "common.h"

namespace {

// Clusters as the JavaScript's clusters(): freed slots go on a stack and are
// reused (last freed, first reused). The reuse order decides the order
// candidates are scored in, which decides the draws, so it has to match.
struct Variants {
  int V;
  std::vector<std::vector<double>> count;  // per variant: token counts
  std::vector<double> total;               // per variant: sum of count
  // per variant: number of observations
  std::vector<double> size;
  std::vector<int> free;

  explicit Variants(int V) : V(V) {}

  int make() {
    if (!free.empty()) {
      const int k = free.back();
      free.pop_back();
      return k;
    }
    count.emplace_back(V, 0.0);
    total.push_back(0);
    size.push_back(0);
    return static_cast<int>(count.size()) - 1;
  }

  void add(int k, const Obs& o, double s) {
    std::vector<double>& a = count[k];
    for (size_t j = 0; j < o.tok.size(); j++) a[o.tok[j]] += s * o.val[j];
    total[k] += s * o.total;
    size[k] += s;
  }
};

}  // namespace

// groups: each lineage's members (0-based observation indices, in observation
// order). Returns, per lineage, its variants as vectors of observation indices:
// biggest first, variants under min_size folded into the biggest. A lineage
// that doesn't split comes back as one variant.
// [[Rcpp::export]]
List split_variants_cpp(IntegerVector row_obs, CharacterVector row_key,
                        NumericVector row_x, int n, List groups, double alpha,
                        double tight, int init, int sweeps, int min_size,
                        double mulberry_seed) {
  int V = 0;
  const std::vector<Obs> obs = tokenise(row_obs, row_key, row_x, n, V);
  const double c = tight;
  const double eps = 0.01;
  // one stream across all lineages, in the order given
  Uniform rng(mulberry_seed);

  List out(groups.size());
  for (R_xlen_t gi = 0; gi < groups.size(); gi++) {
    const IntegerVector mem_r = groups[gi];
    const std::vector<int> mem(mem_r.begin(), mem_r.end());
    const int m = static_cast<int>(mem.size());

    // Start with about one variant per 2 * min_size observations, at most
    // `init`. Too small to split: done, and no random numbers are used.
    const int K0 = std::max(1, std::min(init, m / std::max(2, min_size)));
    if (K0 < 2) {
      out[gi] = List::create(wrap(mem));
      continue;
    }

    // The lineage's pooled mix, smoothed and scaled to total c: the prior every
    // variant shares.
    std::vector<double> base(V, 0.0);
    double tot = 0;
    for (int i : mem) {
      const Obs& o = obs[i];
      for (size_t j = 0; j < o.tok.size(); j++) base[o.tok[j]] += o.val[j];
      tot += o.total;
    }
    const double den = tot + V * eps;
    for (int v = 0; v < V; v++) base[v] = c * (base[v] + eps) / den;

    Variants B(V);
    std::vector<int> zb(m);
    std::vector<int> start(K0);
    for (int k = 0; k < K0; k++) start[k] = B.make();
    for (int q = 0; q < m; q++) {
      zb[q] = start[static_cast<int>(std::floor(rng() * K0))];
      B.add(zb[q], obs[mem[q]], 1);
    }

    // Log marginal likelihood of observation o in variant k, and alone in a new
    // variant.
    auto ll = [&](int k, const Obs& o) {
      const std::vector<double>& a = B.count[k];
      double s = lgam(B.total[k] + c) - lgam(B.total[k] + o.total + c);
      for (size_t j = 0; j < o.tok.size(); j++) {
        const double q = a[o.tok[j]] + base[o.tok[j]];
        s += lgam(q + o.val[j]) - lgam(q);
      }
      return s;
    };
    std::vector<double> ll_new(m);
    for (int q = 0; q < m; q++) {
      const Obs& o = obs[mem[q]];
      double s = lgam(c) - lgam(o.total + c);
      for (size_t j = 0; j < o.tok.size(); j++) {
        const double b = base[o.tok[j]];
        s += lgam(b + o.val[j]) - lgam(b);
      }
      ll_new[q] = s;
    }

    std::vector<double> lp;
    std::vector<int> cand;
    std::vector<int> order(m);
    for (int q = 0; q < m; q++) order[q] = q;

    for (int sw = 0; sw < sweeps; sw++) {
      for (int q = m - 1; q > 0; q--) {
        const int j = static_cast<int>(std::floor(rng() * (q + 1)));
        std::swap(order[q], order[j]);
      }
      for (int q : order) {
        const Obs& o = obs[mem[q]];
        B.add(zb[q], o, -1);
        if (B.size[zb[q]] == 0) B.free.push_back(zb[q]);

        lp.clear();
        cand.clear();
        for (int k = 0; k < static_cast<int>(B.count.size()); k++) {
          if (B.size[k] <= 0) continue;
          lp.push_back(std::log(B.size[k]) + ll(k, o));
          cand.push_back(k);
        }
        lp.push_back(std::log(alpha) + ll_new[q]);
        cand.push_back(-1);

        int k = cand[sample_log(lp, static_cast<int>(lp.size()), rng)];
        if (k < 0) k = B.make();
        zb[q] = k;
        B.add(k, o, 1);
      }
    }

    // Collect the variants in order of first appearance, then biggest first (a
    // stable sort, as in the JavaScript). Variants smaller than min_size are
    // too small to report and go into the biggest.
    std::unordered_map<int, int> slot;
    std::vector<std::vector<int>> found;
    for (int q = 0; q < m; q++) {
      auto it = slot.find(zb[q]);
      if (it == slot.end()) {
        slot.emplace(zb[q], static_cast<int>(found.size()));
        found.emplace_back(1, mem[q]);
      } else {
        found[it->second].push_back(mem[q]);
      }
    }
    std::stable_sort(found.begin(), found.end(),
                     [](const std::vector<int>& a, const std::vector<int>& b) {
                       return a.size() > b.size();
                     });

    std::vector<std::vector<int>> kept;
    for (const std::vector<int>& g : found) {
      if (static_cast<int>(g.size()) >= min_size) kept.push_back(g);
    }
    if (kept.empty()) {
      out[gi] = List::create(wrap(mem));
      continue;
    }
    for (const std::vector<int>& g : found) {
      if (static_cast<int>(g.size()) < min_size)
        kept[0].insert(kept[0].end(), g.begin(), g.end());
    }

    List res(kept.size());
    for (size_t b = 0; b < kept.size(); b++) res[b] = wrap(kept[b]);
    out[gi] = res;
  }
  return out;
}
