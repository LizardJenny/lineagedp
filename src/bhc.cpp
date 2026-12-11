// Bayesian hierarchical clustering (Heller and Ghahramani 2005), with an optional temporal likelihood.
//
// Data. Each observation is a sparse vector of features (tokens), each with a level: the item's copy count
// capped at L - 1, so level 0 means "absent". A feature f has weight w_f (item weight x part weight).
//
// Cluster likelihood f(D) (BHC's p(D | H1)). Features are independent. For feature f, the levels of the
// cluster's observations are categorical with probabilities theta_f ~ Dirichlet(s * m_f), where m_f is the
// feature's pooled level mix over all observations (smoothed) and s is the prior strength (`base`). The
// prior is centred on the pooled mix, so features that every observation lacks (or holds) cost nothing, and
// only what sets a cluster apart counts as evidence. Each feature's log marginal is multiplied by w_f.
//
// Temporal likelihood (carry > 0). The cluster's observations are taken slice by slice. Slice t's levels
// are Dirichlet-categorical with prior s * m_f + carry * h_f, where h_f is the level mix of the cluster's own
// observations in earlier slices, each slice down-weighted by delta per slice of age (delta = 0.5 ^ (1 /
// half_life slices)) and rescaled to total 1, as lineage_fit() carries a lineage's mix. A cluster whose
// mix drifts slowly is then still one cluster, and one that changes in a step is two. f(D) is still a
// function of the set D alone, so the BHC recursion is unchanged.
//
// BHC. For a merge k of subtrees i and j: d_k = alpha Gamma(n_k) + d_i d_j, pi_k = alpha Gamma(n_k) / d_k,
// p(D_k | T_k) = pi_k f(D_k) + (1 - pi_k) p(D_i | T_i) p(D_j | T_j), and r_k = pi_k f(D_k) / p(D_k | T_k).
// The pair with the highest r_k is merged first. Kept in logs throughout.
//
// Randomized BHC (Heller and Ghahramani 2005, "Randomized algorithms for fast Bayesian hierarchical
// clustering"). For a set larger than `m`, run BHC on m observations drawn at random, take its top split,
// and send every observation to the side whose cluster predicts it better (the static f). Recurse on both
// sides; a set of m or fewer is clustered exactly. BHC's quantities are then computed bottom-up on the tree.

#include "common.h"

#include <algorithm>
#include <numeric>
#include <queue>

namespace {

struct Data {
  int n = 0, V = 0, L = 2;
  std::vector<std::vector<int>> tok;  // per observation: feature ids, sorted
  std::vector<std::vector<int>> lev;  // per observation: level of each feature (1..L-1)
  std::vector<int> slice;             // per observation: slice index
  std::vector<double> w;              // per feature: weight
  std::vector<double> prior;          // per feature x level: s * m_f,l
  double s = 1;
  double carry = 0, delta = 1;
  bool temporal = false;
  // absent-feature sums: A0[c] = sum_f w_f g_f(c, no history), A1[c] = same with history all at level 0
  std::vector<double> A0, A1;
};

// One cluster's sufficient statistics: sorted (slice, feature, level) counts, kept as a sorted vector of
// keys and counts. For the static likelihood the slice is ignored.
struct Stat {
  std::vector<long long> key;  // slice * (V * L) + feature * L + level  (level >= 1)
  std::vector<double> cnt;
  std::vector<std::pair<int, int>> slice_n;  // (slice, number of observations), sorted by slice
  int n = 0;
};

inline double dir_cat(const double* a, const double* c, int L) {
  double sa = 0, sc = 0, out = 0;
  for (int l = 0; l < L; l++) {
    sa += a[l];
    sc += c[l];
    if (c[l] > 0) out += std::lgamma(a[l] + c[l]) - std::lgamma(a[l]);
  }
  return out + std::lgamma(sa) - std::lgamma(sa + sc);
}

// Log marginal of n observations all at level 0, prior a (length L).
inline double absent_term(const double* a, int L, double n) {
  double sa = 0;
  for (int l = 0; l < L; l++) sa += a[l];
  return std::lgamma(a[0] + n) - std::lgamma(a[0]) + std::lgamma(sa) - std::lgamma(sa + n);
}

Stat single(const Data& d, int i) {
  Stat s;
  const long long VL = static_cast<long long>(d.V) * d.L;
  const long long sl = d.temporal ? d.slice[i] : 0;
  for (size_t j = 0; j < d.tok[i].size(); j++) {
    s.key.push_back(sl * VL + static_cast<long long>(d.tok[i][j]) * d.L + d.lev[i][j]);
    s.cnt.push_back(1);
  }
  // keys are sorted because tok is sorted and level < L
  s.slice_n.push_back({static_cast<int>(sl), 1});
  s.n = 1;
  return s;
}

Stat merge(const Stat& a, const Stat& b) {
  Stat s;
  s.key.reserve(a.key.size() + b.key.size());
  s.cnt.reserve(a.key.size() + b.key.size());
  size_t i = 0, j = 0;
  while (i < a.key.size() || j < b.key.size()) {
    if (j == b.key.size() || (i < a.key.size() && a.key[i] < b.key[j])) {
      s.key.push_back(a.key[i]);
      s.cnt.push_back(a.cnt[i++]);
    } else if (i == a.key.size() || b.key[j] < a.key[i]) {
      s.key.push_back(b.key[j]);
      s.cnt.push_back(b.cnt[j++]);
    } else {
      s.key.push_back(a.key[i]);
      s.cnt.push_back(a.cnt[i++] + b.cnt[j++]);
    }
  }
  i = j = 0;
  while (i < a.slice_n.size() || j < b.slice_n.size()) {
    if (j == b.slice_n.size() || (i < a.slice_n.size() && a.slice_n[i].first < b.slice_n[j].first)) {
      s.slice_n.push_back(a.slice_n[i++]);
    } else if (i == a.slice_n.size() || b.slice_n[j].first < a.slice_n[i].first) {
      s.slice_n.push_back(b.slice_n[j++]);
    } else {
      s.slice_n.push_back({a.slice_n[i].first, a.slice_n[i].second + b.slice_n[j].second});
      i++;
      j++;
    }
  }
  s.n = a.n + b.n;
  return s;
}

// Temporal log f(D). Workspace vectors are passed in to avoid reallocation.
struct Work {
  std::vector<double> hist;     // V x L, decayed level counts of earlier slices (only touched features)
  std::vector<char> touched;    // V
  std::vector<int> list;        // touched features
  std::vector<double> now;      // V x L, this slice
  std::vector<int> now_list;
  std::vector<char> in_now;
  void init(int V, int L) {
    hist.assign(static_cast<size_t>(V) * L, 0.0);
    now.assign(static_cast<size_t>(V) * L, 0.0);
    touched.assign(V, 0);
    in_now.assign(V, 0);
  }
};

double logf_temporal(const Data& d, const Stat& s, Work& wk) {
  const int L = d.L;
  const long long VL = static_cast<long long>(d.V) * L;
  double out = 0;
  double H = 0;  // decayed observation mass of earlier slices
  int last = -1;
  std::vector<double> a(L), c(L);
  size_t i = 0;
  for (const auto& sn : s.slice_n) {
    const int t = sn.first, nt = sn.second;
    if (last >= 0) {
      const double dec = std::pow(d.delta, t - last);
      H *= dec;
      for (int f : wk.list)
        for (int l = 0; l < L; l++) wk.hist[static_cast<size_t>(f) * L + l] *= dec;
    }
    // this slice's present counts
    while (i < s.key.size() && s.key[i] / VL == t) {
      const long long r = s.key[i] % VL;
      const int f = static_cast<int>(r / L), l = static_cast<int>(r % L);
      wk.now[static_cast<size_t>(f) * L + l] += s.cnt[i];
      if (!wk.in_now[f]) {
        wk.in_now[f] = 1;
        wk.now_list.push_back(f);
      }
      i++;
    }
    const bool has_hist = H > 0;
    out += has_hist ? d.A1[nt] : d.A0[nt];
    // correct every feature that is touched (history) or present now
    for (int f : wk.now_list) {
      if (!wk.touched[f]) {
        wk.touched[f] = 1;
        wk.list.push_back(f);
      }
    }
    for (int f : wk.list) {
      const double* pr = &d.prior[static_cast<size_t>(f) * L];
      double* hf = &wk.hist[static_cast<size_t>(f) * L];
      double* nf = &wk.now[static_cast<size_t>(f) * L];
      double held = 0;
      for (int l = 0; l < L; l++) {
        a[l] = pr[l];
        if (l > 0) held += nf[l];
      }
      if (has_hist) {
        // history mix of this feature, level 0 = mass not at a higher level
        double hh = 0;
        for (int l = 1; l < L; l++) hh += hf[l];
        a[0] += d.carry * (H - hh) / H;
        for (int l = 1; l < L; l++) a[l] += d.carry * hf[l] / H;
      }
      // absent form that A0/A1 assumed
      double a0[8];
      for (int l = 0; l < L; l++) a0[l] = pr[l];
      if (has_hist) a0[0] += d.carry;
      for (int l = 0; l < L; l++) c[l] = nf[l];
      c[0] = nt - held;
      out += d.w[f] * (dir_cat(a.data(), c.data(), L) - absent_term(a0, L, nt));
    }
    // fold this slice into the history
    for (int f : wk.now_list) {
      for (int l = 1; l < L; l++) {
        wk.hist[static_cast<size_t>(f) * L + l] += wk.now[static_cast<size_t>(f) * L + l];
        wk.now[static_cast<size_t>(f) * L + l] = 0;
      }
      wk.in_now[f] = 0;
    }
    wk.now_list.clear();
    H += nt;
    last = t;
  }
  for (int f : wk.list) {
    wk.touched[f] = 0;
    for (int l = 0; l < L; l++) wk.hist[static_cast<size_t>(f) * L + l] = 0;
  }
  wk.list.clear();
  return out;
}

// Static log f(D): slices are pooled. Uses the workspace's dense `now` arrays.
double logf_static(const Data& d, const Stat& s, Work& wk) {
  const int L = d.L;
  const long long VL = static_cast<long long>(d.V) * L;
  double out = d.A0[s.n];
  for (size_t i = 0; i < s.key.size(); i++) {
    const long long r = s.key[i] % VL;
    const int f = static_cast<int>(r / L), l = static_cast<int>(r % L);
    wk.now[static_cast<size_t>(f) * L + l] += s.cnt[i];
    if (!wk.in_now[f]) {
      wk.in_now[f] = 1;
      wk.now_list.push_back(f);
    }
  }
  std::vector<double> c(L);
  for (int f : wk.now_list) {
    double* nf = &wk.now[static_cast<size_t>(f) * L];
    double held = 0;
    for (int l = 1; l < L; l++) {
      c[l] = nf[l];
      held += nf[l];
      nf[l] = 0;
    }
    c[0] = s.n - held;
    wk.in_now[f] = 0;
    const double* a = &d.prior[static_cast<size_t>(f) * L];
    out += d.w[f] * (dir_cat(a, c.data(), L) - absent_term(a, L, s.n));
  }
  wk.now_list.clear();
  return out;
}

struct Engine {
  const Data& d;
  Work wk;
  explicit Engine(const Data& d) : d(d) { wk.init(d.V, d.L); }
  double logf(const Stat& s) { return d.temporal ? logf_temporal(d, s, wk) : logf_static(d, s, wk); }
};

inline double logsumexp2(double a, double b) {
  const double m = std::max(a, b);
  if (m == R_NegInf) return m;
  return m + std::log(std::exp(a - m) + std::exp(b - m));
}

struct Node {
  int left = -1, right = -1, n = 1;
  double logf = 0, logd = 0, logp = 0, logr = 0;
};

// Quantities of merging two nodes given their stats.
inline void combine(double log_alpha, const Node& a, const Node& b, double lf, Node& k) {
  k.n = a.n + b.n;
  const double la = log_alpha + std::lgamma(static_cast<double>(k.n));
  k.logd = logsumexp2(la, a.logd + b.logd);
  const double lpi = la - k.logd;
  const double l1pi = a.logd + b.logd - k.logd;
  k.logf = lf;
  k.logp = logsumexp2(lpi + lf, l1pi + a.logp + b.logp);
  k.logr = lpi + lf - k.logp;
}

Node leaf(Engine& e, const Stat& s, double log_alpha) {
  Node x;
  x.n = 1;
  x.logf = e.logf(s);
  x.logd = log_alpha;
  x.logp = x.logf;
  x.logr = 0;
  return x;
}

// Exact BHC on observations `ids`. Appends nodes to `nodes` (leaves are the ids themselves, which must
// already exist in nodes) and returns the root's index.
int bhc_exact(Engine& e, const std::vector<int>& ids, std::vector<Node>& nodes, std::vector<Stat>& stats,
              double log_alpha, bool keep_stats) {
  if (ids.size() == 1) return ids[0];
  struct Cand {
    double logr;
    int a, b;
    Node k;
    bool operator<(const Cand& o) const { return logr < o.logr; }
  };
  std::priority_queue<Cand> pq;
  std::vector<int> active(ids.begin(), ids.end());
  std::vector<char> alive(nodes.size() + ids.size(), 0);
  auto mark = [&](int x) {
    if (static_cast<size_t>(x) >= alive.size()) alive.resize(x + 1, 0);
    alive[x] = 1;
  };
  for (int x : ids) mark(x);
  auto push = [&](int a, int b) {
    Stat m = merge(stats[a], stats[b]);
    Cand c;
    c.a = a;
    c.b = b;
    combine(log_alpha, nodes[a], nodes[b], e.logf(m), c.k);
    c.logr = c.k.logr;
    pq.push(c);
  };
  for (size_t i = 0; i < active.size(); i++)
    for (size_t j = i + 1; j < active.size(); j++) push(active[i], active[j]);
  int remaining = static_cast<int>(active.size());
  int root = -1;
  while (remaining > 1) {
    Cand c = pq.top();
    pq.pop();
    if (!alive[c.a] || !alive[c.b]) continue;
    Node k = c.k;
    k.left = c.a;
    k.right = c.b;
    const int id = static_cast<int>(nodes.size());
    nodes.push_back(k);
    stats.push_back(merge(stats[c.a], stats[c.b]));
    alive[c.a] = alive[c.b] = 0;
    if (!keep_stats) {
      if (c.a >= e.d.n) Stat().key.swap(stats[c.a].key);
      if (c.b >= e.d.n) Stat().key.swap(stats[c.b].key);
    }
    mark(id);
    remaining--;
    root = id;
    std::vector<int> next;
    for (int x : active)
      if (alive[x]) next.push_back(x);
    for (int x : next) push(x, id);
    next.push_back(id);
    active.swap(next);
  }
  return root;
}

// Recompute BHC quantities bottom-up on a fixed tree (randomized BHC). Returns the root.
void recompute(Engine& e, std::vector<Node>& nodes, std::vector<Stat>& stats, int x, double log_alpha) {
  if (nodes[x].left < 0) return;
  recompute(e, nodes, stats, nodes[x].left, log_alpha);
  recompute(e, nodes, stats, nodes[x].right, log_alpha);
  const int a = nodes[x].left, b = nodes[x].right;
  stats[x] = merge(stats[a], stats[b]);
  Node k;
  combine(log_alpha, nodes[a], nodes[b], e.logf(stats[x]), k);
  k.left = a;
  k.right = b;
  nodes[x] = k;
}

int bhc_random(Engine& e, Data& dstat, const std::vector<int>& ids, std::vector<Node>& nodes,
               std::vector<Stat>& stats, double log_alpha, int m, Mulberry& rng, int depth) {
  if (static_cast<int>(ids.size()) <= m || depth > 60) return bhc_exact(e, ids, nodes, stats, log_alpha, false);
  // draw m at random
  std::vector<int> pool(ids);
  for (int i = 0; i < m; i++) {
    const int j = i + static_cast<int>(rng() * (pool.size() - i));
    std::swap(pool[i], pool[j]);
  }
  std::vector<int> sub(pool.begin(), pool.begin() + m);
  std::sort(sub.begin(), sub.end());
  std::vector<Node> tn(nodes.begin(), nodes.begin() + e.d.n);
  std::vector<Stat> ts(stats.begin(), stats.begin() + e.d.n);
  const int r = bhc_exact(e, sub, tn, ts, log_alpha, true);
  const int L = tn[r].left, R = tn[r].right;
  // side membership by static predictive: log f(S + x) - log f(S)
  Engine es(dstat);
  const double fL = es.logf(ts[L]), fR = es.logf(ts[R]);
  std::vector<int> left, right;
  for (int x : ids) {
    const double pl = es.logf(merge(ts[L], stats[x])) - fL;
    const double pr = es.logf(merge(ts[R], stats[x])) - fR;
    (pl >= pr ? left : right).push_back(x);
  }
  // release the sample tree before recursing: it holds a copy of every leaf's statistics
  std::vector<Node>().swap(tn);
  std::vector<Stat>().swap(ts);
  if (left.empty() || right.empty()) return bhc_exact(e, ids, nodes, stats, log_alpha, false);
  const int a = bhc_random(e, dstat, left, nodes, stats, log_alpha, m, rng, depth + 1);
  const int b = bhc_random(e, dstat, right, nodes, stats, log_alpha, m, rng, depth + 1);
  Node k;
  k.left = a;
  k.right = b;
  nodes.push_back(k);
  stats.emplace_back();
  return static_cast<int>(nodes.size()) - 1;
}

}  // namespace

// obs_tok / obs_lev: per observation, 0-based feature ids and levels (1..L-1). groups: list of integer
// vectors (0-based observations) to cluster separately. Returns, per group, a data frame of nodes.
// [[Rcpp::export]]
List bhc_cpp(List obs_tok, List obs_lev, IntegerVector slice, NumericVector w, NumericVector prior, int L,
             List groups, double alpha, double carry, double delta, int m, double seed) {
  Data d;
  d.n = obs_tok.size();
  d.V = w.size();
  d.L = L;
  d.w.assign(w.begin(), w.end());
  d.prior.assign(prior.begin(), prior.end());
  d.slice.assign(slice.begin(), slice.end());
  d.carry = carry;
  d.delta = delta;
  d.temporal = carry > 0;
  for (int i = 0; i < d.n; i++) {
    IntegerVector t = obs_tok[i], l = obs_lev[i];
    std::vector<std::pair<int, int>> p;
    for (R_xlen_t j = 0; j < t.size(); j++) p.push_back({t[j], l[j]});
    std::sort(p.begin(), p.end());
    std::vector<int> tt, ll;
    for (auto& q : p) {
      tt.push_back(q.first);
      ll.push_back(q.second);
    }
    d.tok.push_back(tt);
    d.lev.push_back(ll);
  }
  // absent-feature tables up to the largest count needed
  int maxn = 1;
  for (R_xlen_t g = 0; g < groups.size(); g++) maxn = std::max(maxn, static_cast<int>(as<IntegerVector>(groups[g]).size()));
  d.A0.assign(maxn + 1, 0.0);
  d.A1.assign(maxn + 1, 0.0);
  std::vector<double> a0(L);
  for (int f = 0; f < d.V; f++) {
    const double* pr = &d.prior[static_cast<size_t>(f) * L];
    for (int l = 0; l < L; l++) a0[l] = pr[l];
    for (int c = 1; c <= maxn; c++) d.A0[c] += d.w[f] * absent_term(a0.data(), L, c);
    if (d.temporal) {
      a0[0] += carry;
      for (int c = 1; c <= maxn; c++) d.A1[c] += d.w[f] * absent_term(a0.data(), L, c);
    }
  }
  Data dstat = d;
  dstat.temporal = false;

  Engine e(d);
  const double log_alpha = std::log(alpha);
  Mulberry rng(static_cast<uint32_t>(seed));
  List out(groups.size());
  for (R_xlen_t g = 0; g < groups.size(); g++) {
    IntegerVector gr = groups[g];
    std::vector<int> ids(gr.begin(), gr.end());
    std::vector<Node> nodes(d.n);
    std::vector<Stat> stats(d.n);
    for (int x : ids) {
      stats[x] = single(d, x);
      nodes[x] = leaf(e, stats[x], log_alpha);
    }
    int root;
    if (m > 0 && static_cast<int>(ids.size()) > m) {
      root = bhc_random(e, dstat, ids, nodes, stats, log_alpha, m, rng, 0);
      recompute(e, nodes, stats, root, log_alpha);
    } else {
      root = bhc_exact(e, ids, nodes, stats, log_alpha, false);
    }
    // collect the internal nodes reachable from the root
    std::vector<int> id, left, right, n;
    std::vector<double> lf, lp, lr;
    std::vector<int> stack{root};
    while (!stack.empty()) {
      const int x = stack.back();
      stack.pop_back();
      if (nodes[x].left < 0) continue;
      id.push_back(x);
      left.push_back(nodes[x].left);
      right.push_back(nodes[x].right);
      n.push_back(nodes[x].n);
      lf.push_back(nodes[x].logf);
      lp.push_back(nodes[x].logp);
      lr.push_back(nodes[x].logr);
      stack.push_back(nodes[x].left);
      stack.push_back(nodes[x].right);
    }
    out[g] = List::create(_["root"] = root, _["id"] = wrap(id), _["left"] = wrap(left), _["right"] = wrap(right),
                          _["n"] = wrap(n), _["logf"] = wrap(lf), _["logp"] = wrap(lp), _["logr"] = wrap(lr),
                          _["leaf_logf"] = [&]() {
                            NumericVector v(ids.size());
                            for (size_t i = 0; i < ids.size(); i++) v[i] = nodes[ids[i]].logf;
                            return v;
                          }());
  }
  return out;
}

// Log predictive of each observation in `x` (0-based) under the static likelihood of each cluster in
// `clusters` (list of 0-based observation vectors): log f(S + x) - log f(S). Returns a matrix x by clusters.
// [[Rcpp::export]]
NumericMatrix bhc_predict_cpp(List obs_tok, List obs_lev, NumericVector w, NumericVector prior, int L,
                              List clusters, IntegerVector x) {
  Data d;
  d.n = obs_tok.size();
  d.V = w.size();
  d.L = L;
  d.w.assign(w.begin(), w.end());
  d.prior.assign(prior.begin(), prior.end());
  d.slice.assign(d.n, 0);
  for (int i = 0; i < d.n; i++) {
    IntegerVector t = obs_tok[i], l = obs_lev[i];
    std::vector<std::pair<int, int>> p;
    for (R_xlen_t j = 0; j < t.size(); j++) p.push_back({t[j], l[j]});
    std::sort(p.begin(), p.end());
    std::vector<int> tt, ll;
    for (auto& q : p) {
      tt.push_back(q.first);
      ll.push_back(q.second);
    }
    d.tok.push_back(tt);
    d.lev.push_back(ll);
  }
  int maxn = 1;
  for (R_xlen_t g = 0; g < clusters.size(); g++) maxn = std::max(maxn, static_cast<int>(as<IntegerVector>(clusters[g]).size()) + 1);
  d.A0.assign(maxn + 1, 0.0);
  std::vector<double> a0(L);
  for (int f = 0; f < d.V; f++) {
    for (int l = 0; l < L; l++) a0[l] = d.prior[static_cast<size_t>(f) * L + l];
    for (int c = 1; c <= maxn; c++) d.A0[c] += d.w[f] * absent_term(a0.data(), L, c);
  }
  Engine e(d);
  NumericMatrix out(x.size(), clusters.size());
  for (R_xlen_t g = 0; g < clusters.size(); g++) {
    IntegerVector cl = clusters[g];
    Stat s;
    bool first = true;
    for (int i : cl) {
      s = first ? single(d, i) : merge(s, single(d, i));
      first = false;
    }
    const double base = cl.size() ? e.logf(s) : 0;
    for (R_xlen_t i = 0; i < x.size(); i++) {
      const Stat xi = single(d, x[i]);
      out(i, g) = (cl.size() ? e.logf(merge(s, xi)) : e.logf(xi)) - base;
    }
  }
  return out;
}
