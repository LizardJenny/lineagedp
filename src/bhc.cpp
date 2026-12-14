// Bayesian hierarchical clustering (Heller and Ghahramani 2005), with an
// optional temporal likelihood.
//
// Data. Each observation is a sparse vector of features (tokens), each with a
// level: the item's copy count capped at L - 1, so level 0 means "absent". A
// feature f has weight w_f (item weight x part weight).
//
// Cluster likelihood f(D) (BHC's p(D | H1)). Features are independent. For
// feature f, the levels of the cluster's observations are categorical with
// probabilities theta_f ~ Dirichlet(s * m_f), where m_f is the feature's pooled
// level mix over all observations (smoothed) and s is the prior strength
// (`base`). The prior is centred on the pooled mix, so features that every
// observation lacks (or holds) cost nothing, and only what sets a cluster apart
// counts as evidence. Each feature's log marginal is multiplied by w_f.
//
// Temporal likelihood (carry > 0). The cluster's observations are taken slice
// by slice. Slice t's levels are Dirichlet-categorical with prior s * m_f +
// carry * h_f, where h_f is the level mix of the cluster's own observations in
// earlier slices, each slice down-weighted by delta per slice of age (delta =
// 0.5 ^ (1 / half_life slices)) and rescaled to total 1, as lineage_fit()
// carries a lineage's mix. A cluster whose mix drifts slowly is then still one
// cluster, and one that changes in a step is two. f(D) is still a function of
// the set D alone, so the BHC recursion is unchanged.
//
// BHC. For a merge k of subtrees i and j:
//   d_k = alpha Gamma(n_k) + d_i d_j,
//   pi_k = alpha Gamma(n_k) / d_k,
//   p(D_k | T_k) = pi_k f(D_k) + (1 - pi_k) p(D_i | T_i) p(D_j | T_j),
//   r_k = pi_k f(D_k) / p(D_k | T_k).
// The pair with the highest r_k is merged first. Kept in logs throughout.
//
// Randomized BHC (Heller and Ghahramani 2005, "Randomized algorithms for fast
// Bayesian hierarchical clustering"). For a set larger than `m`, run BHC on m
// observations drawn at random, take its top split, and send every observation
// to the side whose cluster predicts it better (the static f). Recurse on both
// sides; a set of m or fewer is clustered exactly. BHC's quantities are then
// computed bottom-up on the tree.

#include "common.h"

#include <algorithm>
#include <climits>
#include <numeric>
#include <queue>
#include <thread>

// Speed (2026-12-11). None of these change the algorithm or the tree:
// - Candidate pairs are scored without building their merged statistics: the
//   two clusters' sorted keys are walked together in the order merge() would
//   produce them. Bit-identical.
// - Prefix cache: each cluster keeps its running temporal log f after each of
//   its slices. The slices of the earlier cluster that come before the other
//   cluster's first slice add exactly the terms they add to that cluster alone,
//   so a pair starts from the cached sum and only replays the history (no
//   lgamma) up to there. Bit-identical.
// - Candidate scores are computed on options(lineagedp.threads) threads and
//   pushed in the original order. Bit-identical for any thread count.
// - `fast` terms (optional, off unless asked): per feature and slice, the
//   lgamma(sum a) - lgamma(sum a + n) parts of the Dirichlet-categorical
//   marginal and of its absent-feature form are equal and cancel, lgamma(a +
//   n) - lgamma(a) is taken as the log of a rising product for small n, and the
//   absent form is read from a table. Equal in exact arithmetic; differs from
//   the plain code only in rounding.

namespace {

// lgamma without the write to the global signgam that std::lgamma makes, since
// this runs on several threads. lgamma_r is a glibc extension: macOS (libc++)
// and Windows (MinGW / UCRT) don't declare it, so there std::lgamma is used. It
// gives the same value, and the only shared write is to signgam, which nothing
// here reads.
inline double lgam_r(double x) {
#if defined(__GLIBC__)
  int sg;
  return ::lgamma_r(x, &sg);
#else
  return std::lgamma(x);
#endif
}

const int RISE_CAP = 48;  // rising products up to this many factors

// log Gamma(a + n) - log Gamma(a), n >= 1 a whole number
inline double lrise(double a, double n) {
  if (n <= RISE_CAP) {
    const int k = static_cast<int>(n);
    double p = a;
    for (int i = 1; i < k; i++) p *= a + i;
    return std::log(p);
  }
  return lgam_r(a + n) - lgam_r(a);
}

struct Data {
  int n = 0, V = 0, L = 2;
  std::vector<std::vector<int>> tok;  // per observation: feature ids, sorted
  // per observation: level of each feature (1..L-1)
  std::vector<std::vector<int>> lev;
  std::vector<int> slice;     // per observation: slice index
  std::vector<double> w;      // per feature: weight
  std::vector<double> prior;  // per feature x level: s * m_f,l
  double s = 1;
  double carry = 0, delta = 1;
  bool temporal = false;
  bool fast = false;
  int threads = 1;
  // absent-feature sums: A0[c] = sum_f w_f g_f(c, no history), A1[c] = same
  // with history all at level 0
  std::vector<double> A0, A1;
  std::vector<double> decay;  // decay[k] = pow(delta, k)
  // fast terms: K[(f * 2 + h) * (RISE_CAP + 1) + n] = lgamma(b + n) -
  // lgamma(b), b = prior_f0 (+ carry if h)
  std::vector<double> K;
  double absent_rise(int f, int h, int n) const {
    if (n <= RISE_CAP)
      return K[(static_cast<size_t>(f) * 2 + h) * (RISE_CAP + 1) + n];
    const double b = prior[static_cast<size_t>(f) * L] + (h ? carry : 0.0);
    return lgam_r(b + n) - lgam_r(b);
  }
  void prepare() {
    int maxs = 0;
    for (int x : slice) maxs = std::max(maxs, x);
    decay.resize(maxs + 1);
    for (int k = 0; k <= maxs; k++) decay[k] = std::pow(delta, k);
    if (fast) {
      K.assign(static_cast<size_t>(V) * 2 * (RISE_CAP + 1), 0.0);
      for (int f = 0; f < V; f++)
        for (int h = 0; h < 2; h++) {
          const double b =
              prior[static_cast<size_t>(f) * L] + (h ? carry : 0.0);
          for (int k = 1; k <= RISE_CAP; k++)
            K[(static_cast<size_t>(f) * 2 + h) * (RISE_CAP + 1) + k] =
                lrise(b, k);
        }
    }
  }
};

// One cluster's sufficient statistics: sorted (slice, feature, level) counts,
// kept as a sorted vector of keys and counts. For the static likelihood the
// slice is ignored.
struct Stat {
  // slice * (V * L) + feature * L + level (level >= 1)
  std::vector<long long> key;
  std::vector<double> cnt;
  // (slice, number of observations), sorted by slice
  std::vector<std::pair<int, int>> slice_n;
  // temporal: running log f after each slice (empty: not known)
  std::vector<double> pre;
  int n = 0;
};

inline double dir_cat(const double* a, const double* c, int L) {
  double sa = 0, sc = 0, out = 0;
  for (int l = 0; l < L; l++) {
    sa += a[l];
    sc += c[l];
    if (c[l] > 0) out += lgam_r(a[l] + c[l]) - lgam_r(a[l]);
  }
  return out + lgam_r(sa) - lgam_r(sa + sc);
}

// Log marginal of n observations all at level 0, prior a (length L).
inline double absent_term(const double* a, int L, double n) {
  double sa = 0;
  for (int l = 0; l < L; l++) sa += a[l];
  return lgam_r(a[0] + n) - lgam_r(a[0]) + lgam_r(sa) - lgam_r(sa + n);
}

Stat single(const Data& d, int i) {
  Stat s;
  const long long VL = static_cast<long long>(d.V) * d.L;
  const long long sl = d.temporal ? d.slice[i] : 0;
  for (size_t j = 0; j < d.tok[i].size(); j++) {
    s.key.push_back(sl * VL + static_cast<long long>(d.tok[i][j]) * d.L +
                    d.lev[i][j]);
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
    if (j == b.slice_n.size() ||
        (i < a.slice_n.size() && a.slice_n[i].first < b.slice_n[j].first)) {
      s.slice_n.push_back(a.slice_n[i++]);
    } else if (i == a.slice_n.size() ||
               b.slice_n[j].first < a.slice_n[i].first) {
      s.slice_n.push_back(b.slice_n[j++]);
    } else {
      s.slice_n.push_back(
          {a.slice_n[i].first, a.slice_n[i].second + b.slice_n[j].second});
      i++;
      j++;
    }
  }
  s.n = a.n + b.n;
  return s;
}

// Temporal log f(D). Workspace vectors are passed in to avoid reallocation.
struct Work {
  // V x L, decayed level counts of earlier slices (only touched features)
  std::vector<double> hist;
  std::vector<char> touched;  // V
  std::vector<int> list;      // touched features
  std::vector<double> now;    // V x L, this slice
  std::vector<int> now_list;
  std::vector<char> in_now;
  std::vector<double> htot;  // V, fast terms: sum of hist over levels >= 1
  void init(int V, int L) {
    htot.assign(V, 0.0);
    hist.assign(static_cast<size_t>(V) * L, 0.0);
    now.assign(static_cast<size_t>(V) * L, 0.0);
    touched.assign(V, 0);
    in_now.assign(V, 0);
  }
};

// Temporal log f of the union of x and y (y may be null), without building the
// union. Keys are visited in the order of merge(x, y), so the result is
// bit-for-bit that of scoring merge(x, y) itself. With `pre`, records the
// running log f after each slice (and uses no cache).
double logf_temporal(const Data& d, const Stat& x, const Stat* y, Work& wk,
                     std::vector<double>* pre) {
  const int L = d.L;
  const long long VL = static_cast<long long>(d.V) * L;
  static const Stat empty;
  const Stat* A = &x;
  const Stat* B = y ? y : &empty;
  // A: the cluster whose first slice comes first
  if (!B->slice_n.empty() && B->slice_n[0].first < A->slice_n[0].first)
    std::swap(A, B);
  // A's slices before B's first add the same terms as for A alone: take them
  // from A's cache
  size_t skip = 0;
  if (!pre && !B->slice_n.empty() && A->pre.size() == A->slice_n.size()) {
    const int tb = B->slice_n[0].first;
    while (skip < A->slice_n.size() && A->slice_n[skip].first < tb) skip++;
  }
  double out = 0;
  double H = 0;  // decayed observation mass of earlier slices
  // fast terms keep the history undecayed: the decayed history is hist x S
  double S = 1;
  const bool fast = d.fast;
  int last = -1;
  double a[8], c[8], a0[8];
  size_t i = 0, j = 0, si = 0, sj = 0, slice_idx = 0;
  const std::vector<long long>& ka = A->key;
  const std::vector<long long>& kb = B->key;
  const size_t na = A->slice_n.size(), nb = B->slice_n.size();
  while (si < na || sj < nb) {
    int t, nt;
    if (sj == nb || (si < na && A->slice_n[si].first < B->slice_n[sj].first)) {
      t = A->slice_n[si].first;
      nt = A->slice_n[si].second;
      si++;
    } else if (si == na || B->slice_n[sj].first < A->slice_n[si].first) {
      t = B->slice_n[sj].first;
      nt = B->slice_n[sj].second;
      sj++;
    } else {
      t = A->slice_n[si].first;
      nt = A->slice_n[si].second + B->slice_n[sj].second;
      si++;
      sj++;
    }
    const bool replay = slice_idx < skip;
    if (last >= 0) {
      const double dec = d.decay[t - last];
      H *= dec;
      if (fast) {
        S *= dec;
        if (S < 1e-150) {
          for (int f : wk.list) {
            for (int l = 1; l < L; l++)
              wk.hist[static_cast<size_t>(f) * L + l] *= S;
            wk.htot[f] *= S;
          }
          S = 1;
        }
      } else {
        for (int f : wk.list)
          for (int l = 0; l < L; l++)
            wk.hist[static_cast<size_t>(f) * L + l] *= dec;
      }
    }
    // this slice's present counts, in merged key order
    const long long hi = static_cast<long long>(t + 1) * VL;
    for (;;) {
      const bool ta = i < ka.size() && ka[i] < hi,
                 tb = j < kb.size() && kb[j] < hi;
      if (!ta && !tb) break;
      long long k;
      double cn;
      if (ta && (!tb || ka[i] < kb[j])) {
        k = ka[i];
        cn = A->cnt[i++];
      } else if (!ta || kb[j] < ka[i]) {
        k = kb[j];
        cn = B->cnt[j++];
      } else {
        k = ka[i];
        cn = A->cnt[i++] + B->cnt[j++];
      }
      const long long r = k % VL;
      const int f = static_cast<int>(r / L), l = static_cast<int>(r % L);
      wk.now[static_cast<size_t>(f) * L + l] += cn;
      if (!wk.in_now[f]) {
        wk.in_now[f] = 1;
        wk.now_list.push_back(f);
      }
    }
    const bool has_hist = H > 0;
    // correct every feature that is touched (history) or present now
    for (int f : wk.now_list) {
      if (!wk.touched[f]) {
        wk.touched[f] = 1;
        wk.list.push_back(f);
      }
    }
    if (replay) {
      if (slice_idx + 1 == skip) out = A->pre[slice_idx];
    } else {
      out += has_hist ? d.A1[nt] : d.A0[nt];
      for (int f : wk.list) {
        const double* pr = &d.prior[static_cast<size_t>(f) * L];
        const double* hf = &wk.hist[static_cast<size_t>(f) * L];
        const double* nf = &wk.now[static_cast<size_t>(f) * L];
        if (fast) {
          const double g = has_hist ? d.carry * S / H : 0.0;
          double held = 0, term = 0;
          for (int l = 1; l < L; l++) {
            if (nf[l] > 0) {
              term += lrise(pr[l] + g * hf[l], nf[l]);
              held += nf[l];
            }
          }
          const double c0 = nt - held;
          if (c0 > 0)
            term +=
                lrise(pr[0] + (has_hist ? d.carry - g * wk.htot[f] : 0.0), c0);
          out += d.w[f] * (term - d.absent_rise(f, has_hist ? 1 : 0, nt));
        } else {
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
          for (int l = 0; l < L; l++) a0[l] = pr[l];
          if (has_hist) a0[0] += d.carry;
          for (int l = 0; l < L; l++) c[l] = nf[l];
          c[0] = nt - held;
          out += d.w[f] * (dir_cat(a, c, L) - absent_term(a0, L, nt));
        }
      }
    }
    // fold this slice into the history
    if (fast) {
      const double inv = 1 / S;
      for (int f : wk.now_list) {
        double tot = 0;
        for (int l = 1; l < L; l++) {
          const double v = wk.now[static_cast<size_t>(f) * L + l] * inv;
          wk.hist[static_cast<size_t>(f) * L + l] += v;
          tot += v;
          wk.now[static_cast<size_t>(f) * L + l] = 0;
        }
        wk.htot[f] += tot;
        wk.in_now[f] = 0;
      }
    } else {
      for (int f : wk.now_list) {
        for (int l = 1; l < L; l++) {
          wk.hist[static_cast<size_t>(f) * L + l] +=
              wk.now[static_cast<size_t>(f) * L + l];
          wk.now[static_cast<size_t>(f) * L + l] = 0;
        }
        wk.in_now[f] = 0;
      }
    }
    wk.now_list.clear();
    H += nt;
    last = t;
    if (pre) pre->push_back(out);
    slice_idx++;
  }
  for (int f : wk.list) {
    wk.touched[f] = 0;
    wk.htot[f] = 0;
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
  double c[8];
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
    out += d.w[f] * (dir_cat(a, c, L) - absent_term(a, L, s.n));
  }
  wk.now_list.clear();
  return out;
}

// Run body(k, work) for k in [0, n) on d.threads threads; work is the thread's
// own workspace. Item k goes to thread k % threads, and each item is computed
// as with one thread.
template <class F>
void parallel_for(int n, int threads, std::vector<Work>& wk, F body) {
  const int nt = std::max(1, std::min(threads, n / 8));
  if (nt <= 1) {
    for (int k = 0; k < n; k++) body(k, wk[0]);
    return;
  }
  std::vector<std::thread> pool;
  for (int t = 0; t < nt; t++)
    pool.emplace_back([&, t]() {
      for (int k = t; k < n; k += nt) body(k, wk[t]);
    });
  for (std::thread& th : pool) th.join();
}

struct Engine {
  const Data& d;
  std::vector<Work> wk;  // one per thread
  explicit Engine(const Data& d) : d(d), wk(std::max(1, d.threads)) {
    for (auto& w : wk) w.init(d.V, d.L);
  }
  // log f of one cluster; for the temporal likelihood also fills its prefix
  // cache
  double logf(Stat& s) {
    if (!d.temporal) return logf_static(d, s, wk[0]);
    s.pre.clear();
    return logf_temporal(d, s, nullptr, wk[0], &s.pre);
  }
  double logf_c(const Stat& s, Work& w) {
    return d.temporal ? logf_temporal(d, s, nullptr, w, nullptr)
                      : logf_static(d, s, w);
  }
  // log f of the union of a and b, on workspace w
  double logf_pair(const Stat& a, const Stat& b, Work& w) {
    if (d.temporal) return logf_temporal(d, a, &b, w, nullptr);
    return logf_static(d, merge(a, b), w);
  }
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
inline void combine(double log_alpha, const Node& a, const Node& b, double lf,
                    Node& k) {
  k.n = a.n + b.n;
  const double la = log_alpha + std::lgamma(static_cast<double>(k.n));
  k.logd = logsumexp2(la, a.logd + b.logd);
  const double lpi = la - k.logd;
  const double l1pi = a.logd + b.logd - k.logd;
  k.logf = lf;
  k.logp = logsumexp2(lpi + lf, l1pi + a.logp + b.logp);
  k.logr = lpi + lf - k.logp;
}

Node leaf(Engine& e, Stat& s, double log_alpha) {
  Node x;
  x.n = 1;
  x.logf = e.logf(s);
  x.logd = log_alpha;
  x.logp = x.logf;
  x.logr = 0;
  return x;
}

// Exact BHC on observations `ids`. Appends nodes to `nodes` (leaves are the ids
// themselves, which must already exist in nodes) and returns the root's index.
// Candidate scores are computed in parallel and pushed in the same order as one
// thread would push them.
int bhc_exact(Engine& e, const std::vector<int>& ids, std::vector<Node>& nodes,
              std::vector<Stat>& stats, double log_alpha, bool keep_stats) {
  if (ids.size() == 1) return ids[0];
  // a candidate merge, kept small so the heap is fast; its node is rebuilt from
  // lf when it wins
  struct Cand {
    double logr, lf;
    int a, b;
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
  auto push = [&](int a, int b, double lf) {
    Cand c;
    Node k;
    c.a = a;
    c.b = b;
    c.lf = lf;
    combine(log_alpha, nodes[a], nodes[b], lf, k);
    c.logr = k.logr;
    pq.push(c);
  };
  {
    // all pairs, row by row
    const int na = static_cast<int>(active.size());
    std::vector<size_t> row0(na + 1, 0);
    for (int i = 0; i < na; i++) row0[i + 1] = row0[i] + (na - 1 - i);
    std::vector<double> lf(row0[na]);
    parallel_for(na, e.d.threads, e.wk, [&](int i, Work& w) {
      for (int j = i + 1; j < na; j++)
        lf[row0[i] + (j - i - 1)] =
            e.logf_pair(stats[active[i]], stats[active[j]], w);
    });
    for (int i = 0; i < na; i++)
      for (int j = i + 1; j < na; j++)
        push(active[i], active[j], lf[row0[i] + (j - i - 1)]);
  }
  int remaining = static_cast<int>(active.size());
  int root = -1;
  std::vector<double> lf;
  while (remaining > 1) {
    Cand c = pq.top();
    pq.pop();
    if (!alive[c.a] || !alive[c.b]) continue;
    Node k;
    combine(log_alpha, nodes[c.a], nodes[c.b], c.lf, k);
    k.left = c.a;
    k.right = c.b;
    const int id = static_cast<int>(nodes.size());
    nodes.push_back(k);
    stats.push_back(merge(stats[c.a], stats[c.b]));
    if (e.d.temporal) {
      // prefix cache of the new cluster (its log f is c.lf, bit for bit)
      e.logf(stats.back());
    }
    alive[c.a] = alive[c.b] = 0;
    if (!keep_stats) {
      // merged internal nodes are not needed again: free all of their
      // statistics, not only the keys
      if (c.a >= e.d.n) stats[c.a] = Stat();
      if (c.b >= e.d.n) stats[c.b] = Stat();
    }
    mark(id);
    remaining--;
    root = id;
    std::vector<int> next;
    for (int x : active)
      if (alive[x]) next.push_back(x);
    lf.assign(next.size(), 0.0);
    parallel_for(static_cast<int>(next.size()), e.d.threads, e.wk,
                 [&](int q, Work& w) {
                   lf[q] = e.logf_pair(stats[next[q]], stats[id], w);
                 });
    for (size_t q = 0; q < next.size(); q++) push(next[q], id, lf[q]);
    next.push_back(id);
    active.swap(next);
  }
  return root;
}

// Recompute BHC quantities bottom-up on a fixed tree (randomized BHC). Returns
// the root.
void recompute(Engine& e, std::vector<Node>& nodes, std::vector<Stat>& stats,
               int x, double log_alpha) {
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
  // the children's statistics are not read again (leaves are kept): free them,
  // so the tree's peak memory is one root-to-leaf path rather than every
  // internal node
  if (a >= e.d.n) stats[a] = Stat();
  if (b >= e.d.n) stats[b] = Stat();
}

int bhc_random(Engine& e, Engine& es, const std::vector<int>& ids,
               std::vector<Node>& nodes, std::vector<Stat>& stats,
               double log_alpha, int m, int min_side, Mulberry& rng,
               int depth) {
  if (static_cast<int>(ids.size()) <= m || depth > 60)
    return bhc_exact(e, ids, nodes, stats, log_alpha, false);
  // draw m at random
  std::vector<int> pool(ids);
  for (int i = 0; i < m; i++) {
    const int j = i + static_cast<int>(rng() * (pool.size() - i));
    std::swap(pool[i], pool[j]);
  }
  std::vector<int> sub(pool.begin(), pool.begin() + m);
  std::sort(sub.begin(), sub.end());
  // Join the trees of two parts of the set under a new node (its quantities are
  // set by recompute).
  auto join = [&](const std::vector<int>& left, const std::vector<int>& right) {
    const int a = bhc_random(e, es, left, nodes, stats, log_alpha, m, min_side,
                             rng, depth + 1);
    const int b = bhc_random(e, es, right, nodes, stats, log_alpha, m, min_side,
                             rng, depth + 1);
    Node k;
    k.left = a;
    k.right = b;
    nodes.push_back(k);
    stats.emplace_back();
    return static_cast<int>(nodes.size()) - 1;
  };
  // A set the sample gives no usable split for is clustered exactly while that
  // stays affordable (up to 2 m observations, 4 times the cost of the sample).
  // A bigger one (a large, homogeneous lineage) would cost n^2 time and memory
  // exactly, so it is cut into two random halves instead, each handled the same
  // way. The halves' top merges then score as one cluster, as the set is. Draws
  // no random number.
  auto no_split = [&]() {
    if (static_cast<int>(ids.size()) <= 2 * m)
      return bhc_exact(e, ids, nodes, stats, log_alpha, false);
    const size_t h = pool.size() / 2;
    std::vector<int> left(pool.begin(), pool.begin() + h),
        right(pool.begin() + h, pool.end());
    std::sort(left.begin(), left.end());
    std::sort(right.begin(), right.end());
    return join(left, right);
  };
  // The sample's tree reads only the sampled leaves: copy those, not every leaf
  // of the data.
  std::vector<Node> tn(e.d.n);
  std::vector<Stat> ts(e.d.n);
  for (int x : sub) {
    tn[x] = nodes[x];
    ts[x] = stats[x];
  }
  const int r = bhc_exact(e, sub, tn, ts, log_alpha, true);
  // Outlier rule: the sample's top split often cuts off one or a few outlying
  // observations. Splitting on that would peel them off one level at a time, so
  // descend into the bigger side until both sides hold at least min_side
  // sampled observations. With no such split anywhere in the sample tree (it
  // only peels off outliers), see no_split above.
  int top = r;
  while (tn[top].left >= 0) {
    const int a = tn[top].left, b = tn[top].right;
    if (tn[a].n >= min_side && tn[b].n >= min_side) break;
    top = tn[a].n >= tn[b].n ? a : b;
  }
  if (tn[top].left < 0) return no_split();
  const int L = tn[top].left, R = tn[top].right;
  // The sampled observations keep the side the sample's tree put them on
  // (Heller and Ghahramani's filtering step only places the others). Scoring
  // them like the rest would count each one twice on its own side: it is
  // already in that side's statistics.
  std::vector<char> side(e.d.n, 0);  // per leaf: 1 left, 2 right, 0 not sampled
  for (int top : {L, R}) {
    std::vector<int> st{top};
    while (!st.empty()) {
      const int x = st.back();
      st.pop_back();
      if (tn[x].left < 0) {
        side[x] = top == L ? 1 : 2;
      } else {
        st.push_back(tn[x].left);
        st.push_back(tn[x].right);
      }
    }
  }
  // Every other observation goes to the side whose cluster predicts it better
  // (static predictive: log f(S + x) - log f(S)).
  const double fL = es.logf_c(ts[L], es.wk[0]), fR = es.logf_c(ts[R], es.wk[0]);
  std::vector<char> go_left(ids.size());
  parallel_for(static_cast<int>(ids.size()), es.d.threads, es.wk,
               [&](int q, Work& w) {
                 const int x = ids[q];
                 if (side[x]) {
                   go_left[q] = side[x] == 1;
                   return;
                 }
                 const double pl = es.logf_pair(ts[L], stats[x], w) - fL;
                 const double pr = es.logf_pair(ts[R], stats[x], w) - fR;
                 go_left[q] = pl >= pr;
               });
  std::vector<int> left, right;
  for (size_t q = 0; q < ids.size(); q++)
    (go_left[q] ? left : right).push_back(ids[q]);
  // the sample's copies of every leaf are not needed below: free them before
  // recursing
  std::vector<Node>().swap(tn);
  std::vector<Stat>().swap(ts);
  if (left.empty() || right.empty()) return no_split();
  return join(left, right);
}

// need (optional): read only these observations; the others are left empty
// (bhc_predict_cpp reads a few).
void read_obs(Data& d, List obs_tok, List obs_lev,
              const std::vector<char>* need = nullptr) {
  d.tok.resize(d.n);
  d.lev.resize(d.n);
  for (int i = 0; i < d.n; i++) {
    if (need && !(*need)[i]) continue;
    IntegerVector t = obs_tok[i], l = obs_lev[i];
    std::vector<std::pair<int, int>> p;
    for (R_xlen_t j = 0; j < t.size(); j++) p.push_back({t[j], l[j]});
    std::sort(p.begin(), p.end());
    std::vector<int> tt, ll;
    for (auto& q : p) {
      tt.push_back(q.first);
      ll.push_back(q.second);
    }
    d.tok[i].swap(tt);
    d.lev[i].swap(ll);
  }
}

int option_threads() {
  // options(lineagedp.threads = ), default 1. Read here, on R's thread; worker
  // threads never touch R.
  int k = 1;
  SEXP opt = Rf_GetOption1(Rf_install("lineagedp.threads"));
  if (opt != R_NilValue && (Rf_isReal(opt) || Rf_isInteger(opt)) &&
      Rf_length(opt) >= 1) {
    const double v = Rf_asReal(opt);
    if (R_FINITE(v) && v >= 1) k = static_cast<int>(std::min(v, 256.0));
  }
  return k;
}

}  // namespace

// obs_tok / obs_lev: per observation, 0-based feature ids and levels (1..L-1).
// groups: list of integer vectors (0-based observations) to cluster separately.
// Returns, per group, a data frame of nodes. fast: use the rearranged temporal
// terms (equal in exact arithmetic, see the top of this file).
// [[Rcpp::export]]
List bhc_cpp(List obs_tok, List obs_lev, IntegerVector slice, NumericVector w,
             NumericVector prior, int L, List groups, double alpha,
             double carry, double delta, int m, double seed, bool fast = false,
             int min_side = 1) {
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
  d.fast = fast && d.temporal;
  d.threads = option_threads();
  read_obs(d, obs_tok, obs_lev);
  d.prepare();
  // absent-feature tables up to the largest count needed
  int maxn = 1;
  for (R_xlen_t g = 0; g < groups.size(); g++)
    maxn =
        std::max(maxn, static_cast<int>(as<IntegerVector>(groups[g]).size()));
  d.A0.assign(maxn + 1, 0.0);
  d.A1.assign(maxn + 1, 0.0);
  {
    // each count's sum over features in feature order, so the tables do not
    // depend on the thread count
    std::vector<Work> dummy(std::max(1, d.threads));
    parallel_for(maxn, d.threads, dummy, [&](int k, Work&) {
      const int c = k + 1;
      std::vector<double> a0(L);
      double s0 = 0, s1 = 0;
      for (int f = 0; f < d.V; f++) {
        const double* pr = &d.prior[static_cast<size_t>(f) * L];
        for (int l = 0; l < L; l++) a0[l] = pr[l];
        s0 += d.w[f] * absent_term(a0.data(), L, c);
        if (d.temporal) {
          a0[0] += carry;
          s1 += d.w[f] * absent_term(a0.data(), L, c);
        }
      }
      d.A0[c] = s0;
      d.A1[c] = s1;
    });
  }
  Data dstat = d;
  dstat.temporal = false;
  dstat.fast = false;

  Engine e(d);
  Engine es(dstat);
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
      root =
          bhc_random(e, es, ids, nodes, stats, log_alpha, m, min_side, rng, 0);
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
    out[g] = List::create(
        _["root"] = root, _["id"] = wrap(id), _["left"] = wrap(left),
        _["right"] = wrap(right), _["n"] = wrap(n), _["logf"] = wrap(lf),
        _["logp"] = wrap(lp), _["logr"] = wrap(lr), _["leaf_logf"] = [&]() {
          NumericVector v(ids.size());
          for (size_t i = 0; i < ids.size(); i++) v[i] = nodes[ids[i]].logf;
          return v;
        }());
  }
  return out;
}

// Log predictive of each observation in `x` (0-based) under the static
// likelihood of each cluster in `clusters` (list of 0-based observation
// vectors): log f(S + x) - log f(S). Returns a matrix x by clusters.
// [[Rcpp::export]]
NumericMatrix bhc_predict_cpp(List obs_tok, List obs_lev, NumericVector w,
                              NumericVector prior, int L, List clusters,
                              IntegerVector x) {
  // Speed (bit for bit; bhc_place calls this once per tree node and level).
  // Only the observations named are read; the absent-feature sums are taken
  // only at the counts used (each cluster's size and size + 1), each summed
  // over features in the same order as the full table; and a cluster's
  // statistics are built by one sort of its keys rather than by merging its
  // observations one at a time (counts are whole numbers, so their sums are
  // exact in any order).
  Data d;
  d.n = obs_tok.size();
  d.V = w.size();
  d.L = L;
  d.w.assign(w.begin(), w.end());
  d.prior.assign(prior.begin(), prior.end());
  d.slice.assign(d.n, 0);
  std::vector<IntegerVector> cls;
  std::vector<char> need(d.n, 0);
  for (R_xlen_t g = 0; g < clusters.size(); g++) {
    cls.push_back(clusters[g]);
    for (int i : cls.back()) need[i] = 1;
  }
  for (int i : x) need[i] = 1;
  read_obs(d, obs_tok, obs_lev, &need);
  int maxn = 1;
  std::vector<int> counts{1};
  for (const IntegerVector& cl : cls) {
    const int c = static_cast<int>(cl.size());
    maxn = std::max(maxn, c + 1);
    counts.push_back(c + 1);
    if (c > 0) counts.push_back(c);
  }
  d.A0.assign(maxn + 1, 0.0);
  {
    std::vector<char> done(maxn + 1, 0);
    std::vector<double> a0(L);
    for (int c : counts) {
      if (done[c]) continue;
      done[c] = 1;
      double sum = 0;
      for (int f = 0; f < d.V; f++) {
        for (int l = 0; l < L; l++)
          a0[l] = d.prior[static_cast<size_t>(f) * L + l];
        sum += d.w[f] * absent_term(a0.data(), L, c);
      }
      d.A0[c] = sum;
    }
  }
  Engine e(d);
  std::vector<Stat> xs;
  for (int i : x) xs.push_back(single(d, i));
  NumericMatrix out(x.size(), clusters.size());
  std::vector<long long> keys;
  for (size_t g = 0; g < cls.size(); g++) {
    const IntegerVector& cl = cls[g];
    Stat s;
    if (cl.size()) {
      // the keys of single() (slice 0), sorted, with their counts: what merging
      // the singles one by one gives
      keys.clear();
      for (int i : cl)
        for (size_t j = 0; j < d.tok[i].size(); j++)
          keys.push_back(static_cast<long long>(d.tok[i][j]) * d.L +
                         d.lev[i][j]);
      std::sort(keys.begin(), keys.end());
      for (size_t q = 0; q < keys.size(); q++) {
        if (q > 0 && keys[q] == keys[q - 1]) {
          s.cnt.back() += 1;
        } else {
          s.key.push_back(keys[q]);
          s.cnt.push_back(1);
        }
      }
      s.slice_n.push_back({0, static_cast<int>(cl.size())});
      s.n = static_cast<int>(cl.size());
    }
    const double base = cl.size() ? e.logf(s) : 0;
    for (R_xlen_t i = 0; i < x.size(); i++) {
      out(i, g) =
          (cl.size() ? e.logf_pair(s, xs[i], e.wk[0]) : e.logf(xs[i])) - base;
    }
  }
  return out;
}
