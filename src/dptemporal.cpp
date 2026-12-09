// Gibbs sampler for the temporal Dirichlet process mixture.
//
// This is a port of the JavaScript implementation used for the paper (dptemporal.js, plus the tokeniser,
// random number generator and lgamma of dpcluster.js). The port is deliberately literal: same generator, same lgamma, same order of
// summation, so that a given seed gives exactly the lineages the JavaScript gives. Keep it that way when
// editing. Reordering a sum changes the last bits of a log probability, which is enough to change a draw.
// The JavaScript options `rho` and `baseStrength` are off in the paper and are not ported.
//
// Vocabulary used below:
//   observation  one dated set of counted items (a decklist, a bill, a malware sample)
//   token        a (part, item) pair; the model's "words"
//   slice        a window of slice_days days; observations are fitted one slice at a time
//   carried mix  a cluster's decayed token counts from earlier slices, used as its prior in the next slice
//
// Likelihood. Within a slice, cluster k's token counts are Dirichlet-multinomial with smoothing beta. The
// counts the likelihood reads (`tot`) are the carried mix rescaled to a fixed total `tight` (the "carry"),
// plus the weighted counts of the observations currently assigned to k in this slice. Rescaling to a fixed
// total rather than letting the mass decay is what keeps a lineage's identity from washing out.
//
// Speed. The obvious way to score observation i against K clusters costs K x (tokens of i) lgamma calls.
// Most clusters hold none of most of i's tokens, and for those the term is the same for every cluster:
// lgamma(beta + x) - lgamma(beta). So:
//   (1) that "absent" term is precomputed once per token of each observation (czero, czsum);
//   (2) each cluster caches lgamma(tot + beta) per token (lgt);
//   (3) a score starts every cluster at czsum and corrects only the (cluster, token) pairs where the
//       cluster actually holds the token. To make (3) read memory in order, the held counts are also kept
//       per token (Holders), mirroring the per-cluster arrays.
// The corrections are added in the same order as the JavaScript adds its terms.

#include <Rcpp.h>

#include <cmath>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

using namespace Rcpp;

namespace {

// mulberry32, bit for bit as in dpcluster.js. Not a great generator, but it is the one the paper used.
struct Mulberry {
  uint32_t a;

  explicit Mulberry(uint32_t seed) : a(seed) {}

  double operator()() {
    a += 0x6d2b79f5u;
    uint32_t t = a;
    t = (t ^ (t >> 15)) * (t | 1u);
    t ^= t + (t ^ (t >> 7)) * (t | 61u);
    return static_cast<double>(t ^ (t >> 14)) / 4294967296.0;
  }
};

const double HALF_LOG_2PI = 0.5 * std::log(2 * M_PI);

// lgamma as the JavaScript computes it: shift x up to 7 or more, then a Stirling series. std::lgamma
// differs in the last few bits, which is enough to change draws, so we keep this one.
inline double lgam(double x) {
  double shift = 1;
  while (x < 7) {
    shift *= x;
    x += 1;
  }
  const double z = 1 / (x * x);
  const double series = 1.0 / 12 - z * (1.0 / 360 - z * (1.0 / 1260 - z / 1680));
  const double s = (x - 0.5) * std::log(x) - x + HALF_LOG_2PI + (1 / x) * series;
  return shift == 1 ? s : s - std::log(shift);
}

// Draw an index from unnormalised log probabilities lp[0..n). Overwrites lp.
inline int sample_log(std::vector<double>& lp, int n, Mulberry& rng) {
  double mx = R_NegInf;
  for (int k = 0; k < n; k++) {
    if (lp[k] > mx) mx = lp[k];
  }

  double total = 0;
  for (int k = 0; k < n; k++) {
    lp[k] = std::exp(lp[k] - mx);
    total += lp[k];
  }

  double u = rng() * total;
  for (int k = 0; k < n; k++) {
    u -= lp[k];
    if (u <= 0) return k;
  }
  return n - 1;  // only reached through rounding
}

// One observation as a sparse vector of weighted token counts.
struct Obs {
  std::vector<int> tok;     // token ids, in the order they first appear in the observation's rows
  std::vector<double> val;  // weighted count of each token
  double total = 0;         // sum of val
};

// One cluster (one lineage). "carry_" fields hold what was carried in from earlier slices (already
// decayed); "now_" fields hold the observations assigned to it in the current slice.
struct Cluster {
  double mass = 0;   // carried number of observations, decayed by delta each slice
  double n_now = 0;  // observations assigned in this slice

  double carry_total = 0;  // total of carry_tok
  double now_total = 0;    // total of now_tok
  double lik_total = 0;    // total of tot: what the likelihood sees

  double carry_lab_total = 0;
  double now_lab_total = 0;

  bool open = true;  // closed once its carried mass falls below min_mass; never reopened

  std::vector<double> carry_tok, now_tok;  // token counts, carried and this slice
  std::vector<double> tot;                 // rescaled carried counts + this slice's counts
  std::vector<double> lgt;                 // cache of lgam(tot + beta)
  std::vector<double> carry_lab, now_lab;  // label counts, carried and this slice
  std::vector<int> pos;  // this cluster's place in each token's Holders (-1: holds none of it)

  Cluster(int V, int L, double lgam_beta)
      : carry_tok(V, 0.0), now_tok(V, 0.0), tot(V, 0.0), lgt(V, lgam_beta),
        carry_lab(std::max(1, L), 0.0), now_lab(std::max(1, L), 0.0), pos(V, -1) {}
};

// For one token: the clusters that hold some of it, with their tot and lgam(tot + beta). A transposed
// copy of the per-cluster arrays, kept in step by `sync` below.
struct Holders {
  std::vector<int> k;
  std::vector<double> tot, lgt;
};

}  // namespace

// [[Rcpp::export]]
List dp_temporal_cpp(IntegerVector row_obs, CharacterVector row_key, NumericVector row_x, int n,
                     IntegerVector y, int L, NumericVector day, LogicalVector held_in,
                     NumericVector flux_day, double alpha, double beta, double label_beta,
                     double label_weight, double slice_days, double half_life, double tight,
                     double flux_tight, double flux_days, double min_mass, int sweeps,
                     double seed) {
  // ---- Tokenise ------------------------------------------------------------------------------------
  // Token ids are handed out in order of first appearance across all rows. Rows with zero weight are
  // dropped (an item can be given weight 0 to ignore it).
  std::vector<Obs> obs(n);
  std::unordered_map<std::string, int> vocab;
  {
    std::vector<std::unordered_map<int, int>> where(n);  // token id -> position within obs[i]
    const R_xlen_t R = row_obs.size();
    for (R_xlen_t r = 0; r < R; r++) {
      const double x = row_x[r];
      if (!(x > 0)) continue;

      const int i = row_obs[r];
      const std::string key = as<std::string>(row_key[r]);
      int t;
      auto it = vocab.find(key);
      if (it == vocab.end()) {
        t = static_cast<int>(vocab.size());
        vocab.emplace(key, t);
      } else {
        t = it->second;
      }

      // The same token twice in one observation (e.g. an item listed on two rows) is summed.
      Obs& o = obs[i];
      auto p = where[i].find(t);
      if (p == where[i].end()) {
        where[i].emplace(t, static_cast<int>(o.tok.size()));
        o.tok.push_back(t);
        o.val.push_back(x);
      } else {
        o.val[p->second] += x;
      }
    }
    for (Obs& o : obs) {
      o.total = 0;
      for (double v : o.val) o.total += v;
    }
  }

  const int V = static_cast<int>(vocab.size());
  const double b = beta;
  const double Vb = V * b;
  const double lb = label_beta;
  const double lam = label_weight;
  const double delta = std::pow(0.5, slice_days / half_life);  // per-slice decay of carried mass
  const double lgam_b = lgam(b);
  Mulberry rng(static_cast<uint32_t>(seed));

  // czero[i][j]: the term for token j of observation i in a cluster that holds none of it.
  std::vector<std::vector<double>> czero(n);
  std::vector<double> czsum(n);
  for (int i = 0; i < n; i++) {
    const Obs& o = obs[i];
    czero[i].resize(o.tok.size());
    double s = 0;
    for (size_t j = 0; j < o.tok.size(); j++) {
      czero[i][j] = lgam(b + o.val[j]) - lgam_b;
      s += czero[i][j];
    }
    czsum[i] = s;
  }

  // Log marginal likelihood of observation i alone in a fresh cluster (flat Dirichlet prior).
  std::vector<double> new_ll(n);
  auto set_new_ll = [&](int i) {
    const Obs& o = obs[i];
    double s = lgam(Vb) - lgam(o.total + Vb);
    for (size_t j = 0; j < o.tok.size(); j++) s += lgam(b + o.val[j]) - lgam_b;
    new_ll[i] = s;
  };

  // A new cluster has no label counts, so every label is equally likely under it.
  const double lab_new = L ? std::log(1.0 / L) : 0;

  // ---- Slices --------------------------------------------------------------------------------------
  // Slice 0 starts on the earliest date. Empty slices are kept: the clusters still decay through them.
  double t0 = R_PosInf;
  for (int i = 0; i < n; i++) {
    if (day[i] < t0) t0 = day[i];
  }

  std::vector<int> slice(n);
  int T = 0;
  for (int i = 0; i < n; i++) {
    slice[i] = static_cast<int>(std::floor((day[i] - t0) / slice_days));
    if (slice[i] + 1 > T) T = slice[i] + 1;
  }

  std::vector<std::vector<int>> by_slice(T), held_by_slice(T);
  std::vector<char> held(n, 0);
  const bool any_held = held_in.size() == n;
  for (int i = 0; i < n; i++) {
    if (any_held && held_in[i] == TRUE) held[i] = 1;
    (held[i] ? held_by_slice : by_slice)[slice[i]].push_back(i);
  }
  NumericVector ahead(n, NA_REAL), within(n, NA_REAL);

  // ---- Cluster bookkeeping -------------------------------------------------------------------------
  std::vector<Cluster> K;
  std::vector<Holders> holders(V);

  // Bring token v's Holders entry for cluster k in line with K[k].tot[v] and K[k].lgt[v]. A cluster
  // whose count drops to zero is removed by swapping in the last holder.
  auto sync = [&](int k, int v) {
    Cluster& c = K[k];
    Holders& h = holders[v];
    const int p = c.pos[v];

    if (c.tot[v] != 0) {
      if (p < 0) {
        c.pos[v] = static_cast<int>(h.k.size());
        h.k.push_back(k);
        h.tot.push_back(c.tot[v]);
        h.lgt.push_back(c.lgt[v]);
      } else {
        h.tot[p] = c.tot[v];
        h.lgt[p] = c.lgt[v];
      }
    } else if (p >= 0) {
      const int last = h.k.back();
      if (last != k) {
        h.k[p] = last;
        h.tot[p] = h.tot.back();
        h.lgt[p] = h.lgt.back();
        K[last].pos[v] = p;
      }
      h.k.pop_back();
      h.tot.pop_back();
      h.lgt.pop_back();
      c.pos[v] = -1;
    }
  };

  auto make = [&]() {
    K.emplace_back(V, L, lgam_b);
    return static_cast<int>(K.size()) - 1;
  };

  // Add observation i to cluster k with sign s (+1 to assign, -1 to remove).
  auto add = [&](int k, int i, double s) {
    const Obs& o = obs[i];
    Cluster& c = K[k];
    for (size_t j = 0; j < o.tok.size(); j++) {
      const int v = o.tok[j];
      c.now_tok[v] += s * o.val[j];
      c.tot[v] += s * o.val[j];
      c.lgt[v] = lgam(c.tot[v] + b);
      sync(k, v);
    }
    c.now_total += s * o.total;
    c.lik_total += s * o.total;
    c.n_now += s;
    if (y[i] >= 0) {
      c.now_lab[y[i]] += s;
      c.now_lab_total += s;
    }
  };

  // Clusters an observation can join: open, and with some mass (carried or current).
  std::vector<int> ks;
  auto list_live = [&]() {
    ks.clear();
    for (int k = 0; k < static_cast<int>(K.size()); k++) {
      if (K[k].open && (K[k].n_now > 0 || K[k].mass > 0)) ks.push_back(k);
    }
  };

  // Log predictive probability of observation i under the current state: a mixture over the live
  // clusters (weighted by mass) and a new cluster (weighted by alpha). Items only; labels are not scored.
  std::vector<double> terms;
  auto predict = [&](int i) {
    const Obs& o = obs[i];
    list_live();
    terms.clear();

    double W = alpha;
    for (int k : ks) {
      const Cluster& c = K[k];
      const double w = c.n_now + c.mass;
      W += w;
      double s = std::log(w) + lgam(c.lik_total + Vb) - lgam(c.lik_total + o.total + Vb);
      for (size_t j = 0; j < o.tok.size(); j++) {
        const double tv = c.tot[o.tok[j]];
        if (tv == 0) {
          s += czero[i][j];
        } else {
          const double q = tv + b;
          s += lgam(q + o.val[j]) - lgam(q);
        }
      }
      terms.push_back(s);
    }
    terms.push_back(std::log(alpha) + new_ll[i]);

    // log-sum-exp
    double mx = R_NegInf;
    for (double v : terms) {
      if (v > mx) mx = v;
    }
    double a = 0;
    for (double v : terms) a += std::exp(v - mx);
    return mx + std::log(a) - std::log(W);
  };

  // Draw a cluster for observation i (already removed from its old one). Returns a new cluster's index
  // if the draw is "new".
  std::vector<int> z(n, -1);
  std::vector<double> lp, acc;
  std::vector<int> cand;
  auto draw = [&](int i) {
    list_live();
    const size_t need = ks.size() + 1;
    if (lp.size() < need) {
      lp.resize(2 * need);
      cand.resize(2 * need);
    }
    if (acc.size() < K.size()) acc.resize(2 * K.size());

    // Item term for every live cluster at once (see "Speed" at the top): start from the all-absent sum,
    // then correct the clusters that hold each of i's tokens.
    const Obs& o = obs[i];
    const std::vector<double>& cz = czero[i];
    for (int k : ks) acc[k] = czsum[i];
    for (size_t j = 0; j < o.tok.size(); j++) {
      const Holders& h = holders[o.tok[j]];
      const double q = b + o.val[j];
      const double czj = cz[j];
      const size_t m = h.k.size();
      for (size_t e = 0; e < m; e++) acc[h.k[e]] += lgam(h.tot[e] + q) - h.lgt[e] - czj;
    }

    int c = 0;
    for (int k : ks) {
      const Cluster& cl = K[k];
      double s = std::log(cl.n_now + cl.mass) + lgam(cl.lik_total + Vb) -
                 lgam(cl.lik_total + o.total + Vb) + acc[k];
      // The label, if any, is a second observation of the cluster, tempered by label_weight.
      if (y[i] >= 0 && lam > 0) {
        const double num = cl.carry_lab[y[i]] + cl.now_lab[y[i]] + lb;
        const double den = cl.carry_lab_total + cl.now_lab_total + L * lb;
        s += lam * std::log(num / den);
      }
      lp[c] = s;
      cand[c++] = k;
    }
    lp[c] = std::log(alpha) + new_ll[i] + (y[i] >= 0 ? lam * lab_new : 0);
    cand[c++] = -1;

    const int k = cand[sample_log(lp, c, rng)];
    return k < 0 ? make() : k;
  };

  // ---- Flux slices ---------------------------------------------------------------------------------
  // A slice is in flux if it starts within flux_days after a flux date (or contains the date itself).
  std::vector<char> flux(T, 0);
  for (R_xlen_t f = 0; f < flux_day.size(); f++) {
    const double a = flux_day[f];
    for (int t = 0; t < T; t++) {
      const double start = t0 + t * slice_days;
      if (start >= a - (slice_days - 1) && start < a + flux_days) flux[t] = 1;
    }
  }

  // ---- Fit, slice by slice -------------------------------------------------------------------------
  std::vector<int> out_slice, out_id;
  std::vector<double> out_n, out_carried;
  IntegerVector slice_n(T);
  std::vector<double> group_count(V, 0.0);  // scratch: summed token counts of a label group
  std::vector<int> group_tok;               // scratch: tokens with group_count != 0

  for (int t = 0; t < T; t++) {
    if (t % 8 == 0) checkUserInterrupt();
    const std::vector<int>& E = by_slice[t];

    // Rescale each open cluster's carried mix to total `strength`, so the prior is equally firm however
    // much mass the cluster has carried. In a flux slice it is weaker, to let lineages change faster.
    const double strength = flux[t] ? flux_tight : tight;
    for (int k = 0; k < static_cast<int>(K.size()); k++) {
      Cluster& c = K[k];
      if (!c.open) continue;
      const double f = c.carry_total > 0 ? strength / c.carry_total : 0;
      for (int v = 0; v < V; v++) {
        const double x = f * c.carry_tok[v];
        if (x != c.tot[v]) {
          c.tot[v] = x;
          c.lgt[v] = lgam(x + b);
          sync(k, v);
        }
      }
      c.lik_total = c.carry_total > 0 ? strength : 0;
    }

    for (int i : by_slice[t]) set_new_ll(i);
    for (int i : held_by_slice[t]) set_new_ll(i);

    // Held-out observations are scored before the slice is fitted ("ahead") and after ("within").
    for (int i : held_by_slice[t]) ahead[i] = predict(i);

    if (!E.empty()) {
      std::vector<int> order(E);

      if (t == 0) {
        // Nothing to carry yet: start with one cluster per label, and one per unlabelled observation.
        std::unordered_map<int, int> start;
        for (int i : order) {
          int k;
          if (y[i] >= 0) {
            auto it = start.find(y[i]);
            if (it == start.end()) {
              k = make();
              start.emplace(y[i], k);
            } else {
              k = it->second;
            }
          } else {
            k = make();
          }
          z[i] = k;
          add(k, i, 1);
        }
      } else {
        // Label-guided initialisation. Observations sharing a label go in together, biggest group first,
        // to whichever live cluster gives the group the best joint marginal likelihood, or to a new
        // cluster if that scores higher. Unlabelled observations are then drawn one at a time. The sweeps
        // below can still move anyone; this only decides where the chain starts.
        std::vector<std::vector<int>> groups;
        std::unordered_map<int, int> group_of;
        std::vector<int> singles;
        for (int i : order) {
          if (y[i] < 0) {
            singles.push_back(i);
            continue;
          }
          auto it = group_of.find(y[i]);
          if (it == group_of.end()) {
            group_of.emplace(y[i], static_cast<int>(groups.size()));
            groups.emplace_back(1, i);
          } else {
            groups[it->second].push_back(i);
          }
        }
        std::stable_sort(groups.begin(), groups.end(),
                         [](const std::vector<int>& p, const std::vector<int>& q) {
                           return p.size() > q.size();
                         });

        for (const std::vector<int>& G : groups) {
          group_tok.clear();
          double XG = 0;
          for (int i : G) {
            const Obs& o = obs[i];
            XG += o.total;
            for (size_t j = 0; j < o.tok.size(); j++) {
              const int v = o.tok[j];
              if (group_count[v] == 0) group_tok.push_back(v);
              group_count[v] += o.val[j];
            }
          }

          const double g = static_cast<double>(G.size());
          const int yl = y[G[0]];

          // Score of a new cluster: CRP term for g joining an empty table, items, and the label.
          double best_score = std::log(alpha) + lgam(g) + lgam(Vb) - lgam(XG + Vb) +
                              (lam > 0 ? lam * (lgam(g + lb) - lgam(lb) + lgam(L * lb) - lgam(g + L * lb))
                                       : 0);
          for (int v : group_tok) best_score += lgam(b + group_count[v]) - lgam_b;

          int best = -1;
          list_live();
          for (int k : ks) {
            const Cluster& c = K[k];
            const double w = c.n_now + c.mass;
            double sc = lgam(w + g) - lgam(w) + lgam(c.lik_total + Vb) - lgam(c.lik_total + XG + Vb);
            for (int v : group_tok) sc += lgam(c.tot[v] + b + group_count[v]) - lgam(c.tot[v] + b);
            if (lam > 0) {
              const double cc = c.carry_lab[yl] + c.now_lab[yl] + lb;
              const double N = c.carry_lab_total + c.now_lab_total + L * lb;
              sc += lam * (lgam(cc + g) - lgam(cc) + lgam(N) - lgam(N + g));
            }
            if (sc > best_score) {
              best_score = sc;
              best = k;
            }
          }
          for (int v : group_tok) group_count[v] = 0;

          const int k = best < 0 ? make() : best;
          for (int i : G) {
            z[i] = k;
            add(k, i, 1);
          }
        }

        for (int i : singles) {
          const int k = draw(i);
          z[i] = k;
          add(k, i, 1);
        }
      }

      // Gibbs sweeps, each in a fresh random order (Fisher-Yates, as in the JavaScript).
      for (int sw = 0; sw < sweeps; sw++) {
        for (int q = static_cast<int>(order.size()) - 1; q > 0; q--) {
          const int j = static_cast<int>(std::floor(rng() * (q + 1)));
          std::swap(order[q], order[j]);
        }
        for (int i : order) {
          add(z[i], i, -1);
          const int k = draw(i);
          z[i] = k;
          add(k, i, 1);
        }
      }
    }

    for (int i : held_by_slice[t]) within[i] = predict(i);
    slice_n[t] = static_cast<int>(E.size());

    // Record each cluster used in this slice, in order of its first observation.
    {
      std::vector<char> seen(K.size(), 0);
      for (int i : E) {
        if (seen[z[i]]) continue;
        seen[z[i]] = 1;
        out_slice.push_back(t);
        out_id.push_back(z[i]);
        out_n.push_back(K[z[i]].n_now);
        out_carried.push_back(K[z[i]].mass);
      }
    }

    // End of slice: fold this slice's counts into the carried ones and decay everything by delta.
    // Clusters whose carried mass has decayed below min_mass are closed and their memory freed.
    for (int k = 0; k < static_cast<int>(K.size()); k++) {
      Cluster& c = K[k];
      if (!c.open) continue;

      for (int v = 0; v < V; v++) {
        c.carry_tok[v] = delta * (c.carry_tok[v] + c.now_tok[v]);
        c.now_tok[v] = 0;
      }
      c.carry_total = delta * (c.carry_total + c.now_total);
      c.now_total = 0;

      for (int l = 0; l < L; l++) {
        c.carry_lab[l] = delta * (c.carry_lab[l] + c.now_lab[l]);
        c.now_lab[l] = 0;
      }
      c.carry_lab_total = delta * (c.carry_lab_total + c.now_lab_total);
      c.now_lab_total = 0;

      c.mass = delta * (c.mass + c.n_now);
      c.n_now = 0;

      if (c.mass < min_mass) {
        for (int v = 0; v < V; v++) {
          if (c.pos[v] >= 0) {
            c.tot[v] = 0;
            sync(k, v);
          }
        }
        c.open = false;
        std::vector<double>().swap(c.carry_tok);
        std::vector<double>().swap(c.now_tok);
        std::vector<double>().swap(c.tot);
        std::vector<double>().swap(c.lgt);
        std::vector<int>().swap(c.pos);
      }
    }
  }

  LogicalVector flux_out(T);
  for (int t = 0; t < T; t++) flux_out[t] = flux[t];

  return List::create(
      _["z"] = wrap(z), _["slice"] = wrap(slice), _["slice_n"] = slice_n, _["flux"] = flux_out,
      _["t0"] = t0, _["cl_slice"] = wrap(out_slice), _["cl_id"] = wrap(out_id),
      _["cl_n"] = wrap(out_n), _["cl_carried"] = wrap(out_carried), _["ahead"] = ahead,
      _["within"] = within, _["V"] = V, _["delta"] = delta);
}
