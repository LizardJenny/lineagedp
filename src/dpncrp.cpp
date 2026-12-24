// Gibbs sampler for the temporal nested CRP (lineage_ncrp()).
//
// A tree of unknown depth replaces lineage_fit()'s flat set of lineages. Every
// node below the root is a lineage in lineage_fit()'s sense: it has a carried
// item mix rescaled to a fixed total (`carry`), a decayed size, and it closes
// when its decayed size falls below min_mass. Time is cut into slices, fitted
// one at a time; nothing from an earlier slice is refitted.
//
// Tree prior (within a slice). Node u carries two decayed counts: s_u,
// observations that stopped at u, and p_u, observations that passed through u
// to a child (as Dubey et al. 2014's X and Y). Both decay with the half-life,
// like lineage_fit()'s carried size, and this slice's assignments are added on
// top. An observation walks down from the root:
//   at the root:         it goes to child c with weight m_c = s_c + p_c, or to
//                        a new child with weight gamma;
//   at u (depth d >= 1): it stops with probability
//                        (s_u + a nu) / (s_u + p_u + a), and otherwise goes on,
//                        to child c with weight m_c or to a new child with
//                        weight gamma lambda^d;
//   at depth max_depth:  it stops.
// Every factor is a Polya urn, so within a slice the prior is exchangeable and
// its sequential predictive is exact.
//
// Emissions. An observation is scored where it stops: Dirichlet-multinomial on
// its weighted tokens, with the node's counts `tot` = carried counts rescaled
// to `carry` + this slice's counts (as lineage_fit()). A new child of u starts
// from Dirichlet(base * m_u + beta), where m_u is u's carried mix (fixed within
// the slice), so it pays only for the items it adds to its parent. A new child
// of the root starts flat. The new child's pseudo-counts become its carried
// counts.
//
// Names as paths. An observation can carry a name that is a path (B > B.1 >
// B.1.1 > ...). Node u at depth d keeps a mix over the depth-d names of the
// observations in its subtree (Dirichlet smoothing label_beta, weight
// label_weight). Name levels below where the observation stops score as at a
// new node (1 / number of names at that depth), so every level is scored once
// wherever it stops, and stopping above where the name says costs something.
// Name levels the observation doesn't have cost nothing: names can be coarse.
//
// Speed. As in dptemporal.cpp, a score starts every node at the "absent token"
// term and corrects only the (node, token) pairs where the node holds the
// token, read from per-token holder lists.
//
// Tree moves (split_merge > 0): Jain-Neal split-merge adapted to the tree. Pick
// an ordered pair (i, j) of this slice's observations. If both stop at u,
// propose a new child c of u holding j and a restricted Gibbs share of u's
// other observations of the slice ("split down"). If j stops at a child c of u
// opened this slice, with no children of its own, and i stops at u, propose
// folding c into u ("merge up").
//
// Anchored top level (top given). An observation with a top-level group walks
// from the root straight to that group's depth-1 node: the root step is fixed,
// and only the levels below are sampled. A group's node opens in the first
// slice that has its observations and stays open while later slices still have
// some. Observations without a group walk from the root as usual. Split-merge
// never acts at the root, so it never moves an observation between groups.

#include "common.h"

#include <algorithm>
#include <unordered_map>

namespace {

struct Node {
  int parent = -1, depth = 0;
  std::vector<int> kids;
  bool alive = true;
  bool fresh = true;  // opened in this slice
  // fresh child of a node: pseudo-counts from the parent, smoothing beta_f
  bool pseudo = false;
  int born = 0, died = -1;
  double s_c = 0, p_c = 0;  // carried stop / pass counts (decayed)
  double s_n = 0, p_n = 0;  // this slice's
  // carried token counts (raw, decayed), or a fresh node's pseudo-counts
  std::unordered_map<int, double> ctok;
  std::unordered_map<int, double> ntok;  // this slice's token counts
  double ctot = 0, ntot = 0;
  double f = 1;  // scale of the carried counts: tot(t) = f * ctok(t) + ntok(t)
  double T = 0;  // total of tot
  std::unordered_map<int, int> hpos;  // token -> index in holders[token]
  // (depth, name) -> count, carried and this slice
  std::unordered_map<long long, double> clab, nlab;
  std::unordered_map<int, double> clabT, nlabT;  // depth -> total
  int sm_pin = 0;       // held open during a split-merge move
  bool anchor = false;  // the depth-1 node of an anchored top-level group
};

struct Holders {
  std::vector<int> node;
  std::vector<double> tot;  // f * ctok + ntok
  // ctok / ctot: the carried mix (fixed within the slice)
  std::vector<double> cmix;
};

inline long long lkey(int d, int l) {
  return static_cast<long long>(d) * 100000000LL + l;
}

inline double D1(double a, double x) {  // lgam(a + x) - lgam(a)
  return x == 1 ? std::log(a) : lgam(a + x) - lgam(a);
}

struct Sampler {
  // settings
  int V = 0, max_depth = 8;
  double gamma0 = 3, lambda = 1, nu = 0.5, astop = 1, base = 50, beta = 0.03,
         tight = 300;
  double lam = 1, lb = 0.5, min_mass = 0.05, stop_carry = 1e300;
  std::vector<int> Ld;  // number of names at each depth (index d, 1-based)
  double bV = 0, lgbV = 0;

  std::vector<Obs> obs;
  // per observation: name id at depth 1..g (index d-1), -1 if rare
  std::vector<std::vector<int>> name;
  std::vector<int> at;  // node of each observation (-1: none)
  // anchored top-level group of each observation (-1: free)
  std::vector<int> top;
  // group -> its depth-1 node (-1: not open)
  std::vector<int> anchor_of;
  // group -> last slice with its observations
  std::vector<int> group_last;
  // sum over tokens of lgam(beta + x) - lgam(beta)
  std::vector<double> czsum;
  // the same with beta_f, a fresh node's smoothing
  std::vector<double> czsumF;
  // fresh node: smoothing base*beta/(carry+beta V); pseudo-counts
  // base*carry/(carry+beta V) * mix
  double beta_f = 0, pscale = 0;

  std::vector<Node> nodes;
  std::vector<Holders> holders;
  Uniform rng;
  int slice = 0;

  // scratch
  std::vector<int> order;  // nodes in DFS order (alive), root first
  std::vector<double> lpass, lab_pass, Lstop, Lnew;

  explicit Sampler(double mulberry_seed) : rng(mulberry_seed) {}

  double gam(int d) const { return gamma0 * std::pow(lambda, d - 1); }
  double mass(const Node& u) const { return u.s_c + u.s_n + u.p_c + u.p_n; }
  double stopnew(int d) const { return d >= max_depth ? 0.0 : std::log(nu); }

  void dfs() {
    order.clear();
    std::vector<int> st{0};
    while (!st.empty()) {
      int u = st.back();
      st.pop_back();
      order.push_back(u);
      const auto& k = nodes[u].kids;
      for (int q = static_cast<int>(k.size()) - 1; q >= 0; q--)
        st.push_back(k[q]);
    }
  }

  // log stop / descend at u (u not root)
  void urn(const Node& u, double& ls, double& ld) const {
    if (u.depth >= max_depth) {
      ls = 0;
      ld = R_NegInf;
      return;
    }
    const double k =
        u.s_c + u.p_c > stop_carry ? stop_carry / (u.s_c + u.p_c) : 1.0;
    const double s = k * u.s_c + u.s_n, p = k * u.p_c + u.p_n;
    ls = std::log((s + astop * nu) / (s + p + astop));
    ld = std::log((p + astop * (1 - nu)) / (s + p + astop));
  }
  double kids_mass(const Node& u) const {
    double M = 0;
    for (int c : u.kids) M += mass(nodes[c]);
    return M;
  }

  double lab_term(const Node& u, int d, int l) const {
    double c = 0, T = 0;
    auto a = u.clab.find(lkey(d, l));
    if (a != u.clab.end()) c += a->second;
    auto b = u.nlab.find(lkey(d, l));
    if (b != u.nlab.end()) c += b->second;
    auto e = u.clabT.find(d);
    if (e != u.clabT.end()) T += e->second;
    auto g = u.nlabT.find(d);
    if (g != u.nlabT.end()) T += g->second;
    return lam * std::log((c + lb) / (T + Ld[d] * lb));
  }
  // name levels from_d.. with empty counts
  double lab_new(int i, int from_d) const {
    double s = 0;
    const auto& nm = name[i];
    for (int d = from_d; d <= static_cast<int>(nm.size()); d++)
      if (nm[d - 1] >= 0) s -= lam * std::log(static_cast<double>(Ld[d]));
    return s;
  }
  // Name levels below the stopping node are not explained by any node on the
  // path: each scores as a draw from all names of its depth, as at a new node.
  // Stopping above where the name says costs that much.
  double lab_deep(int i, const Node& v) const {
    return lab_new(i, v.depth + 1);
  }

  // ---- scoring every candidate: stop at u, or open a new child of u --------
  // Fills Lstop/Lnew (full log scores, -inf where not allowed). Observation i
  // must be removed.
  void score_all(int i) {
    const int N = static_cast<int>(nodes.size());
    lpass.assign(N, R_NegInf);
    lab_pass.assign(N, 0.0);
    Lstop.assign(N, R_NegInf);
    Lnew.assign(N, R_NegInf);
    const Obs& o = obs[i];
    const auto& nm = name[i];
    const int g = static_cast<int>(nm.size());
    const double n = o.total;
    const int A = top.empty() || top[i] < 0 ? -1 : anchor_of[top[i]];
    // prior and names, top down
    lpass[0] = 0;
    for (int u : order) {
      const Node& U = nodes[u];
      double ls = R_NegInf, ld = 0;
      if (u != 0) {
        urn(U, ls, ld);
        Lstop[u] = lpass[u] + ls + lab_pass[u] + lab_deep(i, U);
      }
      if (U.depth < max_depth && ld > R_NegInf) {
        const double M = kids_mass(U), G = gam(U.depth + 1);
        const double lden = std::log(M + G);
        for (int c : U.kids) {
          lpass[c] = lpass[u] + ld + std::log(mass(nodes[c])) - lden;
          const int dc = U.depth + 1;
          lab_pass[c] = lab_pass[u] + (dc <= g && nm[dc - 1] >= 0
                                           ? lab_term(nodes[c], dc, nm[dc - 1])
                                           : 0.0);
        }
        Lnew[u] = lpass[u] + ld + std::log(G) - lden + stopnew(U.depth + 1) +
                  lab_pass[u] + lab_new(i, U.depth + 1);
        // anchored: the root step is fixed to the group's node
        if (u == 0 && A >= 0) {
          for (int c : U.kids) lpass[c] = c == A ? 0.0 : R_NegInf;
          Lnew[0] = R_NegInf;
        }
      }
    }
    // likelihood
    const double cz = czsum[i], czF = czsumF[i];
    const double lnew_den = lgam(base) - lgam(base + n);
    const double lroot_den = lgbV - lgam(bV + n);
    const double bfV = beta_f * V;
    for (int u : order) {
      const Node& U = nodes[u];
      if (u != 0)
        Lstop[u] += U.pseudo ? czF + lgam(U.T + bfV) - lgam(U.T + bfV + n)
                             : cz + lgam(U.T + bV) - lgam(U.T + bV + n);
      Lnew[u] += u == 0 ? cz + lroot_den : czF + lnew_den;
    }
    for (size_t q = 0; q < o.tok.size(); q++) {
      const int t = o.tok[q];
      const double x = o.val[q];
      const double ab = D1(beta, x), af = D1(beta_f, x);
      const Holders& H = holders[t];
      for (size_t h = 0; h < H.node.size(); h++) {
        const int u = H.node[h];
        const Node& U = nodes[u];
        if (!U.alive) continue;
        if (H.tot[h] > 0)
          Lstop[u] += U.pseudo ? D1(H.tot[h] + beta_f, x) - af
                               : D1(H.tot[h] + beta, x) - ab;
        if (H.cmix[h] > 0) Lnew[u] += D1(pscale * H.cmix[h] + beta_f, x) - af;
      }
    }
  }

  // ---- one candidate's score (stop at v), for split-merge ------------------
  // v may be an empty pinned child (= new).
  double score_one(int i, int v) {
    const Node& Vn = nodes[v];
    const Obs& o = obs[i];
    const auto& nm = name[i];
    const int g = static_cast<int>(nm.size());
    std::vector<int> path;
    for (int u = v; u != 0; u = nodes[u].parent) path.push_back(u);
    std::reverse(path.begin(), path.end());
    double s = 0;
    int prev = 0;
    for (size_t k = 0; k < path.size(); k++) {
      const int u = path[k];
      const Node& P = nodes[prev];
      if (prev != 0) {
        double ls, ld;
        urn(P, ls, ld);
        s += ld;
      }
      const double M = kids_mass(P), G = gam(P.depth + 1), m = mass(nodes[u]);
      s += (m > 0 ? std::log(m) : std::log(G)) - std::log(M + G);
      const int du = nodes[u].depth;
      if (du <= g && nm[du - 1] >= 0) s += lab_term(nodes[u], du, nm[du - 1]);
      prev = u;
    }
    if (mass(Vn) > 0) {
      double ls, ld;
      urn(Vn, ls, ld);
      s += ls;
    } else
      s += stopnew(Vn.depth);
    s += lab_deep(i, Vn);
    // likelihood at v: tot = f ctok + ntok
    const double b = Vn.pseudo ? beta_f : beta;
    double lik = (Vn.pseudo ? czsumF[i] : czsum[i]) + lgam(Vn.T + b * V) -
                 lgam(Vn.T + b * V + o.total);
    for (size_t q = 0; q < o.tok.size(); q++) {
      const int t = o.tok[q];
      auto it = Vn.hpos.find(t);
      if (it == Vn.hpos.end()) continue;
      const double T = holders[t].tot[it->second];
      if (T > 0) lik += D1(T + b, o.val[q]) - D1(b, o.val[q]);
    }
    return s + lik;
  }

  // ---- tree edits ----------------------------------------------------------
  void hold(int u, int t, double tot, double cmix) {
    Holders& H = holders[t];
    nodes[u].hpos[t] = static_cast<int>(H.node.size());
    H.node.push_back(u);
    H.tot.push_back(tot);
    H.cmix.push_back(cmix);
  }

  int new_child(int u) {
    Node c;
    c.parent = u;
    c.depth = nodes[u].depth + 1;
    c.born = slice;
    c.fresh = true;
    const int id = static_cast<int>(nodes.size());
    nodes.push_back(c);
    nodes[u].kids.push_back(id);
    Node& C = nodes[id];
    if (u != 0) {
      // pseudo-counts base * (u's carried mix); its carried mix is then u's
      const Node& U = nodes[u];
      for (const auto& kv : U.hpos) {
        const double cm = holders[kv.first].cmix[kv.second];
        if (cm > 0) {
          C.ctok[kv.first] = pscale * cm;
          hold(id, kv.first, pscale * cm, cm);
        }
      }
      C.ctot = pscale;
      C.T = pscale;
      C.pseudo = true;
    }
    C.f = 1;
    return id;
  }

  void kill(int u) {  // a fresh node with nothing in it
    Node& U = nodes[u];
    U.alive = false;
    U.died = slice;
    auto& k = nodes[U.parent].kids;
    k.erase(std::find(k.begin(), k.end(), u));
    std::unordered_map<int, double>().swap(U.ctok);
    std::unordered_map<int, double>().swap(U.ntok);
  }

  void add(int i, int v, double sign) {
    at[i] = sign > 0 ? v : -1;
    Node& Vn = nodes[v];
    Vn.s_n += sign;
    for (int u = Vn.parent; u != 0; u = nodes[u].parent) nodes[u].p_n += sign;
    const Obs& o = obs[i];
    for (size_t q = 0; q < o.tok.size(); q++) {
      const int t = o.tok[q];
      const double x = sign * o.val[q];
      Vn.ntok[t] += x;
      auto it = Vn.hpos.find(t);
      if (it == Vn.hpos.end())
        hold(v, t, x, 0.0);
      else
        holders[t].tot[it->second] += x;
    }
    Vn.ntot += sign * o.total;
    Vn.T += sign * o.total;
    const auto& nm = name[i];
    for (int d = 1; d <= static_cast<int>(nm.size()); d++) {
      if (nm[d - 1] < 0) continue;
      if (d > Vn.depth) break;
      int u = v;
      while (nodes[u].depth > d) u = nodes[u].parent;
      nodes[u].nlab[lkey(d, nm[d - 1])] += sign;
      nodes[u].nlabT[d] += sign;
    }
  }
  void remove(int i) {
    const int v = at[i];
    add(i, v, -1.0);
    Node& Vn = nodes[v];
    if (Vn.fresh && Vn.s_n < 0.5 && Vn.kids.empty() && !Vn.sm_pin &&
        !Vn.anchor) {
      kill(v);
      dfs();
    }
  }

  int draw(int i) {
    score_all(i);
    const int N = static_cast<int>(nodes.size());
    std::vector<double> lp;
    std::vector<int> who;
    lp.reserve(2 * order.size());
    who.reserve(2 * order.size());
    for (int u : order) {
      if (Lstop[u] > R_NegInf) {
        lp.push_back(Lstop[u]);
        who.push_back(u);
      }
      if (Lnew[u] > R_NegInf) {
        lp.push_back(Lnew[u]);
        who.push_back(N + u);
      }
    }
    const int k = sample_log(lp, static_cast<int>(lp.size()), rng);
    int v = who[k];
    if (v >= N) {
      v = new_child(v - N);
      dfs();
    }
    return v;
  }

  // items and tree only: names are left out of held-out scores
  double logsum_all(int i) {
    std::vector<int> keep;
    keep.swap(name[i]);
    score_all(i);
    keep.swap(name[i]);
    double mx = R_NegInf;
    for (int u : order) {
      mx = std::max(mx, Lstop[u]);
      mx = std::max(mx, Lnew[u]);
    }
    double s = 0;
    for (int u : order) {
      s += std::exp(Lstop[u] - mx) + std::exp(Lnew[u] - mx);
    }
    return mx + std::log(s);
  }

  // ---- slice boundaries ----------------------------------------------------
  void carry_in(bool first) {
    for (auto& H : holders) {
      H.node.clear();
      H.tot.clear();
      H.cmix.clear();
    }
    for (size_t u = 1; u < nodes.size(); u++) {
      Node& U = nodes[u];
      if (!U.alive) continue;
      U.fresh = false;
      U.pseudo = false;
      U.hpos.clear();
      U.ntok.clear();
      U.ntot = 0;
      U.nlab.clear();
      U.nlabT.clear();
      U.s_n = U.p_n = 0;
      U.f = U.ctot > 0 ? tight / U.ctot : 0;
      U.T = U.f * U.ctot;
      for (const auto& kv : U.ctok)
        hold(static_cast<int>(u), kv.first, U.f * kv.second,
             kv.second / U.ctot);
    }
    (void)first;
    dfs();
  }

  void carry_out(double delta) {
    for (size_t u = 1; u < nodes.size(); u++) {
      Node& U = nodes[u];
      if (!U.alive) continue;
      for (const auto& kv : U.ntok) U.ctok[kv.first] += kv.second;
      for (auto it = U.ctok.begin(); it != U.ctok.end();) {
        it->second *= delta;
        if (it->second < 1e-9)
          it = U.ctok.erase(it);
        else
          ++it;
      }
      U.ctot = delta * (U.ctot + U.ntot);
      U.s_c = delta * (U.s_c + U.s_n);
      U.p_c = delta * (U.p_c + U.p_n);
      for (const auto& kv : U.nlab) U.clab[kv.first] += kv.second;
      for (auto& kv : U.clab) kv.second *= delta;
      for (const auto& kv : U.nlabT) U.clabT[kv.first] += kv.second;
      for (auto& kv : U.clabT) kv.second *= delta;
    }
    // close nodes below min_mass, top down (a child's mass never exceeds its
    // parent's pass count)
    dfs();
    for (int u : order) {
      if (u == 0) continue;
      Node& U = nodes[u];
      if (!U.alive || U.s_c + U.p_c >= min_mass) continue;
      // its group still has observations to come
      if (U.anchor && anchor_open(u)) continue;
      close_subtree(u);
    }
    dfs();
  }
  bool anchor_open(int u) const {
    for (size_t g = 0; g < anchor_of.size(); g++)
      if (anchor_of[g] == u) return group_last[g] > slice;
    return false;
  }
  // open the depth-1 node of every group with observations in this slice
  void open_anchors(const std::vector<int>& sl, const std::vector<int>& held) {
    if (top.empty()) return;
    bool any = false;
    for (const auto* v : {&sl, &held})
      for (int i : *v) {
        const int g = top[i];
        if (g < 0) continue;
        const int a = anchor_of[g];
        if (a >= 0 && nodes[a].alive) continue;
        const int c = new_child(0);
        nodes[c].anchor = true;
        anchor_of[g] = c;
        any = true;
      }
    if (any) dfs();
  }
  void close_subtree(int u) {
    std::vector<int> st{u};
    std::vector<int> all;
    while (!st.empty()) {
      int x = st.back();
      st.pop_back();
      all.push_back(x);
      for (int c : nodes[x].kids) st.push_back(c);
    }
    auto& k = nodes[nodes[u].parent].kids;
    k.erase(std::find(k.begin(), k.end(), u));
    for (int x : all) {
      Node& X = nodes[x];
      X.alive = false;
      X.died = slice + 1;
      if (X.anchor)
        for (auto& a : anchor_of)
          if (a == x) a = -1;
      std::unordered_map<int, double>().swap(X.ctok);
      std::unordered_map<int, double>().swap(X.ntok);
      std::unordered_map<int, int>().swap(X.hpos);
      std::unordered_map<long long, double>().swap(X.clab);
      std::unordered_map<long long, double>().swap(X.nlab);
    }
  }

  // ---- split down / merge up -----------------------------------------------
  // Sum of sequential predictive scores of S, added in order with assignment z
  // (each a node).
  double seq_joint(const std::vector<int>& S, const std::vector<int>& z) {
    double s = 0;
    for (size_t k = 0; k < S.size(); k++) {
      s += score_one(S[k], z[k]);
      add(S[k], z[k], 1.0);
    }
    for (size_t k = 0; k < S.size(); k++) add(S[k], z[k], -1.0);
    return s;
  }
  // One restricted Gibbs scan of S between u and c (anchors fixed). Starts from
  // z with all of S added. If `force` is given, computes the probability of
  // reaching it instead of sampling. Returns log q.
  double scan(const std::vector<int>& S, std::vector<int>& z, int u, int c,
              int ai, int aj, const std::vector<int>* force) {
    double lq = 0;
    for (size_t k = 0; k < S.size(); k++) {
      const int i = S[k];
      if (i == ai || i == aj) continue;
      add(i, z[k], -1.0);
      const double a = score_one(i, u), b = score_one(i, c);
      const double mx = std::max(a, b);
      const double pa =
          std::exp(a - mx) / (std::exp(a - mx) + std::exp(b - mx));
      int pick;
      if (force)
        pick = (*force)[k];
      else
        pick = rng() < pa ? u : c;
      lq += std::log(pick == u ? pa : 1 - pa);
      z[k] = pick;
      add(i, z[k], 1.0);
    }
    return lq;
  }

  int sm_tried[2] = {0, 0}, sm_taken[2] = {0, 0};

  void split_merge(const std::vector<int>& sl, int scans) {
    const int n = static_cast<int>(sl.size());
    if (n < 2) return;
    const int i = sl[static_cast<int>(rng() * n)];
    if (at[i] <= 0) return;
    // j is drawn from i's pool: the slice's observations at i's node or at a
    // fresh, childless child of it. The pool is the same before and after a
    // split or a merge of that child, so the pair is drawn with the same
    // probability in both directions.
    std::vector<int> pool;
    for (int k : sl) {
      if (k == i || at[k] <= 0) continue;
      const Node& K = nodes[at[k]];
      if (at[k] == at[i] || (K.parent == at[i] && K.fresh && K.kids.empty()))
        pool.push_back(k);
    }
    if (pool.empty()) return;
    // a draw kept so that fits stay identical to those made before split_far
    // was removed
    rng();
    const int j = pool[static_cast<int>(rng() * pool.size())];
    const int u = at[i], w = at[j];
    if (u <= 0 || w <= 0) return;
    const bool split = (u == w) && nodes[u].depth < max_depth;
    const bool merge = !split && nodes[w].parent == u && nodes[w].fresh &&
                       nodes[w].kids.empty();
    if (!split && !merge) return;
    sm_tried[split ? 0 : 1]++;

    std::vector<int> S;
    for (int k : sl)
      if (at[k] == u || at[k] == w) S.push_back(k);
    std::vector<int> z0(S.size());
    for (size_t k = 0; k < S.size(); k++) z0[k] = at[S[k]];

    // take S out, keep u (and w) open
    nodes[u].sm_pin++;
    if (merge) nodes[w].sm_pin++;
    for (int k : S) add(k, at[k], -1.0);
    const int c = split ? new_child(u) : w;
    nodes[c].sm_pin++;
    dfs();

    std::vector<int> zm(S.size(), u);  // merged state
    // launch: anchors fixed, others random, then restricted scans
    std::vector<int> z(S.size());
    // launch from the items that tell the anchors apart: those j has and i
    // lacks, and the reverse
    {
      std::unordered_map<int, int> side;  // token -> +1 (only j), -1 (only i)
      for (int t : obs[j].tok) side[t] = 1;
      for (int t : obs[i].tok) {
        auto it = side.find(t);
        if (it == side.end())
          side[t] = -1;
        else
          it->second = 0;
      }
      int nd = 0;
      {
        const auto &ni = name[i], &nj = name[j];
        const int m = static_cast<int>(std::min(ni.size(), nj.size()));
        for (int d = 1; d <= m; d++)
          if (ni[d - 1] >= 0 && nj[d - 1] >= 0 && ni[d - 1] != nj[d - 1]) {
            nd = d;
            break;
          }
      }
      for (size_t k = 0; k < S.size(); k++) {
        if (S[k] == i) {
          z[k] = u;
          continue;
        }
        if (S[k] == j) {
          z[k] = c;
          continue;
        }
        int score = 0;
        // the anchors' names differ: follow the name at the first level where
        // they part
        if (nd > 0) {
          const auto& nk = name[S[k]];
          if (static_cast<int>(nk.size()) >= nd && nk[nd - 1] >= 0) {
            if (nk[nd - 1] == name[j][nd - 1])
              score = 1;
            else if (nk[nd - 1] == name[i][nd - 1])
              score = -1;
          }
        }
        if (score == 0)
          for (int t : obs[S[k]].tok) {
            auto it = side.find(t);
            if (it != side.end()) score += it->second;
          }
        z[k] = score > 0 ? c : score < 0 ? u : (rng() < 0.5 ? u : c);
      }
    }
    for (size_t k = 0; k < S.size(); k++) add(S[k], z[k], 1.0);
    for (int r = 0; r < scans; r++) scan(S, z, u, c, i, j, nullptr);
    double lq;
    std::vector<int> zs;
    if (split) {
      lq = scan(S, z, u, c, i, j, nullptr);
      zs = z;
    } else {
      lq = scan(S, z, u, c, i, j, &z0);
      zs = z0;
    }
    for (size_t k = 0; k < S.size(); k++) add(S[k], z[k], -1.0);

    const double ls = seq_joint(S, zs), lm = seq_joint(S, zm);
    const double la = split ? (ls - lm - lq) : (lm - ls + lq);
    const bool accept = std::log(rng()) < la;
    const std::vector<int>& fin = accept ? (split ? zs : zm) : z0;
    for (size_t k = 0; k < S.size(); k++) add(S[k], fin[k], 1.0);
    nodes[u].sm_pin--;
    nodes[c].sm_pin--;
    if (merge) nodes[w].sm_pin--;
    if (accept) sm_taken[split ? 0 : 1]++;
    if (nodes[c].fresh && nodes[c].s_n < 0.5 && nodes[c].kids.empty()) kill(c);
    dfs();
  }
};

}  // namespace

// [[Rcpp::export]]
List dp_ncrp_cpp(IntegerVector row_obs, CharacterVector row_key,
                 NumericVector row_x, int n, IntegerVector name_ptr,
                 IntegerVector name_idx, IntegerVector Ld_in,
                 IntegerVector top_in, NumericVector day, LogicalVector held_in,
                 double t0, double slice_days, double half_life, double tight,
                 double gamma, double lambda, double nu, double stop_strength,
                 double base, double stop_carry, double beta,
                 double label_weight, double label_beta, int max_depth,
                 double min_mass, int sweeps, int stop_after, int split_merge,
                 int sm_scans, double mulberry_seed) {
  Sampler S(mulberry_seed);
  int V = 0;
  S.obs = tokenise(row_obs, row_key, row_x, n, V);
  S.V = V;
  S.max_depth = max_depth;
  S.gamma0 = gamma;
  S.lambda = lambda;
  S.nu = nu;
  S.astop = stop_strength;
  S.stop_carry = stop_carry > 0 ? stop_carry : 1e300;
  S.base = base;
  S.beta = beta;
  S.tight = tight;
  S.lam = label_weight;
  S.lb = label_beta;
  S.min_mass = min_mass;
  S.bV = beta * V;
  S.lgbV = lgam(S.bV);
  S.Ld.assign(Ld_in.size() + 2, 1);
  for (int d = 0; d < Ld_in.size(); d++) S.Ld[d + 1] = std::max(1, Ld_in[d]);
  S.name.resize(n);
  for (int i = 0; i < n; i++)
    for (int k = name_ptr[i]; k < name_ptr[i + 1]; k++)
      S.name[i].push_back(name_idx[k]);
  S.at.assign(n, -1);
  S.beta_f = base * beta / (tight + beta * V);
  S.pscale = base * tight / (tight + beta * V);
  S.czsum.assign(n, 0.0);
  S.czsumF.assign(n, 0.0);
  for (int i = 0; i < n; i++) {
    double s = 0, sf = 0;
    for (double x : S.obs[i].val) {
      s += D1(beta, x);
      sf += D1(S.beta_f, x);
    }
    S.czsum[i] = s;
    S.czsumF[i] = sf;
  }
  S.holders.resize(V);
  S.nodes.emplace_back();  // root
  S.nodes[0].fresh = false;

  const bool any_held = held_in.size() == n;
  std::vector<int> sl_of(n);
  int n_slices = 0;
  for (int i = 0; i < n; i++) {
    sl_of[i] = static_cast<int>(std::floor((day[i] - t0) / slice_days));
    n_slices = std::max(n_slices, sl_of[i] + 1);
  }
  std::vector<std::vector<int>> by_slice(n_slices), held_slice(n_slices);
  for (int i = 0; i < n; i++)
    (any_held && held_in[i] ? held_slice : by_slice)[sl_of[i]].push_back(i);
  if (top_in.size() == n) {
    S.top.assign(top_in.begin(), top_in.end());
    int G = 0;
    for (int g : S.top) G = std::max(G, g + 1);
    S.anchor_of.assign(G, -1);
    S.group_last.assign(G, -1);
    for (int i = 0; i < n; i++)
      if (S.top[i] >= 0)
        S.group_last[S.top[i]] = std::max(S.group_last[S.top[i]], sl_of[i]);
  }
  const double delta = std::pow(0.5, slice_days / half_life);
  NumericVector ahead(n, NA_REAL), within(n, NA_REAL);
  IntegerVector z(n, -1), slice_n(n_slices), slice_nodes(n_slices);
  std::vector<int> st_node, st_slice;
  std::vector<double> st_n;

  for (int t = 0; t < n_slices; t++) {
    S.slice = t;
    S.carry_in(t == 0);
    S.open_anchors(by_slice[t], held_slice[t]);
    for (int i : held_slice[t]) ahead[i] = S.logsum_all(i);
    const auto& sl = by_slice[t];
    for (int i : sl) {
      int v = S.draw(i);
      S.add(i, v, 1.0);
    }
    int quiet = 0;
    for (int sw = 0; sw < sweeps; sw++) {
      int moved = 0;
      for (int i : sl) {
        const int old = S.at[i];
        S.remove(i);
        const int v = S.draw(i);
        S.add(i, v, 1.0);
        if (v != old) moved++;
      }
      for (int m = 0; m < split_merge; m++) S.split_merge(sl, sm_scans);
      if (moved == 0) {
        if (++quiet >= stop_after && stop_after > 0) break;
      } else
        quiet = 0;
    }
    for (int i : held_slice[t]) within[i] = S.logsum_all(i);
    for (int i : sl) z[i] = S.at[i];
    slice_n[t] = static_cast<int>(sl.size());
    int live = 0;
    for (int u : S.order)
      if (u != 0) {
        live++;
        if (S.nodes[u].s_n > 0.5) {
          st_node.push_back(u);
          st_slice.push_back(t);
          st_n.push_back(S.nodes[u].s_n);
        }
      }
    slice_nodes[t] = live;
    S.carry_out(delta);
    Rcpp::checkUserInterrupt();
  }

  const int N = static_cast<int>(S.nodes.size());
  IntegerVector parent(N), depth(N), born(N), died(N);
  for (int u = 0; u < N; u++) {
    parent[u] = S.nodes[u].parent;
    depth[u] = S.nodes[u].depth;
    born[u] = S.nodes[u].born;
    died[u] = S.nodes[u].died;
  }
  return List::create(
      _["z"] = z, _["slice"] = wrap(sl_of), _["ahead"] = ahead,
      _["within"] = within, _["parent"] = parent, _["depth"] = depth,
      _["born"] = born, _["died"] = died, _["slice_n"] = slice_n,
      _["slice_nodes"] = slice_nodes, _["st_node"] = wrap(st_node),
      _["st_slice"] = wrap(st_slice), _["st_n"] = wrap(st_n),
      _["sm_tried"] = IntegerVector::create(S.sm_tried[0], S.sm_tried[1]),
      _["sm_taken"] = IntegerVector::create(S.sm_taken[0], S.sm_taken[1]),
      _["V"] = V, _["delta"] = delta);
}
