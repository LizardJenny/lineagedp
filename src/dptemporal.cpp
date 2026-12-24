// Gibbs sampler for the temporal Dirichlet process mixture.
//
// This is a port of the JavaScript implementation used for the paper
// (dptemporal.js, plus the tokeniser, random number generator and lgamma of
// dpcluster.js). The port is deliberately literal: same lgamma, same order of
// summation and, with rng = "mulberry32", same generator, so that a given seed
// then gives exactly the lineages the JavaScript gives. Keep it that way when
// editing. Reordering a sum changes the last bits of a log probability, which
// is enough to change a draw. The JavaScript option `rho` (the decayed carried
// counts themselves, added on top of the rescaled mix) is off in the paper and
// in lineage_fit(); lineage_baseline(method = "rcrp") turns it on with tight =
// 0, the plain recurrent CRP. At rho = 0 every sum below is exactly what it was
// before rho was ported. `base_strength` is off for lineage_fit() and on for
// lineage_variants() (the JavaScript's rcrpBuilds), which runs this same
// sampler inside each lineage. Split-merge moves are on for lineage_variants()
// and an option of lineage_fit() (off by default), with the split guard of the
// JavaScript's guarded split-merge sampler.
//
// Vocabulary used below:
//   observation  one dated set of counted items (a decklist, a bill, a malware
//                sample)
//   token        a (part, item) pair; the model's "words"
//   slice        a window of slice_days days; observations are fitted one
//                slice at a time
//   carried mix  a cluster's decayed token counts from earlier slices, used as
//                its prior in the next slice
//
// Likelihood. Within a slice, cluster k's token counts are
// Dirichlet-multinomial with smoothing beta. The counts the likelihood reads
// (`tot`) are the carried mix rescaled to a fixed total `tight` (the "carry"),
// plus the weighted counts of the observations currently assigned to k in this
// slice. Rescaling to a fixed total rather than letting the mass decay is what
// keeps a lineage's identity from washing out.
//
// Speed. The obvious way to score observation i against K clusters costs K x
// (tokens of i) lgamma calls. Most clusters hold none of most of i's tokens,
// and for those the term is the same for every cluster: lgamma(beta + x) -
// lgamma(beta). So:
//   (1) that "absent" term is precomputed once per token of each observation
//       (czero, czsum);
//   (2) each cluster caches lgamma(tot + beta) per token (lgt);
//   (3) a score starts every cluster at czsum and corrects only the (cluster,
//       token) pairs where the cluster actually holds the token.
// To make (3) read memory in order, the held counts are also kept per token
// (Holders), mirroring the per-cluster arrays. The corrections are added in the
// same order as the JavaScript adds its terms.
//
// Base measure (base_strength S0 > 0). A new cluster's prior is Dirichlet(S0 x
// m + beta) rather than a flat Dirichlet(beta), where m is the pooled token mix
// of the previous slice's observations (slice 0 uses its own). Tokens everyone
// holds then cost a new cluster little, so only what sets it apart counts.
//
// Split-merge (Jain and Neal 2004). After each sweep, `split_merge` proposals
// that move many observations of the slice at once: split a cluster in two,
// merge a cluster opened this slice into another, or reshuffle two clusters'
// observations between them. Single-observation moves rarely open a cluster
// that a third of a lineage switches to at once; these can.
//
// Split guard (the JavaScript's smGuard, Paper 1, 10 Dec 2026; off unless
// `guard`). A split is accepted only if its two parts are different decks by
// build promotion's signature test: each part has guard_sig or more signature
// items held by guard_hi or more of its observations and by at most guard_lo of
// the other's. An observation's signature items are given by (sig_obs,
// sig_item), distinct per observation (in a card game, the non-land main-deck
// cards). A split that fails would be two builds of one lineage, which is the
// variants' job, not a new lineage. The guard draws no random number.

#include "common.h"

#include <algorithm>
#include <climits>
#include <chrono>
#include <thread>
#include <unordered_map>

namespace {

// One cluster (one lineage). "carry_" fields hold what was carried in from
// earlier slices (already decayed); "now_" fields hold the observations
// assigned to it in the current slice.
struct Cluster {
  // carried number of observations, decayed by delta each slice
  double mass = 0;
  // observations assigned in this slice (summed weights, with observation
  // weights)
  double n_now = 0;
  // observations assigned in this slice, counted (kept with observation weights
  // only)
  int members = 0;

  double carry_total = 0;  // total of carry_tok
  double now_total = 0;    // total of now_tok
  double lik_total = 0;    // total of tot: what the likelihood sees

  double carry_lab_total = 0;
  double now_lab_total = 0;

  // closed once its carried mass falls below min_mass; never reopened
  bool open = true;
  // slices in a row, up to the last one fitted, in which it had no
  // observation (its carried mix is weakened by dormant_half_life)
  int silent = 0;
  // the cluster it was split from by an accepted split-merge split this slice
  // (-1: none)
  int split_from = -1;

  // Revival (revive > 0; 15 Dec 2026, reworked 18 Dec 2026). Observations it
  // has had in all, weighted (n_seen, its share of the revival weight) and
  // counted (n_obs, against revive_min_obs), the extra CRP weight it gets this
  // slice as a pooled lineage that may come back (0 unless revival is on),
  // whether it is in the revival pool (past the point where it would have been
  // closed, with its carried mix frozen and its label memory scaled by
  // revive_label_weight), and the dormant fading of its carry, frozen when it
  // went into the pool.
  double n_seen = 0;
  double n_obs = 0;
  double lift = 0;
  bool pooled = false;
  double fade = 1;
  // Its slot among the frozen pooled lineages taken out of the Holders, or -1
  // when it is in them, and while out, the tokens it carries (see "the frozen
  // revival pool").
  int frozen = -1;
  std::vector<int> support;

  // Token arrays, either dense (one entry per vocabulary token) or sparse (see
  // below).
  // token counts, carried and this slice
  std::vector<double> carry_tok, now_tok;
  // rescaled carried counts + this slice's counts
  std::vector<double> tot;
  std::vector<double> lgt;  // cache of lgam(tot + beta)
  // label counts, carried and this slice
  std::vector<double> carry_lab, now_lab;
  // this cluster's place in each token's Holders (-1: holds none of it)
  std::vector<int> pos;

  // Memory (10 Dec 2026). Dense arrays cost about 36 bytes per vocabulary token
  // per cluster, and a slice can open thousands of clusters (the first slice
  // starts with one per unlabelled observation), which ran to gigabytes with a
  // vocabulary in the tens of thousands. A cluster opened in this slice
  // therefore starts sparse: only the tokens it has touched are stored (sums
  // over them are taken in token order), and every other token reads as it
  // would in a dense array (counts 0, lgt lgam(beta), pos -1). Its carried
  // counts are all zero, and tot equals now_tok (both start at 0 and take the
  // same additions), so one value serves for both. At the end of its slice a
  // cluster that stays open is made dense. Values, and the order sums are taken
  // in, are the same as with dense arrays, so fits are bit for bit the same.
  struct Tok {
    double tot;
    double lgt;
    int pos;
  };
  bool sparse = false;
  std::unordered_map<int, Tok> sp;
  double lgb = 0;  // lgam(beta)

  Cluster(int V, int L, double lgam_beta, bool dense)
      : carry_lab(std::max(1, L), 0.0),
        now_lab(std::max(1, L), 0.0),
        sparse(!dense),
        lgb(lgam_beta) {
    if (dense) {
      carry_tok.assign(V, 0.0);
      now_tok.assign(V, 0.0);
      tot.assign(V, 0.0);
      lgt.assign(V, lgam_beta);
      pos.assign(V, -1);
    }
  }

  // Sparse entry for token v, or null if untouched.
  const Tok* find(int v) const {
    auto it = sp.find(v);
    return it == sp.end() ? nullptr : &it->second;
  }
  double T(int v) const {
    if (!sparse) return tot[v];
    auto it = sp.find(v);
    return it == sp.end() ? 0.0 : it->second.tot;
  }
  double G(int v) const {
    if (!sparse) return lgt[v];
    auto it = sp.find(v);
    return it == sp.end() ? lgb : it->second.lgt;
  }
  int P(int v) const {
    if (!sparse) return pos[v];
    auto it = sp.find(v);
    return it == sp.end() ? -1 : it->second.pos;
  }
  void setP(int v, int p) {
    if (!sparse) {
      pos[v] = p;
      return;
    }
    // only called for a token the cluster holds or has just touched
    sp.find(v)->second.pos = p;
  }
  void make_dense(int V) {
    if (!sparse) return;
    carry_tok.assign(V, 0.0);
    now_tok.assign(V, 0.0);
    tot.assign(V, 0.0);
    lgt.assign(V, lgb);
    pos.assign(V, -1);
    for (const auto& kv : sp) {
      now_tok[kv.first] = kv.second.tot;
      tot[kv.first] = kv.second.tot;
      lgt[kv.first] = kv.second.lgt;
      pos[kv.first] = kv.second.pos;
    }
    std::unordered_map<int, Tok>().swap(sp);
    sparse = false;
  }
  void free_tokens() {
    std::vector<double>().swap(carry_tok);
    std::vector<double>().swap(now_tok);
    std::vector<double>().swap(tot);
    std::vector<double>().swap(lgt);
    std::vector<int>().swap(pos);
    std::unordered_map<int, Tok>().swap(sp);
  }
  // A closed cluster's label counts are never read again. Without this, every
  // cluster ever opened (one per unlabelled observation of the first slice,
  // plus each new cluster a draw opens) kept 2 x L doubles to the end.
  void free_labels() {
    std::vector<double>().swap(carry_lab);
    std::vector<double>().swap(now_lab);
  }

  // log(n_now + mass) and lgam(lik_total + Vb), cached against the argument
  // they were computed at, so a value is reused only when the argument is the
  // same double (draw scores every live cluster for every observation, and most
  // clusters don't change between two draws).
  double lw_at = R_NaN, lw = 0, ll_at = R_NaN, ll = 0;
  // CRP weight: observations now, carried size and the revival lift. With
  // revival off the lift is 0, and adding 0.0 leaves every sum as it was.
  double weight() const { return n_now + mass + lift; }
  double log_w() {
    const double w = weight();
    if (w != lw_at) {
      lw_at = w;
      lw = std::log(w);
    }
    return lw;
  }
  double lgam_lik(double Vb) {
    const double x = lik_total + Vb;
    if (x != ll_at) {
      ll_at = x;
      ll = lgam(x);
    }
    return ll;
  }

  // Opened in this slice: nothing carried in.
  bool fresh() const { return mass == 0 && carry_total == 0; }
};

// For one token: the clusters that hold some of it, with their tot and
// lgam(tot + beta). A transposed copy of the per-cluster arrays, kept in step
// by `sync` below.
struct Holders {
  std::vector<int> k;
  std::vector<double> tot, lgt;
};

}  // namespace

// [[Rcpp::export]]
List dp_temporal_cpp(
    IntegerVector row_obs, CharacterVector row_key, NumericVector row_x,
    int n_in, IntegerVector y, int L, NumericVector day, LogicalVector held_in,
    NumericVector flux_day, double alpha, double beta, double label_beta,
    double label_weight, double slice_days, double half_life, double tight,
    double flux_tight, double flux_days, double min_mass, int sweeps,
    double mulberry_seed, double base_strength, int split_merge, int sm_scans,
    double sm_near, int stop_after, double t0_in, int merge = 0,
    int merge_window = 3, int merge_min_weeks = 2, int merge_min_lists = 3,
    double merge_cos = 0.8, double merge_margin = 0,
    double merge_evidence = 0.5, double merge_names = NA_REAL,
    int merge_names_min_lists = 10, IntegerVector sig_obs = IntegerVector(),
    IntegerVector sig_item = IntegerVector(), int guard = 0, int guard_sig = 5,
    double guard_hi = 0.75, double guard_lo = 0.15, int group_start = 1,
    IntegerVector lab_ptr = IntegerVector(),
    IntegerVector lab_idx = IntegerVector(),
    NumericVector acc_p = NumericVector(), double acc_c_in = 0,
    double acc_half = 0, double acc_day = NA_REAL, double rho = 0,
    double flux_detect = 0, NumericVector flux_logodds = NumericVector(),
    double flux_temper = 1, int carry_asked = 0, int verbose = 0,
    IntegerVector pool_ptr = IntegerVector(),
    IntegerVector pool_idx = IntegerVector(), double pool_mass = NA_REAL,
    int greedy = 0, SEXP resume_in = R_NilValue, int keep_state = 0,
    int forward = 0, IntegerVector lab_from = IntegerVector(),
    NumericVector obs_w = NumericVector(),
    SEXP quiet = R_NilValue) {
  // Settings for quiet lineages, in one named list because .Call() takes at
  // most 65 arguments: dormant_half_life (absent or 0: off), and for revival
  // revive (absent or 0: off), revive_days, revive_max_days, revive_min_obs and
  // revive_label_weight. A setting not in the list takes its default.
  List q = Rf_isNull(quiet) ? List() : List(quiet);
  auto setting = [&](const char* name, double dflt) {
    return q.containsElementNamed(name) ? Rcpp::as<double>(q[name]) : dflt;
  };
  const double dormant_half_life = setting("dormant_half_life", 0);
  const double revive = setting("revive", 0);
  const double revive_days = setting("revive_days", 84);
  const double revive_max_days =
      setting("revive_max_days", 8 * revive_days);
  const double revive_min_obs = setting("revive_min_obs", 5);
  const double revive_label_weight = setting("revive_label_weight", 0.5);
  // ---- Resume (lineage_update(); 13 Dec 2026) -------------------------------
  // `resume` is the state a fit ended with (its `state` below, as kept by
  // keep_state): the vocabulary, the generator, the clusters still open with
  // their carried counts, and, with merges, the observations of the last slices
  // that the merge window still reads ("ghosts"). The fit then starts at slice
  // `start` from that state instead of at slice 0 from nothing, and fits only
  // the observations given (all in slice `start` or later). Every number of the
  // state is restored exactly, so when the new observations bring no new token
  // and no new label, the slices fitted here are bit for bit those a fit of all
  // the observations at once would give. Without `resume` nothing here runs and
  // fits are as before.
  const List resume = Rf_isNull(resume_in) ? List() : List(resume_in);
  const bool resuming = resume.size() > 0;
  CharacterVector seed_vocab =
      resuming ? as<CharacterVector>(resume["vocab"]) : CharacterVector();
  const int start_slice = resuming ? as<int>(resume["start"]) : 0;

  // ---- Tokenise ------------------------------------------------------------
  int V = 0;
  std::vector<std::string> vocab_keys;
  std::vector<Obs> obs = tokenise(row_obs, row_key, row_x, n_in, V,
                                  resuming ? &seed_vocab : nullptr,
                                  keep_state ? &vocab_keys : nullptr);

  // Ghosts: observations of earlier slices, never fitted here, that merge_step
  // reads. They follow the observations given, with their tokens (ids of the
  // saved vocabulary), names, slice and cluster.
  IntegerVector g_slice, g_z, g_tok_ptr, g_tok, g_lab_ptr, g_lab;
  NumericVector g_val;
  if (resuming && resume.containsElementNamed("ghost_slice")) {
    g_slice = resume["ghost_slice"];
    g_z = resume["ghost_z"];
    g_tok_ptr = resume["ghost_tok_ptr"];
    g_tok = resume["ghost_tok"];
    g_val = resume["ghost_val"];
    g_lab_ptr = resume["ghost_lab_ptr"];
    g_lab = resume["ghost_lab"];
  }
  const int n_ghost = static_cast<int>(g_slice.size());
  const int n = n_in + n_ghost;
  obs.resize(n);
  for (int g = 0; g < n_ghost; g++) {
    Obs& o = obs[n_in + g];
    for (int e = g_tok_ptr[g]; e < g_tok_ptr[g + 1]; e++) {
      o.tok.push_back(g_tok[e]);
      o.val.push_back(g_val[e]);
    }
    o.total = 0;
    for (double v : o.val) o.total += v;
  }

  // Observation weights (survey weights; 14 Dec 2026): observation i counts as
  // w[i] observations in its cluster's size, and (through row_x, already scaled
  // in R) in its item counts. Ghosts take theirs from the state (1 if the fit
  // they come from had none). Without obs_w every observation counts 1 and
  // every sum below is the one it was before weights, bit for bit. Labels are
  // not weighted.
  const bool weighted = obs_w.size() > 0;
  if (weighted && obs_w.size() != n_in)
    Rcpp::stop("obs_w must have one entry per observation");
  std::vector<double> w(weighted ? n : 0, 1.0);
  if (weighted) {
    for (int i = 0; i < n_in; i++) w[i] = obs_w[i];
    if (resuming && resume.containsElementNamed("ghost_w")) {
      NumericVector g_w = resume["ghost_w"];
      for (int g = 0; g < n_ghost; g++) w[n_in + g] = g_w[g];
    }
  }

  const double b = beta;
  // Dormant lineages (15 Dec 2026). A lineage's carried mix is rescaled to the
  // carry however long it has gone without observations, so a lineage that
  // changed while silent comes back to a prior that still holds its old mix
  // at full strength, and its changed observations open a new lineage. With a
  // finite dormant_half_life, the carry of a lineage silent for s slices is
  // multiplied by 0.5^(s * slice_days / dormant_half_life); a lineage with
  // observations in the last slice keeps the full carry. Inf (fit_temporal()'s
  // default, so lineage_baseline()'s; lineage_fit()'s is 14 days) and 0
  // (lineage_variants(), which does not pass it) leave every sum as it was.
  const bool dormant_on =
      std::isfinite(dormant_half_life) && dormant_half_life > 0;
  // A lineage in the revival pool keeps the faded carry it had when it went
  // in (c.fade): it neither snaps back to the full carry nor fades further, so
  // its frozen scores stay valid from slice to slice.
  auto dormant = [&](const Cluster& c) {
    if (c.pooled) return c.fade;
    return c.silent > 0
               ? std::pow(0.5, c.silent * slice_days / dormant_half_life)
               : 1.0;
  };
  // Vb, the Dirichlet's total smoothing, and Lt, the labels in use. With
  // `forward` (lineage_fit()'s default, smoothing = "forward"; 14 Dec 2026)
  // both count only what has been seen by the slice being fitted: Vb is beta x
  // the tokens of the observations of this slice and earlier ones, and Lt the
  // labels whose running count has reached min_label (lab_from, by label, is
  // the slice that happens in; labels are numbered in that order, so the labels
  // in use are always 0 .. Lt - 1). No slice then depends on later data, which
  // is what lets lineage_update() continue a fit exactly. Without it (smoothing
  // = "all", the paper's JavaScript) they are fixed at the whole data's V x
  // beta and L, and fits are bit for bit as before.
  double Vb = V * b;
  int Lt = L;
  // Threads for the split-merge nearest-neighbour table:
  // options(lineagedp.threads = ), default 1. Read here, on R's thread; the
  // worker threads never touch R.
  int n_threads = 1;
  {
    SEXP opt = Rf_GetOption1(Rf_install("lineagedp.threads"));
    if (opt != R_NilValue && Rf_length(opt) == 1 &&
        (Rf_isReal(opt) || Rf_isInteger(opt))) {
      const double v = Rf_asReal(opt);
      if (R_FINITE(v) && v >= 1)
        n_threads = static_cast<int>(std::min(v, 256.0));
    }
  }
  const double lb = label_beta;
  const double lam = label_weight;
  // per-slice decay of carried mass
  const double delta = std::pow(0.5, slice_days / half_life);
  const double lgam_b = lgam(b);
  Uniform rng(mulberry_seed);

  // czero[i][j]: the term for token j of observation i in a cluster that holds
  // none of it.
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

  // The base measure, S0 x the pooled mix of the previous slice (see the top).
  // Empty when it is off.
  const double S0 = base_strength;
  const bool use_base = S0 > 0;
  std::vector<double> base(use_base ? V : 0, 0.0);

  // Log marginal likelihood of observation i alone in a new cluster. Depends on
  // the slice's base measure, so it is set slice by slice.
  std::vector<double> new_ll(n);
  auto set_new_ll = [&](int i) {
    const Obs& o = obs[i];
    double s = lgam(S0 + Vb) - lgam(S0 + o.total + Vb);
    if (use_base) {
      for (size_t j = 0; j < o.tok.size(); j++) {
        const double q = b + base[o.tok[j]];
        s += lgam(q + o.val[j]) - lgam(q);
      }
    } else {
      for (size_t j = 0; j < o.tok.size(); j++)
        s += lgam(b + o.val[j]) - lgam_b;
    }
    new_ll[i] = s;
  };

  // A new cluster has no label counts, so every label is equally likely under
  // it.

  // Each observation's names (a bag of distinct label indices). Without lab_ptr
  // every observation has its one label y[i], or none. y[i] is the first name
  // of the bag: it decides the label-guided start only. Every name in the bag
  // is a further noisy observation of the cluster: they are scored one after
  // another (each sees the ones before it), so a bag of one is exactly the
  // single-label model.
  std::vector<std::vector<int>> bag(n);
  if (lab_ptr.size() == n_in + 1) {
    for (int i = 0; i < n_in; i++)
      for (int e = lab_ptr[i]; e < lab_ptr[i + 1]; e++)
        bag[i].push_back(lab_idx[e]);
  } else {
    for (int i = 0; i < n_in; i++)
      if (y[i] >= 0) bag[i].push_back(y[i]);
  }
  for (int g = 0; g < n_ghost; g++)
    for (int e = g_lab_ptr[g]; e < g_lab_ptr[g + 1]; e++)
      bag[n_in + g].push_back(g_lab[e]);
  // Log predictive of observation i's names under a cluster with label counts
  // cl (and total tot). Speed (bit for bit): log(num / den) is looked up by its
  // two arguments (LogRatioTable), as few clusters' label counts change between
  // two draws.
  LogRatioTable log_ratio;
  auto lab_pred = [&](int i, const std::vector<double>& carry,
                      const std::vector<double>& now, double tot) {
    double s = 0;
    const std::vector<int>& B = bag[i];
    for (size_t j = 0; j < B.size(); j++) {
      const double num = carry[B[j]] + now[B[j]] + lb;
      const double den = tot + Lt * lb;
      s += log_ratio.get(num, j ? den + j : den);
    }
    return s;
  };
  // The same under a new cluster: log(1 / L) for the first name, then lb / (L
  // lb + j), with L the labels in use in the observation's slice (set below,
  // once the slices are known).
  std::vector<double> bag_new(n, 0.0);
  auto set_bag_new = [&](int i, int Li) {
    const double lab_new = Li ? std::log(1.0 / Li) : 0;
    bag_new[i] = 0;
    for (size_t j = 0; j < bag[i].size(); j++)
      bag_new[i] += j ? std::log(lb / (Li * lb + j)) : lab_new;
  };
  for (int i = 0; i < n; i++) set_bag_new(i, L);

  // ---- Label-accuracy prior ------------------------------------------------
  // Off unless acc_p is given; see the top of lineage_fit's Labels section.
  //
  // Each cluster has a latent "own" name o, uniform over the L names. Given o,
  // its name mix is Dirichlet(c x pi_o), where pi_o puts p_o on o and (1 - p_o)
  // / (L - 1) on every other name: names are right a share p_o of the time, and
  // c (acc_c) says how closely each cluster keeps to that. The own name is
  // summed out, so a cluster's name marginal is a mixture over o of
  // Dirichlet-multinomials, and nothing decides a cluster's own name by hand: a
  // new cluster starts with every name equally likely to be its own, and the
  // weights follow the names it collects (a renamed lineage moves its weight to
  // the new name). With one accuracy for all names this prior predicts a new
  // cluster's first name with probability 1 / L, as the flat prior does. Names
  // are grouped by their accuracy (one group for a single p), so a marginal
  // costs (names the cluster holds) x (groups), not L. Drift: in the slice
  // starting on day t, every p_o is pulled towards 1 / L (no information) by
  // 0.5^(|t - acc_day| / acc_half); at 1 / L the prior is the flat Dirichlet(c
  // / L); acc_half 0 or Inf means no drift. Off, none of this runs and fits are
  // bit for bit as before. A forward fit keeps the prior's bookkeeping (each
  // cluster's names in order of first use) from the start, whatever the number
  // of names, so that a fit's state does not depend on how many names later
  // data brings.
  const bool use_acc = acc_p.size() == L && (forward ? acc_c_in != 0 : L >= 2);
  std::vector<int> acc_grp(use_acc ? L : 0, 0);  // each name's accuracy group
  // a group's accuracy as given, and its number of names
  std::vector<double> acc_p0, acc_m;
  if (use_acc) {
    std::unordered_map<double, int> gi;
    for (int l = 0; l < L; l++) {
      auto it = gi.find(acc_p[l]);
      if (it == gi.end()) {
        it = gi.emplace(acc_p[l], static_cast<int>(acc_p0.size())).first;
        acc_p0.push_back(acc_p[l]);
        acc_m.push_back(0);
      }
      acc_grp[l] = it->second;
      acc_m[it->second] += 1;
    }
  }
  const int AG = static_cast<int>(acc_p0.size());
  // This slice's values per group: c p (own name) and c q (any other name), and
  // their lgam.
  std::vector<double> acc_cp(AG), acc_cq(AG), acc_lcp(AG), acc_lcq(AG);
  // acc_c_in < 0 (a forward fit with the default strength): the strength is
  // -acc_c_in per name in use, set slice by slice; otherwise it is acc_c_in
  // throughout.
  double acc_c = acc_c_in < 0 ? -acc_c_in * L : acc_c_in;
  double acc_lgc = use_acc && acc_c > 0 ? lgam(acc_c) : 0;
  double acc_logL = std::log(static_cast<double>(std::max(L, 1)));
  // The accuracy prior needs two names or more in use; in a forward fit's
  // slices with fewer, names are scored with the flat prior (acc_on false).
  bool acc_on = use_acc && L >= 2;
  auto acc_set = [&](double day_t) {
    const double f = !(acc_half > 0) || std::isinf(acc_half) || ISNAN(acc_day)
                         ? 1.0
                         : std::pow(0.5, std::fabs(day_t - acc_day) / acc_half);
    for (int g = 0; g < AG; g++) {
      const double p = 1.0 / Lt + (acc_p0[g] - 1.0 / Lt) * f;
      acc_cp[g] = acc_c * p;
      acc_cq[g] = acc_c * (1 - p) / (Lt - 1);
      acc_lcp[g] = lgam(acc_cp[g]);
      acc_lcq[g] = lgam(acc_cq[g]);
    }
  };
  std::vector<double> acc_terms, acc_base(AG), acc_dl(AG);
  std::vector<int> acc_sg(AG), acc_bg(AG);
  auto acc_lse = [&]() {
    double mx = R_NegInf;
    for (double v : acc_terms)
      if (v > mx) mx = v;
    double a = 0;
    for (double v : acc_terms) a += std::exp(v - mx);
    return mx + std::log(a);
  };
  // Log marginal of name counts cnt[0..m) of the distinct names labs[0..m)
  // under the prior.
  auto acc_lml = [&](const int* labs, const double* cnt, size_t m) {
    double N = 0;
    for (int g = 0; g < AG; g++) {
      acc_base[g] = 0;
      acc_sg[g] = 0;
    }
    for (size_t j = 0; j < m; j++) {
      N += cnt[j];
      if (cnt[j] != 0)
        for (int g = 0; g < AG; g++)
          acc_base[g] += lgam(cnt[j] + acc_cq[g]) - acc_lcq[g];
    }
    acc_terms.clear();
    for (size_t j = 0; j < m; j++) {
      const int g = acc_grp[labs[j]];
      acc_sg[g]++;
      double t = acc_base[g];
      if (cnt[j] != 0)
        t += lgam(cnt[j] + acc_cp[g]) - acc_lcp[g] - lgam(cnt[j] + acc_cq[g]) +
             acc_lcq[g];
      acc_terms.push_back(t);
    }
    for (int g = 0; g < AG; g++) {
      if (acc_m[g] > acc_sg[g])
        acc_terms.push_back(std::log(acc_m[g] - acc_sg[g]) + acc_base[g]);
    }
    return acc_lgc - lgam(N + acc_c) + acc_lse() - acc_logL;
  };
  std::vector<double> acc_ones;
  auto acc_new = [&](int i) {
    const std::vector<int>& B = bag[i];
    if (acc_ones.size() < B.size()) acc_ones.assign(B.size(), 1.0);
    return acc_lml(B.data(), acc_ones.data(), B.size());
  };

  // ---- Slices --------------------------------------------------------------
  // Slice 0 starts on t0_in, which must be on or before the earliest date; NaN
  // means the earliest date. Empty slices are kept: the clusters still decay
  // through them.
  double t0 = R_PosInf;
  for (int i = 0; i < n_in; i++) {
    if (day[i] < t0) t0 = day[i];
  }
  if (!ISNAN(t0_in)) {
    if (t0_in > t0) Rcpp::stop("t0_in is after the earliest date");
    t0 = t0_in;
  }

  std::vector<int> slice(n);
  int T = 0;
  for (int i = 0; i < n_in; i++) {
    slice[i] = static_cast<int>(std::floor((day[i] - t0) / slice_days));
    if (slice[i] < start_slice)
      Rcpp::stop("an observation falls before the slice the fit resumes at");
    if (slice[i] + 1 > T) T = slice[i] + 1;
  }
  for (int g = 0; g < n_ghost; g++) {
    slice[n_in + g] = g_slice[g];
    if (g_slice[g] >= start_slice)
      Rcpp::stop("a ghost falls in a slice the fit resumes at or after");
  }

  // Forward smoothing: the first slice each token appears in (any observation
  // given, held out or not; the saved vocabulary of a resumed fit was all seen
  // before it), and each observation's new-cluster label term at its slice's
  // Lt.
  std::vector<int> tok_first;
  const int seed_V = static_cast<int>(seed_vocab.size());
  if (forward) {
    tok_first.assign(V, INT_MAX);
    for (int v = 0; v < seed_V && v < V; v++) tok_first[v] = -1;
    for (int i = 0; i < n_in; i++)
      for (int v : obs[i].tok) tok_first[v] = std::min(tok_first[v], slice[i]);
  }
  const bool forward_labels = forward && lab_from.size() == L;
  auto labels_at = [&](int t) {
    if (!forward_labels) return L;
    int k = 0;
    while (k < L && lab_from[k] <= t) k++;
    return k;
  };
  if (forward_labels)
    for (int i = 0; i < n; i++) set_bag_new(i, labels_at(slice[i]));

  std::vector<std::vector<int>> by_slice(T), held_by_slice(T);
  std::vector<char> held(n, 0);
  const bool any_held = held_in.size() == n_in;
  for (int i = 0; i < n; i++) {
    if (any_held && i < n_in && held_in[i] == TRUE) held[i] = 1;
    (held[i] ? held_by_slice : by_slice)[slice[i]].push_back(i);
  }
  NumericVector ahead(n, NA_REAL), within(n, NA_REAL);

  // ---- Cluster bookkeeping -------------------------------------------------
  std::vector<Cluster> K;

  // Revival of quiet lineages (revive > 0; 15 Dec 2026; form declared in
  // advance, lineagedp-revival/PREDECLARED.md). Without it a lineage whose
  // decayed size falls below min_mass is closed for good, so any break longer
  // than about ten weekly slices starts a new lineage. With it, a lineage with
  // revive_min_obs or more observations in all (counted, not weighted) goes
  // into the revival pool instead of being closed (see the end of the slice),
  // and stays there until it comes back or has been away more than
  // revive_max_days. A pooled lineage has no carried size; its CRP weight is
  // its `lift`, revive * r / R, with r = n_seen / (1 + d / revive_days), d the
  // days since its last observation and R the sum of r over the pool: the
  // total weight of coming back is `revive`, shared by size and falling
  // hyperbolically with time away. At revive = 0 no lift is ever set.
  const bool revive_on = revive > 0;
  auto revivable = [&](const Cluster& c) { return c.open && c.pooled; };
  // Away too long to stay in (or go into) the pool, after `silent` slices.
  auto expired = [&](const Cluster& c) {
    return c.silent * slice_days > revive_max_days;
  };
  auto set_revival_lifts = [&]() {
    double R = 0;
    for (Cluster& c : K) {
      c.lift = 0;
      if (revivable(c))
        R += c.n_seen / (1 + c.silent * slice_days / revive_days);
    }
    if (R <= 0) return;
    for (Cluster& c : K) {
      if (!revivable(c)) continue;
      const double r = c.n_seen / (1 + c.silent * slice_days / revive_days);
      c.lift = revive * r / R;
    }
  };

  std::vector<Holders> holders(V);
  // lgam of a token's count in a cluster (plus beta, and the observation's
  // count when scoring), by argument: as observations go out of a cluster and
  // back in, the same counts come back, and clusters share counts. Exact: see
  // LgamTable. Its size follows the vocabulary (Speed, 14 Dec 2026): 8 slots
  // per token, from 2^14 to 2^16. A fit of a large vocabulary has many more
  // (cluster, count) arguments in play than 2^14 slots held, and a small one (a
  // lineage's variants) keeps its table in cache. The size changes only which
  // values are kept, never a value, so fits are the same bit for bit.
  int table_bits = 14;
  while (table_bits < 16 && (1 << table_bits) < 8 * V) table_bits++;
  LgamTable lgt_table(table_bits);

  // Label-accuracy prior: per cluster, the names it has held (in order of first
  // use) and a cache of its marginal's pieces, refreshed when its name counts
  // or the slice's prior change.
  struct AccCache {
    bool dirty = true;
    std::vector<int> seen;
    std::vector<char> in;
    // per seen name: own-name term; per group: the other-name sum
    std::vector<double> d, base;
    std::vector<int> sg;  // seen names per group
    double lse = 0, N = 0;
  };
  std::vector<AccCache> ac;
  std::vector<char> acc_mark(use_acc ? L : 0, 0);
  auto acc_refresh = [&](int k) {
    AccCache& a = ac[k];
    if (!a.dirty) return;
    const Cluster& c = K[k];
    a.N = c.carry_lab_total + c.now_lab_total;
    a.base.assign(AG, 0.0);
    a.sg.assign(AG, 0);
    a.d.resize(a.seen.size());
    for (size_t j = 0; j < a.seen.size(); j++) {
      const int l = a.seen[j];
      const double x = c.carry_lab[l] + c.now_lab[l];
      const int g = acc_grp[l];
      a.sg[g]++;
      a.d[j] = 0;
      if (x != 0) {
        for (int h = 0; h < AG; h++)
          a.base[h] += lgam(x + acc_cq[h]) - acc_lcq[h];
        a.d[j] =
            lgam(x + acc_cp[g]) - acc_lcp[g] - lgam(x + acc_cq[g]) + acc_lcq[g];
      }
    }
    acc_terms.clear();
    for (size_t j = 0; j < a.seen.size(); j++)
      acc_terms.push_back(a.base[acc_grp[a.seen[j]]] + a.d[j]);
    for (int g = 0; g < AG; g++) {
      if (acc_m[g] > a.sg[g])
        acc_terms.push_back(std::log(acc_m[g] - a.sg[g]) + a.base[g]);
    }
    a.lse = acc_lse();
    a.dirty = false;
  };
  // Log predictive of observation i's names under cluster k: marginal with them
  // over marginal without.
  auto acc_pred = [&](int k, int i) {
    acc_refresh(k);
    const AccCache& a = ac[k];
    const Cluster& c = K[k];
    const std::vector<int>& B = bag[i];
    for (int g = 0; g < AG; g++) {
      acc_dl[g] = 0;
      acc_bg[g] = 0;
    }
    for (int l : B) {
      const double x = c.carry_lab[l] + c.now_lab[l];
      for (int g = 0; g < AG; g++) acc_dl[g] += std::log(x + acc_cq[g]);
      if (!a.in[l]) acc_bg[acc_grp[l]]++;
      acc_mark[l] = 1;
    }
    acc_terms.clear();
    for (size_t j = 0; j < a.seen.size(); j++) {
      const int o = a.seen[j];
      const int g = acc_grp[o];
      double t = a.base[g] + acc_dl[g] + a.d[j];
      if (acc_mark[o]) {
        const double x = c.carry_lab[o] + c.now_lab[o];
        t += std::log(x + acc_cp[g]) - std::log(x + acc_cq[g]);
      }
      acc_terms.push_back(t);
    }
    for (int l : B) {
      if (a.in[l]) continue;
      const int g = acc_grp[l];
      acc_terms.push_back(a.base[g] + acc_dl[g] + std::log(acc_cp[g]) -
                          std::log(acc_cq[g]));
    }
    for (int g = 0; g < AG; g++) {
      const double left = acc_m[g] - a.sg[g] - acc_bg[g];
      if (left > 0) acc_terms.push_back(std::log(left) + a.base[g] + acc_dl[g]);
    }
    for (int l : B) acc_mark[l] = 0;
    double s = acc_lse() - a.lse;
    for (size_t j = 0; j < B.size(); j++) s -= std::log(a.N + acc_c + j);
    return s;
  };
  // Log marginal of cluster k's names, with extra copies of name `extra` (none
  // if extra < 0), and either all its counts or only the carried ones.
  std::vector<int> acc_l;
  std::vector<double> acc_x;
  auto acc_lml_k = [&](int k, bool carried_only, int extra, double g_extra) {
    const AccCache& a = ac[k];
    const Cluster& c = K[k];
    acc_l.clear();
    acc_x.clear();
    bool found = false;
    for (int l : a.seen) {
      double x = c.carry_lab[l] + (carried_only ? 0 : c.now_lab[l]);
      if (l == extra) {
        x += g_extra;
        found = true;
      }
      acc_l.push_back(l);
      acc_x.push_back(x);
    }
    if (extra >= 0 && !found) {
      acc_l.push_back(extra);
      acc_x.push_back(g_extra);
    }
    return acc_lml(acc_l.data(), acc_x.data(), acc_l.size());
  };

  // Take cluster k out of token v's Holders, where it sits at place p, by
  // swapping in the last holder.
  auto drop_holder = [&](int k, int v, int p) {
    Holders& h = holders[v];
    const int last = h.k.back();
    if (last != k) {
      h.k[p] = last;
      h.tot[p] = h.tot.back();
      h.lgt[p] = h.lgt.back();
      K[last].setP(v, p);
    }
    h.k.pop_back();
    h.tot.pop_back();
    h.lgt.pop_back();
  };
  // Bring token v's Holders entry for cluster k in line with K[k].tot[v] and
  // K[k].lgt[v]. A cluster whose count drops to zero is removed. The same for
  // a sparse cluster, given its entry for v (saves the lookups).
  auto sync_entry = [&](int k, int v, Cluster::Tok& e) {
    Holders& h = holders[v];
    const int p = e.pos;
    if (e.tot != 0) {
      if (p < 0) {
        e.pos = static_cast<int>(h.k.size());
        h.k.push_back(k);
        h.tot.push_back(e.tot);
        h.lgt.push_back(e.lgt);
      } else {
        h.tot[p] = e.tot;
        h.lgt[p] = e.lgt;
      }
    } else if (p >= 0) {
      drop_holder(k, v, p);
      e.pos = -1;
    }
  };
  // A frozen lineage is out of the Holders until attach_frozen() puts it back
  // with its counts as they are then, so it is skipped here.
  auto sync = [&](int k, int v) {
    Cluster& c = K[k];
    if (c.frozen >= 0) return;
    Holders& h = holders[v];
    const int p = c.P(v);
    const double tv = c.T(v);

    if (tv != 0) {
      if (p < 0) {
        c.setP(v, static_cast<int>(h.k.size()));
        h.k.push_back(k);
        h.tot.push_back(tv);
        h.lgt.push_back(c.G(v));
      } else {
        h.tot[p] = tv;
        h.lgt[p] = c.G(v);
      }
    } else if (p >= 0) {
      drop_holder(k, v, p);
      c.setP(v, -1);
    }
  };

  // ---- Speed: the frozen revival pool (bit for bit; 15 Dec 2026) ----------
  // A pooled lineage with no observation this slice ("frozen") does not change
  // while the slice's sweeps run: its counts, its weight and its label memory
  // stay as they are, so its score for an observation is the same in
  // every sweep. With revival on, the pool holds most of the open lineages
  // late in a fit, and scoring each of them in every draw doubled the time of
  // a fit. So frozen lineages are taken out of the Holders (detach_frozen, at
  // the start of each slice's sweeps), and draw() scores each observation
  // against them once and reuses the scores (frozen_scores_for, below draw's
  // helpers). One that gets an observation is put back (attach_frozen) and is
  // scored like any other. Only draw() reads the Holders, so a lineage that
  // stays frozen stays out of them from slice to slice; attach_frozen() puts
  // it back with its counts as they are by then. A reused score is the double
  // draw() would have computed (the same terms in the same order), and the
  // order of the Holders never changes a sum (see defer_sync), so fits are the
  // same bit for bit. With revival off nothing is ever pooled, so nothing here
  // runs.
  std::vector<int> frozen;  // this slice's frozen lineages, by slot
  // A frozen lineage's counts are set by the carry strength alone, and with
  // shock detection set_strength() switches it back and forth within a slice,
  // so the scores are kept per strength ("state"): frozen_keys[s] is state s's
  // strength, NaN for the counts as the start of the slice left them
  // (strength_key is the strength last set by set_strength(), NaN once a slice
  // has rescaled the carried mixes itself).
  double strength_key = R_NaN;
  std::vector<double> frozen_keys;
  int frozen_state = 0;
  auto set_frozen_state = [&](double key) {
    for (size_t s = 0; s < frozen_keys.size(); s++) {
      if (frozen_keys[s] == key) {  // never true for NaN
        frozen_state = static_cast<int>(s);
        return;
      }
    }
    frozen_state = static_cast<int>(frozen_keys.size());
    frozen_keys.push_back(key);
  };
  // Number this slice's frozen lineages, taking out of the Holders those not
  // already out.
  auto detach_frozen = [&]() {
    frozen.clear();
    frozen_keys.clear();
    set_frozen_state(strength_key);
    for (int k = 0; k < static_cast<int>(K.size()); k++) {
      Cluster& c = K[k];
      if (!c.open || !c.pooled || c.n_now != 0 || c.sparse) continue;
      if (c.frozen < 0) {
        c.support.clear();
        for (int v = 0; v < V; v++) {
          if (c.carry_tok[v] != 0) c.support.push_back(v);
          if (c.pos[v] < 0) continue;
          drop_holder(k, v, c.pos[v]);
          c.pos[v] = -1;
        }
      }
      c.frozen = static_cast<int>(frozen.size());
      frozen.push_back(k);
    }
  };
  // The tokens whose counts a rescaling of cluster c's carried mix can change,
  // in token order: all of them, or for a frozen lineage only those it
  // carries. A frozen lineage has no observations and its carried mix does
  // not change, so every other token's count is 0 at every strength (rescaled
  // from a carried 0) and stays 0. Not with carry_asked, which also gives
  // tokens nobody carries a count.
  auto each_rescaled_token = [&](const Cluster& c, auto&& visit) {
    if (c.frozen >= 0 && !carry_asked) {
      for (int v : c.support) visit(v);
    } else {
      for (int v = 0; v < V; v++) visit(v);
    }
  };
  auto attach_frozen = [&](int k) {
    Cluster& c = K[k];
    // read before c.frozen is cleared: the tokens it may hold
    std::vector<int> held;
    each_rescaled_token(c, [&](int v) {
      if (c.tot[v] != 0) held.push_back(v);
    });
    c.frozen = -1;
    std::vector<int>().swap(c.support);
    for (int v : held) sync(k, v);
  };

  // The clusters an observation might join, in the order the JavaScript keeps
  // them: by when they were made or last joined after being dropped. Clusters
  // left empty are dropped between sweeps (compact). Without split-merge moves
  // this is always id order; with them, a spare cluster can rejoin at the end.
  std::vector<int> open_list;
  std::vector<char> in_list;

  auto make = [&]() {
    // with a base measure a new cluster's prior covers every token
    K.emplace_back(V, L, lgam_b, use_base);
    const int k = static_cast<int>(K.size()) - 1;
    if (use_acc) {
      ac.emplace_back();
      ac.back().in.assign(L, 0);
    }
    if (use_base) {
      Cluster& c = K[k];
      for (int v = 0; v < V; v++) {
        c.tot[v] = base[v];
        c.lgt[v] = lgt_table.get(base[v] + b);
      }
      c.lik_total = S0;
      for (int v = 0; v < V; v++) {
        if (base[v] != 0) sync(k, v);
      }
    }
    open_list.push_back(k);
    in_list.push_back(1);
    return k;
  };

  // Speed, bit for bit (as in the JavaScript, 9 Dec 2026). lgam is most of a
  // fit's time, and the same arguments come back: an observation taken out of a
  // cluster and put back restores the cluster's counts, and its score for a
  // cluster computes the lgam its add will need. memo keeps, per token of the
  // last observation handled, (argument, lgam) pairs from its removal (slot 0)
  // and its last two scores (slots 1 and 2). A value is reused only when the
  // argument is the same double, so every number is the one lgam would return.
  struct Memo {
    std::vector<double> a, g;
    int i = -1;
  };
  Memo memo[3];
  int mslot = 1;
  auto memo_for = [&](size_t nnz) {
    if (memo[0].a.size() < nnz) {
      for (Memo& m : memo) {
        m.a.assign(2 * nnz, 0.0);
        m.g.assign(2 * nnz, 0.0);
        m.i = -1;
      }
    }
  };

  // While a split-merge move runs, nothing reads the Holders (only draw does),
  // so `add` leaves them stale and the move brings them up to date once at its
  // end (sm_flush below). Each cluster appears at most once in a token's
  // Holders and draw adds its corrections cluster by cluster in token order, so
  // the order of entries within a Holders list never changes a sum: the fit is
  // the same bit for bit.
  bool defer_sync = false;

  // Add observation i to cluster k with sign s (+1 to assign, -1 to remove).
  auto add = [&](int k, int i, double s) {
    if (s > 0 && !in_list[k]) {
      open_list.push_back(k);
      in_list[k] = 1;
    }
    const Obs& o = obs[i];
    Cluster& c = K[k];
    if (c.frozen >= 0) attach_frozen(k);
    memo_for(o.tok.size());
    if (s < 0) {
      Memo& m0 = memo[0];
      m0.i = i;
      for (size_t j = 0; j < o.tok.size(); j++) {
        const int v = o.tok[j];
        const double x = s * o.val[j];
        if (c.sparse) {
          auto it = c.sp.try_emplace(v, Cluster::Tok{0.0, lgam_b, -1}).first;
          Cluster::Tok& e = it->second;
          m0.a[j] = e.tot + b;
          m0.g[j] = e.lgt;
          e.tot += x;
          e.lgt = lgt_table.get(e.tot + b);
          if (!defer_sync) sync_entry(k, v, e);
          if (e.tot == 0 && e.pos < 0 && e.lgt == lgam_b) c.sp.erase(it);
          continue;
        }
        m0.a[j] = c.tot[v] + b;
        m0.g[j] = c.lgt[v];
        c.now_tok[v] += x;
        c.tot[v] += x;
        c.lgt[v] = lgt_table.get(c.tot[v] + b);
        if (!defer_sync) sync(k, v);
      }
      memo[1].i = memo[2].i = -1;
    } else {
      const Memo* m0 = memo[0].i == i ? &memo[0] : nullptr;
      const Memo* m1 = memo[1].i == i ? &memo[1] : nullptr;
      const Memo* m2 = memo[2].i == i ? &memo[2] : nullptr;
      for (size_t j = 0; j < o.tok.size(); j++) {
        const int v = o.tok[j];
        const double x = s * o.val[j];
        Cluster::Tok* e = nullptr;
        std::unordered_map<int, Cluster::Tok>::iterator it;
        if (c.sparse) {
          it = c.sp.try_emplace(v, Cluster::Tok{0.0, lgam_b, -1}).first;
          e = &it->second;
          e->tot += x;
        } else {
          c.now_tok[v] += x;
          c.tot[v] += x;
        }
        const double q = (e ? e->tot : c.tot[v]) + b;
        const double g = (m1 && m1->a[j] == q)   ? m1->g[j]
                         : (m2 && m2->a[j] == q) ? m2->g[j]
                         : (m0 && m0->a[j] == q) ? m0->g[j]
                                                 : lgt_table.get(q);
        if (e) {
          e->lgt = g;
          if (!defer_sync) sync_entry(k, v, *e);
          if (e->tot == 0 && e->pos < 0 && e->lgt == lgam_b) c.sp.erase(it);
        } else {
          c.lgt[v] = g;
          if (!defer_sync) sync(k, v);
        }
      }
      memo[0].i = memo[1].i = memo[2].i = -1;
    }
    // A sparse cluster that has touched a quarter of the vocabulary is made
    // dense: from there its hash map costs about as much memory as the arrays,
    // and every lookup is slower. Values are unchanged (see "Memory" above), so
    // the fit is the same.
    if (c.sparse && s > 0 && 4 * c.sp.size() >= static_cast<size_t>(V))
      c.make_dense(V);
    c.now_total += s * o.total;
    c.lik_total += s * o.total;
    if (weighted) {
      c.members += s > 0 ? 1 : -1;
      // Weights that do not sum back to exactly zero leave a rounding residue;
      // an empty cluster is empty.
      c.n_now = c.members == 0 ? 0.0 : c.n_now + s * w[i];
    } else {
      c.n_now += s;
    }
    for (int l : bag[i]) {
      c.now_lab[l] += s;
      c.now_lab_total += s;
    }
    if (use_acc && !bag[i].empty()) {
      // Bring the cluster's cached marginal up to date by the names that
      // changed (a full refresh costs a pass over every name it holds, and the
      // sweeps move observations in and out all the time).
      AccCache& a = ac[k];
      for (int l : bag[i]) {
        if (!a.in[l]) {
          a.in[l] = 1;
          a.seen.push_back(l);
          if (!a.dirty) {
            a.d.push_back(0);
            a.sg[acc_grp[l]]++;
          }
        }
      }
      if (!a.dirty) {
        for (size_t j = 0; j < a.seen.size(); j++) {
          const int l = a.seen[j];
          if (std::find(bag[i].begin(), bag[i].end(), l) == bag[i].end())
            continue;
          const double x = c.carry_lab[l] + c.now_lab[l], x0 = x - s;
          const int g = acc_grp[l];
          for (int h = 0; h < AG; h++)
            a.base[h] += lgam(x + acc_cq[h]) - lgam(x0 + acc_cq[h]);
          a.d[j] = x != 0 ? lgam(x + acc_cp[g]) - acc_lcp[g] -
                                lgam(x + acc_cq[g]) + acc_lcq[g]
                          : 0;
        }
        a.N = c.carry_lab_total + c.now_lab_total;
        acc_terms.clear();
        for (size_t j = 0; j < a.seen.size(); j++)
          acc_terms.push_back(a.base[acc_grp[a.seen[j]]] + a.d[j]);
        for (int g = 0; g < AG; g++) {
          if (acc_m[g] > a.sg[g])
            acc_terms.push_back(std::log(acc_m[g] - a.sg[g]) + a.base[g]);
        }
        a.lse = acc_lse();
      }
    }
  };

  // Clusters an observation can join: open, and with some mass (carried,
  // current or revival), or in the revival pool.
  auto live = [&](int k) {
    const Cluster& c = K[k];
    return c.open && (c.n_now > 0 || c.mass + c.lift > 0 || c.pooled);
  };
  std::vector<int> ks;
  auto list_live = [&]() {
    ks.clear();
    for (int k : open_list) {
      if (live(k)) ks.push_back(k);
    }
  };
  auto compact = [&]() {
    std::vector<int> keep;
    for (int k : open_list) {
      if (live(k)) {
        keep.push_back(k);
      } else {
        in_list[k] = 0;
      }
    }
    open_list.swap(keep);
  };

  // Log predictive probability of observation i under the current state: a
  // mixture over the live clusters (weighted by mass) and a new cluster
  // (weighted by alpha). Items only; labels are not scored.
  std::vector<double> terms;
  auto predict = [&](int i) {
    const Obs& o = obs[i];
    list_live();
    terms.clear();

    // Speed (bit for bit; 18 Dec 2026): every lgam is read from a cache or a
    // table by its argument, which gives exactly lgam's double. lgam(tot + b)
    // is the cluster's cached lgt, and lgam(tot + b + x) and the totals come
    // from the tables. The terms are added in the same order as before, so the
    // scores are the same to the last bit. With revival the pool makes most of
    // the live clusters, and calling lgam for each was a large share of a fit
    // with held-out observations.
    double W = alpha;
    for (int k : ks) {
      Cluster& c = K[k];
      const double w = c.weight();
      W += w;
      double s = std::log(w) + c.lgam_lik(Vb) -
                 lgt_table.get(c.lik_total + o.total + Vb);
      for (size_t j = 0; j < o.tok.size(); j++) {
        const int v = o.tok[j];
        const double tv = c.T(v);
        if (tv == 0) {
          s += czero[i][j];
        } else {
          const double q = tv + b;
          s += lgt_table.get(q + o.val[j]) - c.G(v);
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

  // lgam by argument, for the arguments that repeat across the clusters of one
  // draw (clusters with the same total, such as the one-observation clusters of
  // a first slice). A value the draw's small cache does not hold is looked up
  // in a table kept for the whole fit (Speed, 14 Dec 2026): a cluster whose
  // total has not changed since an earlier draw of an observation of the same
  // total needs no new lgam. Exact: a stored value is used only for the same
  // double argument.
  LgamCache lgam_cache;
  LgamTable lgam_lik_table(table_bits);
  auto lgam_with = [&](double x) { return lgam_cache.get(x, &lgam_lik_table); };

  // Draw's log score of observation i in cluster k, given its item term acc_k
  // (the all-absent sum plus the corrections for the tokens k holds; see
  // "Speed" at the top).
  auto draw_score = [&](int k, int i, double acc_k) {
    Cluster& cl = K[k];
    const Obs& o = obs[i];
    double s = cl.log_w() + cl.lgam_lik(Vb) -
               lgam_with(cl.lik_total + o.total + Vb) + acc_k;
    // The label, if any, is a second observation of the cluster, tempered by
    // label_weight.
    if (!bag[i].empty() && lam > 0) {
      s += lam * (acc_on ? acc_pred(k, i)
                         : lab_pred(i, cl.carry_lab, cl.now_lab,
                                    cl.carry_lab_total + cl.now_lab_total));
    }
    return s;
  };

  // Draw's item term for a frozen lineage, read from its own arrays instead of
  // the Holders: the same corrections, added in the same (token) order.
  auto frozen_item_term = [&](const Cluster& c, int i) {
    const Obs& o = obs[i];
    double a = czsum[i];
    for (size_t j = 0; j < o.tok.size(); j++) {
      const int v = o.tok[j];
      if (c.tot[v] == 0) continue;  // not one of token v's holders
      const double q = b + o.val[j];
      a += lgt_table.get(c.tot[v] + q) - c.lgt[v] - czero[i][j];
    }
    return a;
  };

  // Observation i's scores for the frozen lineages, one row of slots per frozen
  // state, each filled at its first draw in that state. Cleared at the end of
  // the slice.
  struct FrozenScores {
    std::vector<std::vector<double>> row;
    std::vector<char> filled;
  };
  std::vector<FrozenScores> frozen_score(n);
  auto frozen_scores_for = [&](int i) -> const std::vector<double>& {
    FrozenScores& fs = frozen_score[i];
    if (fs.row.size() < frozen_keys.size()) {
      fs.row.resize(frozen_keys.size());
      fs.filled.resize(frozen_keys.size(), 0);
    }
    std::vector<double>& s = fs.row[frozen_state];
    if (!fs.filled[frozen_state]) {
      s.resize(frozen.size());
      for (size_t f = 0; f < frozen.size(); f++) {
        const int k = frozen[f];
        if (K[k].frozen < 0) continue;  // attached since: scored by draw()
        s[f] = draw_score(k, i, frozen_item_term(K[k], i));
      }
      fs.filled[frozen_state] = 1;
    }
    return s;
  };

  // Draw a cluster for observation i (already removed from its old one).
  // Returns a new cluster's index if the draw is "new".
  std::vector<int> z(n, -1);
  bool greedy_now = false;  // true in the greedy sweeps that end a slice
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

    // Item term for every live cluster at once (see "Speed" at the top): start
    // from the all-absent sum, then correct the clusters that hold each of i's
    // tokens.
    const Obs& o = obs[i];
    const std::vector<double>& cz = czero[i];
    for (int k : ks) acc[k] = czsum[i];
    for (size_t j = 0; j < o.tok.size(); j++) {
      const Holders& h = holders[o.tok[j]];
      const double q = b + o.val[j];
      const double czj = cz[j];
      const size_t m = h.k.size();
      // Many holders hold the same count (one copy, two copies, ...), so
      // lgam(tot + q) is looked up by its argument. Same argument, same double:
      // the sums are unchanged.
      double last_t = R_NaN, last_g = 0;
      for (size_t e = 0; e < m; e++) {
        const double t = h.tot[e];
        if (t != last_t) {
          last_t = t;
          last_g = lgt_table.get(t + q);
        }
        acc[h.k[e]] += last_g - h.lgt[e] - czj;
      }
    }

    lgam_cache.clear();
    const std::vector<double>* frozen_s =
        frozen.empty() ? nullptr : &frozen_scores_for(i);
    int c = 0;
    for (int k : ks) {
      const int f = K[k].frozen;
      lp[c] = f >= 0 ? (*frozen_s)[f] : draw_score(k, i, acc[k]);
      cand[c++] = k;
    }
    lp[c] = std::log(alpha) + new_ll[i] +
            (!bag[i].empty() ? lam * (acc_on ? acc_new(i) : bag_new[i]) : 0);
    cand[c++] = -1;

    // Greedy sweeps (see the sweeps below) take the most probable choice
    // instead of a draw; the first of equal scores wins.
    int pick = 0;
    if (greedy_now) {
      for (int q = 1; q < c; q++)
        if (lp[q] > lp[pick]) pick = q;
    } else {
      pick = sample_log(lp, c, rng);
    }
    const int k = cand[pick];
    return k < 0 ? make() : k;
  };

  // ---- Split-merge moves ---------------------------------------------------
  // Signature items per observation, for the split guard.
  std::vector<std::vector<int>> sig(n);
  int n_sig_items = 0;
  for (R_xlen_t r = 0; r < sig_obs.size(); r++) {
    sig[sig_obs[r]].push_back(sig_item[r]);
    if (sig_item[r] + 1 > n_sig_items) n_sig_items = sig_item[r] + 1;
  }
  std::vector<int> rate_p(n_sig_items, 0), rate_q(n_sig_items, 0);
  // True if the observations P and Q are different lineages by the signature
  // test.
  auto distinct = [&](const std::vector<int>& P, const std::vector<int>& Q) {
    for (int i : P)
      for (int c : sig[i]) rate_p[c]++;
    for (int i : Q)
      for (int c : sig[i]) rate_q[c]++;
    const double np = static_cast<double>(P.size()),
                 nq = static_cast<double>(Q.size());
    int own_p = 0, own_q = 0;
    for (int c = 0; c < n_sig_items; c++) {
      if (rate_p[c] > 0 && rate_p[c] >= guard_hi * np &&
          rate_q[c] <= guard_lo * nq)
        own_p++;
      if (rate_q[c] > 0 && rate_q[c] >= guard_hi * nq &&
          rate_p[c] <= guard_lo * np)
        own_q++;
    }
    for (int i : P)
      for (int c : sig[i]) rate_p[c] = 0;
    for (int i : Q)
      for (int c : sig[i]) rate_q[c] = 0;
    return own_p >= guard_sig && own_q >= guard_sig;
  };
  // Proposals and acceptances by type (split, merge, reallocation), and splits
  // refused by the guard.
  int sm_tried[3] = {0, 0, 0}, sm_taken[3] = {0, 0, 0}, sm_guarded = 0;

  // Log score of observation i in cluster k, as one term of `draw` (the
  // split-merge moves score two clusters at a time, so they skip draw's
  // all-clusters trick). Note the sum tv + beta + x runs in another order than
  // draw's tv + (beta + x), as in the JavaScript.
  auto score = [&](int k, int i) {
    const Obs& o = obs[i];
    const Cluster& c = K[k];
    // Records its lgam arguments for add (see memo); reuses a value from the
    // removal when the argument matches.
    memo_for(o.tok.size());
    const Memo* m0 = memo[0].i == i ? &memo[0] : nullptr;
    Memo& rec = memo[mslot];
    mslot = 3 - mslot;
    rec.i = i;
    double s = std::log(c.weight()) + lgam(c.lik_total + Vb) -
               lgam(c.lik_total + o.total + Vb);
    for (size_t j = 0; j < o.tok.size(); j++) {
      const int v = o.tok[j];
      const Cluster::Tok* e = c.sparse ? c.find(v) : nullptr;
      const double tv = c.sparse ? (e ? e->tot : 0.0) : c.tot[v];
      if (tv == 0) {
        s += czero[i][j];
        rec.a[j] = R_NaN;
      } else {
        const double q = tv + b + o.val[j];
        const double lg = (m0 && m0->a[j] == q) ? m0->g[j] : lgt_table.get(q);
        rec.a[j] = q;
        rec.g[j] = lg;
        s += lg - (c.sparse ? e->lgt : c.lgt[v]);
      }
    }
    if (!bag[i].empty() && lam > 0) {
      s += lam * (acc_on ? acc_pred(k, i)
                         : lab_pred(i, c.carry_lab, c.now_lab,
                                    c.carry_lab_total + c.now_lab_total));
    }
    return s;
  };

  // Cluster k's part of the slice's log joint: its CRP prior given the carried
  // mass, the marginal of its observations in this slice given its prior, and
  // the tempered label marginal. The split-merge acceptance ratio is a
  // difference of these.
  std::vector<int> sp_keys;  // scratch for log_slice
  // the tokens of the current slice's observations, in token order
  std::vector<int> slice_tok;
  auto log_slice = [&](int k) {
    const Cluster& c = K[k];
    const double nk = c.n_now;
    if (!nk) return 0.0;
    const double m = c.mass + c.lift;
    double s = c.fresh() ? std::log(alpha) + lgam(nk) : lgam(m + nk) - lgam(m);
    s += lgam(c.lik_total - c.now_total + Vb) - lgam(c.lik_total + Vb);
    if (c.sparse) {
      // In token order, as the dense loop adds them; now_tok = tot here.
      sp_keys.clear();
      for (const auto& kv : c.sp) sp_keys.push_back(kv.first);
      std::sort(sp_keys.begin(), sp_keys.end());
      for (int v : sp_keys) {
        const double tv = c.sp.find(v)->second.tot;
        const double a = tv;
        if (a != 0) s += lgt_table.get(tv + b) - lgt_table.get(tv - a + b);
      }
    } else {
      // Only tokens of this slice's observations can have now_tok != 0;
      // slice_tok lists them in token order, so the terms are the dense loop's,
      // added in the same order.
      for (int v : slice_tok) {
        const double a = c.now_tok[v];
        if (a != 0)
          s += lgt_table.get(c.tot[v] + b) - lgt_table.get(c.tot[v] - a + b);
      }
    }
    if (acc_on && lam > 0) {
      s += lam * (acc_lml_k(k, false, -1, 0) - acc_lml_k(k, true, -1, 0));
    } else if (lam > 0 && Lt) {
      for (int l = 0; l < Lt; l++) {
        const double a = c.now_lab[l];
        if (a != 0)
          s +=
              lam * (lgam(c.carry_lab[l] + a + lb) - lgam(c.carry_lab[l] + lb));
      }
      s += lam * (lgam(c.carry_lab_total + Lt * lb) -
                  lgam(c.carry_lab_total + c.now_lab_total + Lt * lb));
    }
    return s;
  };

  auto move = [&](int i, int k) {
    if (z[i] != k) {
      add(z[i], i, -1);
      z[i] = k;
      add(k, i, 1);
    }
  };

  // Each observation's 10 nearest observations of the slice (cosine of token
  // counts). A share sm_near of the split-merge pairs is drawn from these
  // rather than uniformly, so fewer proposals pair two unrelated observations.
  // The pairs depend on the data only, so they cancel in the acceptance ratio.
  std::vector<std::vector<int>> near;
  auto nearest = [&](const std::vector<int>& E) {
    const int nE = static_cast<int>(E.size());
    const int nn = std::min(10, nE - 1);
    std::vector<double> norm(nE);
    for (int a = 0; a < nE; a++) {
      const Obs& o = obs[E[a]];
      double s = 0;
      for (size_t j = 0; j < o.tok.size(); j++) s += o.val[j] * o.val[j];
      norm[a] = std::sqrt(s);
      if (norm[a] == 0) norm[a] = 1;
    }
    // The slice's observations packed end to end (token ids and values), so the
    // scan below reads memory in order. Each similarity is still summed over
    // e's tokens in e's order, as before.
    std::vector<size_t> start(nE + 1, 0);
    for (int c = 0; c < nE; c++) start[c + 1] = start[c] + obs[E[c]].tok.size();
    std::vector<int> ptok(start[nE]);
    std::vector<double> pval(start[nE]);
    for (int c = 0; c < nE; c++) {
      const Obs& e = obs[E[c]];
      std::copy(e.tok.begin(), e.tok.end(), ptok.begin() + start[c]);
      std::copy(e.val.begin(), e.val.end(), pval.begin() + start[c]);
    }
    // The nn best so far, best first, ordered as a stable sort by similarity
    // would order them (ties in index order). Scanning c upwards, a newcomer
    // enters only if strictly better than the last kept, so the list is the
    // first nn of the full stable sort, without storing or sorting all nE
    // similarities. Rows are independent, so with n_threads > 1 they are shared
    // out among threads (row a to thread a % n_threads). Each row is computed
    // exactly as with one thread, so the table is the same.
    near.assign(nE, std::vector<int>());
    auto rows = [&](int first, int step) {
      std::vector<double> dense(V, 0.0);
      std::vector<double> best_v(nn + 1);
      std::vector<int> best_c(nn + 1);
      for (int a = first; a < nE; a += step) {
        const Obs& o = obs[E[a]];
        for (size_t j = 0; j < o.tok.size(); j++) dense[o.tok[j]] = o.val[j];
        int kept = 0;
        for (int c = 0; c < nE; c++) {
          if (c == a) continue;
          double s = 0;
          for (size_t j = start[c]; j < start[c + 1]; j++)
            s += dense[ptok[j]] * pval[j];
          const double sim = s / norm[a] / norm[c];
          if (kept == nn && !(sim > best_v[nn - 1])) continue;
          int r = kept < nn ? kept++ : nn - 1;
          while (r > 0 && sim > best_v[r - 1]) {
            best_v[r] = best_v[r - 1];
            best_c[r] = best_c[r - 1];
            r--;
          }
          best_v[r] = sim;
          best_c[r] = c;
        }
        for (size_t j = 0; j < o.tok.size(); j++) dense[o.tok[j]] = 0;
        near[a].assign(best_c.begin(), best_c.begin() + kept);
      }
    };
    const int nt = std::max(1, std::min(n_threads, nE / 64));
    if (nt == 1) {
      rows(0, 1);
    } else {
      std::vector<std::thread> pool;
      for (int t = 1; t < nt; t++) pool.emplace_back(rows, t, nt);
      rows(0, nt);
      for (std::thread& th : pool) th.join();
    }
  };

  // One split-merge proposal within the slice (only this slice's observations
  // move). Draw a pair (i, j). Same cluster: propose a split, with j and a
  // restricted Gibbs allocation of the others going to a new cluster. Different
  // clusters, j's opened this slice: propose merging j's cluster into i's.
  // Different clusters, j's carried: propose reshuffling the two clusters'
  // observations (a carried cluster keeps its carried mass, so it can't be
  // merged away). The launch state is a random allocation followed by sm_scans
  // restricted Gibbs scans; the last scan from it gives the proposal
  // probability. End of a move: bring the Holders of clusters A and B up to
  // date for every token of the observations that may have moved (S and j),
  // then drop sparse entries left empty, as add does when it syncs at once.
  std::vector<int> flush_stamp(V, -1), flush_tok;
  int flush_gen = 0;
  auto sm_flush = [&](int A, int B, const std::vector<int>& S, int j) {
    defer_sync = false;
    flush_gen++;
    flush_tok.clear();
    auto mark = [&](int i) {
      for (int v : obs[i].tok) {
        if (flush_stamp[v] != flush_gen) {
          flush_stamp[v] = flush_gen;
          flush_tok.push_back(v);
        }
      }
    };
    mark(j);
    for (int i : S) mark(i);
    for (int k : {A, B}) {
      Cluster& c = K[k];
      for (int v : flush_tok) {
        sync(k, v);
        if (c.sparse) {
          auto it = c.sp.find(v);
          if (it != c.sp.end() && it->second.tot == 0 && it->second.pos < 0 &&
              it->second.lgt == lgam_b)
            c.sp.erase(it);
        }
      }
    }
  };
  // an empty cluster kept for the next split, so that rejected splits don't
  // pile up
  int spare = -1;
  bool use_near = false;
  auto sm_move = [&](const std::vector<int>& E) {
    const int nE = static_cast<int>(E.size());
    if (nE < 2) return;
    const int a = static_cast<int>(std::floor(rng() * nE));
    int c;
    if (use_near && rng() < sm_near) {
      c = near[a][static_cast<int>(std::floor(rng() * near[a].size()))];
    } else {
      c = static_cast<int>(std::floor(rng() * (nE - 1)));
      if (c >= a) c++;
    }
    const int i = E[a], j = E[c], A = z[i];

    enum { SPLIT, MERGE, REALLOC } type;
    int B;
    if (A == z[j]) {
      type = SPLIT;
      if (spare < 0 || K[spare].n_now > 0 || !K[spare].fresh() ||
          !K[spare].open)
        spare = make();
      B = spare;
    } else {
      B = z[j];
      type = K[B].fresh() ? MERGE : REALLOC;
    }

    std::vector<int> S;
    for (int s : E) {
      if (s != i && s != j && (z[s] == A || z[s] == B)) S.push_back(s);
    }
    std::vector<int> cur(S.size());
    for (size_t q = 0; q < S.size(); q++) cur[q] = z[S[q]];
    defer_sync = true;
    const double before = log_slice(A) + log_slice(B);
    if (type == SPLIT) move(j, B);

    // Launch: a random allocation, then sm_scans restricted Gibbs scans.
    for (int s : S) move(s, rng() < 0.5 ? A : B);
    // One restricted scan, forced to `forced` if given. Returns the log
    // probability of the scan.
    auto scan = [&](const std::vector<int>* forced) {
      double lq = 0;
      for (size_t q = 0; q < S.size(); q++) {
        const int s = S[q];
        add(z[s], s, -1);
        const double la = score(A, s), lB = score(B, s);
        const double pa = 1 / (1 + std::exp(lB - la));
        const int k = forced ? (*forced)[q] : (rng() < pa ? A : B);
        lq += std::log(k == A ? pa : 1 - pa);
        z[s] = k;
        add(k, s, 1);
      }
      return lq;
    };
    for (int r = 0; r < sm_scans; r++) scan(nullptr);
    std::vector<int> launch(S.size());
    for (size_t q = 0; q < S.size(); q++) launch[q] = z[S[q]];

    double lq_fwd = 0, lq_rev = 0;
    if (type != SPLIT) {
      lq_rev = scan(&cur);
      for (size_t q = 0; q < S.size(); q++) move(S[q], launch[q]);
    }
    if (type == MERGE) {
      for (int s : S) move(s, A);
      move(j, A);
    } else {
      lq_fwd = scan(nullptr);
    }
    const double after = log_slice(A) + log_slice(B);
    const double accept = (after - before) + lq_rev - lq_fwd;

    sm_tried[type]++;
    bool ok = std::log(rng()) < accept;
    if (ok && type == SPLIT && guard) {
      std::vector<int> P{i}, Q{j};
      for (int s : S) (z[s] == A ? P : Q).push_back(s);
      if (!distinct(P, Q)) {
        ok = false;
        sm_guarded++;
      }
    }
    if (ok) {
      sm_taken[type]++;
      if (type == SPLIT) {
        spare = -1;
        K[B].split_from = A;
      }
      if (type == MERGE) spare = B;
    } else {
      for (size_t q = 0; q < S.size(); q++) move(S[q], cur[q]);
      move(j, type == SPLIT ? A : B);
    }
    sm_flush(A, B, S, j);
  };

  // ---- Flux slices ---------------------------------------------------------
  // A slice is in flux if it starts within flux_days after a flux date (or
  // contains the date itself: start <= a < start + slice_days). For whole-day
  // dates and slices this is the earlier start >= a - (slice_days - 1); written
  // this way it also holds for a fractional slice_days.
  std::vector<char> flux(T, 0);
  for (R_xlen_t f = 0; f < flux_day.size(); f++) {
    const double a = flux_day[f];
    for (int t = 0; t < T; t++) {
      const double start = t0 + t * slice_days;
      if (start > a - slice_days && start < a + flux_days) flux[t] = 1;
    }
  }

  // ---- Shock detection (flux_detect > 0; 12 Dec 2026) ----------------------
  // Instead of flux dates, each slice after the first has a hidden switch: on,
  // the carried clusters' prior has total flux_tight; off, tight. Given the
  // slice's assignments, the switch's conditional depends only on the carried
  // clusters' Dirichlet-multinomial item marginals, so it is drawn after every
  // sweep (a Gibbs step), and the slice ends with its last draw. Off
  // (flux_detect = 0), nothing here runs and fits are bit for bit as before.
  const bool detect = flux_detect > 0;
  if (detect && !(flux_detect < 1)) Rcpp::stop("flux_detect must be in (0, 1)");
  std::vector<double> flux_p(T, NA_REAL);
  // the switch's mean log Bayes factor over the slice's draws (untempered)
  std::vector<double> flux_lbf(T, NA_REAL);
  // each slice's log joint at the end of its sweeps (see below)
  std::vector<double> log_joint(T, 0.0);
  // Per-slice prior log-odds (flux_logodds, one per slice; 12 Dec 2026) replace
  // the flat flux_detect when given, and flux_temper scales the evidence.
  // Defaults: flat prior, temper 1 (the exact conditional).
  const bool per_slice = flux_logodds.size() > 0;
  if (detect && per_slice && flux_logodds.size() != T)
    Rcpp::stop("flux_logodds must have one value per slice");
  if (detect && !(flux_temper > 0)) Rcpp::stop("flux_temper must be positive");
  const double flat_lo =
      detect ? std::log(flux_detect) - std::log1p(-flux_detect) : 0;

  // Re-rescale every carried cluster to total `s` mid-slice, keeping this
  // slice's counts on top.
  auto set_strength = [&](double s) {
    for (int k = 0; k < static_cast<int>(K.size()); k++) {
      Cluster& c = K[k];
      if (!c.open || c.sparse || c.carry_total <= 0) continue;
      const double sk = dormant_on ? s * dormant(c) : s;
      const double f = sk / c.carry_total;
      each_rescaled_token(c, [&](int v) {
        const double x = (f + rho) * c.carry_tok[v] + c.now_tok[v];
        if (x != c.tot[v]) {
          c.tot[v] = x;
          c.lgt[v] = lgam(x + b);
          sync(k, v);
        }
      });
      c.lik_total = sk + rho * c.carry_total + c.now_total;
    }
    strength_key = s;
    if (!frozen.empty()) set_frozen_state(s);
  };

  // The log Bayes factor for the switch (flux_tight over tight): the sum over
  // carried clusters with observations in this slice of each one's log item
  // marginal ratio.
  //
  // With a card pool (pool_mass not NA; 12 Dec 2026), slice t's switch is
  // scored on its pool only: the tokens pool_idx[pool_ptr[t] .. pool_ptr[t +
  // 1]) (for example the cards legal that week). Each lineage's carried mix is
  // renormalised to the pool (strength st on the pool's tokens) and the
  // Dirichlet's prior mass is pool_mass in total, spread evenly over the pool,
  // so every slice puts the same prior mass on the switch however many cards a
  // release adds or a rotation removes. Every token in every pool with
  // pool_mass = V x beta is the default switch.
  const bool use_pool = detect && !ISNAN(pool_mass);
  if (use_pool && !(pool_mass > 0 || pool_mass < 0))
    Rcpp::stop("pool_mass must be positive");
  // pool_mass < 0 (a forward fit with no flux_pool_mass given): the prior mass
  // is beta per token in the slice's pool, as in the default switch, and with
  // forward smoothing a pool counts only the tokens seen so far.
  double pool_M = pool_mass;
  if (use_pool && pool_ptr.size() != T + 1)
    Rcpp::stop("pool_ptr must have one entry per slice plus one");
  std::vector<char> in_pool(use_pool ? V : 0, 0);
  std::vector<int> pool_n(T, NA_INTEGER);
  double pool_b = b;
  auto set_pool = [&](int t) {
    std::fill(in_pool.begin(), in_pool.end(), 0);
    int U = 0;
    for (int j = pool_ptr[t]; j < pool_ptr[t + 1]; j++) {
      const int v = pool_idx[j];
      if (forward && tok_first[v] > t) continue;
      if (v >= 0 && v < V && !in_pool[v]) {
        in_pool[v] = 1;
        U++;
      }
    }
    pool_M = pool_mass < 0 ? b * U : pool_mass;
    pool_b = U > 0 ? pool_M / U : b;
    return U;
  };
  // Speed (bit for bit): within a slice only the tokens of its observations
  // (slice_tok, in token order) can have now_tok != 0, so the sums over now_tok
  // run over those, in the same order, skipping the same zeros. The pool's
  // carried total C does not change within a slice, so it is summed once per
  // slice (pool_C).
  std::vector<double> pool_C;
  auto set_pool_C = [&]() {
    pool_C.assign(K.size(), 0.0);
    for (int k = 0; k < static_cast<int>(K.size()); k++) {
      const Cluster& c = K[k];
      if (!c.open || c.sparse || c.carry_total <= 0) continue;
      double C = 0;
      for (int v = 0; v < V; v++)
        if (in_pool[v]) C += c.carry_tok[v];
      pool_C[k] = C;
    }
  };
  auto shock_lbf = [&]() {
    double out = 0;
    for (int k = 0; k < static_cast<int>(K.size()); k++) {
      const Cluster& c = K[k];
      if (!c.open || c.sparse || c.carry_total <= 0 || c.now_total <= 0)
        continue;
      if (use_pool) {
        const double C = pool_C[k];
        double N = 0;
        for (int v : slice_tok)
          if (in_pool[v]) N += c.now_tok[v];
        if (C <= 0 || N <= 0) continue;
        double d = 0;
        for (int side = 0; side < 2; side++) {
          const double st = (side == 0 ? flux_tight : tight) *
                            (dormant_on ? dormant(c) : 1.0);
          const double f = st / C + rho;
          const double A = st + rho * C;
          double l = lgam(A + pool_M) - lgam(A + N + pool_M);
          for (int v : slice_tok) {
            const double n = c.now_tok[v];
            if (n == 0 || !in_pool[v]) continue;
            const double a = f * c.carry_tok[v] + pool_b;
            l += lgam(a + n) - lgam(a);
          }
          d += side == 0 ? l : -l;
        }
        out += d;
        continue;
      }
      double d = 0;
      for (int side = 0; side < 2; side++) {
        const double st = (side == 0 ? flux_tight : tight) *
                          (dormant_on ? dormant(c) : 1.0);
        const double f = st / c.carry_total + rho;
        const double A = st + rho * c.carry_total;
        double l = lgam(A + Vb) - lgam(A + c.now_total + Vb);
        for (int v : slice_tok) {
          const double n = c.now_tok[v];
          if (n == 0) continue;
          const double a = f * c.carry_tok[v] + b;
          l += lgam(a + n) - lgam(a);
        }
        d += side == 0 ? l : -l;
      }
      out += d;
    }
    return out;
  };

  // ---- Forward-only merges -------------------------------------------------
  // As the JavaScript's mergeStep (10 Dec 2026); off unless `merge`.
  //
  // Once slice t is fitted and carried forward, two open clusters that have run
  // side by side (observations in the same merge_min_weeks of the last
  // merge_window slices, merge_min_lists each) with close centres (cosine of
  // mean counts >= merge_cos) are tested one cluster against two on those
  // observations: the DP partition prior, the Dirichlet-multinomial item
  // marginal (copies scaled by merge_evidence) and the label marginal at
  // label_weight. If log BF > merge_margin, the smaller goes on as part of the
  // bigger from slice t + 1: its carried counts are added and it is closed. No
  // observation is relabelled; the merge is recorded. Name guard: two clusters
  // that both have merge_names_min_lists observations in the window, most of
  // them labelled, are merged only if their label shares overlap by merge_names
  // (Inf: never; NaN: no guard).
  std::vector<int> mg_slice, mg_from, mg_into;
  // Clusters closed for good at the end of a slice (18 Dec 2026), and why: 0
  // its carried size fell below min_mass, 1 it was away from the revival pool
  // longer than revive_max_days. Recorded only; nothing reads them here.
  // Merges are listed with the merges, not here.
  std::vector<int> cs_slice, cs_id, cs_why;
  // Accepted split-merge splits whose new cluster still has observations at the
  // end of the slice.
  std::vector<int> sp_slice, sp_from, sp_into;
  std::vector<double> mg_cos, mg_bf;
  struct MGroup {
    int k = 0, n = 0, named = 0;
    // summed observation weights (used only with weights)
    double wsum = 0;
    double X = 0, norm = 1, ml = 0, mn = 0;
    // tokens, labels and slices in order of first appearance
    std::vector<int> tok, lab, at;
    std::vector<double> x, lc;  // their counts
    std::unordered_map<int, int> ti, li;
  };
  auto ml_items = [&](const std::vector<double>& xs, double X) {
    double s = lgam(Vb) - lgam(X + Vb);
    for (double v : xs) s += lgam(b + v) - lgam_b;
    return s;
  };
  auto ml_labels = [&](const std::vector<double>& cs) {
    double s = lgam(Lt * lb), N = 0;
    for (double c : cs) {
      s += lgam(lb + c) - lgam(lb);
      N += c;
    }
    return s - lgam(N + Lt * lb);
  };
  auto merge_step = [&](int t) {
    const int W = std::min(merge_window, t + 1);
    std::vector<MGroup> gs;
    std::unordered_map<int, int> gi;
    for (int u = t - W + 1; u <= t; u++) {
      for (int i : by_slice[u]) {
        const int k = z[i];
        // pooled lineages (revival) take no part in merges
        if (k < 0 || !K[k].open || K[k].pooled) continue;
        auto it = gi.find(k);
        if (it == gi.end()) {
          it = gi.emplace(k, static_cast<int>(gs.size())).first;
          gs.emplace_back();
          gs.back().k = k;
        }
        MGroup& g = gs[it->second];
        const Obs& o = obs[i];
        g.n++;
        if (weighted) g.wsum += w[i];
        g.X += merge_evidence * o.total;
        if (std::find(g.at.begin(), g.at.end(), u) == g.at.end())
          g.at.push_back(u);
        for (size_t j = 0; j < o.tok.size(); j++) {
          auto jt = g.ti.find(o.tok[j]);
          if (jt == g.ti.end()) {
            g.ti.emplace(o.tok[j], static_cast<int>(g.tok.size()));
            g.tok.push_back(o.tok[j]);
            g.x.push_back(merge_evidence * o.val[j]);
          } else
            g.x[jt->second] += merge_evidence * o.val[j];
        }
        for (int l : bag[i]) {
          auto lt = g.li.find(l);
          if (lt == g.li.end()) {
            g.li.emplace(l, static_cast<int>(g.lab.size()));
            g.lab.push_back(l);
            g.lc.push_back(1);
          } else
            g.lc[lt->second] += 1;
        }
        if (!bag[i].empty()) g.named++;
      }
    }
    std::vector<MGroup*> G;
    for (MGroup& g : gs)
      if (g.n >= merge_min_lists &&
          static_cast<int>(g.at.size()) >= merge_min_weeks)
        G.push_back(&g);
    std::sort(G.begin(), G.end(),
              [](const MGroup* p, const MGroup* q) { return p->k < q->k; });
    for (MGroup* g : G) {
      double s = 0;
      for (double v : g->x) s += (v / g->n) * (v / g->n);
      g->norm = std::sqrt(s);
      if (g->norm == 0) g->norm = 1;
      g->ml = ml_items(g->x, g->X);
      g->mn =
          lam > 0 && Lt
              ? (acc_on ? acc_lml(g->lab.data(), g->lc.data(), g->lab.size())
                        : ml_labels(g->lc))
              : 0;
    }
    struct Cand {
      int a, b, nA, nB;
      double cos, bf;
    };
    std::vector<Cand> cands;
    for (size_t a = 0; a < G.size(); a++) {
      for (size_t c = a + 1; c < G.size(); c++) {
        const MGroup& A = *G[a];
        const MGroup& B = *G[c];
        int both = 0;
        for (int u : A.at)
          if (std::find(B.at.begin(), B.at.end(), u) != B.at.end()) both++;
        if (both < merge_min_weeks) continue;
        double dot = 0;
        for (size_t j = 0; j < A.tok.size(); j++) {
          auto jt = B.ti.find(A.tok[j]);
          if (jt != B.ti.end()) {
            dot += weighted ? (A.x[j] / A.wsum) * (B.x[jt->second] / B.wsum)
                            : (A.x[j] / A.n) * (B.x[jt->second] / B.n);
          }
        }
        const double cos = dot / A.norm / B.norm;
        if (cos < merge_cos) continue;
        if (!ISNAN(merge_names) && A.n >= merge_names_min_lists &&
            B.n >= merge_names_min_lists && 2 * A.named >= A.n &&
            2 * B.named >= B.n) {
          double overlap = 0;
          for (size_t l = 0; l < A.lab.size(); l++) {
            auto lt = B.li.find(A.lab[l]);
            if (lt != B.li.end())
              overlap +=
                  std::min(A.lc[l] / A.named, B.lc[lt->second] / B.named);
          }
          if (overlap < merge_names) continue;
        }
        std::vector<double> xs(A.x);
        for (size_t j = 0; j < B.tok.size(); j++) {
          auto jt = A.ti.find(B.tok[j]);
          if (jt != A.ti.end())
            xs[jt->second] += B.x[j];
          else
            xs.push_back(B.x[j]);
        }
        const double crp = weighted ? lgam(A.wsum + B.wsum) - lgam(A.wsum) -
                                          lgam(B.wsum) - std::log(alpha)
                                    : lgam(A.n + B.n) - lgam(A.n) - lgam(B.n) -
                                          std::log(alpha);
        const double cards = ml_items(xs, A.X + B.X) - A.ml - B.ml;
        double nm = 0;
        if (lam > 0 && Lt) {
          std::vector<double> ls(A.lc);
          std::vector<int> ll(A.lab);
          for (size_t l = 0; l < B.lab.size(); l++) {
            auto lt = A.li.find(B.lab[l]);
            if (lt != A.li.end())
              ls[lt->second] += B.lc[l];
            else {
              ls.push_back(B.lc[l]);
              ll.push_back(B.lab[l]);
            }
          }
          nm = lam * ((acc_on ? acc_lml(ll.data(), ls.data(), ll.size())
                              : ml_labels(ls)) -
                      A.mn - B.mn);
        }
        const double bf = crp + cards + nm;
        // Sorted by the log Bayes factor rounded to 2 decimals, as the
        // JavaScript records it.
        if (bf > merge_margin)
          cands.push_back({A.k, B.k, A.n, B.n, std::round(cos * 1e4) / 1e4,
                           std::round(bf * 100) / 100});
      }
    }
    std::stable_sort(cands.begin(), cands.end(),
                     [](const Cand& p, const Cand& q) {
                       if (p.bf != q.bf) return p.bf > q.bf;
                       if (p.a != q.a) return p.a < q.a;
                       return p.b < q.b;
                     });
    std::vector<char> done(K.size(), 0);
    for (const Cand& r : cands) {
      if (done[r.a] || done[r.b]) continue;
      const int A = r.nB > r.nA ? r.b : r.a, B = r.nB > r.nA ? r.a : r.b;
      done[A] = done[B] = 1;
      Cluster& ca = K[A];
      Cluster& cb = K[B];
      for (int v = 0; v < V; v++) ca.carry_tok[v] += cb.carry_tok[v];
      ca.carry_total += cb.carry_total;
      ca.mass += cb.mass;
      ca.silent = std::min(ca.silent, cb.silent);
      // Revival counts: the merged lineage's observations are the survivor's
      // now (they count towards revive_min_obs and the revival weight).
      ca.n_seen += cb.n_seen;
      ca.n_obs += cb.n_obs;
      for (int l = 0; l < L; l++) ca.carry_lab[l] += cb.carry_lab[l];
      ca.carry_lab_total += cb.carry_lab_total;
      if (use_acc) {
        for (int l : ac[B].seen) {
          if (!ac[A].in[l]) {
            ac[A].in[l] = 1;
            ac[A].seen.push_back(l);
          }
        }
        ac[A].dirty = true;
      }
      for (int v = 0; v < V; v++) {
        if (cb.pos[v] >= 0) {
          cb.tot[v] = 0;
          sync(B, v);
        }
      }
      cb.open = false;
      cb.free_labels();
      if (use_acc) ac[B] = AccCache();
      std::vector<double>().swap(cb.carry_tok);
      std::vector<double>().swap(cb.now_tok);
      std::vector<double>().swap(cb.tot);
      std::vector<double>().swap(cb.lgt);
      std::vector<int>().swap(cb.pos);
      mg_slice.push_back(t + 1);
      mg_from.push_back(B);
      mg_into.push_back(A);
      mg_cos.push_back(r.cos);
      mg_bf.push_back(r.bf);
    }
  };

  // ---- Fit, slice by slice -------------------------------------------------
  std::vector<int> out_slice, out_id;
  std::vector<double> out_n, out_w, out_carried;
  IntegerVector slice_n(T);
  // scratch: summed token counts of a label group
  std::vector<double> group_count(V, 0.0);
  // scratch: tokens with group_count != 0
  std::vector<int> group_tok;
  std::vector<double> group_absent;  // per group token: see the group start

  const auto started = std::chrono::steady_clock::now();
  // carry_asked: this slice's pooled item mix, and the items seen in the fitted
  // observations of earlier slices.
  std::vector<double> slice_mix(carry_asked ? V : 0, 0.0);
  std::vector<char> seen_tok(carry_asked ? V : 0, 0);
  double mix_all = 0, mix_new = 0;

  // Resume: restore the saved state exactly (see the top). Cluster indices are
  // kept, closed clusters as empty placeholders, so a resumed fit numbers and
  // orders its clusters as the uninterrupted fit does.
  if (resuming) {
    // R's generator is put back by with_sampler_rng(), before this call.
    if (rng.use_mulberry) {
      rng.mulberry.a = static_cast<uint32_t>(as<double>(resume["rng"]));
    }
    const int nK = as<int>(resume["n_clusters"]);
    IntegerVector r_open = resume["open"];
    NumericVector r_mass = resume["mass"], r_ct = resume["carry_total"],
                  r_clt = resume["carry_lab_total"];
    IntegerVector r_tp = resume["tok_ptr"], r_ti = resume["tok_idx"];
    NumericVector r_tv = resume["tok_val"];
    IntegerVector r_lp = resume["lab_ptr"], r_li = resume["lab_idx"];
    NumericVector r_lv = resume["lab_val"];
    IntegerVector r_ap = resume["acc_ptr"], r_as = resume["acc_seen"];
    IntegerVector r_seen = resume["seen_tok"];
    // Slices each open cluster has gone without observations: only kept by a
    // fit with dormant_half_life (0 for all otherwise).
    IntegerVector r_silent = resume.containsElementNamed("silent")
                                 ? IntegerVector(resume["silent"])
                                 : IntegerVector();
    // Observations so far and pool membership: only kept by a fit with revival.
    NumericVector r_seen_n = resume.containsElementNamed("n_seen")
                                 ? NumericVector(resume["n_seen"])
                                 : NumericVector();
    IntegerVector r_pooled = resume.containsElementNamed("pooled")
                                 ? IntegerVector(resume["pooled"])
                                 : IntegerVector();
    // Observations counted and the pool's frozen fading: kept since the
    // revival rework (18 Dec 2026). A state saved before it continues with the
    // weighted count and the full carry it had then (lineage_update() warns).
    NumericVector r_obs_n = resume.containsElementNamed("n_obs")
                                ? NumericVector(resume["n_obs"])
                                : NumericVector();
    NumericVector r_fade = resume.containsElementNamed("fade")
                               ? NumericVector(resume["fade"])
                               : NumericVector();
    K.reserve(nK);
    for (int k = 0; k < nK; k++) {
      K.emplace_back(V, L, lgam_b, false);
      K.back().open = false;
      K.back().free_labels();
      if (use_acc) ac.emplace_back();
      in_list.push_back(0);
    }
    for (R_xlen_t q = 0; q < r_open.size(); q++) {
      const int k = r_open[q];
      if (k < 0 || k >= nK)
        Rcpp::stop("the saved state names a cluster out of range");
      Cluster c(V, L, lgam_b, true);
      c.mass = r_mass[q];
      c.carry_total = r_ct[q];
      if (r_silent.size()) c.silent = r_silent[q];
      if (r_seen_n.size()) c.n_seen = r_seen_n[q];
      c.n_obs = r_obs_n.size() ? r_obs_n[q] : c.n_seen;
      if (r_fade.size()) c.fade = r_fade[q];
      if (r_pooled.size()) c.pooled = r_pooled[q] != 0;
      c.carry_lab_total = r_clt[q];
      for (int e = r_tp[q]; e < r_tp[q + 1]; e++)
        c.carry_tok[r_ti[e]] = r_tv[e];
      for (int e = r_lp[q]; e < r_lp[q + 1]; e++)
        c.carry_lab[r_li[e]] = r_lv[e];
      K[k] = std::move(c);
      in_list[k] = 1;
      open_list.push_back(k);
      if (use_acc) {
        ac[k].in.assign(L, 0);
        for (int e = r_ap[q]; e < r_ap[q + 1]; e++) {
          ac[k].in[r_as[e]] = 1;
          ac[k].seen.push_back(r_as[e]);
        }
      }
    }
    if (carry_asked)
      for (int v : r_seen) seen_tok[v] = 1;
    for (int g = 0; g < n_ghost; g++) z[n_in + g] = g_z[g];
  }

  for (int t = start_slice; t < T; t++) {
    if (t % 8 == 0) checkUserInterrupt();
    const std::vector<int>& E = by_slice[t];

    // Forward smoothing: the tokens and labels seen by this slice.
    if (forward) {
      int Vt = 0;
      for (int v = 0; v < V; v++) Vt += tok_first[v] <= t;
      Vb = Vt * b;
    }
    if (forward_labels) {
      Lt = labels_at(t);
      acc_on = use_acc && Lt >= 2;
      acc_logL = std::log(static_cast<double>(std::max(Lt, 1)));
      if (use_acc && acc_c_in < 0) {
        acc_c = -acc_c_in * Lt;
        acc_lgc = Lt ? lgam(acc_c) : 0;
      }
      if (use_acc) {
        std::fill(acc_m.begin(), acc_m.end(), 0.0);
        for (int l = 0; l < Lt; l++) acc_m[acc_grp[l]] += 1;
      }
    }

    // The label-accuracy prior of this slice (it can drift); every cluster's
    // cached marginal is stale.
    if (use_acc) {
      if (acc_on) acc_set(t0 + t * slice_days);
      for (AccCache& a : ac) a.dirty = true;
    }

    if (revive_on) set_revival_lifts();

    // Rescale each open cluster's carried mix to total `strength`, so the prior
    // is equally firm however much mass the cluster has carried. In a flux
    // slice it is weaker, to let lineages change faster. With shock detection
    // the slice starts at the normal carry (so held-out "ahead" scores do not
    // know whether a shock is coming); the switch is set below, before the
    // slice is fitted.
    const double strength = (!detect && flux[t]) ? flux_tight : tight;
    strength_key = R_NaN;  // the loop below rescales every carried mix
    // carry_asked: the carried mix is rescaled over the items asked this slice
    // (those in its fitted observations), and items asked for the first time
    // get every lineage the same prior, this slice's pooled mix of them, with
    // the weight they have in that mix. New items then favour no lineage, old
    // or new, and items no longer asked hold no prior weight. (rho is 0
    // whenever carry_asked is set.)
    if (carry_asked) {
      std::fill(slice_mix.begin(), slice_mix.end(), 0.0);
      for (int i : E) {
        const Obs& o = obs[i];
        for (size_t j = 0; j < o.tok.size(); j++)
          slice_mix[o.tok[j]] += o.val[j];
      }
      mix_all = 0;
      mix_new = 0;
      for (int v = 0; v < V; v++) {
        mix_all += slice_mix[v];
        if (!seen_tok[v]) mix_new += slice_mix[v];
      }
    }
    for (int k = 0; k < static_cast<int>(K.size()); k++) {
      Cluster& c = K[k];
      if (!c.open) continue;
      const double strength_k = dormant_on ? strength * dormant(c) : strength;
      if (carry_asked && c.carry_total > 0 && mix_all > 0) {
        double cp = 0;
        for (int v = 0; v < V; v++) {
          if (slice_mix[v] > 0 && seen_tok[v]) cp += c.carry_tok[v];
        }
        const double w_new = cp > 0 ? mix_new / mix_all : 1.0;
        for (int v = 0; v < V; v++) {
          double x = 0;
          if (slice_mix[v] > 0) {
            if (cp > 0 && seen_tok[v]) {
              x = strength_k * (1 - w_new) * c.carry_tok[v] / cp;
            } else if (!seen_tok[v] || cp == 0) {
              x = strength_k * slice_mix[v] / mix_all;
            }
          }
          if (x != c.tot[v]) {
            c.tot[v] = x;
            c.lgt[v] = lgt_table.get(x + b);
            sync(k, v);
          }
        }
        c.lik_total = strength_k;
        continue;
      }
      const double f = c.carry_total > 0 ? strength_k / c.carry_total : 0;
      each_rescaled_token(c, [&](int v) {
        const double x = (f + rho) * c.carry_tok[v];
        if (x != c.tot[v]) {
          c.tot[v] = x;
          c.lgt[v] = lgt_table.get(x + b);
          sync(k, v);
        }
      });
      c.lik_total = c.carry_total > 0 ? strength_k + rho * c.carry_total : 0;
    }

    // The base measure for new clusters: the pooled mix of the previous slice's
    // fitted observations (slice 0's own for slice 0), scaled to total S0. An
    // empty previous slice leaves it as it was.
    if (use_base) {
      const std::vector<int>& src = by_slice[t > 0 ? t - 1 : 0];
      if (!src.empty()) {
        std::fill(base.begin(), base.end(), 0.0);
        double X = 0;
        for (int i : src) {
          const Obs& o = obs[i];
          X += o.total;
          for (size_t j = 0; j < o.tok.size(); j++) base[o.tok[j]] += o.val[j];
        }
        if (X > 0) {
          for (int v = 0; v < V; v++) base[v] *= S0 / X;
        }
      } else if (t == 0) {
        // slice 0 all held out: flat until one is fitted
        std::fill(base.begin(), base.end(), S0 / V);
      }
    }

    for (int i : by_slice[t]) set_new_ll(i);
    for (int i : held_by_slice[t]) set_new_ll(i);

    // Held-out observations are scored before the slice is fitted ("ahead") and
    // after ("within").
    for (int i : held_by_slice[t]) ahead[i] = predict(i);

    // Shock detection: the slice's switch starts on (weak carry), so a lineage
    // that changed is not cut by a strong prior before the evidence is weighed;
    // each sweep then draws it from its conditional.
    bool shock = false;
    double shock_psum = 0;
    double shock_lsum = 0;
    int shock_draws = 0;
    if (detect && t > 0 && !E.empty()) {
      if (use_pool) {
        pool_n[t] = set_pool(t);
        set_pool_C();
      }
      shock = true;
      set_strength(flux_tight);
    }

    if (!E.empty()) {
      std::vector<int> order(E);
      if (revive_on) detach_frozen();

      if (t == 0) {
        // Nothing to carry yet: start with one cluster per label, and one per
        // unlabelled observation.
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
      } else if (!group_start) {
        // group_start off (groupStart: false in the JavaScript): every
        // observation is drawn one at a time from its conditional given the
        // carried clusters, labels or not.
        for (int i : order) {
          const int k = draw(i);
          z[i] = k;
          add(k, i, 1);
        }
      } else {
        // Label-guided initialisation. Observations sharing a label go in
        // together, biggest group first, to whichever live cluster gives the
        // group the best joint marginal likelihood, or to a new cluster if that
        // scores higher. Unlabelled observations are then drawn one at a time.
        // The sweeps below can still move anyone; this only decides where the
        // chain starts.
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
        std::stable_sort(
            groups.begin(), groups.end(),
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

          // Speed (bit for bit; 15 Dec 2026): a cluster that holds none of
          // token v scores lgam(b + count) - lgam(b) for it, the same double
          // for every such cluster (0 + b is b). Most live clusters, the
          // revival pool above all, hold few of a group's tokens, so the term
          // is looked up once per group instead of once per cluster.
          group_absent.clear();
          for (int v : group_tok)
            group_absent.push_back(lgt_table.get(b + group_count[v]) - lgam_b);

          // Score of a new cluster: CRP term for g joining an empty table,
          // items, and the label.
          double best_score =
              std::log(alpha) + lgam(g) + lgam(S0 + Vb) - lgam(S0 + XG + Vb) +
              (lam > 0 ? lam * (acc_on ? acc_lml(&yl, &g, 1)
                                       : lgam(g + lb) - lgam(lb) +
                                             lgam(Lt * lb) - lgam(g + Lt * lb))
                       : 0);
          if (use_base) {
            for (int v : group_tok) {
              const double q = b + base[v];
              best_score += lgam(q + group_count[v]) - lgam(q);
            }
          } else {
            for (int v : group_tok)
              best_score += lgam(b + group_count[v]) - lgam_b;
          }

          int best = -1;
          list_live();
          for (int k : ks) {
            const Cluster& c = K[k];
            const double w = c.weight();
            double sc = lgam(w + g) - lgam(w) + lgam(c.lik_total + Vb) -
                        lgam(c.lik_total + XG + Vb);
            // lgam(T + b) is the cluster's cached lgt (kept equal to lgam(tot +
            // b) wherever tot changes), and lgam(T + b + count) comes from the
            // table by its argument: the same doubles as calling lgam. A token
            // the cluster holds none of takes the group's shared term.
            for (size_t u = 0; u < group_tok.size(); u++) {
              const int v = group_tok[u];
              const double tv = c.T(v), gv = c.G(v);
              if (tv == 0 && gv == lgam_b) {
                sc += group_absent[u];
              } else {
                sc += lgt_table.get(tv + b + group_count[v]) - gv;
              }
            }
            if (lam > 0 && acc_on) {
              sc += lam *
                    (acc_lml_k(k, false, yl, g) - acc_lml_k(k, false, -1, 0));
            } else if (lam > 0) {
              const double cc = c.carry_lab[yl] + c.now_lab[yl] + lb;
              const double N = c.carry_lab_total + c.now_lab_total + Lt * lb;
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

      // Gibbs sweeps, each in a fresh random order (Fisher-Yates, as in the
      // JavaScript), then the split-merge proposals, if any.
      use_near = split_merge > 0 && sm_near > 0 && E.size() > 1;
      if (use_near) nearest(E);
      // split-merge's log_slice and the shock switch read it
      if (split_merge > 0 || (detect && t > 0)) {
        std::vector<char> in_slice(V, 0);
        slice_tok.clear();
        for (int i : E) {
          for (int v : obs[i].tok) {
            if (!in_slice[v]) {
              in_slice[v] = 1;
              slice_tok.push_back(v);
            }
          }
        }
        std::sort(slice_tok.begin(), slice_tok.end());
      }
      // stop_after > 0: the slice's sweeps stop once no observation has moved
      // for that many sweeps in a row.
      std::vector<int> snap;
      if (stop_after > 0)
        for (int i : E) snap.push_back(z[i]);
      int still = 0;
      // greedy > 0: that many more sweeps after the sampled ones, each moving
      // every observation to its most probable cluster (iterated conditional
      // modes), without split-merge proposals. They end the slice at a local
      // mode of its log joint, so that observations between two lineages are
      // not placed by a coin toss (as a latent class model reports each
      // person's most probable class). Off (0), no extra sweep runs and fits
      // are bit for bit as before.
      for (int sw = 0; sw < sweeps + greedy; sw++) {
        greedy_now = sw >= sweeps;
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
        if (!greedy_now)
          for (int r = 0; r < split_merge; r++) sm_move(E);
        compact();
        if (detect && t > 0) {
          // Gibbs step for the switch given the slice's assignments: only the
          // carried clusters' item marginals depend on it. Prior odds
          // flux_detect : 1 - flux_detect.
          const double lbf = shock_lbf();
          shock_lsum += lbf;
          // Flat prior at temper 1 keeps the original expression, so those fits
          // stay bit for bit as before.
          const double lo =
              (!per_slice && flux_temper == 1)
                  ? lbf + std::log(flux_detect) - std::log1p(-flux_detect)
                  : flux_temper * lbf + (per_slice ? flux_logodds[t] : flat_lo);
          const double p = lo > 0 ? 1 / (1 + std::exp(-lo))
                                  : std::exp(lo) / (1 + std::exp(lo));
          shock_psum += p;
          shock_draws++;
          const bool next = rng() < p;
          if (next != shock) {
            shock = next;
            set_strength(shock ? flux_tight : tight);
          }
        }
        if (stop_after > 0) {
          bool same = true;
          for (size_t q = 0; q < E.size(); q++) {
            if (z[E[q]] != snap[q]) {
              same = false;
              snap[q] = z[E[q]];
            }
          }
          still = same ? still + 1 : 0;
          if (still >= stop_after) break;
        }
      }
      if (revive_on) {
        for (int i : E) frozen_score[i] = FrozenScores();
      }
    }

    greedy_now = false;

    // The slice's log joint, log p(items, assignments | earlier slices), at the
    // end of its sweeps: the sum of log_slice over its clusters (the CRP
    // numerators and the item marginals) less the CRP normaliser, sum over q of
    // log(alpha + carried mass + q). lineage_fit(restarts = ) keeps the run
    // whose summed log joint is highest. Labels enter as in log_slice. Reads
    // the state only and draws no random number, so fits are bit for bit as
    // before.
    if (!E.empty()) {
      std::vector<char> in_slice(V, 0);
      slice_tok.clear();
      for (int i : E) {
        for (int v : obs[i].tok) {
          if (!in_slice[v]) {
            in_slice[v] = 1;
            slice_tok.push_back(v);
          }
        }
      }
      std::sort(slice_tok.begin(), slice_tok.end());
      double lj = 0, M = 0;
      for (int k = 0; k < static_cast<int>(K.size()); k++) {
        if (!K[k].open) continue;
        const double m = K[k].mass + K[k].lift;
        if (m > 0) M += m;
        if (K[k].n_now > 0) lj += log_slice(k);
      }
      if (weighted) {
        // The normaliser with each observation counting its weight, in the
        // order E holds them.
        double before = 0;
        for (int i : E) {
          lj -= std::log(alpha + M + before);
          before += w[i];
        }
      } else {
        for (size_t q = 0; q < E.size(); q++)
          lj -= std::log(alpha + M + static_cast<double>(q));
      }
      log_joint[t] = lj;
    }

    if (detect) {
      flux[t] = shock ? 1 : 0;
      flux_p[t] =
          shock_draws > 0 ? shock_psum / shock_draws : (shock ? 1.0 : 0.0);
      if (shock_draws > 0) flux_lbf[t] = shock_lsum / shock_draws;
    }
    for (int i : held_by_slice[t]) within[i] = predict(i);
    slice_n[t] = static_cast<int>(E.size());

    // Record each cluster used in this slice, in order of its first
    // observation.
    int n_used = 0;
    {
      std::vector<char> seen(K.size(), 0);
      for (int i : E) {
        if (seen[z[i]]) continue;
        seen[z[i]] = 1;
        n_used++;
        out_slice.push_back(t);
        out_id.push_back(z[i]);
        out_n.push_back(weighted ? static_cast<double>(K[z[i]].members)
                                 : K[z[i]].n_now);
        if (weighted) out_w.push_back(K[z[i]].n_now);
        out_carried.push_back(K[z[i]].mass);
        if (K[z[i]].split_from >= 0) {
          sp_slice.push_back(t);
          sp_from.push_back(K[z[i]].split_from);
          sp_into.push_back(z[i]);
        }
      }
    }

    if (carry_asked) {
      for (int v = 0; v < V; v++) {
        if (slice_mix[v] > 0) seen_tok[v] = 1;
      }
    }

    if (verbose) {
      // Lineages open: all clusters still carried, used this slice or not.
      // Reads state only, so a verbose fit draws the same random numbers as a
      // quiet one.
      int n_open = 0;
      for (const Cluster& c : K) n_open += c.open ? 1 : 0;
      const double secs = std::chrono::duration<double>(
                              std::chrono::steady_clock::now() - started)
                              .count();
      Rprintf(
          "slice %d/%d: %d observations, %d lineages used, %d open, %.1fs "
          "elapsed\n",
          t + 1, T, static_cast<int>(E.size()), n_used, n_open, secs);
      R_FlushConsole();
    }

    // End of slice: fold this slice's counts into the carried ones and decay
    // everything by delta. Clusters whose carried mass has decayed below
    // min_mass are closed and their memory freed.
    //
    // Close dense cluster k for good: out of the Holders (a frozen pooled
    // lineage already is) and its memory freed.
    auto close_dense = [&](int k) {
      Cluster& c = K[k];
      for (int v = 0; v < V; v++) {
        if (c.pos[v] >= 0) {
          c.tot[v] = 0;
          sync(k, v);
        }
      }
      c.open = false;
      c.pooled = false;
      c.frozen = -1;
      std::vector<int>().swap(c.support);
      c.free_labels();
      if (use_acc) ac[k] = AccCache();
      std::vector<double>().swap(c.carry_tok);
      std::vector<double>().swap(c.now_tok);
      std::vector<double>().swap(c.tot);
      std::vector<double>().swap(c.lgt);
      std::vector<int>().swap(c.pos);
    };
    for (int k = 0; k < static_cast<int>(K.size()); k++) {
      Cluster& c = K[k];
      c.split_from = -1;
      if (!c.open) continue;

      // Revival: the lift is set afresh each slice. A pooled lineage with no
      // observation stays frozen until it has been away more than
      // revive_max_days, and is then closed; one with observations is an
      // ordinary lineage again. A lineage with revive_min_obs or more
      // observations (counted) is pooled instead of closed.
      c.lift = 0;
      if (c.pooled && c.n_now == 0) {
        // Observations that joined it this slice and left again can leave a
        // rounding residue in its slice counts (weighted counts do not always
        // cancel exactly): it has none, so they are cleared. Only one that was
        // attached can have any (a frozen one was never touched).
        if (c.frozen < 0) {
          std::fill(c.now_tok.begin(), c.now_tok.end(), 0.0);
          c.now_total = 0;
        }
        c.silent++;
        if (expired(c)) {
          close_dense(k);
          cs_slice.push_back(t);
          cs_id.push_back(k);
          cs_why.push_back(1);
        }
        continue;
      }
      c.pooled = false;
      // Observations this slice, counted: n_now is the weighted sum with
      // observation weights, and the count without them.
      const double counted = weighted ? c.members : c.n_now;
      const bool poolable = revive_on && c.n_obs + counted >= revive_min_obs;

      // A sparse cluster (opened this slice) that is about to close needs no
      // dense arrays: take it out of the Holders and free it. Any other is made
      // dense before its counts are folded in.
      if (c.sparse && delta * (c.mass + c.n_now) < min_mass && !poolable) {
        c.mass = delta * (c.mass + c.n_now);
        c.n_now = 0;
        c.members = 0;
        for (auto& kv : c.sp) {
          if (kv.second.pos >= 0) {
            kv.second.tot = 0;
            sync(k, kv.first);
          }
        }
        c.open = false;
        c.free_tokens();
        c.free_labels();
        if (use_acc) ac[k] = AccCache();
        cs_slice.push_back(t);
        cs_id.push_back(k);
        cs_why.push_back(0);
        continue;
      }
      c.make_dense(V);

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

      c.silent = c.n_now > 0 ? 0 : c.silent + 1;
      c.mass = delta * (c.mass + c.n_now);
      c.n_seen += c.n_now;
      c.n_obs += counted;
      c.n_now = 0;
      c.members = 0;

      if (c.mass < min_mass && poolable && !expired(c)) {
        // Into the revival pool: no carried size (its weight is the revival
        // share alone), its carried mix frozen from here at the faded strength
        // it has now (the one it would have next slice), and its label memory
        // scaled by revive_label_weight (0: none, so only its cards can bring
        // it back).
        c.fade = dormant_on ? dormant(c) : 1.0;
        c.pooled = true;
        c.mass = 0;
        if (revive_label_weight == 0) {
          std::fill(c.carry_lab.begin(), c.carry_lab.end(), 0.0);
          c.carry_lab_total = 0;
          // As a new cluster's (make): no names seen yet. The pooled lineage
          // is still scored, so its cache needs its per-name flags.
          if (use_acc) {
            ac[k] = AccCache();
            ac[k].in.assign(L, 0);
          }
        } else if (revive_label_weight != 1) {
          for (int l = 0; l < L; l++) c.carry_lab[l] *= revive_label_weight;
          c.carry_lab_total *= revive_label_weight;
          // the names it has held stay; their counts changed
          if (use_acc) ac[k].dirty = true;
        }
      } else if (c.mass < min_mass) {
        close_dense(k);
        cs_slice.push_back(t);
        cs_id.push_back(k);
        cs_why.push_back(0);
      }
    }
    if (merge && t + 1 < T) merge_step(t);
    compact();
  }

  // ---- The state to resume from (keep_state) -------------------------------
  // Everything a later slice reads from earlier ones: the generator, the
  // clusters (open ones with their carried counts, in open_list order, and how
  // many there have been), the items seen (carry_asked) and the vocabulary.
  // With merges, the merge step that would follow the last slice is taken now
  // (it draws no random number), so the state is the one the next slice would
  // start from; its merges are returned as pending, with the observations of
  // the last merge_window - 1 slices, which later merge steps still read.
  // mulberry32's state is the one number `rng`; with R's generator
  // fit_temporal() fills `rng` with the generator's state after this call.
  List state;
  if (keep_state) {
    List pending;
    if (merge) {
      const size_t m0 = mg_slice.size();
      merge_step(T - 1);
      compact();
      pending = List::create(
          _["slice"] = IntegerVector(mg_slice.begin() + m0, mg_slice.end()),
          _["merged"] = IntegerVector(mg_from.begin() + m0, mg_from.end()),
          _["into"] = IntegerVector(mg_into.begin() + m0, mg_into.end()),
          _["cos"] = NumericVector(mg_cos.begin() + m0, mg_cos.end()),
          _["log_bf"] = NumericVector(mg_bf.begin() + m0, mg_bf.end()));
      mg_slice.resize(m0);
      mg_from.resize(m0);
      mg_into.resize(m0);
      mg_cos.resize(m0);
      mg_bf.resize(m0);
    }
    std::vector<int> s_open, s_tp(1, 0), s_ti, s_lp(1, 0), s_li, s_ap(1, 0),
        s_as;
    std::vector<double> s_mass, s_ct, s_clt, s_tv, s_lv;
    std::vector<int> s_silent, s_pooled;
    std::vector<double> s_seen_n, s_obs_n, s_fade;
    for (int k : open_list) {
      const Cluster& c = K[k];
      if (!c.open) continue;
      s_silent.push_back(c.silent);
      s_seen_n.push_back(c.n_seen);
      s_obs_n.push_back(c.n_obs);
      s_fade.push_back(c.fade);
      s_pooled.push_back(c.pooled ? 1 : 0);
      s_open.push_back(k);
      s_mass.push_back(c.mass);
      s_ct.push_back(c.carry_total);
      s_clt.push_back(c.carry_lab_total);
      for (int v = 0; v < V; v++) {
        if (c.carry_tok[v] != 0) {
          s_ti.push_back(v);
          s_tv.push_back(c.carry_tok[v]);
        }
      }
      s_tp.push_back(static_cast<int>(s_ti.size()));
      for (int l = 0; l < L; l++) {
        if (c.carry_lab[l] != 0) {
          s_li.push_back(l);
          s_lv.push_back(c.carry_lab[l]);
        }
      }
      s_lp.push_back(static_cast<int>(s_li.size()));
      if (use_acc)
        for (int l : ac[k].seen) s_as.push_back(l);
      s_ap.push_back(static_cast<int>(s_as.size()));
    }
    std::vector<int> s_seen;
    if (carry_asked)
      for (int v = 0; v < V; v++)
        if (seen_tok[v]) s_seen.push_back(v);
    std::vector<int> gs, gz, gtp(1, 0), gt, glp(1, 0), gl;
    std::vector<double> gv, gw;
    if (merge) {
      for (int u = std::max(0, T - merge_window + 1); u < T; u++) {
        for (int i : by_slice[u]) {
          gs.push_back(u);
          gz.push_back(z[i]);
          if (weighted) gw.push_back(w[i]);
          for (size_t j = 0; j < obs[i].tok.size(); j++) {
            gt.push_back(obs[i].tok[j]);
            gv.push_back(obs[i].val[j]);
          }
          gtp.push_back(static_cast<int>(gt.size()));
          for (int l : bag[i]) gl.push_back(l);
          glp.push_back(static_cast<int>(gl.size()));
        }
      }
    }
    state = List::create(
        _["start"] = T, _["t0"] = t0,
        _["rng"] = static_cast<double>(rng.mulberry.a),
        _["vocab"] = wrap(vocab_keys), _["L"] = L,
        _["n_clusters"] = static_cast<int>(K.size()), _["open"] = wrap(s_open),
        _["mass"] = wrap(s_mass), _["carry_total"] = wrap(s_ct),
        _["carry_lab_total"] = wrap(s_clt), _["tok_ptr"] = wrap(s_tp),
        _["tok_idx"] = wrap(s_ti), _["tok_val"] = wrap(s_tv),
        _["lab_ptr"] = wrap(s_lp), _["lab_idx"] = wrap(s_li),
        _["lab_val"] = wrap(s_lv), _["acc_ptr"] = wrap(s_ap),
        _["acc_seen"] = wrap(s_as), _["seen_tok"] = wrap(s_seen),
        _["pending_merges"] = pending);
    // Only with dormant_half_life, so a state saved without it is unchanged.
    if (dormant_on || revive_on) state["silent"] = wrap(s_silent);
    // Only with revival, likewise.
    if (revive_on) {
      state["n_seen"] = wrap(s_seen_n);
      state["n_obs"] = wrap(s_obs_n);
      state["pooled"] = wrap(s_pooled);
      state["fade"] = wrap(s_fade);
    }
    if (merge) {
      state["ghost_slice"] = wrap(gs);
      state["ghost_z"] = wrap(gz);
      state["ghost_tok_ptr"] = wrap(gtp);
      state["ghost_tok"] = wrap(gt);
      state["ghost_val"] = wrap(gv);
      state["ghost_lab_ptr"] = wrap(glp);
      state["ghost_lab"] = wrap(gl);
      if (weighted) state["ghost_w"] = wrap(gw);
    }
  }

  LogicalVector flux_out(T);
  for (int t = 0; t < T; t++) flux_out[t] = flux[t];
  NumericVector flux_p_out(flux_p.begin(), flux_p.end());

  List out = List::create(
      _["z"] = wrap(z), _["slice"] = wrap(slice), _["slice_n"] = slice_n,
      _["flux"] = flux_out, _["flux_p"] = flux_p_out,
      _["flux_lbf"] = wrap(flux_lbf), _["log_joint"] = wrap(log_joint),
      _["flux_pool_n"] = wrap(pool_n), _["t0"] = t0,
      _["cl_slice"] = wrap(out_slice), _["cl_id"] = wrap(out_id),
      _["cl_n"] = wrap(out_n), _["cl_carried"] = wrap(out_carried),
      _["ahead"] = ahead, _["within"] = within, _["V"] = V, _["delta"] = delta,
      _["merges"] =
          List::create(_["slice"] = wrap(mg_slice), _["merged"] = wrap(mg_from),
                       _["into"] = wrap(mg_into), _["cos"] = wrap(mg_cos),
                       _["log_bf"] = wrap(mg_bf)),
      _["splits"] =
          List::create(_["slice"] = wrap(sp_slice), _["from"] = wrap(sp_from),
                       _["into"] = wrap(sp_into)),
      _["split_merge"] =
          List::create(_["tried"] = IntegerVector(sm_tried, sm_tried + 3),
                       _["taken"] = IntegerVector(sm_taken, sm_taken + 3),
                       _["guarded"] = sm_guarded));
  // (List::create takes at most 20 entries.)
  out["closed"] = List::create(_["slice"] = wrap(cs_slice),
                               _["id"] = wrap(cs_id), _["why"] = wrap(cs_why));
  if (keep_state) out["state"] = state;
  if (weighted) out["cl_w"] = wrap(out_w);
  return out;
}
