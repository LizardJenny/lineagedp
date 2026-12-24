// Pieces shared by the two samplers (dptemporal.cpp, variants.cpp): the
// random number generators, the JavaScript's lgamma, sampling from log weights,
// and the tokeniser. All but R's generator are bit-for-bit ports, so that fits
// with rng = "mulberry32" agree with the JavaScript to the last draw.

#ifndef LINEAGEDP_COMMON_H
#define LINEAGEDP_COMMON_H

#include <Rcpp.h>

#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <unordered_map>
#include <vector>

using namespace Rcpp;

namespace {

// mulberry32, bit for bit as in dpcluster.js. It repeats after 2^32 draws and
// gives only 44% of the 32-bit values (counted over all its states), so it is
// kept only to repeat fits made with it (rng = "mulberry32").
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

// The samplers' uniform draws: R's generator, or mulberry32. R's is seeded, and
// put back as the caller had it, by with_sampler_rng() in R/rng.R; the samplers
// take mulberry32's seed, or NA for R's generator. Draw on R's thread only.
struct Uniform {
  bool use_mulberry;
  Mulberry mulberry;

  explicit Uniform(double mulberry_seed)
      : use_mulberry(!ISNAN(mulberry_seed)),
        mulberry(use_mulberry ? static_cast<uint32_t>(mulberry_seed) : 0u) {}

  double operator()() { return use_mulberry ? mulberry() : unif_rand(); }
};

const double HALF_LOG_2PI = 0.5 * std::log(2 * M_PI);

// lgamma as the JavaScript computes it: shift x up to 7 or more, then a
// Stirling series. std::lgamma differs in the last few bits, which is enough to
// change draws, so we keep this one.
inline double lgam(double x) {
  double shift = 1;
  while (x < 7) {
    shift *= x;
    x += 1;
  }
  const double z = 1 / (x * x);
  const double series =
      1.0 / 12 - z * (1.0 / 360 - z * (1.0 / 1260 - z / 1680));
  const double s =
      (x - 0.5) * std::log(x) - x + HALF_LOG_2PI + (1 / x) * series;
  return shift == 1 ? s : s - std::log(shift);
}

// A small direct-mapped cache of lgam by argument. get(x) returns exactly
// lgam(x): a slot is reused only when it holds the same double. clear() empties
// it in O(slots touched).
struct LgamCache {
  static const int SLOTS = 1024;
  double key[SLOTS], val[SLOTS];
  int used[SLOTS];
  int n_used = 0;
  LgamCache() {
    for (int q = 0; q < SLOTS; q++) key[q] = R_NaN;
  }
  // `more` (optional): where to look up a value this cache does not hold,
  // instead of computing it. Any object whose get(x) returns exactly lgam(x),
  // such as an LgamTable.
  template <class More = LgamCache>
  double get(double x, More* more = nullptr) {
    // NaN marks an empty slot, so it is never stored
    if (x != x) return lgam(x);
    uint64_t bits;
    std::memcpy(&bits, &x, sizeof bits);
    bits ^= bits >> 29;
    bits *= 0xbf58476d1ce4e5b9ULL;
    bits ^= bits >> 32;
    const int q = static_cast<int>(bits & (SLOTS - 1));
    if (key[q] == x) return val[q];
    // first use of the slot since clear()
    if (key[q] != key[q]) used[n_used++] = q;
    key[q] = x;
    val[q] = more ? more->get(x) : lgam(x);
    return val[q];
  }
  void clear() {
    for (int u = 0; u < n_used; u++) key[used[u]] = R_NaN;
    n_used = 0;
  }
};

// A larger direct-mapped table of lgam by argument that is never cleared (lgam
// is a pure function, so a stored value stays right). get(x) returns exactly
// lgam(x): a slot is reused only when it holds the same double. For arguments
// that come back across many calls, such as a token's count in a cluster as
// observations are taken out and put back during split-merge scans.
struct LgamTable {
  static const int BITS = 14;
  static const int SLOTS = 1 << BITS;
  // Key and value side by side, so a lookup touches one cache line.
  struct Slot {
    double key, val;
  };
  uint64_t mask;
  std::vector<Slot> slot;
  explicit LgamTable(int bits = BITS)
      : mask((uint64_t(1) << bits) - 1),
        slot(size_t(1) << bits, Slot{R_NaN, 0.0}) {}
  double get(double x) {
    uint64_t bits;
    std::memcpy(&bits, &x, sizeof bits);
    bits ^= bits >> 29;
    bits *= 0xbf58476d1ce4e5b9ULL;
    bits ^= bits >> 32;
    Slot& e = slot[static_cast<size_t>(bits & mask)];
    // never true for NaN, so NaN is never stored as a hit
    if (e.key == x) return e.val;
    const double g = lgam(x);
    if (x == x) {
      e.key = x;
      e.val = g;
    }
    return g;
  }
};

// std::log(num / den) by its two arguments, in a direct-mapped table that is
// never cleared (log is a pure function). get(num, den) returns exactly
// std::log(num / den): a slot is reused only when it holds the same two
// doubles. For the label term of a draw, which every live cluster computes for
// every observation though few clusters' label counts change between two draws.
struct LogRatioTable {
  static const int BITS = 14;
  static const int SLOTS = 1 << BITS;
  struct Slot {
    double num, den, val;
  };
  std::vector<Slot> slot;
  LogRatioTable() : slot(SLOTS, Slot{R_NaN, R_NaN, 0.0}) {}
  double get(double num, double den) {
    uint64_t a, b;
    std::memcpy(&a, &num, sizeof a);
    std::memcpy(&b, &den, sizeof b);
    uint64_t h = a ^ (b * 0x9e3779b97f4a7c15ULL);
    h ^= h >> 29;
    h *= 0xbf58476d1ce4e5b9ULL;
    h ^= h >> 32;
    Slot& e = slot[static_cast<size_t>(h & (SLOTS - 1))];
    if (e.num == num && e.den == den) return e.val;  // never true for NaN
    const double g = std::log(num / den);
    if (num == num && den == den) {
      e.num = num;
      e.den = den;
      e.val = g;
    }
    return g;
  }
};

// Draw an index from unnormalised log probabilities lp[0..n). Overwrites lp.
inline int sample_log(std::vector<double>& lp, int n, Uniform& rng) {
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
  // token ids, in the order they first appear in the observation's rows
  std::vector<int> tok;
  std::vector<double> val;  // weighted count of each token
  double total = 0;         // sum of val
};

// Turn the rows (observation index, token key, weighted count) into one sparse
// vector per observation. Token ids are handed out in order of first appearance
// across all rows; V is set to their number. Rows with zero weight are dropped
// (an item can be given weight 0 to ignore it).
//
// `seed` (optional) is a vocabulary to start from: its keys get ids 0, 1, ...
// in order, whether or not any row holds them, and new keys follow
// (lineage_update() continues a fit with the vocabulary it ended with). `keys`
// (optional) receives every key, by id.
inline std::vector<Obs> tokenise(const IntegerVector& row_obs,
                                 const CharacterVector& row_key,
                                 const NumericVector& row_x, int n, int& V,
                                 const CharacterVector* seed = nullptr,
                                 std::vector<std::string>* keys = nullptr) {
  std::vector<Obs> obs(n);
  std::unordered_map<std::string, int> vocab;
  if (keys) keys->clear();
  if (seed) {
    for (R_xlen_t q = 0; q < seed->size(); q++) {
      const std::string key = as<std::string>((*seed)[q]);
      if (vocab.emplace(key, static_cast<int>(vocab.size())).second && keys)
        keys->push_back(key);
    }
  }
  // token id -> position within obs[i]
  std::vector<std::unordered_map<int, int>> where(n);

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
      if (keys) keys->push_back(key);
    } else {
      t = it->second;
    }

    // The same token twice in one observation (an item listed on two rows) is
    // summed.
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
  V = static_cast<int>(vocab.size());
  return obs;
}

}  // namespace

#endif
