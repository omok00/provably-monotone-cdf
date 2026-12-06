#pragma once
// Canonical-threshold rounding: a monotone, nearly correctly rounded binary64
// evaluation of any non-decreasing F : binary64 -> [0, 1], built from rigorous
// enclosures of F, with no table-maker's-dilemma analysis.
//
// Setting.  Let Y be the binary64 values in [0, 1] and, for consecutive
// a < b in Y, let mu(a) = (a + b)/2 be the rounding midpoint and
// eps(a) = (b - a) 2^-R the tolerance (R >= 2).  For every midpoint the
// canonical predicate
//     P_a(t) = "F(t) >= mu(a)", decided from enclosures of F(t)
// returns true only if F(t) >= mu - eps and false only if F(t) < mu + eps
// (it answers exactly when the enclosure does not straddle mu, and otherwise
// refines until the width is <= eps, where both answers are admissible).
// P_a(-inf) = false and P_a(+inf) = true.  The canonical threshold s(a) is the
// result of bisection over the ordered binary64 inputs with that predicate:
//     P_a(pred s) = false,  P_a(s) = true.
// s(a) depends only on a (and on the fixed oracle, R and precision schedule),
// never on the input being evaluated.
//
// Output.  A(x) = y_c(x) where c(x) = #{ a : s(a) <= x } counts the midpoints
// whose threshold has been passed.  Hence
//   * A is non-decreasing (c is a count of conditions s <= x);
//   * |A(x) - F(x)| <= (local spacing)/2 + eps, and A(x) = RN(F(x)) whenever
//     F(x) is farther than eps from every midpoint (not a tie).
// Evaluating A(x) needs one enclosure of F(x).  A midpoint is classified
// without its threshold when the enclosure [l, u] of F(x) satisfies
//   l >= mu + eps  (then s <= x)   or   u < mu - eps  (then x < s);
// only otherwise is s(a) computed (bisection, about 64 predicate calls).
// The enclosure of F(x) itself need not be canonical: only thresholds are.
//
// The proofs are in docs/CONSISTENT_ROUNDING.md.  Requirements: the oracle's
// enclosures are rigorous and their width tends to 0 as precision grows.
#include <mpfr.h>

#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <map>
#include <stdexcept>

namespace consistent_rounding {

inline std::int64_t order_key(double x) {
  std::uint64_t b;
  std::memcpy(&b, &x, 8);
  if (b >> 63) return -static_cast<std::int64_t>(b & 0x7fffffffffffffffULL) - 1;
  return static_cast<std::int64_t>(b);
}
inline double from_key(std::int64_t k) {
  std::uint64_t b = k >= 0 ? static_cast<std::uint64_t>(k)
                           : (static_cast<std::uint64_t>(-(k + 1)) | 0x8000000000000000ULL);
  double x;
  std::memcpy(&x, &b, 8);
  return x;
}

struct Stats {
  unsigned long long calls = 0, refinements = 0, ambiguous = 0, threshold_computed = 0,
                     threshold_cache_hits = 0, predicate_calls = 0, predicate_refinements = 0;
};

struct Mpfr {
  mpfr_t v;
  explicit Mpfr(mpfr_prec_t p) { mpfr_init2(v, p); }
  ~Mpfr() { mpfr_clear(v); }
  Mpfr(const Mpfr&) = delete;
  Mpfr& operator=(const Mpfr&) = delete;
};

// Oracle requirements:
//   void enclose(double x, mpfr_prec_t p, mpfr_t lo, mpfr_t hi) const;
//     x finite, not -0.  Writes lo <= F(x) <= hi with 0 <= lo <= hi <= 1;
//     hi - lo -> 0 as p -> infinity.  Must be deterministic in (x, p) for
//     the predicate (the evaluation of A(x) may use it non-canonically).
template <class Oracle>
class ConsistentRounding {
 public:
  explicit ConsistentRounding(const Oracle& oracle, int R = 30, mpfr_prec_t p0 = 96,
                              mpfr_prec_t pmax = 2048)
      : oracle_(oracle), R_(R), p0_(p0), pmax_(pmax) {
    if (R < 2 || R > 200) throw std::invalid_argument("R must lie in [2, 200]");
  }
  int R() const { return R_; }

  double operator()(double x, Stats* st = nullptr) const {
    if (st) ++st->calls;
    if (std::isnan(x)) return x;
    if (x == -std::numeric_limits<double>::infinity()) return 0.0;
    if (x == std::numeric_limits<double>::infinity()) return 1.0;
    if (x == 0.0) x = 0.0;  // -0 and +0 are the same input
    for (mpfr_prec_t p = p0_;; p *= 2) {
      Mpfr lo(p), hi(p);
      oracle_.enclose(x, p, lo.v, hi.v);
      int verdict = 0;
      const double y = select(x, lo.v, hi.v, p >= pmax_, st, &verdict);
      if (verdict == 0) return y;  // decided (possibly through a threshold)
      if (st) ++st->refinements;   // ambiguous with a wide enclosure: refine
    }
  }

  // Canonical threshold of the midpoint above a (0 <= a < 1).
  double threshold(double a, Stats* st = nullptr) const {
    auto it = cache_.find(a);
    if (it != cache_.end()) {
      if (st) ++st->threshold_cache_hits;
      return it->second;
    }
    if (st) ++st->threshold_computed;
    std::int64_t lo = order_key(-std::numeric_limits<double>::infinity());
    std::int64_t hi = order_key(std::numeric_limits<double>::infinity());
    while (static_cast<std::uint64_t>(hi - lo) > 1) {
      const std::int64_t mid = lo + static_cast<std::int64_t>(static_cast<std::uint64_t>(hi - lo) / 2);
      if (predicate(a, from_key(mid), st)) hi = mid;
      else lo = mid;
    }
    const double s = from_key(hi);
    cache_.emplace(a, s);
    return s;
  }

  // P_a(t): does F(t) reach the midpoint above a?  Canonical in (a, t).
  bool predicate(double a, double t, Stats* st = nullptr) const {
    if (st) ++st->predicate_calls;
    if (t == -std::numeric_limits<double>::infinity()) return false;
    if (t == std::numeric_limits<double>::infinity()) return true;
    if (t == 0.0) t = 0.0;
    Mpfr mu(kMidPrec), eps(kMidPrec);
    midpoint(a, mu.v, eps.v);
    for (mpfr_prec_t p = p0_;; p *= 2) {
      Mpfr lo(p), hi(p), w(p + 8);
      oracle_.enclose(t, p, lo.v, hi.v);
      if (mpfr_cmp(lo.v, mu.v) >= 0) return true;
      if (mpfr_cmp(hi.v, mu.v) < 0) return false;
      mpfr_sub(w.v, hi.v, lo.v, MPFR_RNDU);
      if (mpfr_cmp(w.v, eps.v) <= 0) {
        // Straddle with width <= eps: both answers are admissible; use the
        // (deterministic) position of the enclosure's centre.
        Mpfr c(p + 8);
        mpfr_add(c.v, lo.v, hi.v, MPFR_RNDN);
        mpfr_div_2ui(c.v, c.v, 1, MPFR_RNDN);
        return mpfr_cmp(c.v, mu.v) >= 0;
      }
      if (p >= pmax_) throw std::runtime_error("predicate: precision budget exhausted");
      if (st) ++st->predicate_refinements;
    }
  }

 private:
  static constexpr mpfr_prec_t kMidPrec = 320;  // exact for mu +- eps with R <= 200

  // mu = (a + succ a)/2 and eps = (succ a - a) 2^-R, both exact.
  void midpoint(double a, mpfr_t mu, mpfr_t eps) const {
    const double b = std::nextafter(a, 2.0);
    Mpfr h(kMidPrec);
    mpfr_set_d(h.v, b, MPFR_RNDN);
    mpfr_sub_d(h.v, h.v, a, MPFR_RNDN);  // exact: power of two
    mpfr_set_d(mu, a, MPFR_RNDN);
    mpfr_set_d(eps, b, MPFR_RNDN);
    mpfr_add(mu, mu, eps, MPFR_RNDN);    // exact with 320 bits
    mpfr_div_2ui(mu, mu, 1, MPFR_RNDN);
    mpfr_div_2ui(eps, h.v, static_cast<unsigned long>(R_), MPFR_RNDN);
  }

  // Classify the midpoint above a for input x with enclosure [lo, hi]:
  //   +1 counted (s(a) <= x), -1 not counted, 0 ambiguous.
  int classify(double a, mpfr_srcptr lo, mpfr_srcptr hi) const {
    Mpfr mu(kMidPrec), eps(kMidPrec), bound(kMidPrec + 8);
    midpoint(a, mu.v, eps.v);
    mpfr_add(bound.v, mu.v, eps.v, MPFR_RNDN);  // exact
    if (mpfr_cmp(lo, bound.v) >= 0) return +1;
    mpfr_sub(bound.v, mu.v, eps.v, MPFR_RNDN);  // exact
    if (mpfr_cmp(hi, bound.v) < 0) return -1;
    return 0;
  }
  bool narrow(mpfr_srcptr lo, mpfr_srcptr hi, double a) const {
    Mpfr mu(kMidPrec), eps(kMidPrec), w(mpfr_get_prec(lo) + 8);
    midpoint(a, mu.v, eps.v);
    mpfr_sub(w.v, hi, lo, MPFR_RNDU);
    return mpfr_cmp(w.v, eps.v) <= 0;
  }
  // Is the midpoint above a passed by x?  Uses the threshold if ambiguous.
  // Sets *wide when the enclosure is wider than eps and a refinement could
  // avoid computing the threshold.
  bool counted(double a, double x, mpfr_srcptr lo, mpfr_srcptr hi, bool last, Stats* st,
               bool* wide) const {
    const int c = classify(a, lo, hi);
    if (c != 0) return c > 0;
    if (!last && !narrow(lo, hi, a)) {
      *wide = true;
      return false;
    }
    if (st) ++st->ambiguous;
    return threshold(a, st) <= x;
  }
  // y = the value whose lower midpoint is counted and upper midpoint is not.
  double select(double x, mpfr_srcptr lo, mpfr_srcptr hi, bool last, Stats* st, int* verdict) const {
    Mpfr c(mpfr_get_prec(lo) + 8);
    mpfr_add(c.v, lo, hi, MPFR_RNDN);
    mpfr_div_2ui(c.v, c.v, 1, MPFR_RNDN);
    double y = mpfr_get_d(c.v, MPFR_RNDN);
    if (!(y >= 0.0)) y = 0.0;
    if (y > 1.0) y = 1.0;
    for (int guard = 0; guard < 64; ++guard) {
      bool wide = false;
      if (y < 1.0 && counted(y, x, lo, hi, last, st, &wide)) {
        y = std::nextafter(y, 2.0);
        continue;
      }
      if (wide) { *verdict = 1; return y; }
      if (y > 0.0) {
        const double below = std::nextafter(y, -1.0);
        const bool passed = counted(below, x, lo, hi, last, st, &wide);
        if (wide) { *verdict = 1; return y; }
        if (!passed) { y = below; continue; }
      }
      *verdict = 0;
      return y;
    }
    throw std::runtime_error("select: enclosure too wide");
  }

  const Oracle& oracle_;
  int R_;
  mpfr_prec_t p0_, pmax_;
  mutable std::map<double, double> cache_;
};

}  // namespace consistent_rounding
