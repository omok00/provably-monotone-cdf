#pragma once
// Rigorous enclosures of CDFs for consistent_rounding.hpp.
//
// Each oracle writes lo <= F(x) <= hi using MPFR directed rounding only.
//   NormalEnclosure   Phi(x) = erfc(-x/sqrt 2)/2, erfc decreasing.
//   GammaEnclosure    P(a, x/s) = y^a e^-y S(y)/Gamma(a+1), S a positive series.
//                     An optional precision cap makes a deliberately coarse
//                     (still rigorous) oracle for experiments.
//   BetaEnclosure     I_x(a, b) from beta_oracle.hpp (256-bit), reflected
//                     I_x(a,b) = 1 - I_{1-x}(b,a) for x > 1/2 (1-x is exact).
#include <mpfr.h>

#include <algorithm>
#include <map>
#include <memory>
#include <stdexcept>
#include <utility>

#include "beta_oracle.hpp"

namespace cr_oracles {

struct M {
  mpfr_t v;
  explicit M(mpfr_prec_t p) { mpfr_init2(v, p); }
  ~M() { mpfr_clear(v); }
  M(const M&) = delete;
  M& operator=(const M&) = delete;
};

inline void clamp01(mpfr_t lo, mpfr_t hi) {
  if (mpfr_sgn(lo) < 0) mpfr_set_ui(lo, 0, MPFR_RNDN);
  if (mpfr_cmp_ui(hi, 1) > 0) mpfr_set_ui(hi, 1, MPFR_RNDN);
}

struct NormalEnclosure {
  void enclose(double x, mpfr_prec_t p, mpfr_t lo, mpfr_t hi) const {
    const mpfr_prec_t q = p + 16;
    M two(8), r_lo(q), r_hi(q), w_lo(q), w_hi(q), ax(64);
    mpfr_set_ui(two.v, 2, MPFR_RNDN);
    mpfr_rec_sqrt(r_lo.v, two.v, MPFR_RNDD);  // 1/sqrt 2
    mpfr_rec_sqrt(r_hi.v, two.v, MPFR_RNDU);
    mpfr_set_d(ax.v, x < 0 ? -x : x, MPFR_RNDN);
    if (x >= 0) {  // w = -x/sqrt2 <= 0
      mpfr_mul(w_lo.v, ax.v, r_hi.v, MPFR_RNDU);
      mpfr_neg(w_lo.v, w_lo.v, MPFR_RNDN);
      mpfr_mul(w_hi.v, ax.v, r_lo.v, MPFR_RNDD);
      mpfr_neg(w_hi.v, w_hi.v, MPFR_RNDN);
    } else {
      mpfr_mul(w_lo.v, ax.v, r_lo.v, MPFR_RNDD);
      mpfr_mul(w_hi.v, ax.v, r_hi.v, MPFR_RNDU);
    }
    mpfr_erfc(lo, w_hi.v, MPFR_RNDD);
    mpfr_erfc(hi, w_lo.v, MPFR_RNDU);
    mpfr_div_2ui(lo, lo, 1, MPFR_RNDD);
    mpfr_div_2ui(hi, hi, 1, MPFR_RNDU);
    clamp01(lo, hi);
  }
};

class GammaEnclosure {
 public:
  GammaEnclosure(double shape, double scale, mpfr_prec_t cap = 0) : a_(shape), s_(scale), cap_(cap) {
    if (!(shape > 0 && scale > 0)) throw std::invalid_argument("gamma: shape and scale must be positive");
  }
  void enclose(double x, mpfr_prec_t p, mpfr_t lo, mpfr_t hi) const {
    if (x <= 0) {
      mpfr_set_ui(lo, 0, MPFR_RNDN);
      mpfr_set_ui(hi, 0, MPFR_RNDN);
      return;
    }
    if (cap_ && p > cap_) p = cap_;
    M ylo(p + 8), yhi(p + 8), plo(p), phi(p);
    mpfr_set_d(ylo.v, x, MPFR_RNDN);
    mpfr_set_d(yhi.v, x, MPFR_RNDN);
    mpfr_div_d(ylo.v, ylo.v, s_, MPFR_RNDD);
    mpfr_div_d(yhi.v, yhi.v, s_, MPFR_RNDU);
    bound(ylo.v, false, p, plo.v);
    bound(yhi.v, true, p, phi.v);
    mpfr_set(lo, plo.v, MPFR_RNDD);
    mpfr_set(hi, phi.v, MPFR_RNDU);
    clamp01(lo, hi);
  }

 private:
  // Bound of P(a, y) for an exact y > 0 at working precision p.
  void bound(mpfr_srcptr y, bool upper, mpfr_prec_t p, mpfr_t out) const {
    const mpfr_rnd_t r = upper ? MPFR_RNDU : MPFR_RNDD, rr = upper ? MPFR_RNDD : MPFR_RNDU;
    M a(64), term(p), sum(p), den(p), two_y(p), lim(p), pre(p), t(p), g(p);
    mpfr_set_d(a.v, a_, MPFR_RNDN);
    // Far tail: for y > 2a + 2, Gamma(a, y) <= 2 y^(a-1) e^-y (integration by
    // parts gives the factor y/(y-a+1) <= 2 when a > 1; for a <= 1 the factor
    // is 1).  If Q(a, y) <= 2^-(p+8) the enclosure [1 - Q_ub, 1] is used,
    // which keeps huge bisection probes (y ~ 1e300) cheap.  For fixed y the
    // test fails once p is large, so the width still tends to 0.
    mpfr_mul_2ui(lim.v, a.v, 1, MPFR_RNDU);
    mpfr_add_ui(lim.v, lim.v, 2, MPFR_RNDU);
    if (mpfr_cmp(y, lim.v) > 0) {
      mpfr_sub_ui(t.v, a.v, 1, MPFR_RNDU);  // y > 1: a larger exponent bounds above
      mpfr_pow(pre.v, y, t.v, MPFR_RNDU);
      mpfr_neg(t.v, y, MPFR_RNDN);
      mpfr_exp(t.v, t.v, MPFR_RNDU);
      mpfr_mul(pre.v, pre.v, t.v, MPFR_RNDU);
      mpfr_mul_2ui(pre.v, pre.v, 1, MPFR_RNDU);
      gamma1(p, false, g.v);                  // Gamma(a) >= Gamma(a+1)_lo / a
      mpfr_div(g.v, g.v, a.v, MPFR_RNDD);
      mpfr_div(pre.v, pre.v, g.v, MPFR_RNDU);  // Q_ub
      mpfr_set_ui(lim.v, 1, MPFR_RNDN);
      mpfr_div_2si(lim.v, lim.v, static_cast<long>(p) + 8, MPFR_RNDN);
      if (mpfr_cmp(pre.v, lim.v) <= 0) {
        if (upper) mpfr_set_ui(out, 1, MPFR_RNDN);
        else mpfr_ui_sub(out, 1, pre.v, MPFR_RNDD);
        return;
      }
    }
    // S(y) = sum y^n/((a+1)...(a+n)); after 2y <= a+n+1 every further term
    // ratio is <= 1/2, so the remaining tail is at most the last term.
    mpfr_set_ui(term.v, 1, MPFR_RNDN);
    mpfr_set_ui(sum.v, 1, MPFR_RNDN);
    mpfr_mul_2ui(two_y.v, y, 1, MPFR_RNDU);
    for (unsigned long n = 1;; ++n) {
      if (n > 100000000UL) throw std::runtime_error("gamma series did not converge");
      mpfr_add_ui(den.v, a.v, n, rr);
      mpfr_mul(term.v, term.v, y, r);
      mpfr_div(term.v, term.v, den.v, r);
      mpfr_add(sum.v, sum.v, term.v, r);
      mpfr_add_ui(lim.v, a.v, n + 1, MPFR_RNDD);
      if (mpfr_cmp(two_y.v, lim.v) <= 0) {
        mpfr_mul_2si(lim.v, sum.v, -static_cast<long>(p) - 8, MPFR_RNDD);
        if (mpfr_cmp(term.v, lim.v) <= 0) {
          if (upper) mpfr_add(sum.v, sum.v, term.v, MPFR_RNDU);
          break;
        }
      }
    }
    mpfr_pow(pre.v, y, a.v, r);
    mpfr_neg(t.v, y, MPFR_RNDN);
    mpfr_exp(t.v, t.v, r);
    mpfr_mul(pre.v, pre.v, t.v, r);
    mpfr_mul(pre.v, pre.v, sum.v, r);
    gamma1(p, upper ? false : true, g.v);  // divide by the opposite bound of Gamma(a+1)
    mpfr_div(out, pre.v, g.v, r);
  }
  // Lower (want_upper=false) or upper bound of Gamma(a+1) at precision p.
  void gamma1(mpfr_prec_t p, bool want_upper, mpfr_t out) const {
    auto key = std::make_pair(p, want_upper);
    auto it = cache_.find(key);
    if (it == cache_.end()) {
      auto g = std::make_unique<M>(p);
      M a(64);
      mpfr_set_d(a.v, a_, MPFR_RNDN);
      const mpfr_rnd_t r = want_upper ? MPFR_RNDU : MPFR_RNDD;
      mpfr_gamma(g->v, a.v, r);
      mpfr_mul(g->v, g->v, a.v, r);  // Gamma(a+1) = a Gamma(a), a > 0
      it = cache_.emplace(key, std::move(g)).first;
    }
    mpfr_set(out, it->second->v, MPFR_RNDN);  // same precision: exact
  }

  double a_, s_;
  mpfr_prec_t cap_;
  mutable std::map<std::pair<mpfr_prec_t, bool>, std::unique_ptr<M>> cache_;
};

class BetaEnclosure {
 public:
  BetaEnclosure(double a, double b) : direct_(a, b), reflected_(b, a) {}
  void enclose(double x, mpfr_prec_t p, mpfr_t lo, mpfr_t hi) const {
    if (x <= 0) {
      mpfr_set_ui(lo, 0, MPFR_RNDN);
      mpfr_set_ui(hi, 0, MPFR_RNDN);
      return;
    }
    if (x >= 1) {
      mpfr_set_ui(lo, 1, MPFR_RNDN);
      mpfr_set_ui(hi, 1, MPFR_RNDN);
      return;
    }
    beta_oracle::Mp l, h;
    if (x <= 0.5) {
      direct_.cdf(x, l, h);
      mpfr_set(lo, l.v, MPFR_RNDD);
      mpfr_set(hi, h.v, MPFR_RNDU);
    } else {
      reflected_.cdf(1.0 - x, l, h);  // 1 - x exact for x in (1/2, 1)
      mpfr_ui_sub(lo, 1, h.v, MPFR_RNDD);
      mpfr_ui_sub(hi, 1, l.v, MPFR_RNDU);
    }
    (void)p;
    clamp01(lo, hi);
  }

 private:
  beta_oracle::BetaOracle direct_, reflected_;
};

}  // namespace cr_oracles
