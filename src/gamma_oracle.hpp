#pragma once
// Directed-rounding enclosures for the gamma CDF F(x) = P(a, x/s).
//
//   P(a, y) = y^a e^-y S(y) / Gamma(a+1),   S(y) = sum_{n>=0} y^n / ((a+1)...(a+n)),
//
// a series of positive terms (no cancellation).  With L = log x and
// phi(L) = log F(e^L), the logarithmic derivative is
//
//   phi'(L) = y g(y) / P(a, y) = a / S(y),   g = gamma density in y,
//
// and S is increasing in y > 0 (positive coefficients), so phi' is decreasing:
// phi is concave in L.  The log-log table generator relies on this identity.
#include <mpfr.h>

#include <stdexcept>

namespace gamma_oracle {

constexpr mpfr_prec_t kPrec = 256;

struct Mp {
  mpfr_t v;
  explicit Mp(mpfr_prec_t p = kPrec) { mpfr_init2(v, p); }
  Mp(const Mp& o) { mpfr_init2(v, mpfr_get_prec(o.v)); mpfr_set(v, o.v, MPFR_RNDN); }
  Mp& operator=(const Mp& o) {
    mpfr_set_prec(v, mpfr_get_prec(o.v));
    mpfr_set(v, o.v, MPFR_RNDN);
    return *this;
  }
  ~Mp() { mpfr_clear(v); }
};

inline void require(bool ok, const char* message) {
  if (!ok) throw std::runtime_error(message);
}

class GammaOracle {
 public:
  GammaOracle(double shape, double scale) : a_(shape), s_(scale) {
    require(shape >= 0x1p-10 && shape <= 0x1p+12, "shape must lie in [2^-10, 2^12]");
    require(scale >= 0x1p-20 && scale <= 0x1p+20, "scale must lie in [2^-20, 2^20]");
    mpfr_set_d(a_mp_.v, shape, MPFR_RNDN);
    mpfr_sub_ui(am1_.v, a_mp_.v, 1, MPFR_RNDN);  // exact for these shapes
    mpfr_sub_ui(am2_.v, a_mp_.v, 2, MPFR_RNDN);
    mpfr_gamma(gamma_lo_.v, a_mp_.v, MPFR_RNDD);
    mpfr_gamma(gamma_hi_.v, a_mp_.v, MPFR_RNDU);
    mpfr_mul(gamma1_lo_.v, gamma_lo_.v, a_mp_.v, MPFR_RNDD);  // Gamma(a+1) = a Gamma(a)
    mpfr_mul(gamma1_hi_.v, gamma_hi_.v, a_mp_.v, MPFR_RNDU);
    Mp sp, sv;  // c = 1 / (Gamma(a+1) s^a)
    mpfr_set_d(sv.v, scale, MPFR_RNDN);
    mpfr_pow(sp.v, sv.v, a_mp_.v, MPFR_RNDU);
    mpfr_mul(c_lo_.v, sp.v, gamma1_hi_.v, MPFR_RNDU);
    mpfr_ui_div(c_lo_.v, 1, c_lo_.v, MPFR_RNDD);
    mpfr_pow(sp.v, sv.v, a_mp_.v, MPFR_RNDD);
    mpfr_mul(c_hi_.v, sp.v, gamma1_lo_.v, MPFR_RNDD);
    mpfr_ui_div(c_hi_.v, 1, c_hi_.v, MPFR_RNDU);
  }
  double shape() const { return a_; }
  double scale() const { return s_; }
  const Mp& a_mp() const { return a_mp_; }
  const Mp& c_lo() const { return c_lo_; }
  const Mp& c_hi() const { return c_hi_; }

  // Enclosure of y = x / s for a binary64 x.
  void y_of(double x, Mp& lo, Mp& hi) const {
    mpfr_set_d(lo.v, x, MPFR_RNDN);
    mpfr_set_d(hi.v, x, MPFR_RNDN);
    if (s_ != 1.0) {
      mpfr_div_d(lo.v, lo.v, s_, MPFR_RNDD);
      mpfr_div_d(hi.v, hi.v, s_, MPFR_RNDU);
    }
  }
  // Enclosure of y = e^L / s for a binary64 L.
  void y_of_log(double L, Mp& lo, Mp& hi) const {
    Mp l;
    mpfr_set_d(l.v, L, MPFR_RNDN);
    mpfr_exp(lo.v, l.v, MPFR_RNDD);
    mpfr_exp(hi.v, l.v, MPFR_RNDU);
    mpfr_div_d(lo.v, lo.v, s_, MPFR_RNDD);
    mpfr_div_d(hi.v, hi.v, s_, MPFR_RNDU);
  }
  // Lower or upper bound of S(y) for an exact MPFR y >= 0.  For k >= n the
  // ratio of consecutive terms y/(a+k+1) is <= 1/2 once 2y <= a+n+1, so the
  // remaining tail is at most the last term.
  void s_bound(const Mp& y, bool upper, Mp& out) const {
    const mpfr_rnd_t r = upper ? MPFR_RNDU : MPFR_RNDD, rr = upper ? MPFR_RNDD : MPFR_RNDU;
    Mp term, den, tmp, two_y;
    mpfr_set_ui(term.v, 1, MPFR_RNDN);
    mpfr_set_ui(out.v, 1, MPFR_RNDN);
    mpfr_mul_2ui(two_y.v, y.v, 1, MPFR_RNDU);
    for (unsigned long n = 1;; ++n) {
      require(n < 50000000, "series did not converge");
      mpfr_add_ui(den.v, a_mp_.v, n, rr);
      mpfr_mul(term.v, term.v, y.v, r);
      mpfr_div(term.v, term.v, den.v, r);
      mpfr_add(out.v, out.v, term.v, r);
      mpfr_add_ui(tmp.v, a_mp_.v, n + 1, MPFR_RNDD);
      if (mpfr_cmp(two_y.v, tmp.v) <= 0) {
        mpfr_mul_2si(tmp.v, out.v, -static_cast<long>(kPrec) - 8, MPFR_RNDD);
        if (mpfr_cmp(term.v, tmp.v) <= 0) {
          if (upper) mpfr_add(out.v, out.v, term.v, MPFR_RNDU);
          return;
        }
      }
    }
  }
  // Bounds of S = sum P_n, A1 = sum n P_n, A2 = sum n(n-1) P_n with
  // P_n = y^n / ((a+1)...(a+n)) (so A1 = y S', A2 = y^2 S'').  For k >= n >= 2
  // the ratio of consecutive terms of each sequence is at most
  // ((k+1)/(k-1)) y/(a+k+1) <= 1/2 once 2(n+1)y <= (n-1)(a+n+1), so each tail
  // is at most its last term.
  void moments(const Mp& y, bool upper, Mp& S, Mp& A1, Mp& A2) const {
    const mpfr_rnd_t r = upper ? MPFR_RNDU : MPFR_RNDD, rr = upper ? MPFR_RNDD : MPFR_RNDU;
    Mp term, den, t1, t2, lhs, rhs;
    mpfr_set_ui(term.v, 1, MPFR_RNDN);
    mpfr_set_ui(S.v, 1, MPFR_RNDN);
    mpfr_set_ui(A1.v, 0, MPFR_RNDN);
    mpfr_set_ui(A2.v, 0, MPFR_RNDN);
    for (unsigned long n = 1;; ++n) {
      require(n < 50000000, "moment series did not converge");
      mpfr_add_ui(den.v, a_mp_.v, n, rr);
      mpfr_mul(term.v, term.v, y.v, r);
      mpfr_div(term.v, term.v, den.v, r);
      mpfr_add(S.v, S.v, term.v, r);
      mpfr_mul_ui(t1.v, term.v, n, r);
      mpfr_add(A1.v, A1.v, t1.v, r);
      mpfr_mul_ui(t2.v, t1.v, n - 1, r);
      mpfr_add(A2.v, A2.v, t2.v, r);
      if (n < 2) continue;
      mpfr_mul_ui(lhs.v, y.v, 2 * (n + 1), MPFR_RNDU);
      mpfr_add_ui(rhs.v, a_mp_.v, n + 1, MPFR_RNDD);
      mpfr_mul_ui(rhs.v, rhs.v, n - 1, MPFR_RNDD);
      if (mpfr_cmp(lhs.v, rhs.v) > 0) continue;
      mpfr_mul_2si(lhs.v, A2.v, -static_cast<long>(kPrec) - 8, MPFR_RNDD);
      mpfr_mul_2si(rhs.v, S.v, -static_cast<long>(kPrec) - 8, MPFR_RNDD);
      if (mpfr_cmp(t2.v, lhs.v) <= 0 && mpfr_cmp(term.v, rhs.v) <= 0) {
        if (upper) {
          mpfr_add(S.v, S.v, term.v, MPFR_RNDU);
          mpfr_add(A1.v, A1.v, t1.v, MPFR_RNDU);
          mpfr_add(A2.v, A2.v, t2.v, MPFR_RNDU);
        }
        return;
      }
    }
  }
  // Upper bound of |phi'''(L)| for L with e^L/s in [y_lo, y_hi]:
  //   phi' = a/S,  phi'' = -a A1/S^2,  phi''' = -a (A1/S^2 + A2/S^2 - 2 A1^2/S^3),
  // and A1, A2, S are increasing in y; |p - q| <= max(p, q) for p, q >= 0.
  void third_derivative_bound(const Mp& y_lo, const Mp& y_hi, Mp& out) const {
    Mp s_lo, a1_lo, a2_lo, s_hi, a1_hi, a2_hi, p, q, s2;
    moments(y_lo, false, s_lo, a1_lo, a2_lo);
    moments(y_hi, true, s_hi, a1_hi, a2_hi);
    mpfr_sqr(s2.v, s_lo.v, MPFR_RNDD);
    mpfr_add(p.v, a1_hi.v, a2_hi.v, MPFR_RNDU);
    mpfr_div(p.v, p.v, s2.v, MPFR_RNDU);
    mpfr_sqr(q.v, a1_hi.v, MPFR_RNDU);
    mpfr_mul_2ui(q.v, q.v, 1, MPFR_RNDU);
    mpfr_mul(s2.v, s2.v, s_lo.v, MPFR_RNDD);
    mpfr_div(q.v, q.v, s2.v, MPFR_RNDU);
    mpfr_max(out.v, p.v, q.v, MPFR_RNDU);
    mpfr_mul(out.v, out.v, a_mp_.v, MPFR_RNDU);
  }
  // Enclosure of phi at an exact MPFR point L.
  void log_cdf_at_mp(const Mp& L, Mp& lo, Mp& hi) const {
    Mp ylo, yhi, plo, phi;
    mpfr_exp(ylo.v, L.v, MPFR_RNDD);
    mpfr_exp(yhi.v, L.v, MPFR_RNDU);
    mpfr_div_d(ylo.v, ylo.v, s_, MPFR_RNDD);
    mpfr_div_d(yhi.v, yhi.v, s_, MPFR_RNDU);
    p_bound(ylo, false, plo);
    p_bound(yhi, true, phi);
    mpfr_log(lo.v, plo.v, MPFR_RNDD);
    mpfr_log(hi.v, phi.v, MPFR_RNDU);
    if (mpfr_sgn(hi.v) > 0) mpfr_set_ui(hi.v, 0, MPFR_RNDN);
  }
  // Lower or upper bound of P(a, y) for an exact MPFR y > 0.
  void p_bound(const Mp& y, bool upper, Mp& out) const {
    const mpfr_rnd_t r = upper ? MPFR_RNDU : MPFR_RNDD;
    Mp sum, pre, tmp;
    s_bound(y, upper, sum);
    mpfr_pow(pre.v, y.v, a_mp_.v, r);
    mpfr_neg(tmp.v, y.v, MPFR_RNDN);
    mpfr_exp(tmp.v, tmp.v, r);
    mpfr_mul(pre.v, pre.v, tmp.v, r);
    mpfr_mul(pre.v, pre.v, sum.v, r);
    mpfr_div(out.v, pre.v, upper ? gamma1_lo_.v : gamma1_hi_.v, r);
    if (upper && mpfr_cmp_ui(out.v, 1) > 0) mpfr_set_ui(out.v, 1, MPFR_RNDN);
  }
  void cdf(double x, Mp& lo, Mp& hi) const {
    Mp ylo, yhi;
    y_of(x, ylo, yhi);
    p_bound(ylo, false, lo);
    p_bound(yhi, true, hi);
  }
  // Enclosure of phi(L) = log F(e^L).
  void log_cdf_at_log(double L, Mp& lo, Mp& hi) const {
    Mp ylo, yhi, plo, phi;
    y_of_log(L, ylo, yhi);
    p_bound(ylo, false, plo);
    p_bound(yhi, true, phi);
    mpfr_log(lo.v, plo.v, MPFR_RNDD);
    mpfr_log(hi.v, phi.v, MPFR_RNDU);
    if (mpfr_sgn(hi.v) > 0) mpfr_set_ui(hi.v, 0, MPFR_RNDN);
  }
  // phi'(L) = a / S(e^L / s):  upper bound uses the smallest y, lower the largest.
  void slope_upper(const Mp& y_lo, Mp& out) const {
    Mp s;
    s_bound(y_lo, false, s);
    mpfr_div(out.v, a_mp_.v, s.v, MPFR_RNDU);
  }
  void slope_lower(const Mp& y_hi, Mp& out) const {
    Mp s;
    s_bound(y_hi, true, s);
    mpfr_div(out.v, a_mp_.v, s.v, MPFR_RNDD);
  }
  // Upper bound of |F''(x)| on [l, r]:  F''(x) = g'(y)/s^2 with
  // g'(y) = y^(a-2) e^(-y) ((a-1) - y) / Gamma(a).
  void curvature(double l, double r, Mp& upper) const {
    Mp yl_lo, yl_hi, yr_lo, yr_hi, pw, ex, t1, t2;
    y_of(l, yl_lo, yl_hi);
    y_of(r, yr_lo, yr_hi);
    if (mpfr_sgn(am2_.v) >= 0) mpfr_pow(pw.v, yr_hi.v, am2_.v, MPFR_RNDU);
    else mpfr_pow(pw.v, yl_lo.v, am2_.v, MPFR_RNDU);
    mpfr_neg(ex.v, yl_lo.v, MPFR_RNDN);
    mpfr_exp(ex.v, ex.v, MPFR_RNDU);
    mpfr_sub(t1.v, am1_.v, yl_lo.v, MPFR_RNDA);
    mpfr_abs(t1.v, t1.v, MPFR_RNDN);
    mpfr_sub(t2.v, am1_.v, yr_hi.v, MPFR_RNDA);
    mpfr_abs(t2.v, t2.v, MPFR_RNDN);
    mpfr_max(t1.v, t1.v, t2.v, MPFR_RNDU);
    mpfr_mul(upper.v, pw.v, ex.v, MPFR_RNDU);
    mpfr_mul(upper.v, upper.v, t1.v, MPFR_RNDU);
    mpfr_div(upper.v, upper.v, gamma_lo_.v, MPFR_RNDU);
    mpfr_set_d(t2.v, s_, MPFR_RNDN);
    mpfr_sqr(t2.v, t2.v, MPFR_RNDD);
    mpfr_div(upper.v, upper.v, t2.v, MPFR_RNDU);
  }
  // Independent reference: 1 - Gamma(a,y)/Gamma(a) with MPFR's gamma_inc
  // (a different algorithm from the series above) at precision p.
  double reference(double x, mpfr_prec_t p) const {
    Mp y(p), g(p), q(p), a(p);
    mpfr_set_d(a.v, a_, MPFR_RNDN);
    mpfr_set_d(y.v, x, MPFR_RNDN);
    mpfr_div_d(y.v, y.v, s_, MPFR_RNDN);
    mpfr_gamma_inc(q.v, a.v, y.v, MPFR_RNDN);
    mpfr_gamma(g.v, a.v, MPFR_RNDN);
    mpfr_div(q.v, q.v, g.v, MPFR_RNDN);
    mpfr_ui_sub(q.v, 1, q.v, MPFR_RNDN);
    return mpfr_get_d(q.v, MPFR_RNDN);
  }

 private:
  double a_, s_;
  Mp a_mp_, am1_, am2_, gamma_lo_, gamma_hi_, gamma1_lo_, gamma1_hi_, c_lo_, c_hi_;
};

}  // namespace gamma_oracle
