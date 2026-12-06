#pragma once
// Directed-rounding enclosures for the beta CDF I_x(a, b), 0 < x < 1:
//
//   I_x(a,b) = x^a (1-x)^b T(x) / (a B(a,b)),   T(x) = sum_n t_n x^n,
//   t_0 = 1,  t_{n+1} = t_n (a+b+n)/(a+1+n)                 (DLMF 8.17.8)
//
// a series of positive terms.  With L = log x and phi(L) = log I_{e^L}(a,b):
//
//   phi(L)    = a L + b log(1 - e^L) + log T(e^L) - log(a B)
//   phi'(L)   = x f(x) / I_x = a / ((1-x) T(x)) > 0
//   phi'''(L) = -b x(1+x)/(1-x)^3 + kappa_3,
//
// where kappa_3 = M3/M0 - 3 M2 M1/M0^2 + 2 (M1/M0)^3 is the third cumulant of
// the weights t_n x^n (log T(e^L) is their cumulant generating function) and
// M_k = sum n^k t_n x^n.  The moments are increasing in x.
//
// For b <= 1 the Euler transformation T(x) = (1-x)^(-b) W(x),
//   W(x) = 2F1(1-b, a; a+1; x) = sum_n w_n x^n,
//   w_0 = 1,  w_{n+1} = w_n (1-b+n)(a+n) / ((a+1+n)(n+1))   (all >= 0),
// removes the two cancelling singular parts:
//   I_x = x^a W(x)/(a B),  phi' = a + M1/M0 > 0,  phi''' = kappa_3(W weights).
#include "gamma_oracle.hpp"

namespace beta_oracle {

using gamma_oracle::kPrec;
using gamma_oracle::Mp;
using gamma_oracle::require;

class BetaOracle {
 public:
  BetaOracle(double a, double b) : a_(a), b_(b), euler_(b <= 1.0) {
    require(a >= 0x1p-6 && a <= 0x1p+10 && b >= 0x1p-6 && b <= 0x1p+10, "a and b must lie in [2^-6, 2^10]");
    mpfr_set_d(a_mp_.v, a, MPFR_RNDN);
    mpfr_set_d(b_mp_.v, b, MPFR_RNDN);
    mpfr_add(ab_.v, a_mp_.v, b_mp_.v, MPFR_RNDN);    // exact at 256 bits
    mpfr_add_ui(a1_.v, a_mp_.v, 1, MPFR_RNDN);       // exact
    mpfr_ui_sub(one_minus_b_.v, 1, b_mp_.v, MPFR_RNDN);  // exact
    Mp beta;
    mpfr_beta(beta.v, a_mp_.v, b_mp_.v, MPFR_RNDD);
    mpfr_mul(norm_lo_.v, beta.v, a_mp_.v, MPFR_RNDD);  // a B(a,b)
    mpfr_beta(beta.v, a_mp_.v, b_mp_.v, MPFR_RNDU);
    mpfr_mul(norm_hi_.v, beta.v, a_mp_.v, MPFR_RNDU);
  }
  double a() const { return a_; }
  double b() const { return b_; }
  bool euler() const { return euler_; }

  // Bounds of M0..M3 at an exact x in [0, 1) for the weights of T (b > 1) or
  // W (b <= 1).  Each sequence n^k c_n x^n has term ratios at most
  // R_m = ((m+1)/m)^3 rho_m x for indices >= m, where rho_m bounds the
  // coefficient ratios from m on: max(1, (a+b+m)/(a+1+m)) for T, 1 for W
  // (both factors (1-b+m)/(m+1) and (a+m)/(a+1+m) are <= 1).  Once R_m < 1
  // each tail is at most last * R_m / (1 - R_m).
  void moments(const Mp& x, bool upper, Mp M[4]) const {
    const mpfr_rnd_t r = upper ? MPFR_RNDU : MPFR_RNDD, rr = upper ? MPFR_RNDD : MPFR_RNDU;
    Mp term, num, den, t, ratio, tail, limit;
    mpfr_set_ui(term.v, 1, MPFR_RNDN);
    mpfr_set_ui(M[0].v, 1, MPFR_RNDN);
    for (int k = 1; k < 4; ++k) mpfr_set_ui(M[k].v, 0, MPFR_RNDN);
    for (unsigned long n = 0;; ++n) {
      require(n < 50000000, "beta series did not converge");
      if (euler_) {
        // term_{n+1} = term_n * (1-b+n)(a+n) / ((a+1+n)(n+1)) * x
        mpfr_add_ui(num.v, one_minus_b_.v, n, r);
        mpfr_mul(term.v, term.v, num.v, r);
        mpfr_add_ui(num.v, a_mp_.v, n, r);
        mpfr_mul(term.v, term.v, num.v, r);
        mpfr_add_ui(den.v, a1_.v, n, rr);
        mpfr_mul_ui(den.v, den.v, n + 1, rr);
        mpfr_div(term.v, term.v, den.v, r);
      } else {
        // term_{n+1} = term_n * (a+b+n)/(a+1+n) * x
        mpfr_add_ui(num.v, ab_.v, n, r);
        mpfr_add_ui(den.v, a1_.v, n, rr);
        mpfr_mul(term.v, term.v, num.v, r);
        mpfr_div(term.v, term.v, den.v, r);
      }
      mpfr_mul(term.v, term.v, x.v, r);
      const unsigned long m = n + 1;
      Mp last[4];
      mpfr_set(last[0].v, term.v, MPFR_RNDN);
      for (int k = 1; k < 4; ++k) mpfr_mul_ui(last[k].v, last[k - 1].v, m, r);
      for (int k = 0; k < 4; ++k) mpfr_add(M[k].v, M[k].v, last[k].v, r);
      if (euler_ && mpfr_zero_p(term.v)) return;  // b == 1: W == 1 exactly
      // R_m for the tail after index m
      if (euler_) {
        mpfr_set_ui(ratio.v, 1, MPFR_RNDN);
      } else {
        mpfr_add_ui(num.v, ab_.v, m, MPFR_RNDU);
        mpfr_add_ui(den.v, a1_.v, m, MPFR_RNDD);
        mpfr_div(ratio.v, num.v, den.v, MPFR_RNDU);
        if (mpfr_cmp_ui(ratio.v, 1) < 0) mpfr_set_ui(ratio.v, 1, MPFR_RNDN);
      }
      mpfr_set_ui(t.v, m + 1, MPFR_RNDN);
      mpfr_div_ui(t.v, t.v, m, MPFR_RNDU);
      mpfr_pow_ui(t.v, t.v, 3, MPFR_RNDU);
      mpfr_mul(ratio.v, ratio.v, t.v, MPFR_RNDU);
      mpfr_mul(ratio.v, ratio.v, x.v, MPFR_RNDU);
      if (mpfr_cmp_ui(ratio.v, 1) >= 0 || m < 4) continue;
      mpfr_ui_sub(t.v, 1, ratio.v, MPFR_RNDD);
      mpfr_div(t.v, ratio.v, t.v, MPFR_RNDU);  // R/(1-R)
      bool small = true;
      for (int k = 0; k < 4 && small; ++k) {
        mpfr_mul(tail.v, last[k].v, t.v, MPFR_RNDU);
        mpfr_mul_2si(limit.v, M[k].v, -static_cast<long>(kPrec) - 8, MPFR_RNDD);
        small = mpfr_cmp(tail.v, limit.v) <= 0;
      }
      if (small) {
        if (upper)
          for (int k = 0; k < 4; ++k) {
            mpfr_mul(tail.v, last[k].v, t.v, MPFR_RNDU);
            mpfr_add(M[k].v, M[k].v, tail.v, MPFR_RNDU);
          }
        return;
      }
    }
  }
  // Enclosure of x = e^L.
  void x_of_log(const Mp& L, Mp& lo, Mp& hi) const {
    mpfr_exp(lo.v, L.v, MPFR_RNDD);
    mpfr_exp(hi.v, L.v, MPFR_RNDU);
    require(mpfr_cmp_ui(hi.v, 1) < 0, "beta oracle needs x < 1");
  }
  // Lower or upper bound of I_x(a,b) for x in [x_lo, x_hi] (exact MPFR values).
  void cdf_bound(const Mp& x_lo, const Mp& x_hi, bool upper, Mp& out) const {
    const mpfr_rnd_t r = upper ? MPFR_RNDU : MPFR_RNDD, rr = upper ? MPFR_RNDD : MPFR_RNDU;
    const Mp& x_small = upper ? x_hi : x_lo;   // x^a and T increase with x
    const Mp& x_large = upper ? x_lo : x_hi;   // (1-x)^b decreases with x
    Mp M[4], p, q;
    moments(x_small, upper, M);
    mpfr_pow(p.v, x_small.v, a_mp_.v, r);
    if (!euler_) {  // x^a (1-x)^b T(x); the Euler form has no (1-x)^b factor
      mpfr_ui_sub(q.v, 1, x_large.v, r);
      mpfr_pow(q.v, q.v, b_mp_.v, r);
      mpfr_mul(p.v, p.v, q.v, r);
    }
    mpfr_mul(p.v, p.v, M[0].v, r);
    mpfr_div(out.v, p.v, upper ? norm_lo_.v : norm_hi_.v, r);
    (void)rr;
    if (upper && mpfr_cmp_ui(out.v, 1) > 0) mpfr_set_ui(out.v, 1, MPFR_RNDN);
  }
  void cdf(double x, Mp& lo, Mp& hi) const {
    Mp xm;
    mpfr_set_d(xm.v, x, MPFR_RNDN);
    cdf_bound(xm, xm, false, lo);
    cdf_bound(xm, xm, true, hi);
  }
  // Interface used by logquad_generator.hpp ---------------------------------
  // Enclosure of phi(L) = log I_{e^L}(a,b).
  void phi(const Mp& L, Mp& lo, Mp& hi) const {
    Mp x_lo, x_hi, p_lo, p_hi;
    x_of_log(L, x_lo, x_hi);
    cdf_bound(x_lo, x_hi, false, p_lo);
    cdf_bound(x_lo, x_hi, true, p_hi);
    mpfr_log(lo.v, p_lo.v, MPFR_RNDD);
    mpfr_log(hi.v, p_hi.v, MPFR_RNDU);
    if (mpfr_sgn(hi.v) > 0) mpfr_set_ui(hi.v, 0, MPFR_RNDN);
  }
  // Upper bound of phi' on [L1, L2]: a/((1-x)T(x)), or a + M1/M0 in the Euler form.
  void slope_sup(const Mp& L1, const Mp& L2, Mp& out) const {
    Mp x1_lo, x1_hi, x2_lo, x2_hi, M[4], q;
    x_of_log(L1, x1_lo, x1_hi);
    x_of_log(L2, x2_lo, x2_hi);
    moments(x1_lo, false, M);
    if (euler_) {
      Mp H[4];
      moments(x2_hi, true, H);
      mpfr_div(out.v, H[1].v, M[0].v, MPFR_RNDU);
      mpfr_add(out.v, out.v, a_mp_.v, MPFR_RNDU);
      return;
    }
    mpfr_ui_sub(q.v, 1, x2_hi.v, MPFR_RNDD);
    mpfr_mul(q.v, q.v, M[0].v, MPFR_RNDD);
    mpfr_div(out.v, a_mp_.v, q.v, MPFR_RNDU);
  }
  // Upper bound of |phi'''| on [L1, L2].
  void third_sup(const Mp& L1, const Mp& L2, Mp& out) const {
    Mp x1_lo, x1_hi, x2_lo, x2_hi, lo[4], hi[4], t, u, m0;
    x_of_log(L1, x1_lo, x1_hi);
    x_of_log(L2, x2_lo, x2_hi);
    moments(x1_lo, false, lo);
    moments(x2_hi, true, hi);
    mpfr_set(m0.v, lo[0].v, MPFR_RNDN);
    // |kappa_3| <= M3/M0 + 3 M2 M1/M0^2 + 2 (M1/M0)^3
    mpfr_div(out.v, hi[3].v, m0.v, MPFR_RNDU);
    mpfr_mul(t.v, hi[2].v, hi[1].v, MPFR_RNDU);
    mpfr_mul_ui(t.v, t.v, 3, MPFR_RNDU);
    mpfr_sqr(u.v, m0.v, MPFR_RNDD);
    mpfr_div(t.v, t.v, u.v, MPFR_RNDU);
    mpfr_add(out.v, out.v, t.v, MPFR_RNDU);
    mpfr_div(t.v, hi[1].v, m0.v, MPFR_RNDU);
    mpfr_pow_ui(t.v, t.v, 3, MPFR_RNDU);
    mpfr_mul_2ui(t.v, t.v, 1, MPFR_RNDU);
    mpfr_add(out.v, out.v, t.v, MPFR_RNDU);
    if (euler_) return;  // the Euler form has no b log(1-x) term
    // + b x(1+x)/(1-x)^3 at the largest x
    mpfr_add_ui(t.v, x2_hi.v, 1, MPFR_RNDU);
    mpfr_mul(t.v, t.v, x2_hi.v, MPFR_RNDU);
    mpfr_mul(t.v, t.v, b_mp_.v, MPFR_RNDU);
    mpfr_ui_sub(u.v, 1, x2_hi.v, MPFR_RNDD);
    mpfr_pow_ui(u.v, u.v, 3, MPFR_RNDD);
    mpfr_div(t.v, t.v, u.v, MPFR_RNDU);
    mpfr_add(out.v, out.v, t.v, MPFR_RNDU);
  }

 private:
  double a_, b_;
  bool euler_;
  Mp a_mp_, b_mp_, ab_, a1_, one_minus_b_, norm_lo_, norm_hi_;
};

}  // namespace beta_oracle
