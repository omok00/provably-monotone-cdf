// Correctly rounded CDF evaluators for every family in the project documents,
// built on the unbounded-precision ball arithmetic of xball.hpp and the
// kernels of xkernels.hpp.  docs/CR_FAMILIES.md states and proves, family by
// family, the enclosure formula, the exact tie test and the termination class.
#include "cr_families.hpp"

#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <stdexcept>

#include "normal_cr64.hpp"
#include "xbig.hpp"
#include "xkernels.hpp"

namespace crf {
namespace {

using xb::Ball;
using xbig::Rat;

// ---------------------------------------------------------------- Ziv driver
enum class Hook { Value, NotMidpoint, Unknown };
struct HookResult {
  Hook status;
  Rat value;
};
using Enc = std::function<Ball(int)>;
using HookFn = std::function<HookResult()>;

constexpr int kFirstWords = 2;
constexpr int kMaxWords = 160;

// Enclose F(x) with N = 2, 4, 7, 11, ... words until the exact midpoint test
// decides the rounding.  After the second failure the exact test (if any) is
// run once: a rational value is rounded exactly; "not a midpoint" and
// "unknown" let the loop continue.  Soundness: decide() and round_rn() are
// exact.  Termination: if F(x) is not a midpoint, the radius of enc(N) tends
// to 0 and decide() succeeds for large N; if it is, the exact test must
// return its value.
double ziv(const Enc& enc, const HookFn& hook, EvalInfo* info) {
  int N = kFirstWords;
  bool hooked = false;
  for (int round = 1;; ++round) {
    bool ok = false;
    double y = 0;
    try {
      const Ball f = enc(N);
      ok = xb::decide(f, y);
    } catch (const xb::Imprecise&) {
      ok = false;
    }
    if (ok) {
      if (info) {
        info->rounds = round;
        info->words = N;
        info->path = 1;
      }
      return y;
    }
    if (!hooked && round >= 2 && hook) {
      hooked = true;
      const HookResult h = hook();
      if (info) info->hook = h.status == Hook::Value ? 1 : h.status == Hook::NotMidpoint ? 2 : 3;
      if (h.status == Hook::Value) {
        if (info) {
          info->rounds = round;
          info->path = 2;
        }
        return xbig::round_rn(h.value);
      }
    }
    if (N >= kMaxWords) throw std::runtime_error("cr_families: precision cap reached (2^-8000)");
    N = std::min(kMaxWords, N + N / 2 + 1);
  }
}

double special(double v, EvalInfo* info) {
  if (info) *info = EvalInfo{};
  return v;
}

HookResult value(const Rat& q) { return {Hook::Value, q}; }
HookResult not_midpoint() { return {Hook::NotMidpoint, Rat{}}; }
HookResult unknown() { return {Hook::Unknown, Rat{}}; }

// ---------------------------------------------------------------- helpers
Ball E(double v) { return xb::exact(v); }
Ball diff(double a, double b) { return xb::sum_exact({a, -b}); }  // a - b, exact
Ball total(double a, double b) { return xb::sum_exact({a, b}); }  // a + b, exact
// a / b for an exact ball a and b > 0.
Ball quot(const Ball& a, double b, int N) { return xb::div_exact(a, E(b), N); }
Ball quot(double a, double b, int N) { return quot(E(a), b, N); }
Ball half() { return E(0.5); }
Ball over_pi(const Ball& v, int N) { return xb::mul(v, xb::inv(xb::pi(N + 1), N + 1), N); }
Ball one_minus(const Ball& v, int N) { return xb::sub(xb::one(), v, N); }
// exp(-e^u).  If every member of u exceeds 45 then e^u > 2^64 and
// exp(-e^u) <= 2^(-e^u) < 2^(-2^59).
Ball exp_neg_exp(const Ball& u, int N) {
  if (xb::compare_d(u, 45.0) > 0) {
    Ball b;
    b.r = xb::pow2(-(int64_t(1) << 59));
    return b;
  }
  return xb::exp(xb::neg(xb::exp(u, N + 1)), N);
}
// 1 - exp(-e^u), with the same shortcut.
Ball one_minus_exp_neg_exp(const Ball& u, int N) {
  if (xb::compare_d(u, 45.0) > 0) {
    Ball b = xb::one();
    b.r = xb::pow2(-(int64_t(1) << 59));
    return b;
  }
  return xb::neg(xb::expm1(xb::neg(xb::exp(u, N + 1)), N));
}
// Q(u) = 1 - Phi(u) = phi(u) R(u) for u > 0, and its complement.
Ball two_upper_tail(const Ball& u, int N) {  // 2 Q(u), u >= 0
  if (xb::approx(u) < xb::normal_t0(N)) return one_minus(xb::scale2(xb::mul(xb::phi_pdf(u, N + 1), xb::series_S(u, N + 1), N + 1), 1), N + 1);
  return xb::scale2(xb::mul(xb::phi_pdf(u, N + 1), xb::mills(u, N + 1), N + 1), 1);
}
// u - sin u = sum_{n>=1} (-1)^(n+1) u^(2n+1)/(2n+1)!, 0 <= u <= pi: the terms
// decrease (ratio u^2/((2n+2)(2n+3)) < 1/2), so the alternating tail is
// bounded by the first omitted term.
Ball u_minus_sin(const Ball& u, int N) {
  const int W = N + 1;
  const Ball u2 = xb::mul(u, u, W);
  const xb::XD u2u = xb::abs_upper(u2);
  Ball term = xb::div_d(xb::mul(u2, u, W), 6.0, W);
  if (xb::is_exact_zero(term)) return term;
  Ball sum = term;
  const xb::XD first = xb::abs_upper(term);
  for (long n = 2;; ++n) {
    if (n > xb::kSeriesCap) throw std::runtime_error("u_minus_sin: series cap");
    term = xb::neg(xb::div_d(xb::mul(term, u2, W), (2.0 * n) * (2.0 * n + 1), W));
    sum = xb::add(sum, term, W);
    const xb::XD next = xb::up_div(xb::up_mul(xb::abs_upper(term), u2u), xb::xd((2.0 * n + 2) * (2.0 * n + 3)));
    if (xb::rel_small(next, sum, 53 * W + 8) || xb::le(next, xb::xscale(first, -(53 * W + 8)))) {
      sum.r = xb::up_add(sum.r, next);
      break;
    }
  }
  return sum;
}
bool is_integer(double v) { return std::isfinite(v) && std::floor(v) == v; }
Rat R(double v) { return xbig::from_double(v); }
Rat R(int64_t v) { return xbig::from_int(v); }
// Applies f to r^a when rational.
HookResult via_pow(const Rat& r, double a, const std::function<HookResult(const Rat&)>& f) {
  const xbig::PowResult p = xbig::rational_pow(r, a);
  if (p.status == xbig::PowStatus::Irrational) return not_midpoint();
  if (p.status == xbig::PowStatus::TooBig) return unknown();
  return f(p.value);
}
HookResult guarded(const std::function<HookResult()>& f) {
  try {
    return f();
  } catch (const std::length_error&) {
    return unknown();
  }
}

// ---------------------------------------------------------------- families
using Impl = std::function<double(const std::vector<double>&, double, EvalInfo*)>;
struct Entry {
  FamilyInfo info;
  Impl impl;
};

void need(bool ok, const char* what) {
  if (!ok) throw std::invalid_argument(what);
}
bool positive(double v) { return std::isfinite(v) && v > 0; }

std::vector<Entry> build() {
  std::vector<Entry> F;
  auto add = [&](const char* name, std::vector<std::string> params, Termination t, const char* note, Impl impl) {
    F.push_back({{name, std::move(params), t, note}, std::move(impl)});
  };
  using T = Termination;

  add("uniform", {"a", "b"}, T::ExactTieTest, "rational; exact value", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double a = p[0], b = p[1];
    need(std::isfinite(a) && std::isfinite(b) && a < b, "uniform: need a < b");
    if (x <= a) return special(0.0, info);
    if (x >= b) return special(1.0, info);
    return ziv([=](int N) { return xb::div_exact(diff(x, a), diff(b, a), N); },
               [=] { return guarded([&] { return value(xbig::div(xbig::sub(R(x), R(a)), xbig::sub(R(b), R(a)))); }); },
               info);
  });

  add("exponential", {"rate"}, T::NoMidpointValues, "Lindemann", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double lam = p[0];
    need(positive(lam), "exponential: rate > 0");
    if (x <= 0) return special(0.0, info);
    if (std::isinf(x)) return special(1.0, info);
    return ziv([=](int N) { return xb::neg(xb::expm1(xb::neg(xb::mul(E(lam), E(x), N + 2)), N)); }, nullptr, info);
  });

  add("logistic", {"loc", "scale"}, T::NoMidpointValues, "Lindemann", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double mu = p[0], s = p[1];
    need(std::isfinite(mu) && positive(s), "logistic: scale > 0");
    if (x == -INFINITY) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    return ziv([=](int N) {
      const Ball z = quot(diff(x, mu), s, N + 2);
      if (x < mu) {
        const Ball e = xb::exp(z, N + 1);
        return xb::div(e, xb::add(xb::one(), e, N + 1), N);
      }
      return xb::inv(xb::add(xb::one(), xb::exp(xb::neg(z), N + 1), N + 1), N);
    }, nullptr, info);
  });

  add("laplace", {"loc", "scale"}, T::NoMidpointValues, "Lindemann", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double mu = p[0], b = p[1];
    need(std::isfinite(mu) && positive(b), "laplace: scale > 0");
    if (x == -INFINITY) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    return ziv([=](int N) {
      const Ball z = quot(diff(x, mu), b, N + 2);
      if (x < mu) return xb::scale2(xb::exp(z, N), -1);
      return one_minus(xb::scale2(xb::exp(xb::neg(z), N + 1), -1), N);
    }, nullptr, info);
  });

  add("gumbel", {"loc", "scale"}, T::Schanuel, "exp(-exp(-z))", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double mu = p[0], b = p[1];
    need(std::isfinite(mu) && positive(b), "gumbel: scale > 0");
    if (x == -INFINITY) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    return ziv([=](int N) { return exp_neg_exp(xb::neg(quot(diff(x, mu), b, N + 2)), N); }, nullptr, info);
  });

  add("gumbel_min", {"loc", "scale"}, T::Schanuel, "1 - exp(-exp(z))", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double mu = p[0], b = p[1];
    need(std::isfinite(mu) && positive(b), "gumbel_min: scale > 0");
    if (x == -INFINITY) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    return ziv([=](int N) { return one_minus_exp_neg_exp(quot(diff(x, mu), b, N + 2), N); }, nullptr, info);
  });

  add("cauchy", {"loc", "scale"}, T::NoMidpointValues, "Niven", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double x0 = p[0], g = p[1];
    need(std::isfinite(x0) && positive(g), "cauchy: scale > 0");
    if (x == -INFINITY) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    return ziv([=](int N) {
      if (x < x0) return over_pi(xb::atan(xb::div_exact(E(g), diff(x0, x), N + 2), N + 1), N);
      return xb::add(half(), over_pi(xb::atan(quot(diff(x, x0), g, N + 2), N + 1), N + 1), N);
    }, nullptr, info);
  });

  add("half_cauchy", {"scale"}, T::NoMidpointValues, "Niven", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double g = p[0];
    need(positive(g), "half_cauchy: scale > 0");
    if (x <= 0) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    return ziv([=](int N) { return xb::scale2(over_pi(xb::atan(quot(x, g, N + 2), N + 1), N), 1); }, nullptr, info);
  });

  add("hyperbolic_secant", {}, T::NoMidpointValues, "Gelfond-Schneider (e^pi) and Niven", [](const std::vector<double>&, double x, EvalInfo* info) {
    if (x == -INFINITY) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    return ziv([=](int N) {
      const Ball arg = xb::scale2(xb::mul_d(xb::pi(N + 2), std::fabs(x), N + 2), -1);  // pi |x| / 2
      const Ball t = xb::scale2(over_pi(xb::atan(xb::exp(xb::neg(arg), N + 1), N + 1), N + 1), 1);
      return x < 0 ? t : one_minus(t, N);
    }, nullptr, info);
  });

  add("normal", {"mean", "sd"}, T::Open, "(0,1): certificate via normal_cdf_cr64", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double mu = p[0], s = p[1];
    need(std::isfinite(mu) && positive(s), "normal: sd > 0");
    if (x == -INFINITY) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    if (mu == 0 && s == 1) {
      try {
        const double v = monotone_cdf::normal_cdf_cr64(x);
        if (info) {
          *info = EvalInfo{};
          info->path = 3;
        }
        return v;
      } catch (const std::runtime_error&) {
        // fall through to the generic evaluator
      }
    }
    return ziv([=](int N) { return xb::Phi(quot(diff(x, mu), s, N + 2), N); }, nullptr, info);
  });

  add("lognormal", {"mu", "sigma"}, T::Open, "Phi((log x - mu)/sigma)", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double mu = p[0], s = p[1];
    need(std::isfinite(mu) && positive(s), "lognormal: sigma > 0");
    if (x <= 0) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    return ziv([=](int N) { return xb::Phi(xb::div_exact(xb::sub(xb::log(E(x), N + 2), E(mu), N + 2), E(s), N + 2), N); },
               nullptr, info);
  });

  add("half_normal", {"sd"}, T::Open, "2 phi(z) S(z)", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double s = p[0];
    need(positive(s), "half_normal: sd > 0");
    if (x <= 0) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    return ziv([=](int N) {
      const Ball z = quot(x, s, N + 2);
      if (xb::approx(z) < xb::normal_t0(N)) return xb::scale2(xb::mul(xb::phi_pdf(z, N + 1), xb::series_S(z, N + 1), N), 1);
      return one_minus(xb::scale2(xb::mul(xb::phi_pdf(z, N + 1), xb::mills(z, N + 1), N + 1), 1), N);
    }, nullptr, info);
  });

  add("rayleigh", {"scale"}, T::NoMidpointValues, "Lindemann", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double s = p[0];
    need(positive(s), "rayleigh: scale > 0");
    if (x <= 0) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    return ziv([=](int N) {
      const Ball t = quot(x, s, N + 2);
      return xb::neg(xb::expm1(xb::neg(xb::scale2(xb::mul(t, t, N + 2), -1)), N));
    }, nullptr, info);
  });

  add("weibull", {"shape", "scale"}, T::NoMidpointValues, "Lindemann (algebraic exponent)", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double k = p[0], lam = p[1];
    need(positive(k) && positive(lam), "weibull: shape, scale > 0");
    if (x <= 0) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    return ziv([=](int N) { return one_minus_exp_neg_exp(xb::mul_d(xb::log(quot(x, lam, N + 2), N + 2), k, N + 2), N); },
               nullptr, info);
  });

  add("frechet", {"shape", "scale"}, T::NoMidpointValues, "Lindemann (algebraic exponent)", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double a = p[0], s = p[1];
    need(positive(a) && positive(s), "frechet: shape, scale > 0");
    if (x <= 0) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    return ziv([=](int N) { return exp_neg_exp(xb::mul_d(xb::log(quot(s, x, N + 2), N + 2), a, N + 2), N); }, nullptr, info);
  });

  add("pareto", {"xm", "shape"}, T::ExactTieTest, "1 - (xm/x)^a", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double xm = p[0], a = p[1];
    need(positive(xm) && positive(a), "pareto: xm, shape > 0");
    if (x <= xm) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    return ziv([=](int N) {
      const Ball L = xb::log1p(quot(diff(x, xm), xm, N + 2), N + 1);
      return xb::neg(xb::expm1(xb::mul_d(L, -a, N + 1), N));
    }, [=] {
      return guarded([&] {
        return via_pow(xbig::div(R(xm), R(x)), a, [](const Rat& A) { return value(xbig::sub(R(int64_t(1)), A)); });
      });
    }, info);
  });

  add("lomax", {"shape", "scale"}, T::ExactTieTest, "1 - (1 + x/lam)^-a", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double a = p[0], lam = p[1];
    need(positive(a) && positive(lam), "lomax: shape, scale > 0");
    if (x <= 0) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    return ziv([=](int N) {
      const Ball L = xb::log1p(quot(x, lam, N + 2), N + 1);
      return xb::neg(xb::expm1(xb::mul_d(L, -a, N + 1), N));
    }, [=] {
      return guarded([&] {
        const Rat r = xbig::div(xbig::add(R(lam), R(x)), R(lam));
        return via_pow(r, -a, [](const Rat& A) { return value(xbig::sub(R(int64_t(1)), A)); });
      });
    }, info);
  });

  add("log_logistic", {"scale", "shape"}, T::ExactTieTest, "1/(1 + (a/x)^b)", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double a = p[0], b = p[1];
    need(positive(a) && positive(b), "log_logistic: scale, shape > 0");
    if (x <= 0) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    return ziv([=](int N) {
      if (x >= a) {
        const Ball w = xb::exp(xb::mul_d(xb::log(quot(a, x, N + 2), N + 2), b, N + 2), N + 1);
        return xb::inv(xb::add(xb::one(), w, N + 1), N);
      }
      const Ball v = xb::exp(xb::mul_d(xb::log(quot(x, a, N + 2), N + 2), b, N + 2), N + 1);
      return xb::div(v, xb::add(xb::one(), v, N + 1), N);
    }, [=] {
      return guarded([&] {
        return via_pow(xbig::div(R(a), R(x)), b,
                       [](const Rat& A) { return value(xbig::inv(xbig::add(R(int64_t(1)), A))); });
      });
    }, info);
  });

  add("dagum", {"p", "a", "b"}, T::ExactTieTest, "(1 + (b/x)^a)^-p", [](const std::vector<double>& q, double x, EvalInfo* info) {
    const double pp = q[0], a = q[1], b = q[2];
    need(positive(pp) && positive(a) && positive(b), "dagum: p, a, b > 0");
    if (x <= 0) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    return ziv([=](int N) {
      if (x >= b) {
        const Ball w = xb::exp(xb::mul_d(xb::log(quot(b, x, N + 2), N + 2), a, N + 2), N + 1);
        return xb::exp(xb::mul_d(xb::log1p(w, N + 1), -pp, N + 1), N);
      }
      const Ball lv = xb::mul_d(xb::log(quot(x, b, N + 2), N + 2), a, N + 2);
      const Ball v = xb::exp(lv, N + 1);
      return xb::exp(xb::mul_d(xb::sub(lv, xb::log1p(v, N + 1), N + 1), pp, N + 1), N);
    }, [=] {
      return guarded([&] {
        return via_pow(xbig::div(R(b), R(x)), a, [&](const Rat& A) {
          return via_pow(xbig::add(R(int64_t(1)), A), -pp, [](const Rat& B) { return value(B); });
        });
      });
    }, info);
  });

  add("burr12", {"c", "k"}, T::ExactTieTest, "1 - (1 + x^c)^-k", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double c = p[0], k = p[1];
    need(positive(c) && positive(k), "burr12: c, k > 0");
    if (x <= 0) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    return ziv([=](int N) {
      Ball L;
      if (x <= 1) {
        L = xb::log1p(xb::pow(E(x), c, N + 1), N + 1);
      } else {
        const Ball lx = xb::mul_d(xb::log(E(x), N + 2), c, N + 2);
        L = xb::add(lx, xb::log1p(xb::exp(xb::neg(lx), N + 1), N + 1), N + 1);
      }
      return xb::neg(xb::expm1(xb::mul_d(L, -k, N + 1), N));
    }, [=] {
      return guarded([&] {
        return via_pow(R(x), c, [&](const Rat& A) {
          return via_pow(xbig::add(R(int64_t(1)), A), -k,
                         [](const Rat& B) { return value(xbig::sub(R(int64_t(1)), B)); });
        });
      });
    }, info);
  });

  add("gompertz", {"eta", "b"}, T::Schanuel, "1 - exp(-eta (e^(bx) - 1))", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double eta = p[0], b = p[1];
    need(positive(eta) && positive(b), "gompertz: eta, b > 0");
    if (x <= 0) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    return ziv([=](int N) {
      const Ball bx = xb::mul(E(b), E(x), N + 2);
      if (xb::compare_d(bx, 0x1p50) > 0) {  // eta (e^bx - 1) > 2^-1075 2^(2^50) > 2^52
        Ball one = xb::one();
        one.r = xb::pow2(-(int64_t(1) << 52));
        return one;
      }
      const Ball inner = xb::mul_d(xb::expm1(bx, N + 1), eta, N + 1);
      return xb::neg(xb::expm1(xb::neg(inner), N));
    }, nullptr, info);
  });

  add("kumaraswamy", {"a", "b"}, T::TieTestBounded, "1 - (1 - x^a)^b", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double a = p[0], b = p[1];
    need(positive(a) && positive(b), "kumaraswamy: a, b > 0");
    if (x <= 0) return special(0.0, info);
    if (x >= 1) return special(1.0, info);
    return ziv([=](int N) {
      const Ball w = xb::neg(xb::expm1(xb::mul_d(xb::log(E(x), N + 2), a, N + 2), N + 1));  // 1 - x^a
      return xb::neg(xb::expm1(xb::mul_d(xb::log(w, N + 1), b, N + 1), N));
    }, [=] {
      return guarded([&] {
        return via_pow(R(x), a, [&](const Rat& A) {
          return via_pow(xbig::sub(R(int64_t(1)), A), b,
                         [](const Rat& B) { return value(xbig::sub(R(int64_t(1)), B)); });
        });
      });
    }, info);
  });

  add("power_function", {"a"}, T::ExactTieTest, "x^a", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double a = p[0];
    need(positive(a), "power_function: a > 0");
    if (x <= 0) return special(0.0, info);
    if (x >= 1) return special(1.0, info);
    return ziv([=](int N) { return xb::pow(E(x), a, N); },
               [=] { return guarded([&] { return via_pow(R(x), a, [](const Rat& A) { return value(A); }); }); }, info);
  });

  add("arcsine", {}, T::NoMidpointValues, "Niven", [](const std::vector<double>&, double x, EvalInfo* info) {
    if (x <= 0) return special(0.0, info);
    if (x >= 1) return special(1.0, info);
    return ziv([=](int N) {
      const Ball omx = diff(1.0, x);
      if (x <= 0.5) {
        const Ball w = xb::sqrt(xb::div_exact(E(x), omx, N + 2), N + 1);
        return xb::scale2(over_pi(xb::atan(w, N + 1), N), 1);
      }
      const Ball w = xb::sqrt(xb::div_exact(omx, E(x), N + 2), N + 1);
      return one_minus(xb::scale2(over_pi(xb::atan(w, N + 1), N + 1), 1), N);
    }, nullptr, info);
  });

  add("levy", {"scale"}, T::Open, "erfc(sqrt(c/(2x)))", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double c = p[0];
    need(positive(c), "levy: scale > 0");
    if (x <= 0) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    return ziv([=](int N) { return two_upper_tail(xb::sqrt(quot(c, x, N + 2), N + 2), N); }, nullptr, info);
  });

  add("student_t2", {}, T::ExactTieTest, "1/2 + x/(2 sqrt(2 + x^2))", [](const std::vector<double>&, double x, EvalInfo* info) {
    if (x == -INFINITY) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    return ziv([=](int N) {
      const double u = std::fabs(x);
      const int W = N + 2;
      const Ball w = xb::sqrt(xb::add(xb::mul(E(u), E(u), W), E(2.0), W), W);
      const Ball t = xb::inv(xb::mul(w, xb::add(w, E(u), W), W), N + 1);
      return x < 0 ? t : one_minus(t, N);
    }, [=] {
      return guarded([&] {
        if (x == 0) return value(xbig::from_double(0.5));
        const Rat s2 = xbig::add(R(2.0), xbig::mul(R(x), R(x)));
        return via_pow(s2, 0.5, [&](const Rat& s) {
          return value(xbig::add(R(0.5), xbig::div(R(x), xbig::mul(R(2.0), s))));
        });
      });
    }, info);
  });

  add("triangular", {"a", "mode", "b"}, T::ExactTieTest, "rational; exact value", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double a = p[0], c = p[1], b = p[2];
    need(std::isfinite(a) && std::isfinite(b) && a <= c && c <= b && a < b, "triangular: a <= mode <= b, a < b");
    if (x <= a) return special(0.0, info);
    if (x >= b) return special(1.0, info);
    const bool left = x <= c && c > a;
    return ziv([=](int N) {
      const int W = std::max(N, 12);
      if (left) {
        const Ball d = diff(x, a);
        return xb::div_exact(xb::mul(d, d, W), xb::mul(diff(b, a), diff(c, a), W), N);
      }
      const Ball d = diff(b, x);
      return one_minus(xb::div_exact(xb::mul(d, d, W), xb::mul(diff(b, a), diff(b, c), W), N + 1), N);
    }, [=] {
      return guarded([&] {
        if (left) {
          const Rat d = xbig::sub(R(x), R(a));
          return value(xbig::div(xbig::mul(d, d), xbig::mul(xbig::sub(R(b), R(a)), xbig::sub(R(c), R(a)))));
        }
        const Rat d = xbig::sub(R(b), R(x));
        return value(xbig::sub(R(int64_t(1)),
                               xbig::div(xbig::mul(d, d), xbig::mul(xbig::sub(R(b), R(a)), xbig::sub(R(b), R(c))))));
      });
    }, info);
  });

  add("generalized_logistic", {"c"}, T::ExactTieTest, "x != 0: Lindemann; x = 0: exact 2^-c (a midpoint for c = 1075)", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double c = p[0];
    need(positive(c), "generalized_logistic: c > 0");
    if (x == -INFINITY) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    return ziv([=](int N) {
      if (x >= 0) {
        const Ball l = xb::log1p(xb::exp(E(-x), N + 2), N + 1);
        return xb::exp(xb::mul_d(l, -c, N + 1), N);
      }
      const Ball l = xb::sub(E(x), xb::log1p(xb::exp(E(x), N + 2), N + 1), N + 1);
      return xb::exp(xb::mul_d(l, c, N + 1), N);
    }, [=] {
      return guarded([&] {
        if (x != 0 || !is_integer(c)) return not_midpoint();
        if (c > 2000) return not_midpoint();  // 2^-c has denominator > 2^1075
        return value(xbig::make(1, xbig::from_u64(1), xbig::shl(xbig::from_u64(1), static_cast<long>(c))));
      });
    }, info);
  });

  add("geometric", {"p"}, T::ExactTieTest, "1 - (1-p)^floor(x), support {1, 2, ...}", [](const std::vector<double>& q, double x, EvalInfo* info) {
    const double p = q[0];
    need(std::isfinite(p) && p > 0 && p <= 1, "geometric: 0 < p <= 1");
    if (x < 1) return special(0.0, info);
    if (x == INFINITY || p == 1) return special(1.0, info);
    const double k = std::floor(x);
    return ziv([=](int N) {
      const Ball L = xb::log(diff(1.0, p), N + 2);
      return xb::neg(xb::expm1(xb::mul_d(L, k, N + 1), N));
    }, [=] {
      return guarded([&] {
        const Rat qq = xbig::sub(R(int64_t(1)), R(p));  // Q / 2^s, Q odd
        const long s = xbig::ctz(qq.den);
        if (static_cast<double>(s) * k > 1075) return not_midpoint();
        const uint64_t kk = static_cast<uint64_t>(k);
        const Rat pw = xbig::make(1, xbig::pow(qq.num, kk), xbig::pow(qq.den, kk));
        return value(xbig::sub(R(int64_t(1)), pw));
      });
    }, info);
  });

  // ------------------------------------------------ families outside the catalog
  add("gamma", {"shape", "scale"}, T::Open, "P(k, x/theta); integer shape: Lindemann", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double k = p[0], th = p[1];
    need(positive(k) && positive(th), "gamma: shape, scale > 0");
    if (x <= 0) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    return ziv([=](int N) { return xb::gamma_p(k, quot(x, th, N + 2), N); }, nullptr, info);
  });

  add("erlang", {"k", "scale"}, T::NoMidpointValues, "Lindemann", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double k = p[0], th = p[1];
    need(positive(k) && is_integer(k) && positive(th), "erlang: integer k >= 1, scale > 0");
    if (x <= 0) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    return ziv([=](int N) { return xb::gamma_p(k, quot(x, th, N + 2), N); }, nullptr, info);
  });

  add("chi_square", {"df"}, T::Open, "P(df/2, x/2); even df: Lindemann", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double df = p[0];
    need(positive(df), "chi_square: df > 0");
    if (x <= 0) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    return ziv([=](int N) { return xb::gamma_p(df / 2, xb::scale2(E(x), -1), N); }, nullptr, info);
  });

  add("poisson", {"lambda"}, T::NoMidpointValues, "Lindemann; support {0, 1, ...}", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double lam = p[0];
    need(positive(lam) && lam <= 0x1p40, "poisson: 0 < lambda <= 2^40");
    if (x < 0) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    const double k = std::floor(x);
    return ziv([=](int N) {
      if (k >= 0x1p52) {  // P(k+1, lambda) <= 2 (e lambda/(k+1))^(k+1) < 2^-1000
        Ball b = xb::one();
        b.r = xb::pow2(-1000);
        return b;
      }
      if (k + 1 > lam) return one_minus(xb::gamma_p(k + 1, E(lam), N + 1), N);
      // F = e^-lam lam^k / k! sum_{j<=k} k (k-1) ... (k-j+1) / lam^j
      const int W = N + 2;
      const Ball lp = xb::sub(xb::sub(xb::mul_d(xb::log(E(lam), W), k, W), E(lam), W), xb::lngamma(E(k + 1), W), W);
      const Ball pref = xb::exp(lp, W);
      Ball term = xb::one(), sum = xb::one();
      for (double j = 1; j <= k; ++j) {
        term = xb::div_exact(xb::mul_d(term, k - j + 1, W), E(lam), W);
        sum = xb::add(sum, term, W);
        const double rho = (k - j) / lam;  // ratio of the next term, decreasing in j
        if (rho < 0.5) {
          const xb::XD tail = xb::up_mul(xb::abs_upper(term), xb::xd(mw::up(2 * mw::up(rho))));
          if (xb::rel_small(tail, sum, 53 * W + 8)) {
            sum.r = xb::up_add(sum.r, tail);
            break;
          }
        }
      }
      return xb::mul(pref, sum, N);
    }, nullptr, info);
  });

  add("beta", {"a", "b"}, T::Open, "I_x(a,b); integer a, b: exact polynomial", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double a = p[0], b = p[1];
    need(positive(a) && positive(b), "beta: a, b > 0");
    if (x <= 0) return special(0.0, info);
    if (x >= 1) return special(1.0, info);
    return ziv([=](int N) { return xb::beta_i(a, b, E(x), diff(1.0, x), N); }, [=] {
      return guarded([&] {
        if (b == 1) return via_pow(R(x), a, [](const Rat& A) { return value(A); });
        if (a == 1) {
          return via_pow(xbig::sub(R(int64_t(1)), R(x)), b,
                         [](const Rat& B) { return value(xbig::sub(R(int64_t(1)), B)); });
        }
        if (!is_integer(a) || !is_integer(b) || a + b > 2000) return unknown();
        // I_x(a,b) = sum_{j=a}^{n} C(n,j) x^j (1-x)^(n-j), n = a+b-1
        const long n = static_cast<long>(a + b - 1);
        const Rat X = R(x), Y = xbig::sub(R(int64_t(1)), R(x));
        Rat sum = R(int64_t(0)), binom = R(int64_t(1));
        std::vector<Rat> xp(n + 1), yp(n + 1);
        xp[0] = yp[0] = R(int64_t(1));
        for (long j = 1; j <= n; ++j) {
          xp[j] = xbig::mul(xp[j - 1], X);
          yp[j] = xbig::mul(yp[j - 1], Y);
        }
        for (long j = 0; j <= n; ++j) {
          if (j > 0) binom = xbig::div(xbig::mul(binom, R(int64_t(n - j + 1))), R(int64_t(j)));
          if (j >= static_cast<long>(a)) sum = xbig::add(sum, xbig::mul(binom, xbig::mul(xp[j], yp[n - j])));
        }
        return value(sum);
      });
    }, info);
  });

  add("maxwell", {"scale"}, T::Open, "P(3/2, x^2/(2a^2))", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double a = p[0];
    need(positive(a), "maxwell: scale > 0");
    if (x <= 0) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    return ziv([=](int N) {
      const Ball z = quot(x, a, N + 2);
      if (xb::approx(z) < xb::normal_t0(N)) return xb::scale2(xb::mul(xb::phi_pdf(z, N + 1), xb::series_S(z, N + 1, 1), N), 1);
      const Ball rz = xb::add(xb::mills(z, N + 1), z, N + 1);
      return one_minus(xb::scale2(xb::mul(xb::phi_pdf(z, N + 1), rz, N + 1), 1), N);
    }, nullptr, info);
  });

  add("semicircle", {"radius"}, T::NoMidpointValues, "Lindemann", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double R0 = p[0];
    need(positive(R0), "semicircle: radius > 0");
    if (x <= -R0) return special(0.0, info);
    if (x >= R0) return special(1.0, info);
    return ziv([=](int N) {
      const int W = N + 2;
      const double ax = std::fabs(x);
      Ball phi;  // acos(|x|/R) in [0, pi/2]
      if (ax == 0) {
        phi = xb::scale2(xb::pi(W), -1);
      } else {
        const Ball rad = xb::sqrt(xb::mul(diff(R0, ax), total(R0, ax), W), W);  // sqrt(R^2 - x^2)
        phi = xb::atan(xb::div_exact(rad, E(ax), W), W);
      }
      const Ball g = u_minus_sin(xb::scale2(phi, 1), W);
      const Ball left = xb::scale2(over_pi(g, W), -1);  // (2 phi - sin 2 phi)/(2 pi)
      return x <= 0 ? left : one_minus(left, N);
    }, nullptr, info);
  });

  add("student_t", {"df"}, T::Open, "I_{df/(df+x^2)}(df/2, 1/2); odd df: Lindemann; even df: exact test", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double nu = p[0];
    need(positive(nu), "student_t: df > 0");
    if (x == -INFINITY) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    if (x == 0) return special(0.5, info);
    return ziv([=](int N) {
      const int W = N + 2;
      const Ball den = xb::add(E(nu), xb::mul(E(x), E(x), W), W);
      const Ball xb_ = xb::div_exact(E(nu), den, W);
      const Ball omx = xb::div_exact(xb::mul(E(x), E(x), W), den, W);
      const Ball J = xb::scale2(xb::beta_i(nu / 2, 0.5, xb_, omx, N + 1), -1);
      return x < 0 ? J : one_minus(J, N);
    }, [=] {
      return guarded([&] {
        if (!is_integer(nu)) return unknown();
        if (std::fmod(nu, 2.0) == 1.0) return not_midpoint();
        if (nu > 4000) return unknown();
        const Rat s2 = xbig::add(R(nu), xbig::mul(R(x), R(x)));
        return via_pow(s2, 0.5, [&](const Rat& s) {
          // F = 1/2 + x/(2s) sum_{j < nu/2} C(2j,j)/4^j (nu/s^2)^j
          const Rat r = xbig::div(R(nu), s2);
          Rat c = R(int64_t(1)), pw = R(int64_t(1)), sum = R(int64_t(0));
          const long m = static_cast<long>(nu / 2);
          for (long j = 0; j < m; ++j) {
            if (j > 0) {
              c = xbig::div(xbig::mul(c, R(int64_t(2 * j - 1))), R(int64_t(2 * j)));  // C(2j,j)/4^j
              pw = xbig::mul(pw, r);
            }
            sum = xbig::add(sum, xbig::mul(c, pw));
          }
          return value(xbig::add(R(0.5), xbig::mul(xbig::div(R(x), xbig::mul(R(2.0), s)), sum)));
        });
      });
    }, info);
  });

  add("f", {"d1", "d2"}, T::Open, "I_{d1 x/(d1 x + d2)}(d1/2, d2/2)", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double d1 = p[0], d2 = p[1];
    need(positive(d1) && positive(d2), "f: d1, d2 > 0");
    if (x <= 0) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    return ziv([=](int N) {
      const int W = N + 2;
      const Ball num = xb::mul(E(d1), E(x), W);
      const Ball den = xb::add(num, E(d2), W);
      return xb::beta_i(d1 / 2, d2 / 2, xb::div_exact(num, den, W), xb::div_exact(E(d2), den, W), N);
    }, nullptr, info);
  });

  add("inverse_gaussian", {"mean", "shape"}, T::Open, "Phi(t1) + phi(t1) R(t2)", [](const std::vector<double>& p, double x, EvalInfo* info) {
    const double mu = p[0], lam = p[1];
    need(positive(mu) && positive(lam), "inverse_gaussian: mean, shape > 0");
    if (x <= 0) return special(0.0, info);
    if (x == INFINITY) return special(1.0, info);
    return ziv([=](int N) {
      const int W = N + 2;
      const Ball r = xb::sqrt(quot(lam, x, W), W);  // sqrt(lambda/x)
      const Ball t1 = xb::div_exact(xb::mul(r, diff(x, mu), W), E(mu), W);
      const Ball t2 = xb::div_exact(xb::mul(r, total(x, mu), W), E(mu), W);
      const Ball pd = xb::phi_pdf(t1, W);
      if (x < mu) return xb::mul(pd, xb::add(xb::mills(xb::neg(t1), W), xb::mills(t2, W), W), N);
      return xb::add(xb::Phi(t1, W), xb::mul(pd, xb::mills(t2, W), W), N);
    }, nullptr, info);
  });

  return F;
}

const std::vector<Entry>& entries() {
  static const std::vector<Entry> e = build();
  return e;
}

}  // namespace

const char* termination_name(Termination t) {
  switch (t) {
    case Termination::NoMidpointValues: return "no-midpoint-values";
    case Termination::ExactTieTest: return "exact-tie-test";
    case Termination::TieTestBounded: return "tie-test-bounded";
    case Termination::Schanuel: return "schanuel";
    case Termination::Open: return "open";
    case Termination::Certificate: return "certificate";
  }
  return "?";
}

const std::vector<FamilyInfo>& families() {
  static const std::vector<FamilyInfo> v = [] {
    std::vector<FamilyInfo> out;
    for (const Entry& e : entries()) out.push_back(e.info);
    return out;
  }();
  return v;
}

double cdf(const std::string& family, const std::vector<double>& params, double x, EvalInfo* info) {
  for (const Entry& e : entries()) {
    if (e.info.name != family) continue;
    if (params.size() != e.info.params.size()) throw std::invalid_argument("cr_families: wrong parameter count");
    if (std::isnan(x)) return std::numeric_limits<double>::quiet_NaN();
    for (double v : params)
      if (std::isnan(v)) return std::numeric_limits<double>::quiet_NaN();
    if (info) *info = EvalInfo{};
    return e.impl(params, x, info);
  }
  throw std::invalid_argument("cr_families: unknown family " + family);
}

}  // namespace crf
