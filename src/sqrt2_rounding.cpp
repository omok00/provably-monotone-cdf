#include "sqrt2_rounding.hpp"
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>

#if !defined(__SIZEOF_INT128__)
#error "This exact comparator requires a compiler with unsigned 128-bit integers"
#endif

namespace monotone_cdf {
namespace {
__extension__ typedef unsigned __int128 U128;
constexpr std::uint64_t sign_bit = UINT64_C(0x8000000000000000);
constexpr std::uint64_t max_finite = UINT64_C(0x7fefffffffffffff);
constexpr std::uint64_t fraction_mask = UINT64_C(0x000fffffffffffff);
constexpr double inverse_root_two = 0x1.6a09e667f3bcdp-1;

std::uint64_t bits(double x) {
  std::uint64_t result;
  std::memcpy(&result, &x, sizeof result);
  return result;
}
double value(std::uint64_t x) {
  double result;
  std::memcpy(&result, &x, sizeof result);
  return result;
}
struct Dyadic { std::uint64_t significand; int exponent; };
Dyadic decode(std::uint64_t positive) {
  const int exponent = static_cast<int>(positive >> 52);
  return { (positive & fraction_mask) | (exponent ? UINT64_C(1) << 52 : 0),
           exponent ? exponent - 1075 : -1074 };
}
int length(U128 x) {
  const auto hi = static_cast<std::uint64_t>(x >> 64);
  if (hi) return 128 - __builtin_clzll(hi);
  const auto lo = static_cast<std::uint64_t>(x);
  return lo ? 64 - __builtin_clzll(lo) : 0;
}
// Both integers have at most 108 bits. Only align exponents after the top-bit
// exponents agree: every shift then has a result of at most 108 bits.
int compare_scaled(U128 a, int ae, U128 b, int be) {
  if (!a || !b) return a == b ? 0 : a ? 1 : -1;
  const int atop = length(a) + ae, btop = length(b) + be;
  if (atop != btop) return atop < btop ? -1 : 1;
  if (ae > be) a <<= static_cast<unsigned>(ae - be);
  else b <<= static_cast<unsigned>(be - ae);
  return a == b ? 0 : a < b ? -1 : 1;
}
U128 square(std::uint64_t x) { return static_cast<U128>(x) * x; }
// Sign(x/sqrt(2) - y) for positive dyadic x,y.
int compare_point(Dyadic x, std::uint64_t y) {
  const Dyadic dy = decode(y);
  return compare_scaled(square(x.significand), 2*x.exponent,
                        square(dy.significand), 2*dy.exponent + 1);
}
// Sign(x/sqrt(2) - (a+b)/2), with adjacent finite positive a,b.
int compare_midpoint(Dyadic x, std::uint64_t a, std::uint64_t b) {
  const Dyadic da = decode(a), db = decode(b);
  const int exponent = da.exponent < db.exponent ? da.exponent : db.exponent;
  const std::uint64_t sum = (da.significand << (da.exponent - exponent))
                          + (db.significand << (db.exponent - exponent));
  return compare_scaled(square(x.significand), 2*x.exponent,
                        square(sum), 2*(exponent - 1) + 1);
}
Sqrt2Division finish(std::uint64_t magnitude, std::uint64_t rounded,
                     bool negative, unsigned corrections, bool searched) {
  const Dyadic input = decode(magnitude);
  const int relation = compare_point(input, rounded);
  // For nonzero rational x, x/sqrt(2) is irrational, so relation != 0.
  const std::uint64_t lo = relation > 0 ? rounded : rounded - 1;
  const std::uint64_t hi = relation > 0 ? rounded + 1 : rounded;
  if (negative) return {value(rounded | sign_bit), value(hi | sign_bit),
                        value(lo | sign_bit), corrections, searched};
  return {value(rounded), value(lo), value(hi), corrections, searched};
}
}

Sqrt2Division divide_sqrt2_exact(double x) {
  static_assert(sizeof(double) == 8 && std::numeric_limits<double>::digits == 53
                && std::numeric_limits<double>::is_iec559, "binary64 required");
  const std::uint64_t raw = bits(x), magnitude = raw & ~sign_bit;
  const bool negative = (raw & sign_bit) != 0;
  if (!magnitude || magnitude > max_finite) return {x, x, x, 0, false};
  const Dyadic input = decode(magnitude);
  std::uint64_t candidate = bits(value(magnitude) * inverse_root_two);
  // The floating approximation is only a starting point. Exact comparisons
  // certify every accepted answer; the bounded search handles any bad guess.
  for (unsigned corrections = 0; corrections < 4; ++corrections) {
    if (candidate && compare_midpoint(input, candidate-1, candidate) < 0) {
      --candidate;
      continue;
    }
    if (candidate < max_finite && compare_midpoint(input, candidate, candidate+1) > 0) {
      ++candidate;
      continue;
    }
    return finish(magnitude, candidate, negative, corrections, false);
  }
  // 0 < x/sqrt(2) < x. Ordered positive bit patterns give a finite search.
  std::uint64_t lo = 0, hi = magnitude;
  while (hi - lo > 1) {
    const std::uint64_t middle = lo + (hi-lo)/2;
    if (compare_point(input, middle) > 0) lo = middle;
    else hi = middle;
  }
  const int relation = compare_midpoint(input, lo, hi);
  candidate = relation > 0 ? hi : lo;
  return finish(magnitude, candidate, negative, 4, true);
}
}  // namespace monotone_cdf
