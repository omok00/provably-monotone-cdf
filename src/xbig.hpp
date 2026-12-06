#pragma once
// Exact rational arithmetic for the tie tests of the algebraic families
// (docs/CR_FAMILIES.md, "Exact values").  Integers are little-endian vectors
// of 32-bit limbs combined with 64-bit integer operations; every operation is
// exact.  Doubles enter only through their exact significand and exponent.
//
// rational_pow(r, a) decides whether r^a (r > 0 rational, a a binary64 number)
// is rational and, if so and its size is within the cap, returns it.  Write
// r = n/d in lowest terms and |a| = P / 2^k with P odd.  For k > 0,
// r^(P/2^k) is rational iff n and d are perfect 2^k-th powers (gcd(P, 2^k) =
// 1 and unique factorisation); then r^a = (n^(1/2^k) / d^(1/2^k))^P.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace xbig {

constexpr long kCapBits = 1L << 16;  // largest intermediate integer computed

struct Big {
  std::vector<uint32_t> w;  // little endian, no leading zero limbs
  void trim() {
    while (!w.empty() && w.back() == 0) w.pop_back();
  }
  bool zero() const { return w.empty(); }
};

inline Big from_u64(uint64_t v) {
  Big b;
  while (v) {
    b.w.push_back(static_cast<uint32_t>(v));
    v >>= 32;
  }
  return b;
}
inline long bitlen(const Big& a) {
  if (a.zero()) return 0;
  long n = 32L * static_cast<long>(a.w.size() - 1);
  uint32_t t = a.w.back();
  while (t) {
    ++n;
    t >>= 1;
  }
  return n;
}
inline long ctz(const Big& a) {  // a != 0
  long n = 0;
  size_t i = 0;
  while (a.w[i] == 0) {
    ++i;
    n += 32;
  }
  uint32_t t = a.w[i];
  while (!(t & 1)) {
    t >>= 1;
    ++n;
  }
  return n;
}
inline bool is_one(const Big& a) { return a.w.size() == 1 && a.w[0] == 1; }
inline bool is_odd(const Big& a) { return !a.zero() && (a.w[0] & 1); }
inline int cmp(const Big& a, const Big& b) {
  if (a.w.size() != b.w.size()) return a.w.size() < b.w.size() ? -1 : 1;
  for (size_t i = a.w.size(); i-- > 0;)
    if (a.w[i] != b.w[i]) return a.w[i] < b.w[i] ? -1 : 1;
  return 0;
}
inline Big shl(const Big& a, long k) {
  if (a.zero() || k == 0) return a;
  if (k < 0) throw std::invalid_argument("xbig::shl negative");
  if (bitlen(a) + k > 64 * kCapBits) throw std::length_error("xbig: integer too large");
  Big r;
  const long limbs = k / 32, bits = k % 32;
  r.w.assign(static_cast<size_t>(limbs), 0);
  uint32_t carry = 0;
  for (uint32_t x : a.w) {
    r.w.push_back(bits ? (x << bits) | carry : x);
    carry = bits ? x >> (32 - bits) : 0;
  }
  if (carry) r.w.push_back(carry);
  r.trim();
  return r;
}
inline Big shr(const Big& a, long k) {
  if (k <= 0) return a;
  const long limbs = k / 32, bits = k % 32;
  if (static_cast<size_t>(limbs) >= a.w.size()) return Big{};
  Big r;
  for (size_t i = static_cast<size_t>(limbs); i < a.w.size(); ++i) {
    uint64_t v = a.w[i] >> bits;
    if (bits && i + 1 < a.w.size()) v |= static_cast<uint64_t>(a.w[i + 1]) << (32 - bits);
    r.w.push_back(static_cast<uint32_t>(v));
  }
  r.trim();
  return r;
}
inline Big add(const Big& a, const Big& b) {
  Big r;
  const size_t n = std::max(a.w.size(), b.w.size());
  uint64_t c = 0;
  for (size_t i = 0; i < n; ++i) {
    c += (i < a.w.size() ? a.w[i] : 0ULL) + (i < b.w.size() ? b.w[i] : 0ULL);
    r.w.push_back(static_cast<uint32_t>(c));
    c >>= 32;
  }
  if (c) r.w.push_back(static_cast<uint32_t>(c));
  r.trim();
  return r;
}
inline Big sub(const Big& a, const Big& b) {  // a >= b
  if (cmp(a, b) < 0) throw std::invalid_argument("xbig::sub negative result");
  Big r;
  int64_t c = 0;
  for (size_t i = 0; i < a.w.size(); ++i) {
    c += static_cast<int64_t>(a.w[i]) - static_cast<int64_t>(i < b.w.size() ? b.w[i] : 0);
    if (c < 0) {
      r.w.push_back(static_cast<uint32_t>(c + (int64_t(1) << 32)));
      c = -1;
    } else {
      r.w.push_back(static_cast<uint32_t>(c));
      c = 0;
    }
  }
  r.trim();
  return r;
}
inline Big mul(const Big& a, const Big& b) {
  if (a.zero() || b.zero()) return Big{};
  if (bitlen(a) + bitlen(b) > 4 * kCapBits) throw std::length_error("xbig: product too large");
  std::vector<uint64_t> acc(a.w.size() + b.w.size() + 1, 0);
  Big r;
  r.w.assign(a.w.size() + b.w.size(), 0);
  for (size_t i = 0; i < a.w.size(); ++i) {
    uint64_t carry = 0;
    for (size_t j = 0; j < b.w.size(); ++j) {
      const uint64_t t = static_cast<uint64_t>(a.w[i]) * b.w[j] + r.w[i + j] + carry;
      r.w[i + j] = static_cast<uint32_t>(t);
      carry = t >> 32;
    }
    size_t k = i + b.w.size();
    while (carry) {
      const uint64_t t = static_cast<uint64_t>(r.w[k]) + carry;
      r.w[k] = static_cast<uint32_t>(t);
      carry = t >> 32;
      ++k;
    }
  }
  r.trim();
  return r;
}
inline Big mul_small(const Big& a, uint32_t m) { return mul(a, from_u64(m)); }
// Binary long division: q = floor(a / b), rem = a - q b.
inline std::pair<Big, Big> divmod(const Big& a, const Big& b) {
  if (b.zero()) throw std::domain_error("xbig: division by zero");
  if (cmp(a, b) < 0) return {Big{}, a};
  Big q, rem;
  const long n = bitlen(a);
  q.w.assign(a.w.size(), 0);
  for (long i = n - 1; i >= 0; --i) {
    rem = shl(rem, 1);
    if ((a.w[static_cast<size_t>(i / 32)] >> (i % 32)) & 1) {
      if (rem.zero()) rem.w.push_back(1);
      else rem.w[0] |= 1;
    }
    if (cmp(rem, b) >= 0) {
      rem = sub(rem, b);
      q.w[static_cast<size_t>(i / 32)] |= 1u << (i % 32);
    }
  }
  q.trim();
  return {q, rem};
}
// Binary gcd (Stein).
inline Big gcd(Big a, Big b) {
  if (a.zero()) return b;
  if (b.zero()) return a;
  const long sa = ctz(a), sb = ctz(b), s = std::min(sa, sb);
  a = shr(a, sa);
  b = shr(b, sb);
  while (true) {
    const int c = cmp(a, b);
    if (c == 0) break;
    if (c < 0) std::swap(a, b);
    a = sub(a, b);
    a = shr(a, ctz(a));
  }
  return shl(a, s);
}
// floor(sqrt(a)), bit by bit.
inline Big isqrt(const Big& a) {
  if (a.zero()) return a;
  Big r;
  for (long i = (bitlen(a) + 1) / 2; i >= 0; --i) {
    Big cand = r;
    const Big bit = shl(from_u64(1), i);
    cand = add(cand, bit);
    if (cmp(mul(cand, cand), a) <= 0) r = cand;
  }
  return r;
}
// a = s^2 exactly?
inline bool exact_sqrt(const Big& a, Big& s) {
  s = isqrt(a);
  return cmp(mul(s, s), a) == 0;
}
// a^e, or throws std::length_error if the result would exceed the cap.
inline Big pow(const Big& a, uint64_t e) {
  if (e == 0) return from_u64(1);
  if (a.zero() || is_one(a)) return a;
  const long bl = bitlen(a);
  if (static_cast<double>(bl - 1) * static_cast<double>(e) > static_cast<double>(kCapBits))
    throw std::length_error("xbig: power too large");
  Big result = from_u64(1), base = a;
  while (e) {
    if (e & 1) result = mul(result, base);
    e >>= 1;
    if (e) base = mul(base, base);
  }
  return result;
}

// ---------------------------------------------------------------- rationals
struct Rat {
  int sign = 0;  // -1, 0, 1
  Big num, den;  // den > 0, gcd(num, den) = 1
};
inline Rat make(int sign, Big num, Big den) {
  Rat r;
  if (num.zero()) {
    r.den = from_u64(1);
    return r;
  }
  const Big g = gcd(num, den);
  if (!is_one(g)) {
    num = divmod(num, g).first;
    den = divmod(den, g).first;
  }
  r.sign = sign;
  r.num = num;
  r.den = den;
  return r;
}
inline Rat from_int(int64_t v) {
  return make(v < 0 ? -1 : (v > 0 ? 1 : 0), from_u64(static_cast<uint64_t>(v < 0 ? -v : v)), from_u64(1));
}
// Exact value of a finite double.
inline Rat from_double(double v) {
  if (!std::isfinite(v)) throw std::invalid_argument("xbig: non-finite double");
  if (v == 0) return from_int(0);
  int e;
  const double m = std::frexp(std::fabs(v), &e);  // |v| = m 2^e
  const uint64_t M = static_cast<uint64_t>(std::ldexp(m, 53));
  const long E = e - 53;
  const int s = v < 0 ? -1 : 1;
  if (E >= 0) return make(s, shl(from_u64(M), E), from_u64(1));
  return make(s, from_u64(M), shl(from_u64(1), -E));
}
inline Rat neg(Rat a) {
  a.sign = -a.sign;
  return a;
}
inline Rat mul(const Rat& a, const Rat& b) {
  if (a.sign == 0 || b.sign == 0) return from_int(0);
  return make(a.sign * b.sign, mul(a.num, b.num), mul(a.den, b.den));
}
inline Rat inv(const Rat& a) {
  if (a.sign == 0) throw std::domain_error("xbig: inverse of zero");
  return make(a.sign, a.den, a.num);
}
inline Rat div(const Rat& a, const Rat& b) { return mul(a, inv(b)); }
inline Rat add(const Rat& a, const Rat& b) {
  if (a.sign == 0) return b;
  if (b.sign == 0) return a;
  const Big x = mul(a.num, b.den), y = mul(b.num, a.den), d = mul(a.den, b.den);
  if (a.sign == b.sign) return make(a.sign, add(x, y), d);
  const int c = cmp(x, y);
  if (c == 0) return from_int(0);
  return c > 0 ? make(a.sign, sub(x, y), d) : make(b.sign, sub(y, x), d);
}
inline Rat sub(const Rat& a, const Rat& b) { return add(a, neg(b)); }
inline int cmp(const Rat& a, const Rat& b) {
  const Rat d = sub(a, b);
  return d.sign;
}
inline bool is_dyadic(const Rat& a) { return a.sign == 0 || bitlen(a.den) - 1 == ctz(a.den); }

// Correct rounding (to nearest, ties to even) of a rational to binary64,
// with gradual underflow.  |q| must be below 2^1024.
inline double round_rn(const Rat& q) {
  if (q.sign == 0) return 0.0;
  // e = floor(log2 |q|)
  long e = bitlen(q.num) - bitlen(q.den);
  if (cmp(shl(q.num, e < 0 ? -e : 0), shl(q.den, e > 0 ? e : 0)) < 0) --e;
  if (e >= 1024) throw std::overflow_error("xbig::round_rn: overflow");
  const long ue = std::max(e - 52, -1074L);  // exponent of the unit in the last place
  // scaled = |q| 2^-ue = num 2^-ue / den
  const Big n = ue < 0 ? shl(q.num, -ue) : q.num;
  const Big d = ue > 0 ? shl(q.den, ue) : q.den;
  auto qr = divmod(n, d);
  Big I = qr.first;
  const int half = cmp(shl(qr.second, 1), d);
  if (half > 0 || (half == 0 && is_odd(I))) I = add(I, from_u64(1));
  if (bitlen(I) > 54) throw std::logic_error("xbig::round_rn: significand too long");
  uint64_t iv = 0;
  for (size_t i = I.w.size(); i-- > 0;) iv = (iv << 32) | I.w[i];
  const double r = std::ldexp(static_cast<double>(iv), static_cast<int>(ue));
  return q.sign < 0 ? -r : r;
}

// ---------------------------------------------------------------- powers
enum class PowStatus { Rational, Irrational, TooBig };
struct PowResult {
  PowStatus status;
  Rat value;
};
// r^a for r > 0 rational and a finite double.
inline PowResult rational_pow(const Rat& r, double a) {
  if (r.sign <= 0) throw std::domain_error("xbig::rational_pow: base must be positive");
  if (a == 0 || (is_one(r.num) && is_one(r.den))) return {PowStatus::Rational, from_int(1)};
  int e;
  const double m = std::frexp(std::fabs(a), &e);
  uint64_t P = static_cast<uint64_t>(std::ldexp(m, 53));
  long k = 53 - e;  // |a| = P 2^-k
  while (!(P & 1)) {
    P >>= 1;
    --k;
  }
  Big n = r.num, d = r.den;
  try {
    for (long i = 0; i < k; ++i) {  // at most log2(bitlen) + 1 effective steps
      Big sn, sd;
      if (!exact_sqrt(n, sn) || !exact_sqrt(d, sd)) return {PowStatus::Irrational, Rat{}};
      n = sn;
      d = sd;
      if (is_one(n) && is_one(d)) break;  // cannot happen for r != 1
    }
    uint64_t exponent = P;
    if (k < 0) {  // a = P 2^-k is an integer
      const double ev = std::ldexp(static_cast<double>(P), static_cast<int>(-k));
      if (ev > static_cast<double>(kCapBits)) return {PowStatus::TooBig, Rat{}};
      exponent = static_cast<uint64_t>(ev);
    }
    Rat out = make(1, pow(n, exponent), pow(d, exponent));
    if (a < 0) out = inv(out);
    return {PowStatus::Rational, out};
  } catch (const std::length_error&) {
    return {PowStatus::TooBig, Rat{}};
  }
}

}  // namespace xbig
