"""Finite computations of the normal_cdf_cr64 proof that the text does not carry out by hand.

    python scripts/check_cr64_range.py

docs/NORMAL_CR64_PROOF_KO.tex proves that normal_cdf_cr64 returns RN(Phi(x)).
With exact rational arithmetic (fractions.Fraction and Python integers) this
script checks the explicit numerical inequalities of
  * the radius rounding lemma (lem:upsound) and the crude operation bound
    (lem:crude),
  * the TwoSum growth bound of the renormalization fast path (lem:renorm),
    which lem:crude cites,
  * the positivity of the 1/sqrt(2 pi) center (lem:constsound),
  * the range lemma (lem:range): no binary64 value overflows and every loop is
    bounded, for N = 2, 3 and 6 words,
  * the analytic shortcut (lem:shortcut),
  * the values of Phi that the proof compares: Phi(-6) > 2^-30,
    Phi(-6) (1 + 2^-270) + 6 2^-1075 < 2^-29.9, Phi(-7.5) > 2^-45 and
    Phi(-38.25) > 2^-1063, and the midpoint scaling bound of lem:decide (the
    candidate and its neighbor lie within relative 2^-9 of 2^-K M),
    and the cancellation factor kappa of lem:series, which is recomputed here
    without mpmath and compared with results/2026-12-05/cr64-termination.json,
  * the constants that scripts/check_cr64_termination.py takes from the text of
    lem:horner-values, lem:exp, lem:series and lem:cf: r_max = 0.346574,
    |L| <= 0.69315, ub+ = 0.0013811, h = 1 +- 0.0014, E in [0.707, 1.415],
    c E in [0.2820, 0.5642] and [0.282, 0.565] (both inside [0.28, 0.57]),
    R in [1/39.3, 1/6], M in [2^-7.09, 2^-3.41] and [2^-7.2, 2^-3.4] and the
    factor 2^-29 for x > 0.
Comparisons that are plain identities of powers of two, such as
2^-880 / 2^-19 = 2^-861, are left to the text.

Irrational numbers enter only through rational bounds proved here: e^-x by
alternating partial sums (0 <= x <= 1) and powers of e^-1, e by a positive
series with a tail bound, pi by Machin's formula with alternating partial sums,
ln 2 = 2 atanh(1/3) by a positive series with a geometric tail, square roots by
integer square roots, and the Mills ratio R(t) = Phi(-t)/phi(t) by the
convergents of Laplace's continued fraction (even convergents <= R(t) <= odd
convergents, lem:mills).  For (1 + x)^n the script uses (1 + x)^n <= 1/(1 - n x)
when n x < 1 (Bernoulli applied to (1 + x)^-n).

Each check asserts the inequality that the proof uses and records the value.
Results: results/2026-12-05/cr64-range.json.
"""
from __future__ import annotations

import json
import math
from fractions import Fraction as Fr
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "2026-12-05" / "cr64-range.json"
TERMINATION = ROOT / "results" / "2026-12-05" / "cr64-termination.json"

u = Fr(1, 2 ** 53)
nu = Fr(1, 2 ** 52)
omega = 1 + Fr(1, 2 ** 46)  # up(fl(w)) <= omega w + 2^-1068 (Lemma updown)
c1 = 1 + Fr(1, 2 ** 39)     # factor of (C1) in the range lemma
delta = Fr(1, 2 ** 880)     # absolute term of (C1) and (C2)
d = Fr(1, 2 ** 100)         # relative term of (C2)
wf = Fr(1, 2 ** 52) * (1 + Fr(1, 2 ** 50))  # |c0 - M| <= wf |M| + 2^-1068 (Lemma wellformed)


def P(e: int) -> Fr:
    return Fr(2) ** e


def log2(q) -> float:
    q = Fr(q)
    if q <= 0:
        return float("-inf")
    return math.log2(q.numerator) - math.log2(q.denominator)


def le_pow2(q, num: int, den: int) -> bool:
    """q <= 2^(num/den) for q >= 0, decided exactly as q^den <= 2^num."""
    q = Fr(q)
    return q <= 0 or q ** den <= P(num)


def pow_upper(x: Fr, n: int) -> Fr:
    """Upper bound of (1 + x)^n for x >= 0 and n x < 1."""
    assert 0 <= n * x < 1
    return 1 / (1 - n * x)


def rational_above_pow2(num: int, den: int) -> Fr:
    """A rational q >= 2^(num/den), checked exactly."""
    q = Fr(math.ceil(2.0 ** (num / den) * 2 ** 100) + 1, 2 ** 100)
    assert q ** den >= P(num)
    return q


results: dict = {}


def record(name: str, ok: bool, **values) -> None:
    assert ok, (name, values)
    results[name] = {"ok": ok, **{k: (float(v) if isinstance(v, Fr) else v) for k, v in values.items()}}
    print(f"{name:34s} ok  " + "  ".join(f"{k}={results[name][k]}" for k in values))


# ---------------------------------------------------------------- bounds of constants
def alternating_exp(x: Fr, last: int) -> Fr:
    """sum_{k <= last} (-x)^k / k! for 0 <= x <= 1.  The terms alternate and decrease, so this is
    an upper bound of e^-x when last is even and a lower bound when last is odd."""
    assert 0 <= x <= 1
    return sum(((-x) ** k / math.factorial(k) for k in range(last + 1)), Fr(0))


E1_LO, E1_HI = alternating_exp(Fr(1), 81), alternating_exp(Fr(1), 80)


def exp_minus_bounds(x: Fr) -> tuple[Fr, Fr]:
    """Rational bounds of e^-x for x >= 0, as (e^-1)^n e^-f with n = floor(x) and f = x - n."""
    n = math.floor(x)
    f = x - n
    return E1_LO ** n * alternating_exp(f, 81), E1_HI ** n * alternating_exp(f, 80)


def e_upper(terms: int = 40) -> Fr:
    """Upper bound of e: sum_{k<=n} 1/k! + 2/(n+1)! (tail is at most twice its first term)."""
    return sum((Fr(1, math.factorial(k)) for k in range(terms + 1)), Fr(0)) + Fr(2, math.factorial(terms + 1))


def arctan_partial(m: int, last: int) -> Fr:
    return sum((Fr((-1) ** k, (2 * k + 1) * m ** (2 * k + 1)) for k in range(last + 1)), Fr(0))


def sqrt_bounds(q: Fr, digits: int = 100) -> tuple[Fr, Fr]:
    """Rationals lo <= sqrt(q) <= hi from integer square roots."""
    s = 10 ** digits
    lo = Fr(math.isqrt(math.floor(q * s * s)), s)
    hi = Fr(math.isqrt(math.ceil(q * s * s)) + 1, s)
    assert lo * lo <= q <= hi * hi
    return lo, hi


def mills_convergents(t: Fr, n: int) -> list[Fr]:
    """Convergents f_1, ..., f_n of Laplace's continued fraction for R(t) (Lemma mills):
    P_i = t P_{i-1} + a_i P_{i-2}, Q_i likewise, a_1 = 1, a_i = i - 1, P_-1 = 1, P_0 = 0, Q_-1 = 0, Q_0 = 1."""
    p_old, p, q_old, q = Fr(1), Fr(0), Fr(0), Fr(1)
    out = []
    for i in range(1, n + 1):
        a = 1 if i == 1 else i - 1
        p_old, p = p, t * p + a * p_old
        q_old, q = q, t * q + a * q_old
        out.append(p / q)
    return out


def mills_bounds(t: Fr, n: int = 400) -> tuple[Fr, Fr]:
    """Largest even and smallest odd convergent: f_even <= R(t) <= f_odd (Lemma mills)."""
    f = mills_convergents(t, n)
    return max(f[1::2]), min(f[0::2])


# arctan series alternate with decreasing terms: odd last index -> lower bound,
# even last index -> upper bound.
pi_lower = 16 * arctan_partial(5, 201) - 4 * arctan_partial(239, 100)
pi_upper = 16 * arctan_partial(5, 200) - 4 * arctan_partial(239, 101)
s2pi_lo = sqrt_bounds(2 * pi_lower)[0]  # <= sqrt(2 pi)
s2pi_hi = sqrt_bounds(2 * pi_upper)[1]  # >= sqrt(2 pi)
sqrt_2pi_lower = Fr(25066, 10000)
assert sqrt_2pi_lower <= s2pi_lo
E1 = alternating_exp(Fr(1), 60)        # >= e^-1
Ehalf = alternating_exp(Fr(1, 2), 60)  # >= e^-1/2
# ln 2 = 2 atanh(1/3) = 2 sum_k T_k, T_k = 1/((2k+1) 3^(2k+1)); T_{k+1} <= T_k / 9, so the tail after
# k = 59 is at most T_60 / (1 - 1/9).
ln2_lo = 2 * sum((Fr(1, (2 * k + 1) * 3 ** (2 * k + 1)) for k in range(60)), Fr(0))
ln2_hi = ln2_lo + 2 * Fr(1, 121 * 3 ** 121) / (1 - Fr(1, 9))
record("pi_ln2_bounds",
       Fr(314159, 100000) < pi_lower < pi_upper < Fr(314160, 100000) and pi_upper - pi_lower < P(-900)
       and Fr(693147, 10 ** 6) < ln2_lo < ln2_hi < Fr(693148, 10 ** 6),
       pi_width_log2=log2(pi_upper - pi_lower), ln2_width_log2=log2(ln2_hi - ln2_lo))


def phi_minus_bounds(t: Fr) -> tuple[Fr, Fr]:
    """Rational bounds of Phi(-t) = phi(t) R(t) for t > 0, phi(t) = e^(-t^2/2) / sqrt(2 pi)."""
    e_lo, e_hi = exp_minus_bounds(t * t / 2)
    r_lo, r_hi = mills_bounds(t)
    return e_lo * r_lo / s2pi_hi, e_hi * r_hi / s2pi_lo


def main() -> None:
    # ---------------------------------------------------- Lemma upsound (chapter 2)
    coef_up = (1 - u) ** 3 * (1 + (1 - u) * P(-48))
    const_up = -(1 - u) ** 2 * (2 + P(-48)) + 32 * (1 - u)  # unit 2^-1075
    record("up_sound_coefficients", coef_up > 1 and const_up > 0,
           coef_minus_1_log2=log2(coef_up - 1), const=const_up)
    coef_dn = (1 + u) ** 3 * (1 - (1 - u) * P(-48))
    const_dn = (1 + u) ** 3 + (1 + u) ** 2 - 32 * (1 + u)
    record("down_sound_coefficients", coef_dn < 1 and const_dn < 0,
           one_minus_coef_log2=log2(1 - coef_dn), const=const_dn)

    # ---------------------------------------------------- Lemma crude (C1), (C2)
    record("C1_factor", omega ** 50 * (1 + P(-50)) <= c1 and 50 * omega ** 50 * P(-1068) <= P(-1050),
           factor_minus_1_log2=log2(omega ** 50 * (1 + P(-50)) - 1))
    for n_words in (2, 3, 6):
        tail = P(-52 * n_words) * (1 + P(-50))
        rem = (3 * u * (1 + P(-49))) ** n_words
        record(f"C2_N{n_words}", tail <= P(-103) and rem <= P(-102),
               tail_log2=log2(tail), remainder_log2=log2(rem))
    small = 36 * (P(-960) * (1 + u) + P(-1075))
    record("C2_small_products", small <= P(-954), log2=log2(small))
    # mul with input radii <= 2^180: mid_a <= omega^6 sum|a_i| + 6 omega^6 2^-1068 (Lemma chain), and the
    # absolute part times r_b, through the radius chain, adds 6 omega^56 2^-1068 (r_a + r_b) <= 2^-884.
    # Lemma range (4) meets the premise: r_p <= 2^-21 Phat <= 2^-21 Qhat / t with Qhat <= 2^201, t >= 5.
    mul_extra = 6 * omega ** 56 * P(-1068) * 2 * P(180)
    record("C1_mul_radius", mul_extra <= P(-884) and P(-1050) + omega ** 50 * P(-1066) + P(-884) <= P(-880)
           and P(-21) * P(201) / 5 < P(178), extra_log2=log2(mul_extra))
    # Renormalization (Lemma renorm): fewer than 2^24 TwoSums, each raising the absolute sum by at most
    # 1 + 2u, and (1 + 2u)^(2^24) <= exp(2^-28) <= 1/(1 - 2^-28); values inside a TwoSum are at most
    # (1 + 5u) times it.  Lemma crude: at most 176 array terms, each <= (1 + 2^-52) 2^390.
    growth = 1 / (1 - P(24) * 2 * u)
    record("renorm_growth", growth <= 1 + P(-27) and (1 + 5 * u) * (1 + P(-27)) <= 1 + P(-26)
           and (1 + P(-26)) * P(1000) < P(1001) and 176 * (1 + P(-52)) * (1 + P(-26)) * P(390) < P(399),
           crude_array_log2=log2(176 * (1 + P(-52)) * (1 + P(-26)) * P(390)))

    # ---------------------------------------------------- (1) constants
    # arctan_inverse: power_0 = div_d(ball(1), m), power_k = div_d(power_{k-1}, m^2),
    # term_k = div_d(power_k, 2k+1), sum_k = add/sub(sum_{k-1}, term_k).  By (C1) with m^2 >= 9 and
    # 2k+1 >= 3: Mag(power_k) <= c1^(k+1) m^-(2k+1) + pow_abs, Mag(term_k) <= c1^(k+2) T_k + term_abs.
    pow_abs = delta / (1 - c1 / 9)
    term_abs = c1 * pow_abs / 3 + delta
    record("arctan_absolute_terms", pow_abs <= P(-870) and term_abs <= P(-870),
           power_log2=log2(pow_abs), term_log2=log2(term_abs))
    # Stopping test abs_upper(term) < 2^-(53N+24) sum.c0 with 2^-(53N+24) >= 2^-342.  The leading
    # component is c0 >= (1 - 2^-50) M (Lemma wellformed) and the center M of sum is within
    # relative 2^-80 of the partial sum s_k >= (1 - 1/(3m^2))/m (record arctan_center below).
    stops = {}
    for m in (3, 5, 239):
        lead = (1 - Fr(1, 3 * m * m)) * (1 - P(-80)) * (1 - P(-50)) / m
        assert lead >= Fr(95, 100) / m
        k = 1
        while not ((1 + P(-30)) * Fr(1, (2 * k + 1) * m ** (2 * k + 1)) + P(-860) < P(-342) * Fr(95, 100) / m):
            k += 1
        stops[m] = k
        # abs_upper(term_k) <= omega^7 (c1^(k+2) T_k + 2^-870) + 7 omega^7 2^-1068 (Lemma chain)
        assert omega ** 7 * c1 ** (k + 2) <= 1 + P(-30) and omega ** 7 * P(-870) + 8 * P(-1068) <= P(-860)
    record("arctan_iterations", stops == {3: 106, 5: 73, 239: 22}, k3=stops[3], k5=stops[5], k239=stops[239])
    # (C2) for the centers.  With p_k = m^-(2k+1) and the exact partial sum s_k:
    #   |P_k - p_k| <= ep_k,  ep_0 = d/m + delta,  ep_k = ep_{k-1} (1 + d)/m^2 + d p_k + delta,
    #   |T_k - T_k exact| <= et_k = (ep_k (1 + d) + d p_k)/(2k+1) + delta,
    #   |S_k - s_k| <= es_k,  es_0 = ep_0,  es_k = (es_{k-1} + et_k)(1 + d) + d s_max + delta,
    # where (1 - 1/(3m^2))/m <= s_k <= s_max = (1/m)/(1 - 1/m^2) for k >= 1.  es_k increases with k,
    # so the check at k = stops[m] covers every step of the loop.
    center_rel = {}
    for m in (3, 5, 239):
        s_min = (1 - Fr(1, 3 * m * m)) / m
        s_max = Fr(1, m) / (1 - Fr(1, m * m))
        ep = d / m + delta
        es = ep
        for k in range(1, stops[m] + 1):
            p_k = Fr(1, m ** (2 * k + 1))
            ep = ep * (1 + d) / (m * m) + d * p_k + delta
            et = (ep * (1 + d) + d * p_k) / (2 * k + 1) + delta
            es = (es + et) * (1 + d) + d * s_max + delta
        center_rel[m] = es / s_min
    record("arctan_center", all(v <= P(-80) for v in center_rel.values()),
           **{f"relative_log2_m{m}": log2(v) for m, v in center_rel.items()})
    # Mag of the returned sum.  Mag(sum_0) <= c1/m + delta, Mag(sum_k) <= c1 (Mag(sum_{k-1}) + Mag(term_k))
    # + delta.  After the loop sum.r = up(sum.r + 2 next), next = up(up(abs_upper(power_k)/m^2)/(2k+3)),
    # so Mag <= omega Mag + 2 omega next + 2^-1068 (Lemma updown(b)), with Mag(power_k) <= c1^2/m^3 +
    # pow_abs for k >= 1, abs_upper <= omega^7 Mag + 7 omega^7 2^-1068 (Lemma chain) and 2k+3 >= 5.
    # Mag(sum_k) increases with k, so the bound at k = stops[m] covers an earlier stop.
    atanh_major = {m: (1 + P(-30)) * Fr(1, m) / (1 - Fr(1, m * m)) + P(-860) for m in (3, 5, 239)}
    sum_mag = {}
    for m in (3, 5, 239):
        mag = c1 / m + delta
        for k in range(1, stops[m] + 1):
            mag = c1 * (mag + c1 ** (k + 2) * Fr(1, (2 * k + 1) * m ** (2 * k + 1)) + term_abs) + delta
        au = omega ** 7 * (c1 ** 2 / m ** 3 + pow_abs) + 7 * omega ** 7 * P(-1068)
        nxt = omega * (omega * au / (m * m) + P(-1068)) / 5 + P(-1068)
        sum_mag[m] = omega * mag + 2 * omega * nxt + P(-1068)
    record("arctan_sum_magnitude", all(sum_mag[m] <= atanh_major[m] for m in sum_mag),
           **{f"m{m}": v for m, v in sum_mag.items()})
    mag_ln2 = (1 + P(-44)) * 2 * atanh_major[3] * c1
    mag_pi = c1 * ((1 + P(-44)) * 16 * atanh_major[5] + (1 + P(-44)) * 4 * atanh_major[239]) + 2 * delta
    mag_2pi = (1 + P(-44)) * 2 * mag_pi + P(-1065)
    record("constant_magnitudes", mag_ln2 <= 1 and mag_pi <= Fr(34, 10) and mag_2pi <= 7,
           ln2=mag_ln2, pi=mag_pi, two_pi=mag_2pi)
    # inv_sqrt Newton (3 steps for N = 6, 2 for N = 2, 3) with Mag(v) <= 7.  The proof only
    # knows c0 > 3 (V > pi because 2 pi lies in the ball and abs_lower(v) > 0), so
    # z0 = fl(1/fl(sqrt(c0))) <= (1 + u)/((1 - u) sqrt(3)) <= (1 + 2^-50) * 0.5774.
    inv_sqrt3_upper = Fr(5774, 10000)
    assert inv_sqrt3_upper ** 2 * 3 >= 1
    record("inv_sqrt_start", (1 + u) / (1 - u) <= 1 + P(-50) and inv_sqrt3_upper * (1 + P(-50)) < Fr(5775, 10000))
    V = Fr(7)
    z = inv_sqrt3_upper * (1 + P(-50))
    zs = [z]
    for _ in range(3):
        me = c1 * (1 + c1 * V * (c1 * z * z + delta) + delta) + delta
        z = c1 * (z + (1 + P(-44)) / 2 * (c1 * z * me + delta) + P(-1065)) + delta
        zs.append(z)
    resid = c1 * (1 + c1 * V * (c1 * z * z + delta) + delta) + delta
    au = omega ** 7 * (1 + P(-50)) * z + P(-1060)  # abs_upper(z) for a ball of radius 0
    radius = omega * (omega * au * Fr(1, 2) + P(-1068)) / ((1 - P(-47)) * Fr(1, 2) - P(-1069)) + P(-1068)
    mag_c = z + radius  # Mag of the 1/sqrt(2 pi) ball
    record("inv_sqrt_newton", z <= 2 ** 14 and resid <= 2 ** 30 and radius <= 2 ** 14 and mag_c <= 2 ** 15,
           z_steps=[float(t) for t in zs], residual=resid, radius=radius, mag_c=mag_c,
           mag_c_log2=log2(mag_c))
    mag_c = Fr(2 ** 15)
    # Lemma constsound: the center Z returned by inv_sqrt is positive.  From
    # |c0 - V| <= 2^-52 (1 + 2^-50) V + 2^-1068 and V > pi: c0 > 3 and V <= (1 + 2^-51) c0.
    # Mag(v) <= 7 gives c0, V <= 7 and Z_0 >= (1 - u)^2 / sqrt(7) > 0.37.  Induction over the
    # <= 3 steps: V Z_j^2 <= 1 + 2^-48 and Z_j >= 0.37 * 0.49^j, so Z_j < 0.57 (V > pi).  With
    # s = V Z_j^2 in (0, 1 + 2^-48] and d = 2^-100 the (C2) errors of one step are
    #   |A_2 - s| <= (2 + d) d s + 9 * 2^-880                      (mul(z, z), mul(mid, .))
    #   |E - (1 - s)| <= e_rel + e_abs                               (sub(1, .))
    #   |Z + H - g| <= h_rel Z + h_abs                               (mul(z, e), scale2(., -1))
    #   |Z' - g| <= step_rel Z + step_abs                            (add(z, .))
    # with g = g(Z_j) = Z_j (3 - s) / 2 in [Z_j / 2, 1.5 Z_j].
    s_max = 1 + P(-48)
    z_low = Fr(37, 100) * Fr(49, 100) ** 2  # Z_j for j <= 2, the steps that compute Z_1..Z_3
    a2_abs = (1 + 7 * (1 + d)) * delta
    e_rel = max((2 + d) * d * s + d * abs(1 - s) + d * (2 + d) * d * s for s in (Fr(0), Fr(1), s_max))
    e_abs = a2_abs * (1 + d) + delta
    h_rel = d * (1 + e_rel + e_abs) / 2 + e_rel / 2
    h_abs = Fr(57, 100) * e_abs / 2 + delta / 2 + 6 * P(-1075)
    step_rel = Fr(3, 2) * d + (1 + d) * h_rel
    step_abs = (1 + d) * h_abs + delta
    rel_err = 2 * step_rel + 2 * step_abs / z_low  # relative to g >= Z_j / 2
    # Lemma crude applies to each operation of a step: z has radius 0, so Mag(z) <= (1 + 2^-50) Z_j +
    # 2^-1067 (Lemma wellformed), and Mag(mid) <= Mag(v) <= 7.  Op+ of mul(z, z), mul(mid, .), sub(1, .),
    # mul(z, e) and add(z, scale2(., -1)) by (C1) and the scale2 bound:
    mz = (1 + P(-50)) * Fr(57, 100) + P(-1067)
    op_zz = mz ** 2
    op_a2 = 7 * (c1 * op_zz + delta)
    op_e = 1 + c1 * op_a2 + delta
    mag_e = c1 * op_e + delta
    op_ze = mz * mag_e
    op_add = mz + (1 + P(-44)) * (c1 * op_ze + delta) / 2 + P(-1065)
    # The text prints the chain rounded (0.34, 2.39, 3.4, 2, 1.6); it also closes from Mag(z) < 0.58
    # when each printed value is fed to the next link.
    m58 = Fr(58, 100)
    printed_chain = (m58 ** 2 <= Fr(34, 100) and 7 * (c1 * Fr(34, 100) + delta) <= Fr(239, 100)
                     and 1 + c1 * Fr(239, 100) + delta <= Fr(34, 10)
                     and m58 * (c1 * Fr(34, 10) + delta) <= 2
                     and m58 + (1 + P(-44)) * (c1 * 2 + delta) / 2 + P(-1065) <= Fr(16, 10))
    record("inv_sqrt_center_positive",
           pi_lower * (1 - wf) - P(-1068) > 3 and (1 + P(-1068) / 3) / (1 - wf) <= 1 + P(-51)
           and (1 + P(-51)) * (1 + u) ** 2 / (1 - u) ** 2 <= 1 + P(-48)
           and (1 - u) ** 4 > 7 * Fr(37, 100) ** 2 and s_max < Fr(57, 100) ** 2 * pi_lower
           and a2_abs <= 9 * delta and e_rel <= (2 + P(-46)) * d and e_abs <= P(-875)
           and step_rel <= Fr(301, 100) * d and step_abs <= P(-870)
           and z_low / 2 >= P(-6) and rel_err <= Fr(603, 100) * d and Fr(603, 100) * d < P(-97)
           and (1 + P(-97)) ** 2 <= 1 + P(-95) and (1 - P(-97)) / 2 >= Fr(49, 100)
           and mz < Fr(58, 100) and op_zz <= Fr(34, 100) and op_a2 <= Fr(239, 100) and op_e <= Fr(34, 10)
           and op_ze <= 2 and op_add <= Fr(16, 10) and max(op_zz, op_a2, op_e, mag_e, op_ze, op_add) <= 7
           and printed_chain,
           step_rel_over_d=step_rel / d, rel_err_over_d=rel_err / d,
           op_plus=[float(v) for v in (op_zz, op_a2, op_e, op_ze, op_add)])

    # ---------------------------------------------------- (2) exponential
    kmax = math.floor(Fr(800) * Fr(1.4426950408889634) * (1 + u) + Fr(1, 2))
    record("exp_k_max", kmax <= 1154, k_max=kmax)
    # range reduction: y = a^2/2 < 800 exactly (Mag(y) <= (1 + 2u) 800), Mag(ln2) <= 1, k <= 1154
    mag_muld = c1 * 1154 * 1 + delta
    mag_r = c1 * (800 * (1 + 2 * u) + mag_muld) + delta
    mag_u = (1 + P(-44)) * P(-8) * mag_r + P(-1065)
    record("exp_reduction", mag_muld <= P(12) and mag_r <= P(13) and mag_u <= P(5),
           mul_d=mag_muld, r=mag_r, u=mag_u)
    # Taylor degree: next_M = up(up(term_M ub)/(M+1)) <= omega^2 term_M ub/(M+1) + (1 + omega) 2^-1068
    # (Lemma updown(b) twice, M + 1 >= 1).  With ub <= 1/4, by induction
    # next_M <= (omega^2/4)^(M+1)/(M+1)! + A with A <= 2^-1066 / (1 - omega^2/4).
    record("taylor_absolute", (1 + omega) * P(-1068) <= P(-1066) and P(-1066) / (1 - omega ** 2 / 4) <= P(-1065))
    M = 0
    while not (omega ** (2 * (M + 1)) * Fr(1, 4) ** (M + 1) / math.factorial(M + 1) + P(-1065) < P(-334)):
        M += 1
    nxt = omega ** (2 * (M + 1)) * Fr(1, 4) ** (M + 1) / math.factorial(M + 1) + P(-1065)
    record("taylor_degree", M == 52 and nxt < P(-337), M=M, next_log2=log2(nxt))
    # Horner: Mag(e_n) <= c1 (1 + c1^2 Mag(e_{n+1})/(4n)) + c1 (c1 delta + delta) + delta
    # (mul(u, e), div_d(., n), add(1, .) with Mag(u) <= ub <= 1/4)
    record("horner_absolute", c1 * (c1 * delta + delta) + delta <= P(-870))
    X = Fr(4, 3) + P(-30)
    record("horner_majorant", c1 * (1 + c1 ** 2 * X / 4) + P(-870) <= X, X=X)
    # e.r = up(e.r + 2 next) before the squarings, next < 2^-(53N+16) <= 2^-122 (Lemma updown(b))
    start = omega * X + 2 * omega * P(-122) + P(-1068)
    mag = Fr(4, 3) + P(-29)
    for _ in range(8):
        mag = c1 * mag * mag + delta
    record("exp_majorant", start <= Fr(4, 3) + P(-29) and mag <= P(107), log2=log2(mag))

    # ---------------------------------------------------- (3) series, a <= 6
    # a2u = up(fl(s + |e|)) with s = fl(a^2) <= 36 and |e| <= ulp(s)/2 <= 2^-48
    a2u = omega * (36 + P(-48)) + P(-1068)
    record("series_a2u", a2u <= 37, a2u=a2u)
    t = Fr(6)
    S = Fr(0)
    for n in range(201):
        S += t
        t = t * 36 / (2 * n + 3)
    S_up = S + 2 * t  # t = t_201 and the ratio is <= 36/405 < 1/2 afterwards
    record("S6", le_pow2(S_up, 263, 10), S6_upper=S_up, log2=log2(S_up))
    e18 = e_upper() ** 18
    record("absolute_growth_e18", e18 <= P(26), log2=log2(e18))
    record("series_step_factor", c1 ** 2 * (1 + P(-51)) <= (1 + P(-38)) ** 2)
    grow = pow_upper(P(-38), 3 * 100001)
    record("series_growth", grow <= 1 + P(-19), minus_1_log2=log2(grow - 1))
    # absolute terms: term_n adds (c1/(2n+1) + 1) delta <= (c1/3 + 1) delta per step, multiplied later by
    # at most (1 + 2^-38)^(2n) t_n/t_j, and sum_{j <= n} t_n/t_j <= sum_m (a^2/2)^m/m! = e^(a^2/2) <= e^18;
    # sum_n adds c1 A_t + delta per step, at most 100001 steps, each multiplied by <= c1^n <= grow.
    A_t = grow * (c1 / 3 + 1) * delta * e18
    A_s = grow * 100001 * (c1 * A_t + delta)
    record("series_absolute", A_t <= P(-830) and A_s <= P(-830), term_log2=log2(A_t), sum_log2=log2(A_s))
    # Mag(term_n), Mag(sum_n) <= (1 + 2^-19) S(6) + 2^-830.  After the loop sum.r = up(sum.r + 2 next)
    # with abs_upper(term) < 2^-(53N+16) sum.c0 <= 2^-122 2^27 = 2^-95 and
    # next = up(up(abs_upper(term) a2u)/(2n+3)), 2n + 3 >= 5 (Lemma updown(b)).
    term_sum = grow * S_up + P(-830)
    nxt = omega * (omega * P(-95) * 37 + P(-1068)) / 5 + P(-1068)
    record("series_term_sum", term_sum <= P(27) and 2 * omega * nxt + P(-1068) <= P(-91)
           and omega * term_sum + P(-91) <= P(27),
           log2=log2(term_sum), next_log2=log2(nxt), bumped_log2=log2(omega * term_sum + P(-91)))
    # mul(term_{n-1}, a2) has the exact value t_{n-1} a^2 = (2n+1) t_n; the largest is at a = 6.
    t = Fr(6)
    prod_max = Fr(0)
    for n in range(1, 202):
        t = t * 36 / (2 * n + 1)  # t = t_n(6)
        prod_max = max(prod_max, (2 * n + 1) * t)
    # its absolute term is c1 * 37 * 2^-830 + delta <= 2^-800
    prod_bound = (1 + P(-38)) ** 2 * grow * prod_max + P(-800)
    # div_d's remainder array has absolute sum <= 2 (1 + 2^-49) Mag(a) (Lemma crude)
    record("series_values", le_pow2(prod_max, 2806, 100) and le_pow2(prod_bound, 2807, 100)
           and 2 * (1 + P(-49)) * prod_bound <= P(30) and c1 * 37 * P(-830) + delta <= P(-800),
           product_max_log2=log2(prod_max), with_growth_log2=log2(prod_bound),
           div_d_array_log2=log2(2 * (1 + P(-49)) * prod_bound))
    # final ball: add/sub(1/2, scale2(mul(mul(c, E), sum), -k)) with k >= 0
    absolute = c1 * (Fr(1, 2) + (1 + P(-44)) * (c1 * delta * P(27) + delta) + P(-1065)) + delta
    record("series_composition", c1 ** 3 * (1 + P(-44)) <= (1 + P(-38)) ** 2 and absolute <= 1,
           factor_minus_1_log2=log2(c1 ** 3 * (1 + P(-44)) - 1))
    series_final = (1 + P(-38)) ** 2 * mag_c * P(107) * P(27) + 1
    record("series_final_magnitude", series_final <= P(150), log2=log2(series_final))

    # ---------------------------------------------------- (4) continued fraction
    record("cf_index", Fr(153, 4) + 199999 < P(18))  # t + a_i, t < 38.25, a_i = i - 1 <= 199999
    phi_step = c1 * (1 + P(-44)) * (1 + P(-853))
    record("cf_step_factor", le_pow2(phi_step - 1, -389, 10), minus_1_log2=log2(phi_step - 1))
    q = rational_above_pow2(-389, 10)  # q >= 2^-38.9
    big = pow_upper(q, 200000)
    record("cf_growth", le_pow2(big - 1, -212, 10), minus_1_log2=log2(big - 1))
    sandwich = (big - 1) + 200000 * P(-99)  # (1+2^-38.9)^i - (1-2^-99)^i <= this
    record("cf_sandwich", sandwich <= P(-21), log2=log2(sandwich))
    # Stored q.c0 <= 2^200 after the rescaling test, M(q) <= (c0 + 2^-1068)/(1 - wf) (Lemma wellformed),
    # M(q_i) >= (1 - 2^-99)^i Qhat_i >= (1 - 200000 2^-99) Qhat_i and Mag(q_i) <= (1 + 2^-38.9)^i Qhat_i.
    # Right after a rescaling q.c0 > 1, so M(q_i) >= (1 - 2^-1068)/(1 + wf).
    Q_hi = (P(200) + P(-1068)) / (1 - wf) / (1 - 200000 * P(-99))
    stored = big * P(201)
    Mq_min = (1 - P(-1068)) / (1 + wf)
    record("cf_scale_bounds", Q_hi <= P(201) and stored <= P(202) and Mq_min >= 1 - P(-51)
           and (1 - P(-51)) / big >= 1 - P(-21),
           stored_log2=log2(stored))
    # abs_lower(q_i) >= (1 - 2^-45) M - (1 + 2^-42) r - 2^-1060 (Lemma wellformed) with
    # r <= 2^-21 Qhat (record cf_sandwich) and Qhat >= 2^-19
    al = (1 - P(-45)) * (1 - 200000 * P(-99)) - (1 + P(-42)) * P(-21) - P(-1060) / P(-19)
    record("abs_lower_relative", al >= 1 - P(-20) and (1 - P(-20)) * P(-19) >= P(-20),
           one_minus_log2=log2(1 - al))
    # stopping rule: m1, m2 in [1/2, 1), so fl(m1 m2) >= 1/4 and down(v) >= (1 - 2^-47) v - 2^-1069;
    # num_e grows by the frexp exponent of up(num_m a_i) <= 2^18, at most 19 per step; scale by 200.
    record("stop_rule_values", (1 - P(-47)) / 4 - P(-1069) >= Fr(24, 100)
           and 19 * 200000 <= 4 * 10 ** 7 and 200 * 200000 <= 4 * 10 ** 7)
    # inv(q): Mag(mid) = sum |c_i| <= (1 + nu (1 + 2 nu)) |c0| + 2^-1069 (Lemma wellformed),
    # Mag(y0) = fl(1/c0) <= (1 + u)/|c0| and |c0| >= abs_lower(q) >= 2^-20
    mid_y0 = (1 + u) * (1 + nu * (1 + 2 * nu) + P(-1069) / P(-20))
    record("inv_mid_y0", mid_y0 <= 1 + P(-50), minus_1_log2=log2(mid_y0 - 1))
    # Newton majorant C_j >= Mag(mid) Mag(y_j): the absolute terms of y are multiplied by Mag(mid) <= 2^202
    C = 1 + P(-50)
    Cs = [C]
    for _ in range(3):
        me = c1 * (1 + c1 * C + delta) + delta
        C = c1 * C * (1 + c1 * me) + P(202) * (c1 + 1) * delta
        Cs.append(C)
    resid = c1 * (1 + c1 * C + delta) + delta
    record("inv_newton", max(Cs) <= 256 and resid <= 257, majorant=C, residual=resid)
    # the largest other value of inv: mul(mid, y)'s mid_a <= (1 + 2^-40) Mag(mid) + 2^-1065 (Lemma crude)
    record("inv_other_values", (1 + P(-40)) * stored + P(-1065) <= P(202))
    # lower bounds: t/(t^2+1) decreases for t >= 1 and t < 38.25; Qhat'_{i-1} >= Qhat_i / (t + a_i)
    t_max = Fr(153, 4)
    record("cf_lower_bounds", t_max / (t_max ** 2 + 1) >= Fr(10, 383) and (1 - P(-21)) * P(-18) >= P(-19)
           and P(-19) * Fr(10, 383) >= P(-25))
    # r_2 of inv(q): l_B, lb >= (1 - 2^-20) Qhat with Qhat in [2^-19, 2^201] and r_q <= 2^-21 Qhat;
    # down(fl(l_B lb)) >= (1 - 2^-47)(1 - u) l_B lb - 2^-1069 (Lemma updown)
    q_lo, q_hi = P(-19), P(201)
    den_coef = (1 - P(-47)) * (1 - u) * (1 - P(-20)) ** 2 - P(-1069) / q_lo ** 2
    r2_q = omega * P(-21) / (1 - P(-19)) + P(-1068) * q_hi  # Qhat r_2
    record("inv_r2", den_coef >= 1 - P(-19) and (1 - P(-19)) * q_lo ** 2 >= P(-41) and r2_q <= P(-20),
           r2_times_Q_log2=log2(r2_q))
    # upper bound of fl(l_B lb): abs_lower <= down(|c0|) <= (1 - 2^-48)(1 + u)|c0| and c0 <= 2^200
    lead_max = (1 - P(-48)) * (1 + u) * P(200)
    inv_den = (1 + u) * lead_max ** 2
    record("inv_denominator_upper", inv_den < (1 - P(-48)) * P(400),
           one_minus_ratio_log2=log2(1 - inv_den / P(400)))
    # Mag(inv(q)) <= 2^10 / Qhat: Mag(y) <= 256 / Mag(mid) <= 256 / c0 with c0 >= (1 - 2^-20) Qhat,
    # r_1 = up(up(abs_upper(y) eps) / down(1 - eps)) with eps < 1/2, r = up(r_1 + r_2)
    y_q = 256 / (1 - P(-20))
    au_q = (1 + P(-40)) * y_q + P(-1065) * q_hi
    eps = Fr(1, 2)
    den1 = (1 - P(-47)) * (1 - u) * (1 - eps) - P(-1069)
    r1_q = omega * (omega * au_q * eps + P(-1068) * q_hi) / den1 + P(-1068) * q_hi
    inv_q = y_q + omega * (r1_q + r2_q) + P(-1068) * q_hi
    # div(p, q) = mul(p, inv(q)) with Mag(p) <= big Phat and Phat / Qhat <= 1/t <= 1/5
    div_mag = c1 * big * inv_q / 5 + delta
    hull_mag = (1 + P(-38)) * 2 * div_mag + P(-870)
    record("cf_magnitudes", inv_q <= P(10) and le_pow2(c1 * big * inv_q, 101, 10) and div_mag <= P(11)
           and hull_mag <= P(13),
           inv_times_Q=inv_q, div_log2=log2(div_mag), hull_log2=log2(hull_mag))
    cf_final = c1 * (c1 * mag_c * P(107) + delta) * P(13) + delta
    # x > 0: scale2(m, -k) with k >= 0, then sub(1, .)
    cf_final_pos = c1 * (1 + (1 + P(-44)) * P(136) + P(-1065)) + delta
    record("cf_final_magnitude", cf_final <= P(136) and cf_final_pos <= P(137),
           log2=log2(cf_final), x_positive_log2=log2(cf_final_pos))

    # ---------------------------------------------------- (5) decision
    # A normal start y0 = ldexp(c0, -K) is 2^-K c0 exactly when 2^-K c0 >= 2^-1022.  Otherwise it is
    # 2^-1022, rounded up from 2^-K c0 >= 2^-1022 - 2^-1075, so y0 - 2^-K c0 <= 2^-1075 = u y0.  In both
    # cases y0 <= 2^-K c0 / (1 - u).  y moves at most 8 times up and its upper neighbour (nextafter) is
    # one more step; a step multiplies a normal number by <= 1 + 2^-52, and the midpoint parts are below
    # the neighbour.
    record("decision_candidate", (1 + nu) ** 9 / (1 - u) <= 1 + P(-48),
           factor_minus_1_log2=log2((1 + nu) ** 9 / (1 - u) - 1))
    # values: center components and r (<= Mag of the final ball <= 2^150 by (3), (4)), 2^K times
    # the candidate, its neighbours and the midpoint parts (<= (1 + 2^-48) c0 for a normal start,
    # <= 2^(K - 1021) for a subnormal one)
    final = P(150)
    assert series_final <= final and cf_final_pos <= final
    edge = max((1 + P(-48)) * final, P(1154 - 1021))
    array_sum = final + 2 * edge  # renormalization intermediates of compare_edge are below this
    record("decision_magnitude", array_sum <= P(152),
           edge_log2=log2(edge), array_sum_log2=log2(array_sum))

    # ---------------------------------------------------- analytic shortcut
    s40 = E1 ** 800 / (40 * sqrt_2pi_lower)
    s9 = E1 ** 40 * Ehalf / (9 * sqrt_2pi_lower)
    record("shortcut_minus40", s40 < P(-1160), log2=log2(s40))
    record("shortcut_plus9", s9 < P(-62), log2=log2(s9))
    record("phi0_below_half", sqrt_2pi_lower > 2)

    # ---------------------------------------------------- (6) values of Phi and kappa
    # Phi(-t) = phi(t) R(t) with f_even <= R(t) <= f_odd (Lemma mills); f_2 = t/(t^2+1),
    # f_3 = (t^2+2)/(t^3+3t).
    f6 = mills_convergents(Fr(6), 4)
    record("mills_small_convergents", f6[0] == Fr(1, 6) and f6[1] == Fr(6, 37) and f6[2] == Fr(38, 234)
           and f6[3] == Fr(246, 1515))
    e18_lo, e18_hi = exp_minus_bounds(Fr(18))
    phi6_f3 = e18_hi * Fr(38, 234) / s2pi_lo  # phi(6) f_3(6) >= Phi(-6)
    phi6_lo, phi6_hi = phi_minus_bounds(Fr(6))
    phi75_lo = phi_minus_bounds(Fr(15, 2))[0]
    phi3825_lo = phi_minus_bounds(Fr(153, 4))[0]
    record("phi_values",
           phi6_lo > P(-30) and (phi6_f3 * (1 + P(-270)) + 6 * P(-1075)) ** 10 < P(-299) and phi6_hi <= phi6_f3
           and phi6_hi - phi6_lo <= P(-100) * phi6_lo and phi75_lo > P(-45) and phi3825_lo > P(-1063),
           phi_minus_6_log2=[log2(phi6_lo), log2(phi6_hi)], phi6_f3_log2=log2(phi6_f3),
           phi_minus_7_5_lower_log2=log2(phi75_lo), phi_minus_38_25_lower_log2=log2(phi3825_lo))
    # kappa = (floor(10^6 * 0.5 / Phi(-6)) + 1) 10^-6 (1 + 2^-200) (Lemma series).  The bounds of
    # Phi(-6) fix the floor; the proof needs P/(1/2 - P) <= kappa with 1/2 - P >= Phi(-6)(1 - 2^-260).
    F = math.floor(Fr(10 ** 6, 2) / phi6_hi)
    kappa = Fr(F + 1, 10 ** 6) * (1 + P(-200))
    kappa_json = json.loads(TERMINATION.read_text(encoding="utf-8"))["bounds"]["cancellation_kappa"]
    record("kappa", F == math.floor(Fr(10 ** 6, 2) / phi6_lo) and 2 * kappa * phi6_lo * (1 - P(-260)) >= 1
           and float(kappa) == kappa_json,
           kappa=kappa, log2=log2(kappa), termination_json=kappa_json)

    # ---------------------------------------------------- (7) inputs of the termination script
    # Lemma horner-values (a): kd = nearbyint(fl(Y0 c_e)), c_e = fl(1/ln2) with |c_e - 1/ln2| <= 2^-53
    # and y = Y0 + Y1, |Y1| <= u Y0, so |y/ln2 - fl(Y0 c_e)| <= (2/ln2 + 1 + u) u Y0, Y0 <= (1 + u) y,
    # y = a^2/2 < 38.25^2/2.  Then |R| <= ln2 (1/2 + 2^-41.5) and kd <= y/ln2 + 2^-41.5 + 1/2.
    q415 = rational_above_pow2(-83, 2)  # >= 2^-41.5
    r_max = Fr(346574, 10 ** 6)
    y_max = Fr(153, 4) ** 2 / 2
    record("exp_reduction_inputs",
           2 / ln2_lo + 1 + u <= Fr(3886, 1000) and (1 + u) * y_max < Fr(7316, 10)
           and (Fr(3886, 1000) * Fr(7316, 10) * u) ** 2 < P(-83)
           and ln2_hi * (Fr(1, 2) + q415) < r_max and ln2_hi + P(-317) <= Fr(69315, 100000)
           and y_max / ln2_lo + q415 < Fr(10554, 10) and y_max / ln2_lo + q415 + Fr(1, 2) < 1056
           and 18 / ln2_lo + q415 + Fr(1, 2) < 27,
           y_max=y_max, kd_cf=y_max / ln2_lo, r_max_slack=r_max - ln2_hi * (Fr(1, 2) + q415))
    # Lemma horner-values (b)-(d) with the constants of the termination chapter (lambda = 2^-40,
    # theta_a = 2^-312 (1 + 2^-39)(1 + lambda), eta_a = 2^-890) and r_l <= 2^-317.28 (Lemma constants)
    lam = P(-40)
    theta_a = P(-312) * (1 + P(-39)) * (1 + lam)
    r_r = (1 + lam) ** 2 * 1056 * P(-317) + theta_a * (1 + lam) * (1056 * Fr(69315, 100000) + r_max) + 3 * P(-890)
    r_u = (1 + lam) * r_r / 256 + P(-1060)
    ub = (1 + P(-42)) * (r_max / 256 + 2 * r_u) * (1 + P(-50)) + P(-1060)
    ub_plus = Fr(13811, 10 ** 7)
    h_dev = ub_plus / (1 - ub_plus)
    record("horner_value_inputs",
           le_pow2(r_r, -3024, 10) and le_pow2(r_u, -3104, 10)
           and ub < Fr(13540, 10 ** 7) and Fr(13540, 10 ** 7) <= ub_plus and ub_plus ** 2 >= P(-19)
           and h_dev < Fr(1384, 10 ** 6) and Fr(1384, 10 ** 6) + P(-290) <= Fr(14, 10000),
           r_u_log2=log2(r_u), ub=ub, h_deviation=h_dev)
    # Lemma exp, series and cf: the values lie in [e^-r_max, e^r_max] (E), 1/sqrt(2 pi) (c) and
    # [f_2(38.25), f_1(6)] (R); the centers of E and c E are within relative rho <= 2^-280 of the
    # value v, so they lie in [v (1 - rho), v / (1 - rho)].  The proof of Lemma cf puts the center M
    # within relative 2^-270 of its value.
    em_lo = exp_minus_bounds(r_max)[0]  # <= e^-r_max, so e^r_max <= 1/em_lo
    E_lo, E_hi = em_lo * (1 - P(-280)), 1 / ((1 - P(-280)) * em_lo)
    cE_lo = (1 - P(-280)) / s2pi_hi * E_lo
    cE_hi = E_hi / ((1 - P(-280)) * s2pi_lo)
    R_lo, R_hi = Fr(153, 4) / (Fr(153, 4) ** 2 + 1), Fr(1, 6)
    M_lo, M_hi = cE_lo * R_lo * (1 - P(-270)), cE_hi * R_hi * (1 + P(-270))
    # The intervals printed in the text.  Lemma exp: [e^-0.3466, e^0.3466] is in [0.70708, 1.41426] and a
    # center within relative 2^-279 of it is in [0.707, 1.415].  Lemma series and cf: 0.707/sqrt(2 pi)
    # > 0.282 and 1.415/sqrt(2 pi) < 0.565; a center within relative 2^-270 of a value in
    # [0.282/39.3, 0.565/6] lies in [2^-7.2, 2^-3.4].  Finite-computation section: c E in
    # [0.2820, 0.5642] and M in [0.2820 f_2(38.25)(1 - 2^-270), 0.5642 (1 + 2^-270)/6], which lies in
    # [2^-7.09, 2^-3.41].
    e3466_lo = exp_minus_bounds(Fr(3466, 10000))[0]  # <= e^-0.3466, so e^0.3466 <= 1/e3466_lo
    t5_lo, t5_hi = Fr(282, 1000) * (1 - P(-270)) / Fr(393, 10), Fr(565, 1000) * (1 + P(-270)) / 6
    text_lo, text_hi = Fr(2820, 10 ** 4) * R_lo * (1 - P(-270)), Fr(5642, 10 ** 4) * (1 + P(-270)) * R_hi
    printed = (e3466_lo >= Fr(70708, 10 ** 5) and 1 / e3466_lo <= Fr(141426, 10 ** 5)
               and Fr(70708, 10 ** 5) * (1 - P(-279)) >= Fr(707, 1000)
               and Fr(141426, 10 ** 5) * (1 + P(-279)) <= Fr(1415, 1000)
               and E_lo >= Fr(707, 1000) and E_hi <= Fr(1415, 1000)
               and Fr(707, 1000) / s2pi_hi > Fr(282, 1000) and Fr(1415, 1000) / s2pi_lo < Fr(565, 1000)
               and t5_lo ** 5 >= P(-36) and t5_hi ** 5 <= P(-17)
               and cE_lo >= Fr(2820, 10 ** 4) and cE_hi <= Fr(5642, 10 ** 4)
               and text_lo ** 100 >= P(-709) and text_hi ** 100 <= P(-341))
    # x > 0: 2^-k M <= Phi(-6)(1 + 2^-270) < 2^-29.9 (record phi_values) and rho_m >= theta_0 >= 2^-312
    w = rational_above_pow2(-299, 10)  # >= 2^-29.9
    pos_factor = (1 + P(-44)) * w / (1 - w) + P(-752)
    record("cf_value_inputs",
           E_lo >= Fr(70, 100) and E_hi <= Fr(142, 100) and cE_lo >= Fr(28, 100) and cE_hi <= Fr(57, 100)
           and R_lo >= Fr(10, 393) and R_lo ** 10 >= P(-53) and R_hi ** 2 <= P(-5)
           and M_lo ** 5 >= P(-36) and M_hi ** 5 <= P(-17) and pos_factor <= P(-29)
           and cE_lo * P(-55) * P(-26) >= P(-83) and printed,
           E=[float(E_lo), float(E_hi)], cE=[float(cE_lo), float(cE_hi)],
           M_log2=[log2(M_lo), log2(M_hi)], M_text_log2=[log2(text_lo), log2(text_hi)],
           M_kernel_text_log2=[log2(t5_lo), log2(t5_hi)], x_positive_factor_log2=log2(pos_factor))
    # Lemma decide, midpoint scaling for x < 0 (continued fraction).  |w - F| <= c_w F with
    # c_w = 2^-52 (1 + 2^-47), y0 = RN(w) and y* = RN(F), so both are within a F + 2^-1075 of F; the
    # candidate y lies between them and its neighbor z has |z - y| <= 2^-52 y + 2^-1074.  Hence
    # |y - F|, |z - F| <= 2^-50 F + 2^-1073.  With F > 2^-1063 and |2^K F - M| <= r <= 2^-235 M, y and z
    # are within relative 2^-9 of 2^-K M, and M in [2^-7.2, 2^-3.4] puts 2^K y, 2^K z in [2^-7.3, 2^-3.3].
    c_w = P(-52) * (1 + P(-47))
    a_y = u * (1 + c_w) + c_w
    rel_F = a_y + P(-52) * (1 + a_y)
    abs_F = P(-1075) * (1 + P(-52)) + P(-1074)
    rel_V = (P(-50) + P(-10)) * (1 + P(-235)) + P(-235)
    record("decide_scaling",
           rel_F <= P(-50) and abs_F <= P(-1073) and P(-1073) <= P(-10) * P(-1063) and rel_V <= P(-9)
           and (1 - P(-9)) ** 10 >= Fr(1, 2) and (1 + P(-9)) ** 10 <= 2,
           relative_to_F_log2=log2(rel_F), relative_to_value_log2=log2(rel_V))

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print("all checks passed; wrote", OUT.relative_to(ROOT))


if __name__ == "__main__":
    main()
