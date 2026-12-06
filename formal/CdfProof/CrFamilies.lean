import CdfProof.Rounding
import Mathlib.Algebra.GeomSum
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Data.Int.GCD
import Mathlib.Data.Nat.Prime.Basic
import Mathlib.Data.Rat.Lemmas
import Mathlib.Data.Real.Irrational
import Mathlib.Data.ZMod.Basic
import Mathlib.Topology.Order.Basic

/-!
# Correct rounding of every documented CDF family: the decision layer

Proof layer of `src/cr_families.cpp` (docs/CR_FAMILIES.md).  The evaluator
encloses `F(x)` in balls of growing precision (Ziv's strategy) and returns a
value only when an exact comparison puts the enclosure strictly inside one
rounding cell, or when an exact rational computation gives `F(x)` itself.
This file proves

1. the Ziv loop: enclosures whose widths tend to 0 eventually lie inside the
   rounding cell of `RN(F)` whenever `F` is not a rounding midpoint, and then
   every member rounds to the same value; at a midpoint no enclosure can
   decide, so an exact test is necessary;
2. midpoints of binary64 are dyadic: their reduced denominator is `2^e` with
   `e ≤ 1075`, so an irrational value, or a rational value whose reduced
   denominator is not such a power of two, is never a midpoint;
3. the rational-power lemma behind the exact tie tests: if `t^P` and `t^M`
   are rational with `gcd(P, M) = 1` then `t` is rational, and the numerator
   and denominator of `t^k` are `k`-th powers;
4. the geometric tail bound used by every positive series of the kernels
   (ratio `ρ < 1`, not only `ρ ≤ 1/2`);
5. the size bound of the Burr XII / Dagum ties: odd `u, v` with
   `u^C + v^C = 2^E` satisfy `u^C + v^C = u + v` for odd `C`, and `u = v = 1`
   for `C ≥ 2` (odd `C ≥ 3` or even `C`).

Visible hypotheses: the enclosures (C++ ball arithmetic, docs/CR_FAMILIES.md
§2–3), the nearest-rounding selector of `Rounding.lean`, the binary64 cell
structure (neighbours of a representable value), and the transcendence
theorems (Lindemann–Weierstrass, Gelfond–Schneider, Niven) quoted in the
document for the families without midpoint values.
-/

set_option autoImplicit false

namespace CdfProof
namespace CrFamilies

noncomputable section

open Finset Filter Topology

/-! ## 1. The Ziv loop -/

/-- Closed enclosures `[lo n, hi n]` of `F` whose widths tend to 0. -/
structure Enclosures (F : ℝ) where
  lo : ℕ → ℝ
  hi : ℕ → ℝ
  lo_le : ∀ n, lo n ≤ F
  le_hi : ∀ n, F ≤ hi n
  width : Tendsto (fun n => hi n - lo n) atTop (𝓝 0)

/-- Balls `|v - M n| ≤ r n` with `r n → 0` give enclosures. -/
def Enclosures.ofBalls {F : ℝ} (M r : ℕ → ℝ) (hin : ∀ n, |F - M n| ≤ r n)
    (hr : Tendsto r atTop (𝓝 0)) : Enclosures F where
  lo n := M n - r n
  hi n := M n + r n
  lo_le n := by have := (abs_le.mp (hin n)).1; linarith
  le_hi n := by have := (abs_le.mp (hin n)).2; linarith
  width := by
    have h : Tendsto (fun n => 2 * r n) atTop (𝓝 (2 * 0)) := hr.const_mul 2
    simp only [mul_zero] at h
    refine h.congr (fun n => ?_)
    ring

/-- If `a < F < b`, all enclosures from some index on lie strictly inside `(a, b)`. -/
theorem Enclosures.eventually_inside {F : ℝ} (E : Enclosures F) {a b : ℝ} (ha : a < F)
    (hb : F < b) : ∀ᶠ n in atTop, a < E.lo n ∧ E.hi n < b := by
  have hδ : (0 : ℝ) < min (F - a) (b - F) := lt_min (by linarith) (by linarith)
  have hw : ∀ᶠ n in atTop, E.hi n - E.lo n < min (F - a) (b - F) :=
    E.width.eventually (gt_mem_nhds hδ)
  filter_upwards [hw] with n hn
  have h1 := E.lo_le n
  have h2 := E.le_hi n
  have hm1 := min_le_left (F - a) (b - F)
  have hm2 := min_le_right (F - a) (b - F)
  constructor <;> linarith

/-- **Termination and correctness of the decision.**  Let `q` be representable
with neighbours `l < q < u` and let `F` lie strictly between the midpoints
`(l+q)/2` and `(q+u)/2` (that is, `F` is not a midpoint and `RN(F) = q`).
Then some enclosure lies strictly inside the cell, and every member of that
enclosure rounds to `q`; in particular `R.round F = q`. -/
theorem ziv_decides {Fs : Set ℝ} (R : NearestRounding Fs) {F : ℝ} (E : Enclosures F)
    {l q u : ℝ} (hq : q ∈ Fs) (hleft : ∀ f ∈ Fs, f < q → f ≤ l)
    (hright : ∀ f ∈ Fs, q < f → u ≤ f) (hlo : (l + q) / 2 < F) (hup : F < (q + u) / 2) :
    ∃ n, (l + q) / 2 < E.lo n ∧ E.hi n < (q + u) / 2 ∧
      ∀ v, E.lo n ≤ v → v ≤ E.hi n → R.round v = q := by
  obtain ⟨n, hn⟩ := (E.eventually_inside hlo hup).exists
  exact ⟨n, hn.1, hn.2, fun v hv1 hv2 =>
    interior_cell_rounds R hq hleft hright (by linarith [hn.1]) (by linarith [hn.2])⟩

/-- **Soundness of a single decision**, independent of any convergence: an
enclosure strictly inside the cell of `q` proves `R.round F = q`. -/
theorem decision_sound {Fs : Set ℝ} (R : NearestRounding Fs) {F lo hi l q u : ℝ}
    (hF : lo ≤ F ∧ F ≤ hi) (hq : q ∈ Fs) (hleft : ∀ f ∈ Fs, f < q → f ≤ l)
    (hright : ∀ f ∈ Fs, q < f → u ≤ f) (hlo : (l + q) / 2 < lo) (hhi : hi < (q + u) / 2) :
    R.round F = q :=
  interior_cell_rounds R hq hleft hright (by linarith [hF.1]) (by linarith [hF.2])

/-- At a midpoint no enclosure can be strictly inside a cell bounded by it:
the decision step alone never terminates there, so the exact test is needed. -/
theorem no_decision_at_midpoint {F : ℝ} (E : Enclosures F) {a b : ℝ} (hF : F = a ∨ F = b)
    (n : ℕ) : ¬ (a < E.lo n ∧ E.hi n < b) := by
  rintro ⟨h1, h2⟩
  have := E.lo_le n
  have := E.le_hi n
  rcases hF with rfl | rfl <;> linarith

/-- The exact test returns `F` itself as a rational; rounding it is rounding `F`. -/
theorem exact_value_sound {Fs : Set ℝ} (R : NearestRounding Fs) {F : ℝ} {q : ℚ}
    (h : F = q) : R.round F = R.round (q : ℝ) := by rw [h]

/-! ## 2. Midpoints are dyadic rationals -/

/-- A rounding midpoint of binary64 in `[0, 1]`: `(2j+1)/2^k` with `k ≤ 1075`
(between `Y 2^(e-52)` and `(Y+1) 2^(e-52)`, or between consecutive
subnormals, `e - 53 ≥ -1075`). -/
def IsMidpoint (m : ℚ) : Prop := ∃ j k : ℕ, k ≤ 1075 ∧ m = (2 * j + 1 : ℚ) / 2 ^ k

theorem IsMidpoint.den_eq {m : ℚ} (h : IsMidpoint m) : ∃ e ≤ 1075, m.den = 2 ^ e := by
  obtain ⟨j, k, hk, rfl⟩ := h
  have h1 : ((2 * j + 1 : ℚ) / 2 ^ k) = Rat.divInt (2 * j + 1 : ℤ) ((2 : ℤ) ^ k) := by
    rw [Rat.divInt_eq_div]; push_cast; ring
  have h2 := Rat.den_dvd (2 * j + 1 : ℤ) ((2 : ℤ) ^ k)
  rw [← h1] at h2
  have h3 : ((2 * j + 1 : ℚ) / 2 ^ k).den ∣ 2 ^ k := by exact_mod_cast h2
  obtain ⟨e, he, heq⟩ := (Nat.dvd_prime_pow Nat.prime_two).mp h3
  exact ⟨e, le_trans he hk, heq⟩

/-- A rational whose reduced denominator is not `2^e` with `e ≤ 1075` is not a
midpoint (used for geometric with `s k > 1075`, `2^-c` with `c > 1075`, and
every rational with an odd factor in its denominator). -/
theorem not_midpoint_of_den {q : ℚ} (h : ∀ e ≤ 1075, q.den ≠ 2 ^ e) : ¬ IsMidpoint q := by
  intro hm
  obtain ⟨e, he, heq⟩ := hm.den_eq
  exact h e he heq

/-- An irrational value is never a midpoint (families without midpoint values). -/
theorem irrational_ne_midpoint {x : ℝ} (hx : Irrational x) (m : ℚ) : x ≠ (m : ℝ) :=
  hx.ne_rat m

/-- A dyadic `j / 2^k` with `j` even (in particular a representable binary64
value written with its own exponent) can equal a midpoint only through a
smaller denominator; concretely a midpoint is never an integer multiple of
`2^-(k-1)` when written as `(2j+1)/2^k` with `k ≥ 1`. -/
theorem midpoint_not_coarser {j k : ℕ} (hk : 1 ≤ k) (i : ℤ) :
    (2 * j + 1 : ℚ) / 2 ^ k ≠ (i : ℚ) / 2 ^ (k - 1) := by
  intro h
  have h2 : (2 : ℚ) ^ k = 2 * 2 ^ (k - 1) := by
    rw [← pow_succ']; congr 1; omega
  rw [h2, div_eq_div_iff (by positivity) (by positivity)] at h
  have h3 : ((2 * j + 1 : ℤ) : ℚ) * 2 ^ (k - 1) = ((2 * i : ℤ) : ℚ) * 2 ^ (k - 1) := by
    push_cast; linarith
  have h4 : (2 * j + 1 : ℤ) = 2 * i := by
    exact_mod_cast mul_right_cancel₀ (by positivity) h3
  omega

/-! ## 3. Rational powers (the exact tie tests) -/

/-- Numerator and denominator of a power (`Rat` keeps lowest terms). -/
theorem pow_num_den (t : ℚ) (k : ℕ) : (t ^ k).num = t.num ^ k ∧ (t ^ k).den = t.den ^ k :=
  ⟨Rat.num_pow t k, Rat.den_pow t k⟩

/-- If `r = t^k` for a rational `t`, the reduced numerator and denominator of
`r` are perfect `k`-th powers.  Contrapositive: when the root extraction of
`xbig::rational_pow` fails, `r^(1/k)` is irrational. -/
theorem num_den_perfect_powers {r t : ℚ} {k : ℕ} (h : t ^ k = r) :
    r.num = t.num ^ k ∧ r.den = t.den ^ k := by
  subst h; exact pow_num_den t k

/-- **Bézout step.**  If `t ≠ 0` and both `t^P` and `t^M` are rational with
`gcd(P, M) = 1`, then `t` is rational. -/
theorem rational_of_coprime_powers {t : ℝ} (ht : t ≠ 0) {P M : ℕ} (hcop : Nat.Coprime P M)
    {a b : ℚ} (ha : t ^ P = a) (hb : t ^ M = b) : ∃ c : ℚ, t = c := by
  have hg : ((Nat.gcd P M : ℕ) : ℤ) = (P : ℤ) * Nat.gcdA P M + (M : ℤ) * Nat.gcdB P M :=
    Nat.gcd_eq_gcd_ab P M
  rw [hcop] at hg
  refine ⟨a ^ (Nat.gcdA P M) * b ^ (Nat.gcdB P M), ?_⟩
  push_cast
  rw [← ha, ← hb, ← zpow_natCast, ← zpow_natCast, ← zpow_mul, ← zpow_mul, ← zpow_add₀ ht,
    ← hg]
  simp

/-- `r^(P/2^k)` with `P` odd: rationality of `t^P` and `t^(2^k)` (`t = r^(1/2^k)`)
forces `t` rational, hence `r.num` and `r.den` are perfect `2^k`-th powers. -/
theorem odd_over_two_pow_rational {t : ℝ} (ht : t ≠ 0) {P : ℕ} (hP : Odd P) (k : ℕ) {a b : ℚ}
    (ha : t ^ P = a) (hb : t ^ (2 ^ k) = b) :
    ∃ c : ℚ, t = c ∧ b.num = c.num ^ (2 ^ k) ∧ b.den = c.den ^ (2 ^ k) := by
  have hcop : Nat.Coprime P (2 ^ k) := Nat.Coprime.pow_right k hP.coprime_two_right
  obtain ⟨c, hc⟩ := rational_of_coprime_powers ht hcop ha hb
  have hcb : c ^ (2 ^ k) = b := by
    have : ((c ^ (2 ^ k) : ℚ) : ℝ) = (b : ℝ) := by push_cast; rw [← hc]; exact hb
    exact_mod_cast this
  exact ⟨c, hc, num_den_perfect_powers hcb⟩

/-- A perfect `2^k`-th power `n ≥ 2` has at least `2^k` bits, so the root
extraction stops after at most `log₂ log₂ n + 1` successful square roots. -/
theorem two_pow_le_of_perfect_power {c k : ℕ} (hc : 2 ≤ c) : 2 ^ (2 ^ k) ≤ c ^ (2 ^ k) :=
  Nat.pow_le_pow_left hc _

/-! ## 4. Geometric tails of positive series -/

/-- If the terms after index `K` are bounded by `T ρ^i` with `0 ≤ ρ < 1`, the
tail is at most `T / (1 - ρ)`.  The kernels use `T = |t_K| ρ`. -/
theorem tail_le_ratio {f : ℕ → ℝ} {s : ℝ} (hf : HasSum f s) (K : ℕ) {T ρ : ℝ}
    (hρ0 : 0 ≤ ρ) (hρ1 : ρ < 1) (hb : ∀ i, |f (i + (K + 1))| ≤ T * ρ ^ i) :
    |s - ∑ i ∈ range (K + 1), f i| ≤ T / (1 - ρ) := by
  have htail := (hasSum_nat_add_iff' (K + 1)).mpr hf
  have hgeo := (hasSum_geometric_of_lt_one hρ0 hρ1).mul_left T
  have hup := hasSum_le (fun i => le_trans (le_abs_self _) (hb i)) htail hgeo
  have hdown := hasSum_le (fun i => le_trans (neg_le_abs _) (hb i)) htail.neg hgeo
  rw [abs_le, div_eq_mul_inv]
  constructor <;> linarith

/-- Terms with ratio at most `ρ` are dominated by the geometric sequence. -/
theorem ratio_bound {t : ℕ → ℝ} {ρ : ℝ} (hρ : 0 ≤ ρ) (K : ℕ)
    (hrat : ∀ n, K ≤ n → |t (n + 1)| ≤ ρ * |t n|) :
    ∀ i, |t (i + (K + 1))| ≤ (|t K| * ρ) * ρ ^ i := by
  intro i
  induction i with
  | zero => simpa [add_comm, mul_comm] using hrat K le_rfl
  | succ i ih =>
    have h := hrat (i + (K + 1)) (by omega)
    rw [show i + 1 + (K + 1) = i + (K + 1) + 1 by ring]
    calc |t (i + (K + 1) + 1)| ≤ ρ * |t (i + (K + 1))| := h
      _ ≤ ρ * ((|t K| * ρ) * ρ ^ i) := mul_le_mul_of_nonneg_left ih hρ
      _ = (|t K| * ρ) * ρ ^ (i + 1) := by ring

/-! ## 5. Sums of odd powers equal to a power of two (Burr XII / Dagum ties) -/

/-- If `u, v, C` are odd and `u^C + v^C` is a power of two, then
`u^C + v^C = u + v`: with `Q = Σ u^i (-v)^(C-1-i)` one has
`u^C + v^C = (u + v) Q` and `Q` is odd (a sum of `C` odd terms), so the odd
factor `Q` of a power of two is `1`. -/
theorem odd_pow_add_pow_eq_two_pow {u v C E : ℕ} (hu : Odd u) (hv : Odd v) (hC : Odd C)
    (h : u ^ C + v ^ C = 2 ^ E) : u ^ C + v ^ C = u + v := by
  set Q : ℤ := ∑ i ∈ range C, (u : ℤ) ^ i * (-(v : ℤ)) ^ (C - 1 - i) with hQdef
  have hprod : Q * ((u : ℤ) + v) = (u : ℤ) ^ C + (v : ℤ) ^ C := by
    have := geom_sum₂_mul (u : ℤ) (-(v : ℤ)) C
    rw [hC.neg_pow] at this
    simpa [hQdef, sub_neg_eq_add] using this
  have hQodd : Odd Q := by
    have hu2 : (u : ZMod 2) = 1 := ZMod.eq_one_iff_odd.mpr hu
    have hv2 : (v : ZMod 2) = 1 := ZMod.eq_one_iff_odd.mpr hv
    have hC2 : (C : ZMod 2) = 1 := ZMod.eq_one_iff_odd.mpr hC
    have h2 : ((Q : ℤ) : ZMod 2) = 1 := by
      rw [hQdef]
      push_cast
      rw [hu2, hv2]
      simp [ZMod.neg_eq_self_mod_two, hC2]
    rw [← Int.not_even_iff_odd, even_iff_two_dvd]
    intro hdvd
    have h0 : ((Q : ℤ) : ZMod 2) = 0 :=
      (ZMod.intCast_zmod_eq_zero_iff_dvd Q 2).mpr (by exact_mod_cast hdvd)
    rw [h0] at h2
    exact absurd h2 (by decide)
  have hE : Q * ((u : ℤ) + v) = (2 : ℤ) ^ E := by rw [hprod]; exact_mod_cast h
  have hdiv : Q.natAbs ∣ 2 ^ E := by
    have hq : Q ∣ (2 : ℤ) ^ E := ⟨(u : ℤ) + v, hE.symm⟩
    have := Int.natAbs_dvd_natAbs.mpr hq
    simpa [Int.natAbs_pow] using this
  obtain ⟨j, -, hj⟩ := (Nat.dvd_prime_pow Nat.prime_two).mp hdiv
  have hj0 : j = 0 := by
    rcases Nat.eq_zero_or_pos j with hz | hpos
    · exact hz
    · exfalso
      have he : Even Q.natAbs := by
        rw [hj]; exact Nat.even_pow.mpr ⟨even_two, hpos.ne'⟩
      exact (Int.not_even_iff_odd.mpr hQodd) (Int.natAbs_even.mp he)
  have hsum : (0 : ℤ) < (u : ℤ) + v := by have := hu.pos; positivity
  have hQpos : 0 < Q := by
    have : (0 : ℤ) < Q * ((u : ℤ) + v) := by rw [hE]; positivity
    exact (mul_pos_iff_of_pos_right hsum).mp this
  have hQ1 : Q = 1 := by
    have h1 : Q.natAbs = 1 := by rw [hj, hj0]; rfl
    have h2 : ((Q.natAbs : ℕ) : ℤ) = Q := Int.natAbs_of_nonneg hQpos.le
    rw [h1] at h2
    exact h2.symm
  have : (u : ℤ) ^ C + (v : ℤ) ^ C = (u : ℤ) + v := by rw [← hprod, hQ1, one_mul]
  exact_mod_cast this

/-- Consequently, for an odd exponent `C ≥ 3`, `u^C + v^C = 2^E` with odd
`u, v` forces `u = v = 1`. -/
theorem odd_pow_add_pow_two_pow_trivial {u v C E : ℕ} (hu : Odd u) (hv : Odd v) (hC : Odd C)
    (h3 : 3 ≤ C) (h : u ^ C + v ^ C = 2 ^ E) : u = 1 ∧ v = 1 := by
  have h1 := odd_pow_add_pow_eq_two_pow hu hv hC h
  have hu1 : 1 ≤ u := hu.pos
  have hv1 : 1 ≤ v := hv.pos
  have hule : u ≤ u ^ C := Nat.le_self_pow (by omega) u
  have hvle : v ≤ v ^ C := Nat.le_self_pow (by omega) v
  have strict : ∀ w : ℕ, 2 ≤ w → w < w ^ C := fun w hw => by
    calc w = w ^ 1 := (pow_one w).symm
      _ < w ^ C := Nat.pow_lt_pow_right hw (by omega)
  constructor
  · by_contra hne
    have := strict u (by omega)
    omega
  · by_contra hne
    have := strict v (by omega)
    omega

/-- For an even exponent `C ≥ 2`, odd `u, v` with `u^C + v^C = 2^E` are both `1`:
odd squares are `1 mod 4`, so the sum is `2 mod 4`. -/
theorem even_pow_add_pow_two_pow_trivial {u v C E : ℕ} (hu : Odd u) (hv : Odd v) (hC : Even C)
    (hC0 : C ≠ 0) (h : u ^ C + v ^ C = 2 ^ E) : u = 1 ∧ v = 1 := by
  obtain ⟨k, hk⟩ := hC
  obtain ⟨a, ha⟩ := hu.pow (n := k)
  obtain ⟨b, hb⟩ := hv.pow (n := k)
  have hu2 : u ^ C = 4 * (a * a + a) + 1 := by
    rw [hk, ← two_mul, pow_mul', ha]; ring
  have hv2 : v ^ C = 4 * (b * b + b) + 1 := by
    rw [hk, ← two_mul, pow_mul', hb]; ring
  have hE1 : E = 1 := by
    rcases Nat.lt_or_ge E 2 with hlt | hge
    · interval_cases E
      · rw [hu2, hv2] at h; omega
      · rfl
    · have : 2 ^ E = 4 * 2 ^ (E - 2) := by
        rw [show 4 = 2 ^ 2 by norm_num, ← pow_add]; congr 1; omega
      rw [hu2, hv2, this] at h
      omega
  rw [hE1, hu2, hv2] at h
  have hu1 : u ^ C = 1 := by rw [hu2]; omega
  have hv1 : v ^ C = 1 := by rw [hv2]; omega
  exact ⟨(pow_eq_one_iff hC0).mp hu1, (pow_eq_one_iff hC0).mp hv1⟩

end
end CrFamilies
end CdfProof
