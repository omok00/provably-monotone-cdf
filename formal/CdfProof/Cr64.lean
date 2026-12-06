import CdfProof.Rounding
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Complex.Arctan
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Arctan
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Data.Complex.Exponential
import Mathlib.Data.Int.Log

/-!
# Binary64-only correct rounding of the normal CDF: the real-number model

Proof layer of `src/normal_cr64.cpp` and `src/multiword_ball.hpp`
(docs/NORMAL_CR64.md).  A ball `(M, r)` stands for every real `v` with
`|v - M| ≤ r`.  The file proves

1. soundness of every ball operation used by the C++ code (`add`, `mul`,
   truncation, long division by a positive constant, Newton inverse and
   inverse square root, hull of two balls), and of the radius roundings
   `up`/`down` in the standard model of one binary64 operation;
2. exactness of the renormalisation sweep and of the long-division
   invariant, given exact two-sum / two-product operators;
3. the mathematics of the enclosures: the geometric tail bound, the series
   terms of `Φ`, Laplace's continued fraction bracket (mediant lemma and the
   Möbius form of the convergent recurrence), the exponential's range
   reduction, Horner form and Taylor remainder, and the constants `log 2`
   and `π` (from Mathlib's series and Machin's formula);
4. the decision theorem (an enclosure strictly inside a rounding cell gives
   the nearest value) and the termination theorem (under the 2^-180-ulp
   certificate, the final enclosure never meets a midpoint).

Visible hypotheses (theorem parameters, no new axioms): exactness of the
binary64 two-sum / two-product operators, the standard rounding model,
the analytic identities `Φ(x) = 1/2 + φ(x) S(x)` and Laplace's positive
continued-fraction tails for the Mills ratio, the hard-case certificate,
and the correspondence between the C++ code and this model.
-/

set_option autoImplicit false

namespace CdfProof
namespace Cr64

noncomputable section

open Finset

/-! ## 1. Balls -/

/-- `v` lies in the ball with centre `M` and radius `r`. -/
def InBall (M r v : ℝ) : Prop := |v - M| ≤ r

theorem InBall.radius_nonneg {M r v : ℝ} (h : InBall M r v) : 0 ≤ r :=
  le_trans (abs_nonneg _) h

theorem InBall.mono {M r R v : ℝ} (h : InBall M r v) (hR : r ≤ R) : InBall M R v :=
  le_trans h hR

theorem InBall.bounds {M r v : ℝ} (h : InBall M r v) : M - r ≤ v ∧ v ≤ M + r := by
  unfold InBall at h
  rw [abs_le] at h
  constructor <;> linarith [h.1, h.2]

theorem inBall_of_bounds {M r v : ℝ} (h1 : M - r ≤ v) (h2 : v ≤ M + r) : InBall M r v := by
  unfold InBall
  rw [abs_le]
  constructor <;> linarith

theorem inBall_exact (v : ℝ) : InBall v 0 v := by simp [InBall]

theorem inBall_add {A ra a B rb b R : ℝ} (ha : InBall A ra a) (hb : InBall B rb b)
    (hR : ra + rb ≤ R) : InBall (A + B) R (a + b) := by
  unfold InBall at *
  calc |a + b - (A + B)| = |(a - A) + (b - B)| := by ring_nf
    _ ≤ |a - A| + |b - B| := abs_add _ _
    _ ≤ R := by linarith

theorem inBall_neg {A r a : ℝ} (h : InBall A r a) : InBall (-A) r (-a) := by
  unfold InBall at *
  rw [show -a - -A = -(a - A) by ring, abs_neg]
  exact h

theorem inBall_sub {A ra a B rb b R : ℝ} (ha : InBall A ra a) (hb : InBall B rb b)
    (hR : ra + rb ≤ R) : InBall (A - B) R (a - b) := by
  simpa [sub_eq_add_neg] using inBall_add ha (inBall_neg hb) hR

/-- Product of balls: `|ab - AB| ≤ |A| r_b + |B| r_a + r_a r_b`, with the centre
magnitudes replaced by any upper bounds (the code uses the sum of the word
magnitudes). -/
theorem inBall_mul {A ra a B rb b SA SB R : ℝ} (ha : InBall A ra a) (hb : InBall B rb b)
    (hSA : |A| ≤ SA) (hSB : |B| ≤ SB) (hR : SA * rb + SB * ra + ra * rb ≤ R) :
    InBall (A * B) R (a * b) := by
  have hra := ha.radius_nonneg
  have hrb := hb.radius_nonneg
  unfold InBall at *
  have e : a * b - A * B = A * (b - B) + B * (a - A) + (a - A) * (b - B) := by ring
  rw [e]
  calc |A * (b - B) + B * (a - A) + (a - A) * (b - B)|
      ≤ |A * (b - B)| + |B * (a - A)| + |(a - A) * (b - B)| := abs_add_three _ _ _
    _ = |A| * |b - B| + |B| * |a - A| + |a - A| * |b - B| := by
        rw [abs_mul, abs_mul, abs_mul]
    _ ≤ SA * rb + SB * ra + ra * rb := by
        gcongr
        · exact le_trans (abs_nonneg _) hSA
        · exact le_trans (abs_nonneg _) hSB
    _ ≤ R := hR

/-- Multiplication by an exact constant (including `2^k` scaling). -/
theorem inBall_const_mul {A r a : ℝ} (c : ℝ) (h : InBall A r a) :
    InBall (c * A) (|c| * r) (c * a) := by
  unfold InBall at *
  rw [show c * a - c * A = c * (a - A) by ring, abs_mul]
  exact mul_le_mul_of_nonneg_left h (abs_nonneg c)

/-- Truncation: replacing the centre by `M'` with `|M - M'| ≤ d` (the dropped
words) adds `d` to the radius. -/
theorem inBall_recentre {M M' r d v : ℝ} (h : InBall M r v) (hd : |M - M'| ≤ d) :
    InBall M' (r + d) v := by
  unfold InBall at *
  calc |v - M'| = |(v - M) + (M - M')| := by ring_nf
    _ ≤ |v - M| + |M - M'| := abs_add _ _
    _ ≤ r + d := by linarith

/-- Long division by a positive constant: if `A = d·Q + rem` exactly and
`|rem| ≤ ρ`, then `a/d` lies within `(ρ + r_a)/d` of `Q`. -/
theorem inBall_div_const {A ra a Q rem ρ d : ℝ} (ha : InBall A ra a) (hd : 0 < d)
    (hA : A = d * Q + rem) (hrem : |rem| ≤ ρ) : InBall Q ((ρ + ra) / d) (a / d) := by
  unfold InBall at *
  have e : a / d - Q = ((a - A) + rem) / d := by
    rw [hA]; field_simp; ring
  rw [e, abs_div, abs_of_pos hd]
  apply div_le_div_of_nonneg_right _ hd.le
  calc |a - A + rem| ≤ |a - A| + |rem| := abs_add _ _
    _ ≤ ρ + ra := by linarith

/-- Newton inverse: with `E = 1 - B Y` and `|E| ≤ ε < 1`,
`1/B - Y = Y E / (1 - E)`; for `b` in the ball of `B`,
`|1/b - 1/B| ≤ r_b / (|B| |b|)`. -/
theorem inBall_inv {B Y rb b eps lb lB : ℝ} (hb : InBall B rb b)
    (heps : |1 - B * Y| ≤ eps) (heps1 : eps < 1)
    (hlb : 0 < lb) (hlb' : lb ≤ |b|) (hlB : 0 < lB) (hlB' : lB ≤ |B|) :
    InBall Y (|Y| * eps / (1 - eps) + rb / (lB * lb)) b⁻¹ := by
  have hrb := hb.radius_nonneg
  unfold InBall at *
  have hB0 : B ≠ 0 := by intro h; rw [h, abs_zero] at hlB'; linarith
  have hb0 : b ≠ 0 := by intro h; rw [h, abs_zero] at hlb'; linarith
  set E := 1 - B * Y with hE
  have h1E : 0 < 1 - eps := by linarith
  have hE1 : 1 - eps ≤ |1 - E| := by
    have := abs_sub_abs_le_abs_sub 1 E
    rw [abs_one] at this
    linarith
  have hE0 : 1 - E ≠ 0 := by
    intro h; rw [h, abs_zero] at hE1; linarith
  -- 1/B - Y = Y E / (1 - E), since B Y = 1 - E
  have hBY : B * Y = 1 - E := by rw [hE]; ring
  have hY0 : Y ≠ 0 := by
    intro h; apply hE0; rw [← hBY, h, mul_zero]
  have k1 : B⁻¹ - Y = Y * E / (1 - E) := by
    rw [← hBY, hE]; field_simp; ring
  have k2 : b⁻¹ - B⁻¹ = (B - b) / (b * B) := inv_sub_inv hb0 hB0
  calc |b⁻¹ - Y| = |(b⁻¹ - B⁻¹) + (B⁻¹ - Y)| := by ring_nf
    _ ≤ |b⁻¹ - B⁻¹| + |B⁻¹ - Y| := abs_add _ _
    _ ≤ rb / (lB * lb) + |Y| * eps / (1 - eps) := by
        gcongr
        · rw [k2, abs_div, abs_mul, abs_sub_comm]
          apply div_le_div₀ hrb hb (mul_pos hlB hlb)
          rw [mul_comm lB lb]
          exact mul_le_mul hlb' hlB' hlB.le (abs_nonneg _)
        · rw [k1, abs_div, abs_mul]
          apply div_le_div₀ (mul_nonneg (abs_nonneg _) (le_trans (abs_nonneg _) heps))
            (mul_le_mul_of_nonneg_left heps (abs_nonneg _)) h1E hE1
    _ = |Y| * eps / (1 - eps) + rb / (lB * lb) := by ring

/-- `|(1-e)^(-1/2) - 1| ≤ |e|/(1-|e|)` in the form used for the Newton inverse
square root: if `|1 - w Z²| ≤ ε < 1` with `w, Z > 0`, then
`|1/√w - Z| ≤ Z ε/(1-ε)`. -/
theorem inBall_inv_sqrt {w Z eps : ℝ} (hZ : 0 < Z)
    (heps : |1 - w * Z ^ 2| ≤ eps) (heps1 : eps < 1) :
    InBall Z (Z * eps / (1 - eps)) (Real.sqrt w)⁻¹ := by
  unfold InBall
  set e := 1 - w * Z ^ 2 with he
  have h1e : 0 < 1 - eps := by linarith
  have habs := abs_le.mp heps
  have hpos : 0 < 1 - e := by linarith [habs.1]
  set s := Real.sqrt (1 - e) with hs
  have hs0 : 0 < s := Real.sqrt_pos.mpr hpos
  have hss : s ^ 2 = 1 - e := Real.sq_sqrt hpos.le
  -- √w = s / Z
  have hwZ : w = s ^ 2 / Z ^ 2 := by
    rw [hss, he]; field_simp
  have hsw : Real.sqrt w = s / Z := by
    rw [hwZ, Real.sqrt_div' _ (by positivity), Real.sqrt_sq hs0.le, Real.sqrt_sq hZ.le]
  -- s ≥ 1 - ε
  have hs1 : 1 - eps ≤ s := by
    rw [hs]
    apply Real.le_sqrt_of_sq_le
    nlinarith [habs.2]
  rw [hsw, inv_div]
  have k : Z / s - Z = Z * (1 - s) / s := by field_simp; ring
  rw [k, abs_div, abs_mul, abs_of_pos hZ, abs_of_pos hs0]
  have h1s : |1 - s| ≤ eps := by
    -- (1 - s)(1 + s) = e
    have hprod : (1 - s) * (1 + s) = e := by nlinarith [hss]
    have h1 : |1 - s| * (1 + s) = |e| := by
      rw [← hprod, abs_mul, abs_of_pos (by linarith : (0 : ℝ) < 1 + s)]
    have : |1 - s| ≤ |e| := by nlinarith [abs_nonneg (1 - s)]
    linarith
  apply div_le_div₀ (mul_nonneg hZ.le (le_trans (abs_nonneg _) heps))
    (mul_le_mul_of_nonneg_left h1s hZ.le) h1e hs1

/-- Hull of two balls: a value between two members of the balls of `A` and `B`
lies within `|A-B|/2 + max r_a r_b` of `(A+B)/2`, hence of any `M` close to it. -/
theorem inBall_hull {fa fb A B ra rb v M m g : ℝ} (ha : InBall A ra fa) (hb : InBall B rb fb)
    (hv1 : min fa fb ≤ v) (hv2 : v ≤ max fa fb)
    (hM : |M - (A + B) / 2| ≤ m) (hg : |A - B| ≤ g) :
    InBall M (m + g / 2 + max ra rb) v := by
  have ba := ha.bounds
  have bb := hb.bounds
  have hM' := abs_le.mp hM
  have hg' := abs_le.mp hg
  have hra : ra ≤ max ra rb := le_max_left _ _
  have hrb : rb ≤ max ra rb := le_max_right _ _
  apply inBall_of_bounds
  · rcases le_total fa fb with h | h
    · rw [min_eq_left h] at hv1
      linarith
    · rw [min_eq_right h] at hv1
      linarith
  · rcases le_total fa fb with h | h
    · rw [max_eq_right h] at hv2
      linarith
    · rw [max_eq_left h] at hv2
      linarith

/-! ## 2. Binary64 layer: radius rounding, exact transformations, signs -/

/-- One binary64 operation with round-to-nearest in the standard model: the
computed `c` of the exact result `q` satisfies `|c - q| ≤ u|q| + η`
(`u = 2^-53`, `η = 2^-1075` for binary64 with gradual underflow). -/
def StdRound (u η q c : ℝ) : Prop := |c - q| ≤ u * |q| + η

private lemma one_sub_cube {u : ℝ} (hu : u ≤ 1) : 1 - 3 * u ≤ (1 - u) ^ 3 := by
  nlinarith [mul_nonneg (sq_nonneg u) (by linarith : (0 : ℝ) ≤ 3 - u)]

private lemma one_add_cube {u : ℝ} (hu0 : 0 ≤ u) (hu : u ≤ 1 / 8) : (1 + u) ^ 3 ≤ 1 + 4 * u := by
  nlinarith [mul_nonneg hu0 (by linarith : (0 : ℝ) ≤ 1 / 8 - u),
    mul_nonneg (mul_nonneg hu0 hu0) (by linarith : (0 : ℝ) ≤ 1 / 8 - u)]

/-- `up(v) = (v + v·c) + c₂`, evaluated with three roundings, bounds from above
the exact nonnegative `q` whose rounding is `v`.  Constants are symbolic; see
`up_sound_binary64` for `u = 2^-53`, `c = 2^-48`, `η = 2^-1075`,
`c₂ = 2^-1070`.  Rounding a nonnegative value gives a nonnegative value, so
`w, s ≥ 0` are part of the model. -/
theorem up_sound {u η c c2 q v w s t : ℝ} (hu0 : 0 ≤ u) (hu : u ≤ 1 / 8) (hη : 0 ≤ η)
    (hc : 8 * u ≤ c) (hc2 : 8 * η ≤ c2)
    (hq : 0 ≤ q) (hv0 : 0 ≤ v) (hw0 : 0 ≤ w) (hs0 : 0 ≤ s)
    (hv : StdRound u η q v) (hw : StdRound u η (v * c) w)
    (hs : StdRound u η (v + w) s) (ht : StdRound u η (s + c2) t) : q ≤ t := by
  unfold StdRound at *
  have hc0 : 0 ≤ c := by linarith
  rw [abs_of_nonneg hq] at hv
  rw [abs_of_nonneg (mul_nonneg hv0 hc0)] at hw
  rw [abs_of_nonneg (by linarith : 0 ≤ v + w)] at hs
  rw [abs_of_nonneg (by linarith : 0 ≤ s + c2)] at ht
  have hv' := (abs_le.mp hv).1
  have hw' := (abs_le.mp hw).1
  have hs' := (abs_le.mp hs).1
  have ht' := (abs_le.mp ht).1
  obtain ⟨U, hU⟩ : ∃ U, U = 1 - u := ⟨_, rfl⟩
  have hU0 : 7 / 8 ≤ U := by linarith
  have hU1 : U ≤ 1 := by linarith
  have hUn : 0 ≤ U := by linarith
  have e1 : q * U ≤ v + η := by rw [hU]; linarith
  have e2 : v * c * U - η ≤ w := by rw [hU]; linarith
  have e3 : (v + w) * U - η ≤ s := by rw [hU]; linarith
  have e4 : (s + c2) * U - η ≤ t := by rw [hU]; linarith
  -- U^3 (1 + c U) ≥ 1
  have hU3 : 1 - 3 * u ≤ U ^ 3 := by rw [hU]; exact one_sub_cube (by linarith)
  have h1c : 1 + c * (7 / 8) ≤ 1 + c * U := by
    have := mul_le_mul_of_nonneg_left hU0 hc0; linarith
  have huc : u * c ≤ 1 / 8 * c := mul_le_mul_of_nonneg_right hu hc0
  have hprod : 1 ≤ (1 - 3 * u) * (1 + c * (7 / 8)) := by linarith
  have hcube : 1 ≤ U ^ 3 * (1 + c * U) := by
    have := mul_le_mul hU3 h1c (by linarith) (by positivity)
    linarith
  have f1 := mul_le_mul_of_nonneg_right e2 hUn
  have s1 : v * U + v * c * U ^ 2 - η * U - η ≤ s := by linarith
  have f2 := mul_le_mul_of_nonneg_right s1 hUn
  have t1 : v * U ^ 2 + v * c * U ^ 3 - η * U ^ 2 - η * U + c2 * U - η ≤ t := by linarith
  have f3 := mul_le_mul_of_nonneg_right t1 hUn
  have hv3 : v ≤ v * (U ^ 3 * (1 + c * U)) := by
    have := mul_le_mul_of_nonneg_left hcube hv0; linarith
  have hU2 : 49 / 64 ≤ U ^ 2 := by
    have := mul_le_mul hU0 hU0 (by norm_num) hUn; linarith
  have hUU2 : U ^ 2 ≤ 1 := pow_le_one₀ hUn hU1
  have hUU3 : U ^ 3 ≤ 1 := pow_le_one₀ hUn hU1
  have a1 := mul_le_mul_of_nonneg_left hU2 (by linarith : (0 : ℝ) ≤ c2)
  have a2 := mul_le_mul_of_nonneg_left hUU3 hη
  have a3 := mul_le_mul_of_nonneg_left hUU2 hη
  have a4 := mul_le_mul_of_nonneg_left hU1 hη
  have hη3 : η ≤ c2 * U ^ 2 - η * U ^ 3 - η * U ^ 2 - η * U := by linarith
  have hfin : v + η ≤ t * U := by linarith
  have hU0' : 0 < U := by linarith
  exact le_of_mul_le_mul_right (le_trans e1 hfin) hU0'

theorem up_sound_binary64 {q v w s t : ℝ} (hq : 0 ≤ q) (hv0 : 0 ≤ v) (hw0 : 0 ≤ w)
    (hs0 : 0 ≤ s)
    (hv : StdRound (2⁻¹ ^ 53) (2⁻¹ ^ 1075) q v)
    (hw : StdRound (2⁻¹ ^ 53) (2⁻¹ ^ 1075) (v * 2⁻¹ ^ 48) w)
    (hs : StdRound (2⁻¹ ^ 53) (2⁻¹ ^ 1075) (v + w) s)
    (ht : StdRound (2⁻¹ ^ 53) (2⁻¹ ^ 1075) (s + 2⁻¹ ^ 1070) t) : q ≤ t :=
  up_sound (by positivity) (by norm_num) (by positivity) (by norm_num) (by norm_num)
    hq hv0 hw0 hs0 hv hw hs ht

/-- `down(v) = max(0, (v - v·c) - c₂)` bounds from below the exact nonnegative
`q` whose rounding is `v` (`0 ≤ w ≤ v` and `s ≥ 0` hold because rounding is
monotone and `v` is representable). -/
theorem down_sound {u η c c2 q v w s t : ℝ} (hu0 : 0 ≤ u) (hu : u ≤ 1 / 8) (hη : 0 ≤ η)
    (hc : 8 * u ≤ c) (hc1 : c ≤ 1) (hc2 : 8 * η ≤ c2)
    (hq : 0 ≤ q) (hw0 : 0 ≤ w) (hwv : w ≤ v) (hs0 : 0 ≤ s)
    (hv : StdRound u η q v) (hw : StdRound u η (v * c) w)
    (hs : StdRound u η (v - w) s) (ht : StdRound u η (s - c2) t) : max 0 t ≤ q := by
  unfold StdRound at *
  have hc0 : 0 ≤ c := by linarith
  have hv0 : 0 ≤ v := le_trans hw0 hwv
  rw [abs_of_nonneg hq] at hv
  rw [abs_of_nonneg (mul_nonneg hv0 hc0)] at hw
  rw [abs_of_nonneg (by linarith : 0 ≤ v - w)] at hs
  have hv' := (abs_le.mp hv).2
  have hw' := (abs_le.mp hw).1
  have hs' := (abs_le.mp hs).2
  have ht' := (abs_le.mp ht).2
  have habs : |s - c2| ≤ s + c2 := by
    rw [abs_le]; constructor <;> linarith
  apply max_le hq
  obtain ⟨U, hU⟩ : ∃ U, U = 1 - u := ⟨_, rfl⟩
  obtain ⟨P, hP⟩ : ∃ P, P = 1 + u := ⟨_, rfl⟩
  have hUn : 0 ≤ U := by linarith
  have hU1 : U ≤ 1 := by linarith
  have hU0 : 7 / 8 ≤ U := by linarith
  have hPn : 0 ≤ P := by linarith
  have hP1 : P ≤ 9 / 8 := by linarith
  have e1 : v ≤ q * P + η := by rw [hP]; linarith
  have e2 : v * c * U - η ≤ w := by rw [hU]; linarith
  have e3 : s ≤ (v - w) * P + η := by rw [hP]; linarith
  have hut : u * |s - c2| ≤ u * (s + c2) := mul_le_mul_of_nonneg_left habs hu0
  have e4 : t ≤ s * P - c2 * U + η := by rw [hP, hU]; linarith
  have f1 := mul_le_mul_of_nonneg_right e2 hPn
  have s1 : s ≤ v * P - v * c * U * P + η * P + η := by linarith
  have f2 := mul_le_mul_of_nonneg_right s1 hPn
  have t1 : t ≤ v * (P ^ 2 * (1 - c * U)) + η * P ^ 2 + η * P - c2 * U + η := by linarith
  have hcU : c * U ≤ 1 := by
    have := mul_le_mul hc1 hU1 hUn (by norm_num : (0 : ℝ) ≤ 1); linarith
  have hX0 : 0 ≤ 1 - c * U := by linarith
  have hk0 : 0 ≤ P ^ 2 * (1 - c * U) := mul_nonneg (sq_nonneg P) hX0
  have f3 := mul_le_mul_of_nonneg_right e1 hk0
  have hP3 : P ^ 3 ≤ 1 + 4 * u := by rw [hP]; exact one_add_cube hu0 hu
  have hX1 : 1 - c * U ≤ 1 - c * (7 / 8) := by
    have := mul_le_mul_of_nonneg_left hU0 hc0; linarith
  have hk : P * (P ^ 2 * (1 - c * U)) ≤ 1 := by
    have := mul_le_mul hP3 hX1 hX0 (by linarith)
    have huc := mul_nonneg hu0 hc0
    linarith
  have hq' : q * P * (P ^ 2 * (1 - c * U)) ≤ q := by
    have := mul_le_mul_of_nonneg_left hk hq; linarith
  have hP2 : P ^ 2 ≤ 81 / 64 := by
    have := mul_le_mul hP1 hP1 hPn (by norm_num); linarith
  have hk1 : P ^ 2 * (1 - c * U) ≤ 81 / 64 := by
    have := mul_le_mul hP2 (by linarith : 1 - c * U ≤ 1) hX0 (by norm_num); linarith
  have hηk := mul_le_mul_of_nonneg_left hk1 hη
  have hη2 : η * P ^ 2 ≤ η * (81 / 64) := mul_le_mul_of_nonneg_left hP2 hη
  have hη1 : η * P ≤ η * (9 / 8) := mul_le_mul_of_nonneg_left hP1 hη
  have hc2U : c2 * (7 / 8) ≤ c2 * U := mul_le_mul_of_nonneg_left hU0 (by linarith)
  have f3' : v * (P ^ 2 * (1 - c * U)) ≤ q * P * (P ^ 2 * (1 - c * U)) +
      η * (P ^ 2 * (1 - c * U)) := by linarith
  linarith

theorem down_sound_binary64 {q v w s t : ℝ} (hq : 0 ≤ q) (hw0 : 0 ≤ w) (hwv : w ≤ v)
    (hs0 : 0 ≤ s)
    (hv : StdRound (2⁻¹ ^ 53) (2⁻¹ ^ 1075) q v)
    (hw : StdRound (2⁻¹ ^ 53) (2⁻¹ ^ 1075) (v * 2⁻¹ ^ 48) w)
    (hs : StdRound (2⁻¹ ^ 53) (2⁻¹ ^ 1075) (v - w) s)
    (ht : StdRound (2⁻¹ ^ 53) (2⁻¹ ^ 1075) (s - 2⁻¹ ^ 1070) t) : max 0 t ≤ q :=
  down_sound (by positivity) (by norm_num) (by positivity) (by norm_num) (by norm_num)
    (by norm_num) hq hw0 hwv hs0 hv hw hs ht

/-- `abs_upper`: `|v| ≤ |c₀| + Σ|rest| + r` for every member of the ball. -/
theorem abs_upper_sound {c0 rest ρ r v : ℝ} (hv : InBall (c0 + rest) r v) (hρ : |rest| ≤ ρ) :
    |v| ≤ |c0| + ρ + r := by
  unfold InBall at hv
  calc |v| = |(v - (c0 + rest)) + c0 + rest| := by ring_nf
    _ ≤ |v - (c0 + rest)| + |c0| + |rest| := abs_add_three _ _ _
    _ ≤ |c0| + ρ + r := by linarith

/-- `abs_lower`: `|c₀| - Σ|rest| - r ≤ |v|` for every member of the ball. -/
theorem abs_lower_sound {c0 rest ρ r v : ℝ} (hv : InBall (c0 + rest) r v) (hρ : |rest| ≤ ρ) :
    |c0| - ρ - r ≤ |v| := by
  unfold InBall at hv
  have h1 : |c0| ≤ |v| + |v - (c0 + rest)| + |rest| := by
    calc |c0| = |v - (v - (c0 + rest)) - rest| := by ring_nf
      _ ≤ |v - (v - (c0 + rest))| + |rest| := abs_sub _ _
      _ ≤ |v| + |v - (c0 + rest)| + |rest| := by linarith [abs_sub v (v - (c0 + rest))]
  linarith

/-- The carry sweep of `renorm`: `two_sum` on the last pair, then upwards. -/
def sweep (ts : ℝ → ℝ → ℝ × ℝ) : List ℝ → List ℝ
  | [] => []
  | a :: rest =>
    match sweep ts rest with
    | [] => [a]
    | b :: tail => (ts a b).1 :: (ts a b).2 :: tail

/-- With an exact two-sum, a sweep keeps the exact sum of the words. -/
theorem sweep_sum (ts : ℝ → ℝ → ℝ × ℝ) (hts : ∀ a b, (ts a b).1 + (ts a b).2 = a + b) :
    ∀ l : List ℝ, (sweep ts l).sum = l.sum
  | [] => rfl
  | a :: rest => by
    have ih := sweep_sum ts hts rest
    simp only [sweep]
    cases h : sweep ts rest with
    | nil =>
      rw [h] at ih
      simp only [List.sum_cons, List.sum_nil] at ih ⊢
      linarith
    | cons b tail =>
      rw [h] at ih
      simp only [List.sum_cons] at ih ⊢
      linarith [hts a b]

theorem sum_filter_ne_zero (l : List ℝ) : (l.filter (fun x => x ≠ 0)).sum = l.sum := by
  induction l with
  | nil => rfl
  | cons a rest ih =>
    rw [List.filter_cons]
    split_ifs with ha
    · rw [List.sum_cons, List.sum_cons, ih]
    · have h0 : a = 0 := by simpa using ha
      rw [List.sum_cons, ih, h0, zero_add]

/-- One `renorm` pass (drop zeros, reorder by magnitude, sweep) keeps the
exact sum, whatever order the sort produces. -/
theorem renorm_pass_sum (ts : ℝ → ℝ → ℝ × ℝ) (hts : ∀ a b, (ts a b).1 + (ts a b).2 = a + b)
    (l l' : List ℝ) (hperm : l'.Perm (l.filter (fun x => x ≠ 0))) :
    (sweep ts l').sum = l.sum := by
  rw [sweep_sum ts hts, hperm.sum_eq, sum_filter_ne_zero]

theorem abs_list_sum_le (l : List ℝ) : |l.sum| ≤ (l.map abs).sum := by
  induction l with
  | nil => simp
  | cons a rest ih =>
    simp only [List.sum_cons, List.map_cons]
    exact le_trans (abs_add _ _) (by linarith)

/-- Truncation to the first `N` words: the kept centre is within the sum of
the dropped magnitudes of the exact sum. -/
theorem truncate_sound (l : List ℝ) (N : ℕ) {r d v : ℝ} (hv : InBall l.sum r v)
    (hd : ((l.drop N).map abs).sum ≤ d) : InBall (l.take N).sum (r + d) v := by
  apply inBall_recentre hv
  have : l.sum - (l.take N).sum = (l.drop N).sum := by
    rw [← List.sum_take_add_sum_drop l N]; ring
  rw [this]
  exact le_trans (abs_list_sum_le _) hd

/-- Long division by `d`: each digit `q` subtracts `q·d`, split exactly into two
words by `two_prod`.  After any list of digits, `A = d·Σq + rem` exactly. -/
def divRem (tp : ℝ → ℝ → ℝ × ℝ) (d : ℝ) : ℝ → List ℝ → ℝ
  | rem, [] => rem
  | rem, q :: qs => divRem tp d (rem - (tp q d).1 - (tp q d).2) qs

theorem divRem_invariant (tp : ℝ → ℝ → ℝ × ℝ) (htp : ∀ a b, (tp a b).1 + (tp a b).2 = a * b)
    (d : ℝ) : ∀ (qs : List ℝ) (rem : ℝ), rem = d * qs.sum + divRem tp d rem qs
  | [], rem => by simp [divRem]
  | q :: qs, rem => by
    have ih := divRem_invariant tp htp d qs (rem - (tp q d).1 - (tp q d).2)
    simp only [divRem, List.sum_cons]
    linarith [htp q d]

/-- The sign of an exact sum is the sign of its leading word once the other
words are bounded by less than the leading magnitude. -/
theorem sign_of_leading {v0 rest ρ : ℝ} (h : |rest| ≤ ρ) (hρ : ρ < |v0|) :
    (0 < v0 → 0 < v0 + rest) ∧ (v0 < 0 → v0 + rest < 0) := by
  have h' := abs_le.mp h
  constructor
  · intro hv; rw [abs_of_pos hv] at hρ; linarith
  · intro hv; rw [abs_of_neg hv] at hρ; linarith

/-! ## 3. The mathematics of the enclosures -/

/-- A convergent series whose terms after index `K` are dominated by `T q^i`
with `q ≤ 1/2` has tail at most `2T`. -/
theorem tail_le_two {f : ℕ → ℝ} {s : ℝ} (hf : HasSum f s) (K : ℕ) {T q : ℝ}
    (hq0 : 0 ≤ q) (hq : q ≤ 1 / 2) (hb : ∀ i, |f (i + (K + 1))| ≤ T * q ^ i) :
    |s - ∑ i ∈ range (K + 1), f i| ≤ 2 * T := by
  have htail := (hasSum_nat_add_iff' (K + 1)).mpr hf
  have hT : 0 ≤ T := by
    have := hb 0
    simp only [pow_zero, mul_one] at this
    exact le_trans (abs_nonneg _) this
  have hq1 : q < 1 := by linarith
  have hgeo := (hasSum_geometric_of_lt_one hq0 hq1).mul_left T
  have hup := hasSum_le (fun i => le_trans (le_abs_self _) (hb i)) htail hgeo
  have hdown := hasSum_le (fun i => le_trans (neg_le_abs _) (hb i)) htail.neg hgeo
  have hinv : T * (1 - q)⁻¹ ≤ 2 * T := by
    have : (1 - q)⁻¹ ≤ 2 := by
      rw [inv_le_comm₀ (by linarith) (by norm_num)]; linarith
    nlinarith
  rw [abs_le]
  constructor <;> linarith

/-- Terms of `S(a) = Σ a^(2n+1)/(2n+1)!!` by their recurrence:
`t₀ = a`, `t_{n+1} = t_n · a² / (2n+3)`. -/
def phiTerm (a : ℝ) : ℕ → ℝ
  | 0 => a
  | n + 1 => phiTerm a n * a ^ 2 / (2 * n + 3)

theorem phiTerm_nonneg {a : ℝ} (ha : 0 ≤ a) : ∀ n, 0 ≤ phiTerm a n
  | 0 => ha
  | n + 1 => by
    simp only [phiTerm]
    exact div_nonneg (mul_nonneg (phiTerm_nonneg ha n) (sq_nonneg a)) (by positivity)

/-- After index `n` with `2a² ≤ 2n+5` the terms decrease at least geometrically
with ratio 1/2. -/
theorem phiTerm_geometric {a : ℝ} (ha : 0 ≤ a) {n : ℕ} (hn : 2 * a ^ 2 ≤ 2 * n + 5) :
    ∀ i, phiTerm a (i + (n + 1)) ≤ phiTerm a (n + 1) * (1 / 2) ^ i
  | 0 => by simp
  | i + 1 => by
    have ih := phiTerm_geometric ha hn i
    have hpos := phiTerm_nonneg ha (i + (n + 1))
    rw [show i + 1 + (n + 1) = (i + (n + 1)) + 1 by ring]
    simp only [phiTerm]
    have hden : (0 : ℝ) < 2 * ((i + (n + 1) : ℕ) : ℝ) + 3 := by positivity
    have hratio : a ^ 2 / (2 * ((i + (n + 1) : ℕ) : ℝ) + 3) ≤ 1 / 2 := by
      rw [div_le_iff₀ hden]; push_cast; nlinarith
    calc phiTerm a (i + (n + 1)) * a ^ 2 / (2 * ((i + (n + 1) : ℕ) : ℝ) + 3)
        = phiTerm a (i + (n + 1)) * (a ^ 2 / (2 * ((i + (n + 1) : ℕ) : ℝ) + 3)) := by ring
      _ ≤ phiTerm a (i + (n + 1)) * (1 / 2) := mul_le_mul_of_nonneg_left hratio hpos
      _ ≤ phiTerm a (n + 1) * (1 / 2) ^ i * (1 / 2) := by nlinarith
      _ = phiTerm a (n + 1) * (1 / 2) ^ (i + 1) := by ring

theorem phiTerm_summable {a : ℝ} (ha : 0 ≤ a) : Summable (phiTerm a) := by
  obtain ⟨n, hn⟩ : ∃ n : ℕ, 2 * a ^ 2 ≤ 2 * n + 5 := by
    obtain ⟨n, hn⟩ := exists_nat_ge (a ^ 2)
    exact ⟨n, by linarith⟩
  rw [← summable_nat_add_iff (n + 1)]
  exact Summable.of_nonneg_of_le (fun i => phiTerm_nonneg ha _) (phiTerm_geometric ha hn)
    ((summable_geometric_of_lt_one (by norm_num) (by norm_num)).mul_left _)

/-- Series enclosure: from a ball for the partial sum `t₀+…+t_n`, an upper
bound `tub ≥ t_n` and `a² ≤ a2u ≤ (2n+5)/2`, the full sum lies in the ball
enlarged by `2·tub·a2u/(2n+3)`; this is the code's stopping rule. -/
theorem series_enclosure {a Ms rs tub a2u : ℝ} {n : ℕ} (ha : 0 ≤ a)
    (hpart : InBall Ms rs (∑ i ∈ range (n + 1), phiTerm a i)) (ht : phiTerm a n ≤ tub)
    (ha2 : a ^ 2 ≤ a2u) (hn : 2 * a2u ≤ 2 * n + 5) :
    InBall Ms (rs + 2 * (tub * a2u / (2 * n + 3))) (∑' i, phiTerm a i) := by
  have hS := (phiTerm_summable ha).hasSum
  have hn' : 2 * a ^ 2 ≤ 2 * n + 5 := by linarith
  have hnext : phiTerm a (n + 1) ≤ tub * a2u / (2 * n + 3) := by
    simp only [phiTerm]
    have hden : (0 : ℝ) < 2 * (n : ℝ) + 3 := by positivity
    apply div_le_div_of_nonneg_right _ hden.le
    exact mul_le_mul ht ha2 (sq_nonneg a) (le_trans (phiTerm_nonneg ha n) ht)
  have htail := tail_le_two hS n (T := phiTerm a (n + 1)) (q := 1 / 2) (by norm_num) le_rfl
    (fun i => by
      rw [abs_of_nonneg (phiTerm_nonneg ha _)]
      exact phiTerm_geometric ha hn' i)
  unfold InBall at *
  calc |∑' i, phiTerm a i - Ms|
      = |(∑' i, phiTerm a i - ∑ i ∈ range (n + 1), phiTerm a i) +
          (∑ i ∈ range (n + 1), phiTerm a i - Ms)| := by ring_nf
    _ ≤ |∑' i, phiTerm a i - ∑ i ∈ range (n + 1), phiTerm a i| +
          |∑ i ∈ range (n + 1), phiTerm a i - Ms| := abs_add _ _
    _ ≤ 2 * (tub * a2u / (2 * n + 3)) + rs := by linarith
    _ = rs + 2 * (tub * a2u / (2 * n + 3)) := by ring

/-- Partial numerators of Laplace's fraction for the Mills ratio:
`R(t) = 1/(t+ 1/(t+ 2/(t+ 3/(t+ …))))`, i.e. `a₁ = 1`, `a_i = i - 1`. -/
def millsNum (i : ℕ) : ℝ := if i ≤ 1 then 1 else (i : ℝ) - 1

theorem millsNum_pos (i : ℕ) : 0 < millsNum i := by
  unfold millsNum
  split_ifs with h
  · norm_num
  · have : (2 : ℝ) ≤ i := by exact_mod_cast (by omega : 2 ≤ i)
    linarith

/-- Convergent numerators and denominators with the C++ recurrence, shifted by
one: `cfP t 0 = P₋₁ = 1`, `cfP t 1 = P₀ = 0`, and
`P_{i} = t P_{i-1} + a_i P_{i-2}`. -/
def cfP (t : ℝ) : ℕ → ℝ
  | 0 => 1
  | 1 => 0
  | n + 2 => t * cfP t (n + 1) + millsNum (n + 1) * cfP t n

def cfQ (t : ℝ) : ℕ → ℝ
  | 0 => 0
  | 1 => 1
  | n + 2 => t * cfQ t (n + 1) + millsNum (n + 1) * cfQ t n

theorem cfQ_pos {t : ℝ} (ht : 0 < t) : ∀ n, 0 ≤ cfQ t n ∧ 0 < cfQ t (n + 1)
  | 0 => by simp [cfQ]
  | n + 1 => by
    obtain ⟨h0, h1⟩ := cfQ_pos ht n
    refine ⟨h1.le, ?_⟩
    show 0 < t * cfQ t (n + 1) + millsNum (n + 1) * cfQ t n
    have := millsNum_pos (n + 1)
    positivity

/-- The fraction truncated after `n` levels with tail `τ`:
`cfTail t 0 τ = τ`, `cfTail t (n+1) τ = cfTail t n (a_{n+1}/(t + τ))`. -/
def cfTail (t : ℝ) : ℕ → ℝ → ℝ
  | 0, τ => τ
  | n + 1, τ => cfTail t n (millsNum (n + 1) / (t + τ))

/-- Möbius form of the truncated fraction: the recurrence computes it. -/
theorem cfTail_eq {t : ℝ} (ht : 0 < t) :
    ∀ (n : ℕ) (τ : ℝ), 0 ≤ τ →
      cfTail t n τ = (cfP t (n + 1) + τ * cfP t n) / (cfQ t (n + 1) + τ * cfQ t n)
  | 0, τ, _ => by simp [cfTail, cfP, cfQ]
  | n + 1, τ, hτ => by
    have hσ : 0 ≤ millsNum (n + 1) / (t + τ) :=
      div_nonneg (millsNum_pos _).le (by linarith)
    rw [cfTail, cfTail_eq ht n _ hσ]
    obtain ⟨hq0, hq1⟩ := cfQ_pos ht n
    have htτ : 0 < t + τ := by linarith
    have hd1 : 0 < cfQ t (n + 1) + millsNum (n + 1) / (t + τ) * cfQ t n := by
      have := millsNum_pos (n + 1); positivity
    have hd2 : 0 < cfQ t (n + 1 + 1) + τ * cfQ t (n + 1) := by
      show 0 < (t * cfQ t (n + 1) + millsNum (n + 1) * cfQ t n) + τ * cfQ t (n + 1)
      have := millsNum_pos (n + 1); positivity
    rw [div_eq_div_iff hd1.ne' hd2.ne']
    show (cfP t (n + 1) + millsNum (n + 1) / (t + τ) * cfP t n) *
        ((t * cfQ t (n + 1) + millsNum (n + 1) * cfQ t n) + τ * cfQ t (n + 1)) =
      ((t * cfP t (n + 1) + millsNum (n + 1) * cfP t n) + τ * cfP t (n + 1)) *
        (cfQ t (n + 1) + millsNum (n + 1) / (t + τ) * cfQ t n)
    field_simp
    ring

/-- Mediant: `(p₁ + τp₀)/(q₁ + τq₀)` lies between `p₁/q₁` and `p₀/q₀`. -/
theorem mediant_between {p1 q1 p0 q0 τ : ℝ} (hq1 : 0 < q1) (hq0 : 0 < q0) (hτ : 0 ≤ τ) :
    min (p1 / q1) (p0 / q0) ≤ (p1 + τ * p0) / (q1 + τ * q0) ∧
      (p1 + τ * p0) / (q1 + τ * q0) ≤ max (p1 / q1) (p0 / q0) := by
  have hd : 0 < q1 + τ * q0 := by positivity
  rcases le_total (p1 / q1) (p0 / q0) with h | h
  · rw [min_eq_left h, max_eq_right h]
    rw [div_le_div_iff₀ hq1 hq0] at h
    constructor
    · rw [div_le_div_iff₀ hq1 hd]; nlinarith
    · rw [div_le_div_iff₀ hd hq0]; nlinarith
  · rw [min_eq_right h, max_eq_left h]
    rw [div_le_div_iff₀ hq0 hq1] at h
    constructor
    · rw [div_le_div_iff₀ hq0 hd]; nlinarith
    · rw [div_le_div_iff₀ hd hq1]; nlinarith

/-- Laplace's fraction for the Mills ratio as positive tails (the analytic
input, a theorem parameter): `ρ₀ = R` and `ρ_k = a_{k+1}/(t + ρ_{k+1})`. -/
structure MillsTails (t R : ℝ) where
  ρ : ℕ → ℝ
  nonneg : ∀ k, 0 ≤ ρ k
  head : ρ 0 = R
  step : ∀ k, ρ k = millsNum (k + 1) / (t + ρ (k + 1))

theorem MillsTails.eq_cfTail {t R : ℝ} (T : MillsTails t R) : ∀ n, R = cfTail t n (T.ρ n)
  | 0 => by simp [cfTail, T.head]
  | n + 1 => by rw [cfTail, ← T.step n]; exact T.eq_cfTail n

/-- Consecutive convergents bracket the Mills ratio. -/
theorem mills_bracket {t R : ℝ} (ht : 0 < t) (T : MillsTails t R) (n : ℕ) :
    min (cfP t (n + 2) / cfQ t (n + 2)) (cfP t (n + 1) / cfQ t (n + 1)) ≤ R ∧
      R ≤ max (cfP t (n + 2) / cfQ t (n + 2)) (cfP t (n + 1) / cfQ t (n + 1)) := by
  rw [T.eq_cfTail (n + 1), cfTail_eq ht (n + 1) _ (T.nonneg _)]
  exact mediant_between (cfQ_pos ht (n + 1)).2 (cfQ_pos ht n).2 (T.nonneg _)

/-- Rescaling numerator and denominator by the same `2^-200` keeps the ratio. -/
theorem ratio_rescale {p q c : ℝ} (hc : c ≠ 0) : (c * p) / (c * q) = p / q :=
  mul_div_mul_left p q hc

/-- Continued-fraction enclosure: balls for two consecutive convergents give,
by the hull, a ball for the Mills ratio. -/
theorem cf_enclosure {t R A ra B rb M m g : ℝ} (ht : 0 < t) (T : MillsTails t R) (n : ℕ)
    (ha : InBall A ra (cfP t (n + 2) / cfQ t (n + 2)))
    (hb : InBall B rb (cfP t (n + 1) / cfQ t (n + 1)))
    (hM : |M - (A + B) / 2| ≤ m) (hg : |A - B| ≤ g) :
    InBall M (m + g / 2 + max ra rb) R :=
  let h := mills_bracket ht T n
  inBall_hull ha hb h.1 h.2 hM hg

/-- Horner form used by the code: `H_0(s) = 1`,
`H_{m+1}(s) = 1 + u·H_m(s+1)/(s+1)`; `H_M(0)` is the Taylor polynomial. -/
def hornerExp (u : ℝ) : ℕ → ℕ → ℝ
  | 0, _ => 1
  | m + 1, s => 1 + u * hornerExp u m (s + 1) / ((s : ℝ) + 1)

theorem hornerExp_eq (u : ℝ) : ∀ (m s : ℕ),
    hornerExp u m s = ∑ j ∈ range (m + 1), u ^ j * (s.factorial : ℝ) / ((s + j).factorial : ℝ)
  | 0, s => by
    have hs : (s.factorial : ℝ) ≠ 0 := by positivity
    simp [hornerExp, hs]
  | m + 1, s => by
    rw [hornerExp, hornerExp_eq u m (s + 1), Finset.sum_range_succ' _ (m + 1)]
    have hs : (s.factorial : ℝ) ≠ 0 := by positivity
    have h0 : u ^ 0 * (s.factorial : ℝ) / ((s + 0).factorial : ℝ) = 1 := by simp [hs]
    rw [h0, add_comm (1 : ℝ) _]
    congr 1
    rw [Finset.mul_sum, Finset.sum_div]
    apply Finset.sum_congr rfl
    intro j _
    rw [show s + 1 + j = s + (j + 1) by ring, Nat.factorial_succ s]
    push_cast
    have h1 : ((s : ℝ) + 1) ≠ 0 := by positivity
    have h2 : ((s + (j + 1)).factorial : ℝ) ≠ 0 := by positivity
    field_simp
    ring

theorem hornerExp_taylor (u : ℝ) (M : ℕ) :
    hornerExp u M 0 = ∑ j ∈ range (M + 1), u ^ j / (j.factorial : ℝ) := by
  rw [hornerExp_eq]
  apply Finset.sum_congr rfl
  intro j _
  simp

/-- Taylor remainder used by the code: for `|u| ≤ 1`,
`|e^u - Σ_{j≤M} u^j/j!| ≤ 2|u|^(M+1)/(M+1)!`. -/
theorem exp_taylor_two {u : ℝ} (hu : |u| ≤ 1) (M : ℕ) :
    |Real.exp u - ∑ j ∈ range (M + 1), u ^ j / (j.factorial : ℝ)| ≤
      2 * |u| ^ (M + 1) / ((M + 1).factorial : ℝ) := by
  have h : |Real.exp u - ∑ j ∈ range (M + 1), u ^ j / (j.factorial : ℝ)| ≤
      |u| ^ (M + 1) * (((M + 2 : ℕ) : ℝ) / (((M + 1).factorial : ℝ) * ((M + 1 : ℕ) : ℝ))) :=
    Real.exp_bound hu (Nat.succ_pos M)
  have hf : (0 : ℝ) < ((M + 1).factorial : ℝ) := by positivity
  have hfrac : ((M + 2 : ℕ) : ℝ) / (((M + 1).factorial : ℝ) * ((M + 1 : ℕ) : ℝ)) ≤
      2 / ((M + 1).factorial : ℝ) := by
    rw [div_le_div_iff₀ (by positivity) hf]
    push_cast
    nlinarith [hf]
  calc |Real.exp u - ∑ j ∈ range (M + 1), u ^ j / (j.factorial : ℝ)|
      ≤ |u| ^ (M + 1) * (((M + 2 : ℕ) : ℝ) / (((M + 1).factorial : ℝ) * ((M + 1 : ℕ) : ℝ))) := h
    _ ≤ |u| ^ (M + 1) * (2 / ((M + 1).factorial : ℝ)) :=
        mul_le_mul_of_nonneg_left hfrac (by positivity)
    _ = 2 * |u| ^ (M + 1) / ((M + 1).factorial : ℝ) := by ring

/-- Range reduction with the power of two kept apart:
`e^{-y} = 2^{-k} (e^{-(y - k ln 2)/2^J})^(2^J)`. -/
theorem exp_range_reduction (y : ℝ) (k : ℤ) (J : ℕ) :
    Real.exp (-y) =
      (2 : ℝ) ^ (-k) * (Real.exp (-(y - k * Real.log 2) / 2 ^ J)) ^ (2 ^ J) := by
  rw [← Real.exp_nat_mul]
  push_cast
  rw [show (2 : ℝ) ^ J * (-(y - k * Real.log 2) / 2 ^ J) = -(y - k * Real.log 2) by
    field_simp]
  rw [show (2 : ℝ) ^ (-k) = Real.exp (-k * Real.log 2) by
    rw [← Real.rpow_intCast, Real.rpow_def_of_pos (by norm_num)]; push_cast; ring_nf]
  rw [← Real.exp_add]
  ring_nf

/-- `log 2 = 2 atanh(1/3) = Σ 2/(2k+1) · (1/3)^(2k+1)` (Mathlib). -/
theorem log_two_hasSum :
    HasSum (fun k : ℕ => (2 : ℝ) * (1 / (2 * k + 1)) * (1 / 3) ^ (2 * k + 1)) (Real.log 2) := by
  have h := Real.hasSum_log_one_add_inv (a := 1) one_pos
  norm_num at h ⊢
  exact h

/-- Tail of the `log 2` series after `K+1` terms. -/
theorem log_two_tail (K : ℕ) :
    |Real.log 2 - ∑ k ∈ range (K + 1), (2 : ℝ) * (1 / (2 * k + 1)) * (1 / 3) ^ (2 * k + 1)| ≤
      2 * (2 * (1 / (2 * (K + 1) + 1)) * (1 / 3) ^ (2 * (K + 1) + 1)) := by
  apply tail_le_two log_two_hasSum K (q := 1 / 9) (by norm_num) (by norm_num)
  intro i
  rw [abs_of_nonneg (by positivity)]
  push_cast
  have h1 : (1 : ℝ) / (2 * ((i : ℝ) + (K + 1)) + 1) ≤ 1 / (2 * ((K : ℝ) + 1) + 1) := by
    apply one_div_le_one_div_of_le (by positivity); linarith [(Nat.cast_nonneg i : (0 : ℝ) ≤ i)]
  have h2 : ((1 : ℝ) / 3) ^ (2 * (i + (K + 1)) + 1) =
      (1 / 3) ^ (2 * (K + 1) + 1) * (1 / 9) ^ i := by
    rw [show 2 * (i + (K + 1)) + 1 = (2 * (K + 1) + 1) + 2 * i by ring, pow_add, pow_mul]
    norm_num
  rw [h2]
  have := mul_le_mul_of_nonneg_right h1
    (by positivity : (0 : ℝ) ≤ (1 / 3) ^ (2 * (K + 1) + 1) * (1 / 9) ^ i)
  nlinarith [this]

/-- Machin's formula in the form computed: `π = 16 atan(1/5) - 4 atan(1/239)`. -/
theorem pi_machin : Real.pi = 16 * Real.arctan (1 / 5) - 4 * Real.arctan (1 / 239) := by
  have h := Real.four_mul_arctan_inv_5_sub_arctan_inv_239
  rw [one_div, one_div]
  linarith

/-- Tail of the arctan series for `0 ≤ x ≤ 1/2`. -/
theorem arctan_tail {x : ℝ} (hx0 : 0 ≤ x) (hx : x ≤ 1 / 2) (K : ℕ) :
    |Real.arctan x - ∑ n ∈ range (K + 1), (-1) ^ n * x ^ (2 * n + 1) / ((2 * n + 1 : ℕ) : ℝ)| ≤
      2 * (x ^ (2 * (K + 1) + 1) / ((2 * (K + 1) + 1 : ℕ) : ℝ)) := by
  have hx1 : ‖x‖ < 1 := by rw [Real.norm_eq_abs, abs_of_nonneg hx0]; linarith
  apply tail_le_two (Real.hasSum_arctan hx1) K (q := x ^ 2) (sq_nonneg x) (by nlinarith)
  intro i
  rw [abs_div, abs_mul, abs_pow, abs_neg, abs_one, one_pow, one_mul, abs_pow,
    abs_of_nonneg hx0, Nat.abs_cast]
  have hpow : x ^ (2 * (i + (K + 1)) + 1) = x ^ (2 * (K + 1) + 1) * (x ^ 2) ^ i := by
    rw [show 2 * (i + (K + 1)) + 1 = (2 * (K + 1) + 1) + 2 * i by ring, pow_add, pow_mul]
  rw [hpow]
  have hd : (0 : ℝ) < ((2 * (K + 1) + 1 : ℕ) : ℝ) := by positivity
  have hd' : ((2 * (K + 1) + 1 : ℕ) : ℝ) ≤ ((2 * (i + (K + 1)) + 1 : ℕ) : ℝ) := by
    exact_mod_cast (by omega)
  rw [div_le_iff₀ (by positivity)]
  have hnum : 0 ≤ x ^ (2 * (K + 1) + 1) * (x ^ 2) ^ i := by positivity
  calc x ^ (2 * (K + 1) + 1) * (x ^ 2) ^ i
      = x ^ (2 * (K + 1) + 1) / ((2 * (K + 1) + 1 : ℕ) : ℝ) * (x ^ 2) ^ i *
          ((2 * (K + 1) + 1 : ℕ) : ℝ) := by field_simp
    _ ≤ x ^ (2 * (K + 1) + 1) / ((2 * (K + 1) + 1 : ℕ) : ℝ) * (x ^ 2) ^ i *
          ((2 * (i + (K + 1)) + 1 : ℕ) : ℝ) := by
        apply mul_le_mul_of_nonneg_left hd' (by positivity)

/-! ## 4. Decision and termination -/

/-- Decision: if `2^K Φ` lies in the ball and the ball lies strictly between
`2^K` times the two midpoints around a representable `y` (whose neighbours
are `lo` and `hi`), then `Φ` rounds to `y`.  No search result is used. -/
theorem decide_sound {F : Set ℝ} (R : NearestRounding F) {y lo hi Φ M r : ℝ} (K : ℤ)
    (hy : y ∈ F) (hleft : ∀ f ∈ F, f < y → f ≤ lo) (hright : ∀ f ∈ F, y < f → hi ≤ f)
    (hΦ : InBall M r ((2 : ℝ) ^ K * Φ))
    (hlo : (2 : ℝ) ^ K * ((lo + y) / 2) < M - r)
    (hhi : M + r < (2 : ℝ) ^ K * ((y + hi) / 2)) :
    R.round Φ = y := by
  have hp : (0 : ℝ) < (2 : ℝ) ^ K := zpow_pos (by norm_num) K
  have hb := hΦ.bounds
  apply interior_cell_rounds R hy hleft hright
  · exact lt_of_mul_lt_mul_left (by linarith) hp.le
  · exact lt_of_mul_lt_mul_left (by linarith) hp.le

/-- The certificate's spacing `g(F) = max(2^-1074, 2^(⌊log₂ F⌋ - 52))`. -/
def gap (F : ℝ) : ℝ := max ((2 : ℝ) ^ (-1074 : ℤ)) ((2 : ℝ) ^ (Int.log 2 F - 52))

/-- The final-phase width test of the code implies the certificate's width:
if `2^(e-1) ≤ M - r` and `r ≤ max(2^(K-1255), 2^(e-234))`, the enclosure
`2^{-K}[M-r, M+r]` is at most `2^-180 g(Φ)` wide. -/
theorem final_width {Φ M r : ℝ} {K e : ℤ} (hΦ : InBall M r ((2 : ℝ) ^ K * Φ))
    (hlb : (2 : ℝ) ^ (e - 1) ≤ M - r)
    (hr : r ≤ max ((2 : ℝ) ^ (K - 1255)) ((2 : ℝ) ^ (e - 234))) :
    (2 : ℝ) ^ (-K) * (2 * r) ≤ (2 : ℝ) ^ (-180 : ℤ) * gap Φ := by
  have h2 : (2 : ℝ) ≠ 0 := by norm_num
  have hpK : (0 : ℝ) < (2 : ℝ) ^ (-K) := zpow_pos (by norm_num) _
  have hb := hΦ.bounds
  -- Φ ≥ 2^(e-1-K)
  have hΦlow : (2 : ℝ) ^ (e - 1 - K) ≤ Φ := by
    have : (2 : ℝ) ^ (e - 1 - K) = (2 : ℝ) ^ (-K) * (2 : ℝ) ^ (e - 1) := by
      rw [← zpow_add₀ h2]; ring_nf
    rw [this]
    have hΦK : Φ = (2 : ℝ) ^ (-K) * ((2 : ℝ) ^ K * Φ) := by
      rw [← mul_assoc, ← zpow_add₀ h2]; simp
    rw [hΦK]
    exact mul_le_mul_of_nonneg_left (by linarith) hpK.le
  have hΦpos : 0 < Φ := lt_of_lt_of_le (zpow_pos (by norm_num) _) hΦlow
  have hlog : e - 1 - K ≤ Int.log 2 Φ :=
    (Int.zpow_le_iff_le_log (b := 2) (x := e - 1 - K) (by norm_num) hΦpos).mp
      (by exact_mod_cast hΦlow)
  have hgap1 : (2 : ℝ) ^ (-1074 : ℤ) ≤ gap Φ := le_max_left _ _
  have hgap2 : (2 : ℝ) ^ (e - 53 - K) ≤ gap Φ :=
    le_trans (zpow_le_zpow_right₀ (by norm_num) (by omega)) (le_max_right _ _)
  rcases le_max_iff.mp hr with h | h
  · calc (2 : ℝ) ^ (-K) * (2 * r) ≤ (2 : ℝ) ^ (-K) * (2 * (2 : ℝ) ^ (K - 1255)) := by
          gcongr
      _ = (2 : ℝ) ^ (-180 : ℤ) * (2 : ℝ) ^ (-1074 : ℤ) := by
          rw [← zpow_one_add₀ h2, ← zpow_add₀ h2, ← zpow_add₀ h2]; congr 1; ring
      _ ≤ (2 : ℝ) ^ (-180 : ℤ) * gap Φ := by gcongr
  · calc (2 : ℝ) ^ (-K) * (2 * r) ≤ (2 : ℝ) ^ (-K) * (2 * (2 : ℝ) ^ (e - 234)) := by
          gcongr
      _ = (2 : ℝ) ^ (-180 : ℤ) * (2 : ℝ) ^ (e - 53 - K) := by
          rw [← zpow_one_add₀ h2, ← zpow_add₀ h2, ← zpow_add₀ h2]; congr 1; ring
      _ ≤ (2 : ℝ) ^ (-180 : ℤ) * gap Φ := by gcongr

/-- Termination of the last phase: under the certificate
`2^-180 g(Φ) < |Φ - μ|` for every midpoint `μ`, an enclosure passing the
width test contains no midpoint, so the decision cannot fail by meeting one. -/
theorem final_phase_meets_no_midpoint {Φ M r : ℝ} {K e : ℤ} (mids : Set ℝ)
    (hΦ : InBall M r ((2 : ℝ) ^ K * Φ))
    (hlb : (2 : ℝ) ^ (e - 1) ≤ M - r)
    (hr : r ≤ max ((2 : ℝ) ^ (K - 1255)) ((2 : ℝ) ^ (e - 234)))
    (hcert : ∀ μ ∈ mids, (2 : ℝ) ^ (-180 : ℤ) * gap Φ < |Φ - μ|) :
    ∀ μ ∈ mids, ¬((2 : ℝ) ^ (-K) * (M - r) ≤ μ ∧ μ ≤ (2 : ℝ) ^ (-K) * (M + r)) := by
  intro μ hμ hin
  have hw := final_width hΦ hlb hr
  have hc := hcert μ hμ
  have h2 : (2 : ℝ) ≠ 0 := by norm_num
  have hb := hΦ.bounds
  have hpK : (0 : ℝ) < (2 : ℝ) ^ (-K) := zpow_pos (by norm_num) _
  have hΦK : Φ = (2 : ℝ) ^ (-K) * ((2 : ℝ) ^ K * Φ) := by
    rw [← mul_assoc, ← zpow_add₀ h2]; simp
  have hlo : (2 : ℝ) ^ (-K) * (M - r) ≤ Φ := by
    rw [hΦK]; exact mul_le_mul_of_nonneg_left hb.1 hpK.le
  have hhi : Φ ≤ (2 : ℝ) ^ (-K) * (M + r) := by
    rw [hΦK]; exact mul_le_mul_of_nonneg_left hb.2 hpK.le
  have : |Φ - μ| ≤ (2 : ℝ) ^ (-K) * (2 * r) := by
    rw [abs_le]; constructor <;> nlinarith [hin.1, hin.2]
  linarith

end
end Cr64
end CdfProof
