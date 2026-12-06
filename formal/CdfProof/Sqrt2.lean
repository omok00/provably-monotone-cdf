import Mathlib.Data.Real.Irrational
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

set_option autoImplicit false

namespace CdfProof

theorem sqrt_two_pos : 0 < Real.sqrt (2 : ℝ) := by positivity

theorem divide_sqrt_two_lt_iff {x y : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y) :
    x / Real.sqrt 2 < y ↔ x ^ 2 < 2 * y ^ 2 := by
  rw [div_lt_iff₀ sqrt_two_pos]
  have hnonneg := mul_nonneg hy (le_of_lt sqrt_two_pos)
  rw [← sq_lt_sq₀ hx hnonneg, mul_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)]
  rw [mul_comm (y ^ 2) 2]

theorem divide_sqrt_two_le_iff {x y : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y) :
    x / Real.sqrt 2 ≤ y ↔ x ^ 2 ≤ 2 * y ^ 2 := by
  rw [div_le_iff₀ sqrt_two_pos]
  have hnonneg := mul_nonneg hy (le_of_lt sqrt_two_pos)
  rw [← sq_le_sq₀ hx hnonneg, mul_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)]
  rw [mul_comm (y ^ 2) 2]

theorem rational_divide_sqrt_two_irrational (x : ℚ) (hx : x ≠ 0) :
    Irrational ((x : ℝ) / Real.sqrt 2) :=
  irrational_ratCast_div_iff.mpr ⟨hx, irrational_sqrt_two⟩

theorem rational_divide_sqrt_two_ne (x y : ℚ) (hx : x ≠ 0) :
    (x : ℝ) / Real.sqrt 2 ≠ (y : ℝ) :=
  (rational_divide_sqrt_two_irrational x hx).ne_rat y

theorem rational_divide_sqrt_two_ne_midpoint (x a b : ℚ) (hx : x ≠ 0) :
    (x : ℝ) / Real.sqrt 2 ≠ ((a : ℝ) + (b : ℝ)) / 2 := by
  simpa only [Rat.cast_div, Rat.cast_add, Rat.cast_ofNat] using
    rational_divide_sqrt_two_ne x ((a + b) / 2) hx

theorem positive_quotient_below_input {x : ℝ} (hx : 0 < x) :
    0 < x / Real.sqrt 2 ∧ x / Real.sqrt 2 < x := by
  have hs : 1 < Real.sqrt (2 : ℝ) := by
    have hsq := Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)
    nlinarith [Real.sqrt_nonneg (2 : ℝ)]
  constructor
  · exact div_pos hx sqrt_two_pos
  · rw [div_lt_iff₀ sqrt_two_pos]
    nlinarith

end CdfProof
