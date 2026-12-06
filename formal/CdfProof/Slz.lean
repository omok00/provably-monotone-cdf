import CdfProof.HardCases
import Mathlib.Algebra.Order.BigOperators.Group.Finset

set_option autoImplicit false

namespace CdfProof

/-- At a true candidate, each original SLZ row evaluates to an integer
multiple of C^alpha. Here t = T*u and q(u)+D*v = C*k have already been
substituted. This is an algebraic identity for every degree and alpha. -/
theorem slz_original_row_evaluation (t C k : ℤ) (i j alpha : ℕ)
    (hj : j ≤ alpha) :
    t ^ i * (C * k) ^ j * C ^ (alpha - j) =
      (t ^ i * k ^ j) * C ^ alpha := by
  rw [mul_pow]
  calc
    t ^ i * (C ^ j * k ^ j) * C ^ (alpha - j) =
        (t ^ i * k ^ j) * (C ^ j * C ^ (alpha - j)) := by ring
    _ = (t ^ i * k ^ j) * C ^ alpha := by
      rw [← pow_add, Nat.add_sub_of_le hj]

theorem slz_original_row_divisible (t C k : ℤ) (i j alpha : ℕ)
    (hj : j ≤ alpha) : C ^ alpha ∣ t ^ i * (C * k) ^ j * C ^ (alpha - j) := by
  rw [slz_original_row_evaluation t C k i j alpha hj]
  exact dvd_mul_left _ _

/-- Every monomial in the normalized SLZ square has absolute value at
most one, including either exponent being zero. -/
theorem slz_unit_monomial_bound {u v : ℝ} (hu : |u| ≤ 1) (hv : |v| ≤ 1)
    (i j : ℕ) : |u ^ i * v ^ j| ≤ 1 := by
  rw [abs_mul, abs_pow, abs_pow]
  have hi : |u| ^ i ≤ 1 := pow_le_one₀ (abs_nonneg u) hu
  have hj : |v| ^ j ≤ 1 := pow_le_one₀ (abs_nonneg v) hv
  nlinarith [pow_nonneg (abs_nonneg u) i, pow_nonneg (abs_nonneg v) j]

/-- This is the L1 bound used by the actual exact-integer norm test;
the weights may be arbitrary normalized monomials. -/
theorem slz_evaluation_le_norm {ι : Type} (s : Finset ι)
    (coeff : ι → ℤ) (weight : ι → ℝ)
    (hw : ∀ i ∈ s, |weight i| ≤ 1) :
    |∑ i ∈ s, (coeff i : ℝ) * weight i| ≤ ∑ i ∈ s, |(coeff i : ℝ)| := by
  calc
    |∑ i ∈ s, (coeff i : ℝ) * weight i| ≤
        ∑ i ∈ s, |(coeff i : ℝ) * weight i| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ i ∈ s, |(coeff i : ℝ)| := by
      apply Finset.sum_le_sum
      intro i hi
      rw [abs_mul]
      exact mul_le_of_le_one_right (abs_nonneg _) (hw i hi)

/-- Exact integer row evaluation plus the checked L1 bound implies zero.
The concrete C++ matrix-to-polynomial correspondence and directed Taylor
enclosures are separate obligations; neither is assumed implicitly. -/
theorem slz_short_polynomial_zero {ι : Type} (s : Finset ι)
    (coeff : ι → ℤ) (weight : ι → ℝ) (value modulus : ℤ)
    (hw : ∀ i ∈ s, |weight i| ≤ 1)
    (heval : ∑ i ∈ s, (coeff i : ℝ) * weight i = (value : ℝ))
    (hdiv : modulus ∣ value) (hnorm : (∑ i ∈ s, |coeff i|) < modulus) :
    value = 0 := by
  have hb := slz_evaluation_le_norm s coeff weight hw
  rw [heval] at hb
  have hn : (∑ i ∈ s, |(coeff i : ℝ)|) < (modulus : ℝ) := by
    exact_mod_cast hnorm
  have hs : |value| < modulus := by exact_mod_cast lt_of_le_of_lt hb hn
  exact small_divisible_integer_zero hdiv hs

end CdfProof
