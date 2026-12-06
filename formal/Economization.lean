import Mathlib.Analysis.SpecialFunctions.Trigonometric.Chebyshev
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Inverse
import Mathlib.Algebra.Order.BigOperators.Group.Finset

set_option autoImplicit false

namespace CdfEconomization

theorem chebyshev_abs_le_one (n : ℤ) (v : ℝ) (hv : -1 ≤ v ∧ v ≤ 1) :
    |(Polynomial.Chebyshev.T ℝ n).eval v| ≤ 1 := by
  have heq := Polynomial.Chebyshev.T_real_cos (Real.arccos v) n
  rw [Real.cos_arccos hv.1 hv.2] at heq
  rw [heq]
  exact abs_le.mpr ⟨Real.neg_one_le_cos _, Real.cos_le_one _⟩

theorem economized_point_error (f p a b error v : ℝ)
    (hv : -1 ≤ v ∧ v ≤ 1) (herr : |f - p| ≤ error) :
    |f - (p - (a / 512) * (Polynomial.Chebyshev.T ℝ 10).eval v
             - (b / 1024) * (Polynomial.Chebyshev.T ℝ 11).eval v)| ≤
      error + |a| / 512 + |b| / 1024 := by
  have ha : |(a / 512) * (Polynomial.Chebyshev.T ℝ 10).eval v| ≤ |a| / 512 := by
    rw [abs_mul]
    calc
      _ ≤ |a / 512| := mul_le_of_le_one_right (abs_nonneg _) (chebyshev_abs_le_one 10 v hv)
      _ = _ := by rw [abs_div]; norm_num
  have hb : |(b / 1024) * (Polynomial.Chebyshev.T ℝ 11).eval v| ≤ |b| / 1024 := by
    rw [abs_mul]
    calc
      _ ≤ |b / 1024| := mul_le_of_le_one_right (abs_nonneg _) (chebyshev_abs_le_one 11 v hv)
      _ = _ := by rw [abs_div]; norm_num
  calc
    _ = |(f - p) + (a / 512) * (Polynomial.Chebyshev.T ℝ 10).eval v
                    + (b / 1024) * (Polynomial.Chebyshev.T ℝ 11).eval v| := by congr 1; ring
    _ ≤ |(f - p) + (a / 512) * (Polynomial.Chebyshev.T ℝ 10).eval v| +
          |(b / 1024) * (Polynomial.Chebyshev.T ℝ 11).eval v| := abs_add _ _
    _ ≤ (|f - p| + |(a / 512) * (Polynomial.Chebyshev.T ℝ 10).eval v|) +
          |(b / 1024) * (Polynomial.Chebyshev.T ℝ 11).eval v| :=
      add_le_add_right (abs_add _ _) _
    _ ≤ _ := by linarith

theorem polynomial_conversion_error (s : Finset ℕ) (a b : ℕ → ℝ) (v : ℝ)
    (hv : |v| ≤ 1) :
    |s.sum (fun j => a j * v ^ j) - s.sum (fun j => b j * v ^ j)| ≤
      s.sum (fun j => |a j - b j|) := by
  have heq : s.sum (fun j => a j * v ^ j) - s.sum (fun j => b j * v ^ j) =
      s.sum (fun j => (a j - b j) * v ^ j) := by
    rw [← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro j hj
    ring
  rw [heq]
  calc
    _ ≤ s.sum (fun j => |(a j - b j) * v ^ j|) := Finset.abs_sum_le_sum_abs _ _
    _ ≤ _ := by
      apply Finset.sum_le_sum
      intro j hj
      rw [abs_mul, abs_pow]
      exact mul_le_of_le_one_right (abs_nonneg _) (pow_le_one₀ (abs_nonneg v) hv)

#print axioms chebyshev_abs_le_one
#print axioms economized_point_error
#print axioms polynomial_conversion_error

end CdfEconomization
