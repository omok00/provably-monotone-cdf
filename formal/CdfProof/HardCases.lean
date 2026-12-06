import CdfProof.IntegerBounds
import CdfProof.Rounding
import Mathlib.Data.Int.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset

set_option autoImplicit false

namespace CdfProof

/-- Algebraic core of the SLZ norm test: a sufficiently small integer
multiple of the modulus must vanish. Constructing that multiple from the
actual C++ polynomial matrix remains a separate refinement obligation. -/
theorem small_divisible_integer_zero {n c : ℤ}
    (hdiv : c ∣ n) (hsmall : |n| < c) : n = 0 := by
  have hz : |n| = 0 := Int.eq_zero_of_dvd_of_nonneg_of_lt
    (abs_nonneg n) hsmall ((dvd_abs c n).mpr hdiv)
  exact abs_eq_zero.mp hz

/-- Only integer-combination witnesses are needed. The coefficient matrix
need not be unimodular, and no lattice-reducedness property is assumed. -/
theorem integer_combination_preserves_divisibility {ι : Type}
    (s : Finset ι) (coeff value : ι → ℤ) (modulus : ℤ)
    (hdiv : ∀ i ∈ s, modulus ∣ value i) :
    modulus ∣ ∑ i ∈ s, coeff i * value i := by
  exact Finset.dvd_sum fun i hi => dvd_mul_of_dvd_right (hdiv i hi) (coeff i)

/-- Core of the used-row checker plus SLZ's norm bound: every true candidate
annihilates any exactly checked short integer combination of original rows. -/
theorem checked_integer_combination_zero {ι : Type}
    (s : Finset ι) (coeff value : ι → ℤ) (modulus : ℤ)
    (hdiv : ∀ i ∈ s, modulus ∣ value i)
    (hsmall : |∑ i ∈ s, coeff i * value i| < modulus) :
    ∑ i ∈ s, coeff i * value i = 0 :=
  small_divisible_integer_zero
    (integer_combination_preserves_divisibility s coeff value modulus hdiv) hsmall

/-- Uniqueness of a bounded x projection after Hensel lifting. This does
not require bounding the other coordinate of the lifted polynomial root. -/
theorem bounded_congruent_projection_unique {x y modulus bound : ℤ}
    (hx : |x| ≤ bound) (hy : |y| ≤ bound)
    (hlarge : 2 * bound < modulus) (hcong : modulus ∣ x - y) : x = y := by
  have hsmall : |x - y| < modulus := lt_of_le_of_lt
    (le_trans (abs_sub x y) (by omega)) hlarge
  exact sub_eq_zero.mp (small_divisible_integer_zero hcong hsmall)

/-- A stricter distance threshold has fewer hard inputs. This justifies
reusing a completed coarse search in a finer campaign, provided both
searches use the same exact distance and spacing functions. -/
theorem hard_set_threshold_subset {α : Type} (domain : Set α)
    (distance spacing : α → ℝ) {fine coarse : ℝ}
    (hthreshold : fine ≤ coarse) (hspacing : ∀ x, 0 ≤ spacing x) :
    {x | x ∈ domain ∧ distance x ≤ fine * spacing x} ⊆
      {x | x ∈ domain ∧ distance x ≤ coarse * spacing x} := by
  intro x hx
  exact ⟨hx.1, le_trans hx.2 (mul_le_mul_of_nonneg_right hthreshold (hspacing x))⟩

/-- Half-open integer cells form an exact partition after a split. -/
theorem split_cell_exact_cover {a b c x : ℕ} (hab : a ≤ b) (hbc : b ≤ c) :
    (a ≤ x ∧ x < c) ↔ ((a ≤ x ∧ x < b) ∨ (b ≤ x ∧ x < c)) := by
  omega

/-- Child cell lengths add to their parent; the intermediate endpoint
cannot silently count an unsearched point or duplicate a boundary. -/
theorem split_cell_count {a b c : ℕ} (hab : a ≤ b) (hbc : b ≤ c) :
    (b - a) + (c - b) = c - a := by omega

/-- Two certified endpoint values cover EVERY interior real input of a
monotone function, not merely the sampled floating-point endpoints. -/
theorem constant_rounded_monotone_interval {F : Set ℝ} (R : NearestRounding F)
    (f : ℝ → ℝ) (hf : Monotone f) {a b x value : ℝ}
    (hax : a ≤ x) (hxb : x ≤ b)
    (ha : R.round (f a) = value) (hb : R.round (f b) = value) :
    R.round (f x) = value :=
  interval_rounding_sound R (hf hax) (hf hxb) ha hb

end CdfProof
