import CdfProof.HardCases
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma

set_option autoImplicit false

namespace CdfLazyRows

/-- Prepared rows equal the complete target row, including unselected columns. -/
def Invariant {ι κ : Type} (prepared : ι → Bool)
    (cache target : ι → κ → ℤ) : Prop :=
  ∀ i, prepared i = true → cache i = target i

def readRow {ι κ : Type} (prepared : ι → Bool)
    (cache target : ι → κ → ℤ) (i : ι) : κ → ℤ :=
  if prepared i then cache i else target i

theorem lazy_read_eq_target {ι κ : Type} (prepared : ι → Bool)
    (cache target : ι → κ → ℤ) (h : Invariant prepared cache target) (i : ι) :
    readRow prepared cache target i = target i := by
  by_cases hi : prepared i = true
  · simpa [readRow, hi] using h i hi
  · simp [readRow, hi]

theorem prepare_preserves_invariant {ι κ : Type} [DecidableEq ι]
    (prepared : ι → Bool) (cache target : ι → κ → ℤ)
    (h : Invariant prepared cache target) (i : ι) :
    Invariant (fun k => if k = i then true else prepared k)
      (fun k => if k = i then target i else cache k) target := by
  intro k hk
  by_cases hi : k = i
  · subst k; simp
  · simpa [hi] using h k (by simpa [hi] using hk)

theorem reset_preserves_invariant {ι κ : Type} (cache target : ι → κ → ℤ) :
    Invariant (fun _ => false) cache target := by
  intro i hi
  cases hi

def fullRow {ι κ : Type} (rows : Finset ι) (a : ι → κ → ℤ)
    (u : ι → ℤ) (j : κ) : ℤ := rows.sum (fun k => u k * a k j)

/-- Expanding the complete reconstructed coefficient row commutes with
polynomial evaluation. No assumption about a projected matrix is needed. -/
theorem full_row_evaluation {ι κ : Type} (rows : Finset ι) (cols : Finset κ)
    (a : ι → κ → ℤ) (u : ι → ℤ) (weight : κ → ℤ) :
    cols.sum (fun j => fullRow rows a u j * weight j) =
      rows.sum (fun k => u k * cols.sum (fun j => a k j * weight j)) := by
  simp only [fullRow, Finset.sum_mul]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro k hk
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro j hj
  ring

theorem full_row_divisible {ι κ : Type} (rows : Finset ι) (cols : Finset κ)
    (a : ι → κ → ℤ) (u : ι → ℤ) (weight : κ → ℤ) (modulus : ℤ)
    (h : ∀ k ∈ rows, modulus ∣ cols.sum (fun j => a k j * weight j)) :
    modulus ∣ cols.sum (fun j => fullRow rows a u j * weight j) := by
  rw [full_row_evaluation]
  exact Finset.dvd_sum fun k hk => dvd_mul_of_dvd_right (h k hk) (u k)

/-- The same coefficient identity at real normalized monomials, as used
by the SLZ full-coefficient norm bound. -/
theorem full_row_real_evaluation {ι κ : Type} (rows : Finset ι) (cols : Finset κ)
    (a : ι → κ → ℤ) (u : ι → ℤ) (weight : κ → ℝ) :
    cols.sum (fun j => (fullRow rows a u j : ℝ) * weight j) =
      rows.sum (fun k => (u k : ℝ) * cols.sum (fun j => (a k j : ℝ) * weight j)) := by
  simp only [fullRow, Int.cast_sum, Int.cast_mul, Finset.sum_mul]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro k hk
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro j hj
  ring

/-- The exact full-row norm consequence remains valid after lazy reading.
The concrete C++ row representation, integer library operations and SLZ's
derivation of the strict bound remain source refinement obligations. -/
theorem lazy_checked_row_zero {ι κ η : Type} (rows : Finset ι) (cols : Finset κ)
    (a : ι → κ → ℤ) (u : η → ι → ℤ) (weight : κ → ℤ)
    (prepared : η → Bool) (cache : η → κ → ℤ) (index : η) (modulus : ℤ)
    (hinv : Invariant prepared cache (fun i => fullRow rows a (u i)))
    (hdiv : ∀ k ∈ rows, modulus ∣ cols.sum (fun j => a k j * weight j))
    (hsmall : |cols.sum (fun j =>
      readRow prepared cache (fun i => fullRow rows a (u i)) index j * weight j)| < modulus) :
    cols.sum (fun j =>
      readRow prepared cache (fun i => fullRow rows a (u i)) index j * weight j) = 0 := by
  rw [lazy_read_eq_target prepared cache _ hinv index] at hsmall ⊢
  exact CdfProof.small_divisible_integer_zero
    (full_row_divisible rows cols a (u index) weight modulus hdiv) hsmall

#print axioms lazy_read_eq_target
#print axioms prepare_preserves_invariant
#print axioms reset_preserves_invariant
#print axioms full_row_evaluation
#print axioms full_row_divisible
#print axioms full_row_real_evaluation
#print axioms lazy_checked_row_zero

end CdfLazyRows
