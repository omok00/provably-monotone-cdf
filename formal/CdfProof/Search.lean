import CdfProof.IntegerBounds

set_option autoImplicit false

namespace CdfProof

/-- Pure natural-number model of the fallback search. Lean checks termination
from hi-lo. The Boolean comparator is supplied explicitly. -/
def bracketSearch (test : ℕ → Bool) (lo hi : ℕ) : ℕ × ℕ :=
  if hgap : 1 < hi - lo then
    if test (lo + (hi - lo) / 2) then
      bracketSearch test (lo + (hi - lo) / 2) hi
    else
      bracketSearch test lo (lo + (hi - lo) / 2)
  else (lo, hi)
termination_by hi - lo
decreasing_by
  · exact bisect_right_measure hgap
  · exact bisect_left_measure hgap

/-- Search preserves the real bracket and returns adjacent indices.
It does not assume that the C++ comparator satisfies htest: that separate
refinement obligation is visible as a parameter of the theorem. -/
theorem bracketSearch_correct (test : ℕ → Bool) (value : ℕ → ℝ) (t : ℝ)
    (htest : ∀ k, test k = true ↔ value k < t)
    (hnoTie : ∀ k, value k ≠ t)
    (lo hi : ℕ) (hindex : lo < hi) (hl : value lo < t) (hu : t < value hi) :
    let result := bracketSearch test lo hi
    lo ≤ result.1 ∧ result.2 ≤ hi ∧ result.2 = result.1 + 1 ∧
      value result.1 < t ∧ t < value result.2 := by
  rw [bracketSearch]
  split
  · rename_i hgap
    have hm := bisect_middle_interior hgap
    split
    · rename_i htrue
      have rec := bracketSearch_correct test value t htest hnoTie
        (lo + (hi - lo) / 2) hi hm.2 ((htest _).mp htrue) hu
      exact ⟨Nat.le_trans (Nat.le_of_lt hm.1) rec.1,
        rec.2.1, rec.2.2.1, rec.2.2.2⟩
    · rename_i hfalse
      have hnotlt : ¬value (lo + (hi - lo) / 2) < t :=
        fun hlt => hfalse ((htest _).mpr hlt)
      have hmid : t < value (lo + (hi - lo) / 2) :=
        lt_of_le_of_ne (le_of_not_gt hnotlt) (Ne.symm (hnoTie _))
      have rec := bracketSearch_correct test value t htest hnoTie
        lo (lo + (hi - lo) / 2) hm.1 hl hmid
      exact ⟨rec.1, Nat.le_trans rec.2.1 (Nat.le_of_lt hm.2),
        rec.2.2.1, rec.2.2.2⟩
  · rename_i hgap
    exact ⟨le_rfl, le_rfl, by omega, hl, hu⟩
termination_by hi - lo
decreasing_by
  all_goals omega

end CdfProof
