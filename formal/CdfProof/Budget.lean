import Mathlib.Data.Nat.Basic

set_option autoImplicit false

namespace CdfProof

def nextPrecision (p P : ℕ) : ℕ := min (2 * p) P

theorem next_precision_grows {p P : ℕ} (hp : 0 < p) (hbudget : p < P) :
    p < nextPrecision p P ∧ nextPrecision p P ≤ P := by
  simp only [nextPrecision]
  constructor
  · omega
  · exact Nat.min_le_right _ _

theorem precision_budget_measure_decreases {p P : ℕ}
    (hp : 0 < p) (hbudget : p < P) : P - nextPrecision p P < P - p := by
  have hn := next_precision_grows hp hbudget
  omega

theorem cpp_precision_update_matches {p P : ℕ} :
    (if p > P / 2 then P else p * 2) = nextPrecision p P := by
  simp only [nextPrecision]
  split <;> omega

end CdfProof
