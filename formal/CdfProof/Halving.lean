import CdfProof.Rounding

set_option autoImplicit false

namespace CdfProof

/-- The exceptional normal/subnormal boundary: inclusion, not equal cells. -/
theorem boundary_half_interval {r delta eta : ℝ}
    (hl : 2 * delta - eta / 2 ≤ r) (hu : r ≤ 2 * delta + eta) :
    delta - eta / 4 ≤ r / 2 ∧ r / 2 ≤ delta + eta / 2 := by
  constructor <;> linarith

theorem boundary_half_correct {F : Set ℝ} (R : NearestRounding F)
    {r delta eta : ℝ} (heta : 0 < eta) (hq : delta ∈ F)
    (hleft : ∀ f ∈ F, f < delta → f ≤ delta - eta)
    (hright : ∀ f ∈ F, delta < f → delta + eta ≤ f)
    (hupperTie : R.round (delta + eta / 2) = delta)
    (hl : 2 * delta - eta / 2 ≤ r) (hu : r ≤ 2 * delta + eta) :
    R.round (r / 2) = delta := by
  have hlow : R.round (delta - eta / 4) = delta :=
    interior_cell_rounds R hq hleft hright (by linarith) (by linarith)
  have hi := boundary_half_interval hl hu
  exact interval_rounding_sound R hi.1 hi.2 hlow hupperTie

theorem half_even_error_bound {r eta : ℝ} (k : ℕ)
    (herr : |r - 2 * (k : ℝ) * eta| ≤ eta / 2) :
    |r / 2 - (k : ℝ) * eta| ≤ eta / 4 := by
  rw [abs_le] at herr ⊢
  constructor <;> linarith [herr.1, herr.2]

theorem even_subnormal_half_correct {F : Set ℝ} (R : NearestRounding F)
    {r eta : ℝ} (k : ℕ) (heta : 0 < eta) (hq : (k : ℝ) * eta ∈ F)
    (hleft : ∀ f ∈ F, f < (k : ℝ) * eta → f ≤ (k : ℝ) * eta - eta)
    (hright : ∀ f ∈ F, (k : ℝ) * eta < f → (k : ℝ) * eta + eta ≤ f)
    (herr : |r - 2 * (k : ℝ) * eta| ≤ eta / 2) :
    R.round (r / 2) = (k : ℝ) * eta := by
  have he := half_even_error_bound k herr
  rw [abs_le] at he
  exact interior_cell_rounds R hq hleft hright (by linarith [he.1]) (by linarith [he.2])

/-- A concrete arithmetic witness behind the odd-lattice double-rounding
example. Choosing 2*eta at the intermediate tie gives the wrong final value. -/
theorem odd_lattice_double_rounding_witness {eta : ℝ} (heta : 0 < eta) :
    5 * eta / 2 < 11 * eta / 4 ∧ 11 * eta / 4 < 7 * eta / 2 ∧
      eta / 2 < (11 * eta / 4) / 2 ∧ (11 * eta / 4) / 2 < 3 * eta / 2 ∧
      (3 * eta) / 2 = (eta + 2 * eta) / 2 ∧ eta ≠ 2 * eta := by
  constructor
  · linarith
  constructor
  · linarith
  constructor
  · linarith
  constructor
  · linarith
  constructor
  · linarith
  · linarith

end CdfProof
