import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

set_option autoImplicit false

namespace CdfProof

/-- A nearest-value specification. The set of representable values is explicit.
This does not specify how a C++ binary64 routine implements ties to even. -/
def IsNearest (F : Set ℝ) (x q : ℝ) : Prop :=
  q ∈ F ∧ ∀ f ∈ F, (x - q) ^ 2 ≤ (x - f) ^ 2

/-- A deterministic rounding function satisfying nearestness.
Nearestness is a visible hypothesis, not a new global axiom. -/
structure NearestRounding (F : Set ℝ) where
  round : ℝ → ℝ
  nearest : ∀ x, IsNearest F x (round x)

/-- Monotonicity is proved from nearestness, rather than assumed. -/
theorem nearest_rounding_monotone {F : Set ℝ} (R : NearestRounding F) :
    Monotone R.round := by
  intro a b hab
  rcases eq_or_lt_of_le hab with heq | hlt
  · subst b
    exact le_rfl
  · by_contra hn
    have hq : R.round b < R.round a := lt_of_not_ge hn
    have ha := (R.nearest a).2 (R.round b) (R.nearest b).1
    have hb := (R.nearest b).2 (R.round a) (R.nearest a).1
    have hp : 0 < (b - a) * (R.round a - R.round b) :=
      mul_pos (sub_pos.mpr hlt) (sub_pos.mpr hq)
    nlinarith

theorem interval_rounding_sound {F : Set ℝ} (R : NearestRounding F)
    {L r U v : ℝ} (hL : L ≤ r) (hU : r ≤ U)
    (hLv : R.round L = v) (hUv : R.round U = v) : R.round r = v := by
  have hlo := nearest_rounding_monotone R hL
  have hup := nearest_rounding_monotone R hU
  rw [hLv] at hlo
  rw [hUv] at hup
  exact le_antisymm hup hlo

/-- Unique nearest value in the strict interior of a rounding cell.
The hypotheses about representable neighbors are explicit. -/
theorem interior_cell_rounds {F : Set ℝ} (R : NearestRounding F)
    {l q u r : ℝ} (hq : q ∈ F)
    (hleft : ∀ f ∈ F, f < q → f ≤ l)
    (hright : ∀ f ∈ F, q < f → u ≤ f)
    (hlo : (l + q) / 2 < r) (hup : r < (q + u) / 2) :
    R.round r = q := by
  have hn := (R.nearest r).2 q hq
  rcases lt_trichotomy (R.round r) q with hlt | heq | hgt
  · have hp := hleft (R.round r) (R.nearest r).1 hlt
    have hd : 0 < (q - R.round r) * (2 * r - q - R.round r) :=
      mul_pos (sub_pos.mpr hlt) (by linarith)
    nlinarith
  · exact heq
  · have hp := hright (R.round r) (R.nearest r).1 hgt
    have hd : 0 < (R.round r - q) * (R.round r + q - 2 * r) :=
      mul_pos (sub_pos.mpr hgt) (by linarith)
    nlinarith

theorem rounded_monotone_function {F : Set ℝ} (R : NearestRounding F)
    {f : ℝ → ℝ} (hf : Monotone f) : Monotone (fun x => R.round (f x)) :=
  (nearest_rounding_monotone R).comp hf

end CdfProof
