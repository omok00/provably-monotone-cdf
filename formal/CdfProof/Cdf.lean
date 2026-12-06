import CdfProof.Rounding
import Mathlib.Probability.CDF

set_option autoImplicit false

namespace CdfProof

/-- For an actual probability measure, monotonicity of its real CDF comes
from mathlib's measure-theoretic definition, not an assumed analytic oracle.
The rounding function still has its explicit nearest-value contract. -/
theorem rounded_probability_cdf_monotone {F : Set ℝ} (R : NearestRounding F)
    (mu : MeasureTheory.Measure ℝ) [MeasureTheory.IsProbabilityMeasure mu] :
    Monotone (fun x : ℝ => R.round (mu.real (Set.Iic x))) := by
  intro x y hxy
  change R.round (mu.real (Set.Iic x)) ≤ R.round (mu.real (Set.Iic y))
  rw [← ProbabilityTheory.cdf_eq_real mu x, ← ProbabilityTheory.cdf_eq_real mu y]
  exact nearest_rounding_monotone R (ProbabilityTheory.monotone_cdf mu hxy)

end CdfProof
