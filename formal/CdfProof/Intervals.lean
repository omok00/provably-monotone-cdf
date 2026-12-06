import CdfProof.Rounding
import CdfProof.Sqrt2

set_option autoImplicit false

namespace CdfProof

noncomputable section

def normalFromErfc (E : ℝ → ℝ) (x : ℝ) : ℝ :=
  E (-x / Real.sqrt 2) / 2

/-- Analytic erfc monotonicity is an explicit hypothesis in this model. -/
theorem normalFromErfc_monotone {E : ℝ → ℝ} (hE : Antitone E) :
    Monotone (normalFromErfc E) := by
  intro x y hxy
  have hz : -y / Real.sqrt 2 ≤ -x / Real.sqrt 2 :=
    div_le_div_of_nonneg_right (neg_le_neg hxy) (le_of_lt sqrt_two_pos)
  exact div_le_div_of_nonneg_right (hE hz) (by norm_num)

theorem negated_bracket {x l u : ℝ}
    (hl : l ≤ x / Real.sqrt 2) (hu : x / Real.sqrt 2 ≤ u) :
    -u ≤ -x / Real.sqrt 2 ∧ -x / Real.sqrt 2 ≤ -l := by
  constructor
  · simpa only [neg_div] using neg_le_neg hu
  · simpa only [neg_div] using neg_le_neg hl

theorem antitone_endpoint_rounding {F : Set ℝ} (R : NearestRounding F)
    {E : ℝ → ℝ} (hE : Antitone E) {zl z zu q : ℝ}
    (hl : zl ≤ z) (hu : z ≤ zu)
    (hleft : R.round (E zu) = q) (hright : R.round (E zl) = q) :
    R.round (E z) = q :=
  interval_rounding_sound R (hE hu) (hE hl) hleft hright

def productLower (s cl cu : ℝ) : ℝ := if 0 ≤ s then s * cl else s * cu
def productUpper (s cl cu : ℝ) : ℝ := if 0 ≤ s then s * cu else s * cl

theorem signed_product_enclosure {s cl c cu : ℝ} (hl : cl ≤ c) (hu : c ≤ cu) :
    productLower s cl cu ≤ s * c ∧ s * c ≤ productUpper s cl cu := by
  by_cases hs : 0 ≤ s
  · simp only [productLower, productUpper, if_pos hs]
    exact ⟨mul_le_mul_of_nonneg_left hl hs, mul_le_mul_of_nonneg_left hu hs⟩
  · simp only [productLower, productUpper, if_neg hs]
    exact ⟨mul_le_mul_of_nonpos_left hu (le_of_lt (lt_of_not_ge hs)),
      mul_le_mul_of_nonpos_left hl (le_of_lt (lt_of_not_ge hs))⟩

/-- Abstract directed operations; these contract fields must be supplied for
real MPFR calls. They are not proved properties of an MPFR binary. -/
structure DirectedOps where
  down : ℝ → ℝ
  up : ℝ → ℝ
  down_le : ∀ y, down y ≤ y
  le_up : ∀ y, y ≤ up y

def lowerInterval (D : DirectedOps) (E : ℝ → ℝ) (zu : ℝ) : ℝ :=
  D.down (D.down (E zu) / 2)
def upperInterval (D : DirectedOps) (E : ℝ → ℝ) (zl : ℝ) : ℝ :=
  D.up (D.up (E zl) / 2)

theorem directed_cdf_enclosure (D : DirectedOps) {E : ℝ → ℝ} (hE : Antitone E)
    {s cl c cu : ℝ} (hcl : cl ≤ c) (hcu : c ≤ cu) :
    lowerInterval D E (D.up (productUpper s cl cu)) ≤ E (s * c) / 2 ∧
    E (s * c) / 2 ≤ upperInterval D E (D.down (productLower s cl cu)) := by
  have hp := signed_product_enclosure (s := s) hcl hcu
  have hzl := le_trans (D.down_le (productLower s cl cu)) hp.1
  have hzu := le_trans hp.2 (D.le_up (productUpper s cl cu))
  constructor
  · exact le_trans (D.down_le _) (div_le_div_of_nonneg_right
      (le_trans (D.down_le _) (hE hzu)) (by norm_num))
  · exact le_trans (div_le_div_of_nonneg_right
      (le_trans (hE hzl) (D.le_up _)) (by norm_num)) (D.le_up _)

theorem mpfr_acceptance_sound {F : Set ℝ} (R : NearestRounding F)
    (D : DirectedOps) {E : ℝ → ℝ} (hE : Antitone E)
    {s cl c cu v : ℝ} (hcl : cl ≤ c) (hcu : c ≤ cu)
    (hL : R.round (lowerInterval D E (D.up (productUpper s cl cu))) = v)
    (hU : R.round (upperInterval D E (D.down (productLower s cl cu))) = v) :
    R.round (E (s * c) / 2) = v := by
  have hi := directed_cdf_enclosure D hE (s := s) hcl hcu
  exact interval_rounding_sound R hi.1 hi.2 hL hU

def normalLower (D : DirectedOps) (E : ℝ → ℝ) (x : ℝ) : ℝ :=
  lowerInterval D E (D.up (productUpper (-x)
    (D.down (1 / Real.sqrt 2)) (D.up (1 / Real.sqrt 2))))

def normalUpper (D : DirectedOps) (E : ℝ → ℝ) (x : ℝ) : ℝ :=
  upperInterval D E (D.down (productLower (-x)
    (D.down (1 / Real.sqrt 2)) (D.up (1 / Real.sqrt 2))))

/-- The implemented interval expression, specialized to the normal formula.
The analytic erfc and actual library contracts remain visible parameters. -/
theorem normal_mpfr_acceptance_sound {F : Set ℝ} (R : NearestRounding F)
    (D : DirectedOps) {E : ℝ → ℝ} (hE : Antitone E) {x v : ℝ}
    (hL : R.round (normalLower D E x) = v)
    (hU : R.round (normalUpper D E x) = v) :
    R.round (normalFromErfc E x) = v := by
  have h := mpfr_acceptance_sound R D hE
    (s := -x) (D.down_le (1 / Real.sqrt 2)) (D.le_up (1 / Real.sqrt 2)) hL hU
  simpa only [normalFromErfc, div_eq_mul_inv, one_mul] using h

/-- Local call contracts avoid claiming that finite-exponent MPFR is a
real-valued directed operator on *every* real input. Only the inequalities
needed for this concrete evaluation are assumed. -/
theorem local_normal_interval_rounding_sound {F : Set ℝ} (R : NearestRounding F)
    {E : ℝ → ℝ} (hE : Antitone E)
    {x cl cu zl zu el eu L U v : ℝ}
    (hcl : cl ≤ 1 / Real.sqrt 2) (hcu : 1 / Real.sqrt 2 ≤ cu)
    (hzl : zl ≤ productLower (-x) cl cu)
    (hzu : productUpper (-x) cl cu ≤ zu)
    (hel : el ≤ E zu) (heu : E zl ≤ eu)
    (hL : L ≤ el / 2) (hU : eu / 2 ≤ U)
    (hRL : R.round L = v) (hRU : R.round U = v) :
    R.round (normalFromErfc E x) = v := by
  have hp := signed_product_enclosure (s := -x) hcl hcu
  have hlz := le_trans hzl hp.1
  have huz := le_trans hp.2 hzu
  have hlow := le_trans hL (div_le_div_of_nonneg_right
    (le_trans hel (hE huz)) (by norm_num : (0 : ℝ) ≤ 2))
  have hupp := le_trans (div_le_div_of_nonneg_right
    (le_trans (hE hlz) heu) (by norm_num : (0 : ℝ) ≤ 2)) hU
  have h := interval_rounding_sound R hlow hupp hRL hRU
  simpa only [normalFromErfc, div_eq_mul_inv, one_mul] using h

theorem successful_normal_values_monotone {F : Set ℝ} (R : NearestRounding F)
    {E : ℝ → ℝ} (hE : Antitone E) {x y vx vy : ℝ} (hxy : x ≤ y)
    (hx : vx = R.round (normalFromErfc E x))
    (hy : vy = R.round (normalFromErfc E y)) : vx ≤ vy := by
  rw [hx, hy]
  exact rounded_monotone_function R (normalFromErfc_monotone hE) hxy

end
end CdfProof
