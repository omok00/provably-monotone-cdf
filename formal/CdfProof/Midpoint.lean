import CdfProof.Rounding

set_option autoImplicit false

namespace CdfProof

noncomputable section

/-- Two-value nearest rounding with an even tie at zero.
This is a countermodel to inferring successful termination solely from
interval convergence, not a counterexample about the normal CDF. -/
def toyRound (x : ℝ) : ℝ := if x ≤ 1 / 2 then 0 else 1

theorem toyRound_nearest (x : ℝ) : IsNearest ({0, 1} : Set ℝ) x (toyRound x) := by
  by_cases hx : x ≤ 1 / 2
  · simp only [IsNearest, toyRound, if_pos hx]
    constructor
    · simp
    · intro f hf
      simp only [Set.mem_insert_iff, Set.mem_singleton_iff] at hf
      rcases hf with rfl | rfl <;> nlinarith
  · simp only [IsNearest, toyRound, if_neg hx]
    constructor
    · simp
    · intro f hf
      simp only [Set.mem_insert_iff, Set.mem_singleton_iff] at hf
      rcases hf with rfl | rfl <;> nlinarith

def toyRounding : NearestRounding ({0, 1} : Set ℝ) :=
  ⟨toyRound, toyRound_nearest⟩

theorem shrinking_midpoint_bracket_never_accepts {epsilon : ℝ} (he : 0 < epsilon) :
    (1 / 2 - epsilon ≤ (1 / 2 : ℝ)) ∧
      ((1 / 2 : ℝ) ≤ 1 / 2 + epsilon) ∧
      toyRound (1 / 2 - epsilon) = 0 ∧
      toyRound (1 / 2 + epsilon) = 1 ∧
      toyRound (1 / 2 - epsilon) ≠ toyRound (1 / 2 + epsilon) := by
  have hl : (1 / 2 : ℝ) - epsilon ≤ 1 / 2 := by linarith
  have hu : ¬((1 / 2 : ℝ) + epsilon ≤ 1 / 2) := by linarith
  simp only [toyRound, if_pos hl, if_neg hu]
  constructor
  · linarith
  constructor
  · linarith
  norm_num

end
end CdfProof
