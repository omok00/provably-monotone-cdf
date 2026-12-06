import Mathlib.Data.Real.Basic
import Mathlib.Data.Finset.Card
import Mathlib.Order.Monotone.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

set_option autoImplicit false

/-! # Canonical-threshold (consistent) rounding: abstract model

Outputs form a finite increasing grid `y 0 < y 1 < ... < y N` (the binary64
values of `[0, 1]`).  Between `y k` and `y (k+1)` lies the rounding midpoint
`mid k` with a tolerance `eps k`, `2 eps k ≤ y (k+1) - y k`.

A threshold `s k` for midpoint `k` is any input such that `F` stays below
`mid k + eps k` before `s k` and has reached `mid k - eps k` at `s k`.
The rounded value of an input `x` is `y (count x)`, where `count x` is the
number of midpoints whose threshold is `≤ x`.

Proved here, with no hypothesis on how thresholds or enclosures are computed:
* the output is monotone (for *any* thresholds: `out_mono`);
* with a monotone `F`, an enclosure of `F x` decides whether a midpoint is
  counted unless it meets `(mid - eps, mid + eps)` (`classify_enclosure`);
* the output is faithful and equals the nearest grid value unless
  `|F x - mid j| < eps j` (`out_faithful`, `out_nearest`, `abs_out_sub_le`);
* the search used by the C++ code returns exactly `count x` (`select_unique`);
* bisection with any predicate satisfying the contract below produces
  thresholds (`bisect_spec`, `thresholdsOfBisect`), and the enclosure-based
  canonical predicate satisfies that contract (`decideMid_sound`).

Not proved here: that MPFR enclosures are correct, the binary64 encoding of
the grid, and the C++ code itself.  Those remain explicit obligations. -/

namespace CdfProof.Consistent

/-- Output grid with midpoint tolerances. -/
structure Grid (N : ℕ) where
  y : ℕ → ℝ
  eps : ℕ → ℝ
  step : ∀ k, k < N → y k < y (k + 1)
  eps_le : ∀ k, k < N → 2 * eps k ≤ y (k + 1) - y k

variable {N : ℕ}

/-- The rounding midpoint between `y k` and `y (k+1)`. -/
noncomputable def Grid.mid (g : Grid N) (k : ℕ) : ℝ := (g.y k + g.y (k + 1)) / 2

theorem Grid.y_mono (g : Grid N) {i j : ℕ} (hij : i ≤ j) (hj : j ≤ N) : g.y i ≤ g.y j := by
  induction j, hij using Nat.le_induction with
  | base => exact le_rfl
  | succ n hin ih => exact le_trans (ih (by omega)) (le_of_lt (g.step n (by omega)))

theorem Grid.mid_add_eps_le (g : Grid N) {k : ℕ} (hk : k < N) :
    g.mid k + g.eps k ≤ g.y (k + 1) := by
  have := g.eps_le k hk
  unfold Grid.mid
  linarith

theorem Grid.le_mid_sub_eps (g : Grid N) {k : ℕ} (hk : k < N) :
    g.y k ≤ g.mid k - g.eps k := by
  have := g.eps_le k hk
  unfold Grid.mid
  linarith

/-- `eps = h 2^-R` satisfies the grid condition for every `R ≥ 1`. -/
theorem eps_of_R_le {h : ℝ} (hh : 0 ≤ h) {R : ℕ} (hR : 1 ≤ R) :
    2 * (h / 2 ^ R) ≤ h := by
  have h2 : (2 : ℝ) ≤ 2 ^ R := by
    calc (2 : ℝ) = 2 ^ 1 := by norm_num
      _ ≤ 2 ^ R := pow_le_pow_right₀ (by norm_num) hR
  have hpos : (0 : ℝ) < 2 ^ R := by positivity
  rw [mul_div_assoc', div_le_iff₀ hpos]
  nlinarith

variable {X : Type*} [LinearOrder X]

/-- Threshold contract for every midpoint. -/
structure Thresholds (g : Grid N) (F : X → ℝ) where
  s : ℕ → X
  below : ∀ k, k < N → ∀ t, t < s k → F t < g.mid k + g.eps k
  reach : ∀ k, k < N → g.mid k - g.eps k ≤ F (s k)

/-- Number of midpoints whose threshold has been passed. -/
def count {g : Grid N} {F : X → ℝ} (T : Thresholds g F) (x : X) : ℕ :=
  ((Finset.range N).filter (fun k => T.s k ≤ x)).card

/-- The rounded value. -/
def out (g : Grid N) {F : X → ℝ} (T : Thresholds g F) (x : X) : ℝ := g.y (count T x)

theorem count_mono {g : Grid N} {F : X → ℝ} (T : Thresholds g F) : Monotone (count T) := by
  intro x x' h
  unfold count
  apply Finset.card_le_card
  intro k hk
  simp only [Finset.mem_filter] at hk ⊢
  exact ⟨hk.1, le_trans hk.2 h⟩

theorem count_le {g : Grid N} {F : X → ℝ} (T : Thresholds g F) (x : X) : count T x ≤ N := by
  unfold count
  calc _ ≤ (Finset.range N).card := Finset.card_filter_le _ _
    _ = N := Finset.card_range N

/-- Monotonicity needs nothing about `F` or how thresholds were obtained. -/
theorem out_mono (g : Grid N) {F : X → ℝ} (T : Thresholds g F) : Monotone (out g T) := by
  intro x x' h
  exact g.y_mono (count_mono T h) (count_le T x')

theorem counted_of_high {g : Grid N} {F : X → ℝ} (T : Thresholds g F) {k : ℕ} (hk : k < N)
    {x : X} (hx : g.mid k + g.eps k ≤ F x) : T.s k ≤ x := by
  by_contra h
  push_neg at h
  have := T.below k hk x h
  linarith

theorem not_counted_of_low {g : Grid N} {F : X → ℝ} (hF : Monotone F) (T : Thresholds g F)
    {k : ℕ} (hk : k < N) {x : X} (hx : F x < g.mid k - g.eps k) : ¬ T.s k ≤ x := by
  intro h
  have h1 := hF h
  have h2 := T.reach k hk
  linarith

/-- Classification from any enclosure `l ≤ F x ≤ u`. -/
theorem classify_enclosure {g : Grid N} {F : X → ℝ} (hF : Monotone F) (T : Thresholds g F)
    {k : ℕ} (hk : k < N) {x : X} {l u : ℝ} (hl : l ≤ F x) (hu : F x ≤ u) :
    (g.mid k + g.eps k ≤ l → T.s k ≤ x) ∧ (u < g.mid k - g.eps k → ¬ T.s k ≤ x) :=
  ⟨fun h => counted_of_high T hk (le_trans h hl),
   fun h => not_counted_of_low hF T hk (lt_of_le_of_lt hu h)⟩

section Bracket

set_option linter.unusedSectionVars false

variable {g : Grid N} {F : X → ℝ} (hF : Monotone F) (T : Thresholds g F)
  {x : X} {j : ℕ} (hj : j < N) (hlo : g.y j ≤ F x) (hhi : F x < g.y (j + 1))
include hF hj hlo hhi

theorem counted_below {k : ℕ} (hk : k < j) : T.s k ≤ x :=
  counted_of_high T (by omega)
    (le_trans (g.mid_add_eps_le (by omega)) (le_trans (g.y_mono (by omega) (by omega)) hlo))

theorem not_counted_above {k : ℕ} (hjk : j < k) (hkN : k < N) : ¬ T.s k ≤ x :=
  not_counted_of_low hF T hkN
    (lt_of_lt_of_le hhi (le_trans (g.y_mono (by omega) (by omega)) (g.le_mid_sub_eps hkN)))

/-- Only the midpoint next to `F x` can go either way. -/
theorem count_eq : count T x = if T.s j ≤ x then j + 1 else j := by
  unfold count
  by_cases hsj : T.s j ≤ x
  · rw [if_pos hsj]
    have hset : (Finset.range N).filter (fun k => T.s k ≤ x) = Finset.range (j + 1) := by
      ext k
      simp only [Finset.mem_filter, Finset.mem_range]
      constructor
      · rintro ⟨hkN, hks⟩
        rcases Nat.lt_or_ge k (j + 1) with h | h
        · exact h
        · exact absurd hks (not_counted_above hF T hj hlo hhi (by omega) hkN)
      · intro hk
        refine ⟨by omega, ?_⟩
        rcases Nat.lt_or_ge k j with h | h
        · exact counted_below hF T hj hlo hhi h
        · rw [show k = j by omega]
          exact hsj
    rw [hset, Finset.card_range]
  · rw [if_neg hsj]
    have hset : (Finset.range N).filter (fun k => T.s k ≤ x) = Finset.range j := by
      ext k
      simp only [Finset.mem_filter, Finset.mem_range]
      constructor
      · rintro ⟨hkN, hks⟩
        rcases Nat.lt_or_ge k j with h | h
        · exact h
        · rcases Nat.lt_or_ge j k with h' | h'
          · exact absurd hks (not_counted_above hF T hj hlo hhi h' hkN)
          · rw [show k = j by omega] at hks
            exact absurd hks hsj
      · intro hk
        exact ⟨by omega, counted_below hF T hj hlo hhi hk⟩
    rw [hset, Finset.card_range]

/-- Faithfulness: the output is one of the two grid values around `F x`. -/
theorem out_faithful : out g T x = g.y j ∨ out g T x = g.y (j + 1) := by
  unfold out
  rw [count_eq hF T hj hlo hhi]
  split_ifs
  · exact Or.inr rfl
  · exact Or.inl rfl

theorem out_of_high (h : g.mid j + g.eps j ≤ F x) : out g T x = g.y (j + 1) := by
  unfold out
  rw [count_eq hF T hj hlo hhi, if_pos (counted_of_high T hj h)]

theorem out_of_low (h : F x < g.mid j - g.eps j) : out g T x = g.y j := by
  unfold out
  rw [count_eq hF T hj hlo hhi, if_neg (not_counted_of_low hF T hj h)]

/-- Outside the open tolerance band the output is the nearest grid value
(the midpoint itself is rounded upward). -/
theorem out_nearest (h : g.eps j < |F x - g.mid j|) :
    out g T x = if g.mid j ≤ F x then g.y (j + 1) else g.y j := by
  split_ifs with hm
  · apply out_of_high hF T hj hlo hhi
    rw [abs_of_nonneg (by linarith)] at h
    linarith
  · push_neg at hm
    apply out_of_low hF T hj hlo hhi
    rw [abs_of_neg (by linarith)] at h
    linarith

/-- Error bound: half a spacing plus the tolerance. -/
theorem abs_out_sub_le : |out g T x - F x| ≤ (g.y (j + 1) - g.y j) / 2 + g.eps j := by
  have hstep := g.step j hj
  rcases out_faithful hF T hj hlo hhi with h | h
  · rw [h]
    by_cases hlow : F x < g.mid j + g.eps j
    · unfold Grid.mid at hlow
      rw [abs_of_nonpos (by linarith)]
      linarith
    · push_neg at hlow
      rw [out_of_high hF T hj hlo hhi hlow] at h
      linarith
  · rw [h]
    by_cases hhigh : g.mid j - g.eps j ≤ F x
    · unfold Grid.mid at hhigh
      rw [abs_of_nonneg (by linarith)]
      linarith
    · push_neg at hhigh
      rw [out_of_low hF T hj hlo hhi hhigh] at h
      linarith

/-- The C++ search stops at an index whose lower midpoint is counted and whose
upper midpoint is not.  Exactly one index has that property: `count x`. -/
theorem select_unique {i : ℕ} (hiN : i ≤ N) (hdown : i = 0 ∨ T.s (i - 1) ≤ x)
    (hup : i = N ∨ ¬ T.s i ≤ x) : i = count T x := by
  rw [count_eq hF T hj hlo hhi]
  by_cases hsj : T.s j ≤ x
  · rw [if_pos hsj]
    rcases Nat.lt_or_ge i (j + 1) with h | h
    · exfalso
      rcases hup with h1 | h1
      · omega
      · rcases Nat.lt_or_ge i j with h2 | h2
        · exact h1 (counted_below hF T hj hlo hhi h2)
        · rw [show i = j by omega] at h1
          exact h1 hsj
    · rcases Nat.lt_or_ge (j + 1) i with h' | h'
      · exfalso
        rcases hdown with h1 | h1
        · omega
        · exact not_counted_above hF T hj hlo hhi (by omega) (by omega) h1
      · omega
  · rw [if_neg hsj]
    rcases Nat.lt_or_ge i j with h | h
    · exfalso
      rcases hup with h1 | h1
      · omega
      · exact h1 (counted_below hF T hj hlo hhi h)
    · rcases Nat.lt_or_ge j i with h' | h'
      · exfalso
        rcases hdown with h1 | h1
        · omega
        · rcases Nat.lt_or_ge j (i - 1) with h3 | h3
          · exact not_counted_above hF T hj hlo hhi h3 (by omega) h1
          · rw [show i - 1 = j by omega] at h1
            exact hsj h1
      · omega

end Bracket

/-- At the top of the grid every midpoint is counted. -/
theorem count_top {g : Grid N} {F : X → ℝ} (T : Thresholds g F) {x : X} (hx : g.y N ≤ F x) :
    count T x = N := by
  unfold count
  rw [Finset.filter_true_of_mem, Finset.card_range]
  intro k hk
  rw [Finset.mem_range] at hk
  exact counted_of_high T hk
    (le_trans (g.mid_add_eps_le hk) (le_trans (g.y_mono (by omega) le_rfl) hx))

/-! ## Bisection over ordered input keys -/

/-- Bisection on keys `lo < hi`, as in `ConsistentRounding::threshold`. -/
def bisect (P : ℕ → Bool) (lo hi : ℕ) : ℕ :=
  if lo + 1 < hi then
    if P (lo + (hi - lo) / 2) then bisect P lo (lo + (hi - lo) / 2)
    else bisect P (lo + (hi - lo) / 2) hi
  else hi
termination_by hi - lo
decreasing_by all_goals omega

/-- Bisection returns an adjacent false/true pair inside the bracket.  `P`
need not be monotone. -/
theorem bisect_spec (P : ℕ → Bool) (lo hi : ℕ) (hlt : lo < hi) (hlo : P lo = false)
    (hhi : P hi = true) :
    lo < bisect P lo hi ∧ bisect P lo hi ≤ hi ∧
      P (bisect P lo hi - 1) = false ∧ P (bisect P lo hi) = true := by
  rw [bisect]
  split
  · rename_i h
    split
    · rename_i hm
      have ih := bisect_spec P lo (lo + (hi - lo) / 2) (by omega) hlo hm
      exact ⟨ih.1, by omega, ih.2.2⟩
    · rename_i hm
      have hm' : P (lo + (hi - lo) / 2) = false := by simpa using hm
      have ih := bisect_spec P (lo + (hi - lo) / 2) hi (by omega) hm' hhi
      exact ⟨by omega, ih.2.1, ih.2.2⟩
  · rename_i h
    have h1 : hi = lo + 1 := by omega
    refine ⟨hlt, le_rfl, ?_, hhi⟩
    rw [h1, Nat.add_sub_cancel]
    exact hlo
termination_by hi - lo
decreasing_by all_goals omega

/-- A predicate with the canonical contract yields a threshold by bisection. -/
theorem bisect_threshold (F : ℕ → ℝ) (hF : Monotone F) (P : ℕ → Bool) (mu e : ℝ)
    (htrue : ∀ t, P t = true → mu - e ≤ F t) (hfalse : ∀ t, P t = false → F t < mu + e)
    (lo hi : ℕ) (hlt : lo < hi) (hlo : P lo = false) (hhi : P hi = true) :
    (∀ t, t < bisect P lo hi → F t < mu + e) ∧ mu - e ≤ F (bisect P lo hi) := by
  obtain ⟨h1, -, h3, h4⟩ := bisect_spec P lo hi hlt hlo hhi
  exact ⟨fun t ht => lt_of_le_of_lt (hF (by omega : t ≤ bisect P lo hi - 1)) (hfalse _ h3),
    htrue _ h4⟩

/-- Thresholds for every midpoint from per-midpoint predicates. -/
def thresholdsOfBisect (g : Grid N) (F : ℕ → ℝ) (hF : Monotone F) (P : ℕ → ℕ → Bool)
    (lo hi : ℕ) (hlt : lo < hi) (hlo : ∀ k, P k lo = false) (hhi : ∀ k, P k hi = true)
    (htrue : ∀ k t, P k t = true → g.mid k - g.eps k ≤ F t)
    (hfalse : ∀ k t, P k t = false → F t < g.mid k + g.eps k) : Thresholds g F where
  s k := bisect (P k) lo hi
  below k _ t ht :=
    (bisect_threshold F hF (P k) _ _ (htrue k) (hfalse k) lo hi hlt (hlo k) (hhi k)).1 t ht
  reach k _ :=
    (bisect_threshold F hF (P k) _ _ (htrue k) (hfalse k) lo hi hlt (hlo k) (hhi k)).2

/-! ## The canonical predicate decided from an enclosure -/

/-- Decision from an enclosure `[l, u]`: exact when the enclosure does not
straddle `mu`; by the centre when it straddles with width `≤ e`; otherwise
`none` (refine). -/
noncomputable def decideMid (l u mu e : ℝ) : Option Bool := by
  classical
  exact if mu ≤ l then some true else if u < mu then some false
    else if u - l ≤ e then some (decide (mu ≤ (l + u) / 2)) else none

theorem decideMid_sound {l u v mu e : ℝ} (he : 0 ≤ e) (hl : l ≤ v) (hu : v ≤ u) {b : Bool}
    (h : decideMid l u mu e = some b) :
    (b = true → mu - e ≤ v) ∧ (b = false → v < mu + e) := by
  unfold decideMid at h
  split_ifs at h with h1 h2 h3
  · cases h
    exact ⟨fun _ => by linarith, fun h => absurd h (by decide)⟩
  · cases h
    exact ⟨fun h => absurd h (by decide), fun _ => by linarith⟩
  · cases h
    push_neg at h1 h2
    by_cases hc : mu ≤ (l + u) / 2
    · rw [decide_eq_true hc]
      exact ⟨fun _ => by linarith, fun h => absurd h (by decide)⟩
    · rw [decide_eq_false hc]
      push_neg at hc
      exact ⟨fun h => absurd h (by decide), fun _ => by linarith⟩

/-- Once the enclosure is at most `e` wide the predicate always answers. -/
theorem decideMid_isSome {l u mu e : ℝ} (hw : u - l ≤ e) : (decideMid l u mu e).isSome := by
  unfold decideMid
  split_ifs <;> rfl

end CdfProof.Consistent
