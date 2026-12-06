import Mathlib.Data.Complex.Exponential
import Mathlib.Data.Real.Sqrt
import Mathlib.Order.Bounds.Basic
import Mathlib.Tactic.Linarith

/-!
# A variance calculus for floating-point monotonicity

This file proves soundness of a small type system ("variance calculus") that
certifies that a straight-line floating-point program in one input `x` is
nondecreasing or nonincreasing in `x`.

## The model, and what it does *not* cover

* Values are **real numbers**.
* Rounding is an **abstract function** `rnd : ℝ → ℝ` about which we assume only
  `Monotone rnd`.  This is the only property of rounding that the monotonicity
  arguments use.  That a nearest-value rounding of the reals is monotone is
  proved separately in this project (`CdfProof.nearest_rounding_monotone` in
  `CdfProof/Rounding.lean`); it is a hypothesis here, not a claim about any
  hardware.  Some instance theorems additionally assume `rnd 0 = 0` and
  `rnd 1 = 1` (0 and 1 are representable).
* A library kernel such as `exp`, `expm1`, `log1p`, `erfc` is modelled as
  `rnd (f t)` for a real function `f`, i.e. as a *correctly rounded* kernel.
  A kernel that is not correctly rounded is covered only if its input-output
  map can be written as `rnd ∘ f` with `f` monotone (or antitone) where needed.
* **Outside the model:** infinities, NaN, signed zeros, overflow/underflow
  flags, the binary64 format, ties-to-even, and any correspondence with C++
  source code or with a compiler.  Division by zero follows the mathlib
  convention `a / 0 = 0`, which is *not* IEEE behaviour; the `div` typing rule
  therefore demands a strict sign for the computed denominator.
* The sign side conditions of the typing rules are semantic facts about the
  *computed* (rounded) sub-expression values on the domain `S`.  This file does
  not decide them; `endpoint_range_of_monotoneOn` and
  `endpoint_range_of_antitoneOn` justify reading them off from two endpoint
  evaluations of a sub-expression that is already known to be monotone.

So the theorems here are statements about a real-number model with an abstract
monotone rounding.  They are not a verification of binary64 arithmetic or of any
implementation.

## Contents

* `Var`, `Expr`, `eval`, `Contrib`, `HasVar` : the calculus (deep embedding).
* `HasVar.sem`, `soundness`, `HasVar.monotoneOn`, `HasVar.antitoneOn`,
  `HasVar.eqOn` : soundness.
* `endpoint_range_of_monotoneOn`, `endpoint_range_of_antitoneOn`,
  `HasVar.endpoint_bounds`, `HasVar.nonneg_of_endpoints` (and `pos`, `nonpos`,
  `neg` variants) : endpoint range lemmas.
* `piecewise_monotoneOn`, `junction_of_single_comparison`,
  `piecewise_monotoneOn_of_single_comparison` : piecewise junction.
* Instances: exponential, logistic, Gumbel, Rayleigh, Student-t (2 d.o.f.).
-/

set_option autoImplicit false

namespace CdfVariance

/-! ## Variances -/

/-- Variance of a computed value as a function of the input:
`up` = nondecreasing, `down` = nonincreasing, `const` = constant. -/
inductive Var where
  | up
  | down
  | const

namespace Var

/-- Swap `up` and `down`; `const` is fixed. -/
def flip : Var → Var
  | .up => .down
  | .down => .up
  | .const => .const

/-- `v.Rel a b` compares the values `a`, `b` taken at two inputs `x ≤ y`. -/
def Rel : Var → ℝ → ℝ → Prop
  | .up, a, b => a ≤ b
  | .down, a, b => b ≤ a
  | .const, a, b => a = b

theorem flip_flip (v : Var) : v.flip.flip = v := by
  cases v <;> rfl

theorem Rel.refl (v : Var) (a : ℝ) : v.Rel a a := by
  cases v
  · exact le_refl a
  · exact le_refl a
  · exact Eq.refl a

theorem Rel.trans {v : Var} {a b c : ℝ} (h1 : v.Rel a b) (h2 : v.Rel b c) : v.Rel a c := by
  cases v
  · exact le_trans (show a ≤ b from h1) (show b ≤ c from h2)
  · exact le_trans (show c ≤ b from h2) (show b ≤ a from h1)
  · exact Eq.trans (show a = b from h1) (show b = c from h2)

/-- Subsumption: equal values are related by every variance. -/
theorem Rel.of_const {v : Var} {a b : ℝ} (h : Var.const.Rel a b) : v.Rel a b := by
  have h' : a = b := h
  subst h'
  exact Rel.refl v a

theorem Rel.neg {v : Var} {a b : ℝ} (h : v.Rel a b) : v.flip.Rel (-a) (-b) := by
  cases v
  · exact neg_le_neg (show a ≤ b from h)
  · exact neg_le_neg (show b ≤ a from h)
  · exact congrArg (fun t : ℝ => -t) (show a = b from h)

theorem Rel.add {v : Var} {a b c d : ℝ} (h1 : v.Rel a b) (h2 : v.Rel c d) :
    v.Rel (a + c) (b + d) := by
  cases v
  · exact add_le_add (show a ≤ b from h1) (show c ≤ d from h2)
  · exact add_le_add (show b ≤ a from h1) (show d ≤ c from h2)
  · exact congrArg₂ (fun s t : ℝ => s + t) (show a = b from h1) (show c = d from h2)

theorem Rel.emin {v : Var} {a b c d : ℝ} (h1 : v.Rel a b) (h2 : v.Rel c d) :
    v.Rel (min a c) (min b d) := by
  cases v
  · exact min_le_min (show a ≤ b from h1) (show c ≤ d from h2)
  · exact min_le_min (show b ≤ a from h1) (show d ≤ c from h2)
  · exact congrArg₂ (fun s t : ℝ => min s t) (show a = b from h1) (show c = d from h2)

theorem Rel.emax {v : Var} {a b c d : ℝ} (h1 : v.Rel a b) (h2 : v.Rel c d) :
    v.Rel (max a c) (max b d) := by
  cases v
  · exact max_le_max (show a ≤ b from h1) (show c ≤ d from h2)
  · exact max_le_max (show b ≤ a from h1) (show d ≤ c from h2)
  · exact congrArg₂ (fun s t : ℝ => max s t) (show a = b from h1) (show c = d from h2)

/-- A function monotone on `T` preserves the relation between two points of `T`. -/
theorem Rel.map_monotoneOn {v : Var} {φ : ℝ → ℝ} {T : Set ℝ} (hφ : MonotoneOn φ T)
    {a b : ℝ} (ha : a ∈ T) (hb : b ∈ T) (h : v.Rel a b) : v.Rel (φ a) (φ b) := by
  cases v
  · exact hφ ha hb (show a ≤ b from h)
  · exact hφ hb ha (show b ≤ a from h)
  · exact congrArg φ (show a = b from h)

/-- A function antitone on `T` flips the relation between two points of `T`. -/
theorem Rel.map_antitoneOn {v : Var} {φ : ℝ → ℝ} {T : Set ℝ} (hφ : AntitoneOn φ T)
    {a b : ℝ} (ha : a ∈ T) (hb : b ∈ T) (h : v.Rel a b) : v.flip.Rel (φ a) (φ b) := by
  cases v
  · exact hφ ha hb (show a ≤ b from h)
  · exact hφ hb ha (show b ≤ a from h)
  · exact congrArg φ (show a = b from h)

/-- A monotone rounding preserves every variance. -/
theorem Rel.round {v : Var} {rnd : ℝ → ℝ} (hr : Monotone rnd) {a b : ℝ} (h : v.Rel a b) :
    v.Rel (rnd a) (rnd b) :=
  Rel.map_monotoneOn (T := Set.univ) (hr.monotoneOn _) (Set.mem_univ a) (Set.mem_univ b) h

theorem Rel.mul_nonneg {v : Var} {a b c : ℝ} (hc : 0 ≤ c) (h : v.Rel a b) :
    v.Rel (a * c) (b * c) := by
  cases v
  · exact mul_le_mul_of_nonneg_right (show a ≤ b from h) hc
  · exact mul_le_mul_of_nonneg_right (show b ≤ a from h) hc
  · exact congrArg (fun t : ℝ => t * c) (show a = b from h)

theorem Rel.mul_nonpos {v : Var} {a b c : ℝ} (hc : c ≤ 0) (h : v.Rel a b) :
    v.flip.Rel (a * c) (b * c) := by
  cases v
  · exact mul_le_mul_of_nonpos_right (show a ≤ b from h) hc
  · exact mul_le_mul_of_nonpos_right (show b ≤ a from h) hc
  · exact congrArg (fun t : ℝ => t * c) (show a = b from h)

theorem Rel.inv_of_pos {v : Var} {a b : ℝ} (ha : 0 < a) (hb : 0 < b) (h : v.Rel a b) :
    v.flip.Rel a⁻¹ b⁻¹ := by
  cases v
  · exact inv_anti₀ ha (show a ≤ b from h)
  · exact inv_anti₀ hb (show b ≤ a from h)
  · exact congrArg (fun t : ℝ => t⁻¹) (show a = b from h)

theorem Rel.inv_of_neg {v : Var} {a b : ℝ} (ha : a < 0) (hb : b < 0) (h : v.Rel a b) :
    v.flip.Rel a⁻¹ b⁻¹ := by
  cases v
  · exact (inv_le_inv_of_neg hb ha).mpr (show a ≤ b from h)
  · exact (inv_le_inv_of_neg ha hb).mpr (show b ≤ a from h)
  · exact congrArg (fun t : ℝ => t⁻¹) (show a = b from h)

end Var

open Var

/-! ## Semantic variance of a real function on a set -/

/-- `Sem S v f`: the real function `f` has variance `v` on `S`. -/
def Sem (S : Set ℝ) (v : Var) (f : ℝ → ℝ) : Prop :=
  ∀ x ∈ S, ∀ y ∈ S, x ≤ y → v.Rel (f x) (f y)

theorem sem_up_iff {S : Set ℝ} {f : ℝ → ℝ} : Sem S .up f ↔ MonotoneOn f S :=
  ⟨fun h _ hx _ hy hxy => h _ hx _ hy hxy, fun h _ hx _ hy hxy => h hx hy hxy⟩

theorem sem_down_iff {S : Set ℝ} {f : ℝ → ℝ} : Sem S .down f ↔ AntitoneOn f S :=
  ⟨fun h _ hx _ hy hxy => h _ hx _ hy hxy, fun h _ hx _ hy hxy => h hx hy hxy⟩

theorem sem_const_iff {S : Set ℝ} {f : ℝ → ℝ} :
    Sem S .const f ↔ ∀ x ∈ S, ∀ y ∈ S, f x = f y := by
  constructor
  · intro h x hx y hy
    rcases le_total x y with hxy | hyx
    · exact h x hx y hy hxy
    · exact (show f y = f x from h y hy x hx hyx).symm
  · intro h x hx y hy _
    exact h x hx y hy

/-- `Contrib S va g v`: a factor of variance `va`, multiplied by the function
`g` on `S`, is compatible with a product of variance `v`.

* a constant factor is compatible with everything and needs no sign of `g`;
* if `g ≥ 0` on `S` the factor contributes its own variance;
* if `g ≤ 0` on `S` the factor contributes the flipped variance. -/
inductive Contrib (S : Set ℝ) : Var → (ℝ → ℝ) → Var → Prop
  | const (g : ℝ → ℝ) (v : Var) : Contrib S .const g v
  | nonneg {va : Var} {g : ℝ → ℝ} : (∀ x ∈ S, 0 ≤ g x) → Contrib S va g va
  | nonpos {va : Var} {g : ℝ → ℝ} : (∀ x ∈ S, g x ≤ 0) → Contrib S va g va.flip

/-- Multiplying both sides by the value of `g` at one point of `S`. -/
theorem Contrib.scale {S : Set ℝ} {va v : Var} {g : ℝ → ℝ} (c : Contrib S va g v)
    {w : ℝ} (hw : w ∈ S) {a b : ℝ} (h : va.Rel a b) : v.Rel (a * g w) (b * g w) := by
  cases c with
  | const =>
      have h' : a = b := h
      subst h'
      exact Rel.refl _ _
  | nonneg hg => exact Rel.mul_nonneg (hg w hw) h
  | nonpos hg => exact Rel.mul_nonpos (hg w hw) h

/-- The sign of `g⁻¹` is the sign of `g`. -/
theorem Contrib.inv {S : Set ℝ} {va v : Var} {g : ℝ → ℝ} (c : Contrib S va g v) :
    Contrib S va (fun x => (g x)⁻¹) v := by
  cases c with
  | const => exact Contrib.const _ _
  | nonneg hg => exact Contrib.nonneg (fun x hx => inv_nonneg.mpr (hg x hx))
  | nonpos hg => exact Contrib.nonpos (fun x hx => inv_nonpos.mpr (hg x hx))

section SemLemmas

variable {S : Set ℝ} {v va vb : Var} {f g : ℝ → ℝ}

theorem Sem.id : Sem S .up (fun x => x) :=
  fun _ _ _ _ hxy => hxy

theorem Sem.const (c : ℝ) : Sem S .const (fun _ => c) :=
  fun _ _ _ _ _ => rfl

theorem Sem.of_const (h : Sem S .const f) (v : Var) : Sem S v f :=
  fun x hx y hy hxy => Rel.of_const (h x hx y hy hxy)

theorem Sem.neg (h : Sem S v f) : Sem S v.flip (fun x => -(f x)) :=
  fun x hx y hy hxy => (h x hx y hy hxy).neg

theorem Sem.add (hf : Sem S v f) (hg : Sem S v g) : Sem S v (fun x => f x + g x) :=
  fun x hx y hy hxy => (hf x hx y hy hxy).add (hg x hx y hy hxy)

theorem Sem.emin (hf : Sem S v f) (hg : Sem S v g) : Sem S v (fun x => min (f x) (g x)) :=
  fun x hx y hy hxy => (hf x hx y hy hxy).emin (hg x hx y hy hxy)

theorem Sem.emax (hf : Sem S v f) (hg : Sem S v g) : Sem S v (fun x => max (f x) (g x)) :=
  fun x hx y hy hxy => (hf x hx y hy hxy).emax (hg x hx y hy hxy)

theorem Sem.round {rnd : ℝ → ℝ} (hr : Monotone rnd) (h : Sem S v f) :
    Sem S v (fun x => rnd (f x)) :=
  fun x hx y hy hxy => (h x hx y hy hxy).round hr

theorem Sem.comp_monotoneOn {φ : ℝ → ℝ} {T : Set ℝ} (h : Sem S v f)
    (hφ : MonotoneOn φ T) (hT : ∀ x ∈ S, f x ∈ T) : Sem S v (fun x => φ (f x)) :=
  fun x hx y hy hxy => (h x hx y hy hxy).map_monotoneOn hφ (hT x hx) (hT y hy)

theorem Sem.comp_antitoneOn {φ : ℝ → ℝ} {T : Set ℝ} (h : Sem S v f)
    (hφ : AntitoneOn φ T) (hT : ∀ x ∈ S, f x ∈ T) : Sem S v.flip (fun x => φ (f x)) :=
  fun x hx y hy hxy => (h x hx y hy hxy).map_antitoneOn hφ (hT x hx) (hT y hy)

/-- Exact product.  For `x ≤ y` the step `f x * g x → f y * g x` is justified by
the contribution of `f` (scaled by `g x`), and `f y * g x → f y * g y` by the
contribution of `g` (scaled by `f y`). -/
theorem Sem.mul (hf : Sem S va f) (hg : Sem S vb g)
    (ca : Contrib S va g v) (cb : Contrib S vb f v) : Sem S v (fun x => f x * g x) := by
  intro x hx y hy hxy
  have step1 : v.Rel (f x * g x) (f y * g x) := ca.scale hx (hf x hx y hy hxy)
  have step2 : v.Rel (g x * f y) (g y * f y) := cb.scale hy (hg x hx y hy hxy)
  rw [mul_comm (g x) (f y), mul_comm (g y) (f y)] at step2
  exact step1.trans step2

/-- Exact reciprocal of a function of constant strict sign. -/
theorem Sem.inv (hg : Sem S v g)
    (hs : (∀ x ∈ S, 0 < g x) ∨ (∀ x ∈ S, g x < 0)) : Sem S v.flip (fun x => (g x)⁻¹) := by
  intro x hx y hy hxy
  rcases hs with hpos | hneg
  · exact (hg x hx y hy hxy).inv_of_pos (hpos x hx) (hpos y hy)
  · exact (hg x hx y hy hxy).inv_of_neg (hneg x hx) (hneg y hy)

/-- Exact quotient, as the product of the numerator with the reciprocal. -/
theorem Sem.div (hf : Sem S va f) (hg : Sem S vb g)
    (hs : (∀ x ∈ S, 0 < g x) ∨ (∀ x ∈ S, g x < 0))
    (ca : Contrib S va g v) (cb : Contrib S vb.flip f v) : Sem S v (fun x => f x / g x) := by
  have h := Sem.mul hf (hg.inv hs) ca.inv cb
  intro x hx y hy hxy
  show v.Rel (f x / g x) (f y / g y)
  rw [div_eq_mul_inv, div_eq_mul_inv]
  exact h x hx y hy hxy

end SemLemmas

/-! ## Syntax and evaluation -/

/-- Floating-point expressions in one input.  `add`, `mul`, `div`, `fma`, `app`
round their result once; `neg`, `emin`, `emax` are exact. -/
inductive Expr where
  /-- the input `x` -/
  | var : Expr
  /-- a literal -/
  | const (c : ℝ) : Expr
  /-- exact negation -/
  | neg (e : Expr) : Expr
  /-- `rnd (a + b)` -/
  | add (a b : Expr) : Expr
  /-- `rnd (a * b)` -/
  | mul (a b : Expr) : Expr
  /-- `rnd (a / b)` -/
  | div (a b : Expr) : Expr
  /-- `rnd (a * b + c)` -/
  | fma (a b c : Expr) : Expr
  /-- `rnd (f e)`: a correctly rounded kernel for the real function `f` -/
  | app (f : ℝ → ℝ) (e : Expr) : Expr
  /-- exact minimum -/
  | emin (a b : Expr) : Expr
  /-- exact maximum -/
  | emax (a b : Expr) : Expr

/-- Value computed by an expression at input `x`, for the rounding `rnd`. -/
noncomputable def eval (rnd : ℝ → ℝ) : Expr → ℝ → ℝ
  | .var, x => x
  | .const c, _ => c
  | .neg e, x => -(eval rnd e x)
  | .add a b, x => rnd (eval rnd a x + eval rnd b x)
  | .mul a b, x => rnd (eval rnd a x * eval rnd b x)
  | .div a b, x => rnd (eval rnd a x / eval rnd b x)
  | .fma a b c, x => rnd (eval rnd a x * eval rnd b x + eval rnd c x)
  | .app f e, x => rnd (f (eval rnd e x))
  | .emin a b, x => min (eval rnd a x) (eval rnd b x)
  | .emax a b, x => max (eval rnd a x) (eval rnd b x)

/-! ## The typing relation -/

/-- `HasVar rnd S e v`: the variance calculus derives variance `v` for `e` on
the domain `S`.  Sign side conditions refer to the *computed* values
`eval rnd _` of sub-expressions on `S`. -/
inductive HasVar (rnd : ℝ → ℝ) (S : Set ℝ) : Expr → Var → Prop
  /-- the input is nondecreasing in itself -/
  | var : HasVar rnd S .var .up
  /-- a literal is constant -/
  | const (c : ℝ) : HasVar rnd S (.const c) .const
  /-- subsumption: constant is nondecreasing -/
  | sub_up {e : Expr} : HasVar rnd S e .const → HasVar rnd S e .up
  /-- subsumption: constant is nonincreasing -/
  | sub_down {e : Expr} : HasVar rnd S e .const → HasVar rnd S e .down
  /-- negation flips -/
  | neg {e : Expr} {v : Var} : HasVar rnd S e v → HasVar rnd S (.neg e) v.flip
  /-- rounded sum of two operands of the same variance -/
  | add {a b : Expr} {v : Var} :
      HasVar rnd S a v → HasVar rnd S b v → HasVar rnd S (.add a b) v
  /-- rounded product: each factor contributes according to the sign of the other -/
  | mul {a b : Expr} {va vb v : Var} :
      HasVar rnd S a va → HasVar rnd S b vb →
      Contrib S va (eval rnd b) v → Contrib S vb (eval rnd a) v →
      HasVar rnd S (.mul a b) v
  /-- rounded quotient: the denominator has a strict constant sign on `S`; the
  numerator contributes according to that sign, and the denominator contributes
  its flipped variance according to the sign of the numerator -/
  | div {a b : Expr} {va vb v : Var} :
      HasVar rnd S a va → HasVar rnd S b vb →
      ((∀ x ∈ S, 0 < eval rnd b x) ∨ (∀ x ∈ S, eval rnd b x < 0)) →
      Contrib S va (eval rnd b) v → Contrib S vb.flip (eval rnd a) v →
      HasVar rnd S (.div a b) v
  /-- fused multiply-add: an exact product added to `c`, rounded once -/
  | fma {a b c : Expr} {va vb v : Var} :
      HasVar rnd S a va → HasVar rnd S b vb → HasVar rnd S c v →
      Contrib S va (eval rnd b) v → Contrib S vb (eval rnd a) v →
      HasVar rnd S (.fma a b c) v
  /-- a kernel monotone on a set `T` containing all computed arguments -/
  | app_monoOn {f : ℝ → ℝ} {T : Set ℝ} {e : Expr} {v : Var} :
      MonotoneOn f T → (∀ x ∈ S, eval rnd e x ∈ T) →
      HasVar rnd S e v → HasVar rnd S (.app f e) v
  /-- a kernel antitone on a set `T` containing all computed arguments -/
  | app_antiOn {f : ℝ → ℝ} {T : Set ℝ} {e : Expr} {v : Var} :
      AntitoneOn f T → (∀ x ∈ S, eval rnd e x ∈ T) →
      HasVar rnd S e v → HasVar rnd S (.app f e) v.flip
  /-- exact minimum of two operands of the same variance -/
  | emin {a b : Expr} {v : Var} :
      HasVar rnd S a v → HasVar rnd S b v → HasVar rnd S (.emin a b) v
  /-- exact maximum of two operands of the same variance -/
  | emax {a b : Expr} {v : Var} :
      HasVar rnd S a v → HasVar rnd S b v → HasVar rnd S (.emax a b) v

section Calculus

variable {rnd : ℝ → ℝ} {S : Set ℝ}

/-! ### Derived rules -/

/-- A globally monotone kernel preserves variance. -/
theorem HasVar.app_mono {f : ℝ → ℝ} {e : Expr} {v : Var} (hf : Monotone f)
    (h : HasVar rnd S e v) : HasVar rnd S (.app f e) v :=
  HasVar.app_monoOn (T := Set.univ) (hf.monotoneOn _) (fun _ _ => Set.mem_univ _) h

/-- A globally antitone kernel flips variance. -/
theorem HasVar.app_anti {f : ℝ → ℝ} {e : Expr} {v : Var} (hf : Antitone f)
    (h : HasVar rnd S e v) : HasVar rnd S (.app f e) v.flip :=
  HasVar.app_antiOn (T := Set.univ) (hf.antitoneOn _) (fun _ _ => Set.mem_univ _) h

/-- Multiplying by a nonnegative literal on the left preserves variance. -/
theorem HasVar.const_mul_nonneg {c : ℝ} {e : Expr} {v : Var} (hc : 0 ≤ c)
    (h : HasVar rnd S e v) : HasVar rnd S (.mul (.const c) e) v :=
  HasVar.mul (HasVar.const c) h (Contrib.const _ _) (Contrib.nonneg (fun _ _ => hc))

/-- Multiplying by a nonnegative literal on the right preserves variance. -/
theorem HasVar.mul_const_nonneg {c : ℝ} {e : Expr} {v : Var} (hc : 0 ≤ c)
    (h : HasVar rnd S e v) : HasVar rnd S (.mul e (.const c)) v :=
  HasVar.mul h (HasVar.const c) (Contrib.nonneg (fun _ _ => hc)) (Contrib.const _ _)

/-- A nonnegative literal divided by a strictly positive expression flips variance. -/
theorem HasVar.const_div_pos {c : ℝ} {e : Expr} {v : Var} (hc : 0 ≤ c)
    (h : HasVar rnd S e v) (hpos : ∀ x ∈ S, 0 < eval rnd e x) :
    HasVar rnd S (.div (.const c) e) v.flip :=
  HasVar.div (HasVar.const c) h (Or.inl hpos) (Contrib.const _ _)
    (Contrib.nonneg (fun _ _ => hc))

/-! ### Soundness -/

/-- **Soundness**, uniform in the variance: a derivable judgement holds
semantically for every monotone rounding.  Proved by induction on the
derivation; the three variances are handled together through `Sem`. -/
theorem HasVar.sem (hr : Monotone rnd) {e : Expr} {v : Var} (h : HasVar rnd S e v) :
    Sem S v (eval rnd e) := by
  induction h with
  | var => exact Sem.id
  | const c => exact Sem.const c
  | sub_up _ ih => exact ih.of_const _
  | sub_down _ ih => exact ih.of_const _
  | neg _ ih => exact ih.neg
  | add _ _ iha ihb => exact Sem.round (rnd := rnd) hr (iha.add ihb)
  | mul _ _ ca cb iha ihb => exact Sem.round (rnd := rnd) hr (iha.mul ihb ca cb)
  | div _ _ hs ca cb iha ihb => exact Sem.round (rnd := rnd) hr (iha.div ihb hs ca cb)
  | fma _ _ _ ca cb iha ihb ihc =>
      exact Sem.round (rnd := rnd) hr ((iha.mul ihb ca cb).add ihc)
  | app_monoOn hf hT _ ih => exact Sem.round (rnd := rnd) hr (ih.comp_monotoneOn hf hT)
  | app_antiOn hf hT _ ih => exact Sem.round (rnd := rnd) hr (ih.comp_antitoneOn hf hT)
  | emin _ _ iha ihb => exact iha.emin ihb
  | emax _ _ iha ihb => exact iha.emax ihb

/-- **Soundness theorem** in the three classical forms. -/
theorem soundness (hr : Monotone rnd) (e : Expr) :
    (HasVar rnd S e .up → MonotoneOn (eval rnd e) S) ∧
    (HasVar rnd S e .down → AntitoneOn (eval rnd e) S) ∧
    (HasVar rnd S e .const → ∀ x ∈ S, ∀ y ∈ S, eval rnd e x = eval rnd e y) :=
  ⟨fun h => sem_up_iff.mp (h.sem hr), fun h => sem_down_iff.mp (h.sem hr),
    fun h => sem_const_iff.mp (h.sem hr)⟩

/-- An `up` expression computes a nondecreasing function on `S`. -/
theorem HasVar.monotoneOn (hr : Monotone rnd) {e : Expr} (h : HasVar rnd S e .up) :
    MonotoneOn (eval rnd e) S :=
  (soundness hr e).1 h

/-- A `down` expression computes a nonincreasing function on `S`. -/
theorem HasVar.antitoneOn (hr : Monotone rnd) {e : Expr} (h : HasVar rnd S e .down) :
    AntitoneOn (eval rnd e) S :=
  (soundness hr e).2.1 h

/-- A `const` expression computes a constant function on `S`. -/
theorem HasVar.eqOn (hr : Monotone rnd) {e : Expr} (h : HasVar rnd S e .const) :
    ∀ x ∈ S, ∀ y ∈ S, eval rnd e x = eval rnd e y :=
  (soundness hr e).2.2 h

end Calculus

/-! ## Endpoint range lemmas

These justify discharging a sign side condition on `S ∩ [lo, hi]` from the two
concrete evaluations `f lo` and `f hi`. -/

/-- On `[lo, hi]` a function monotone on `S` takes values in `[f lo, f hi]`. -/
theorem endpoint_range_of_monotoneOn {f : ℝ → ℝ} {S : Set ℝ} {lo hi x : ℝ}
    (hf : MonotoneOn f S) (hlo : lo ∈ S) (hhi : hi ∈ S) (hx : x ∈ S)
    (h1 : lo ≤ x) (h2 : x ≤ hi) : f lo ≤ f x ∧ f x ≤ f hi :=
  ⟨hf hlo hx h1, hf hx hhi h2⟩

/-- On `[lo, hi]` a function antitone on `S` takes values in `[f hi, f lo]`. -/
theorem endpoint_range_of_antitoneOn {f : ℝ → ℝ} {S : Set ℝ} {lo hi x : ℝ}
    (hf : AntitoneOn f S) (hlo : lo ∈ S) (hhi : hi ∈ S) (hx : x ∈ S)
    (h1 : lo ≤ x) (h2 : x ≤ hi) : f hi ≤ f x ∧ f x ≤ f lo :=
  ⟨hf hx hhi h2, hf hlo hx h1⟩

/-- Endpoint bounds, uniform in the variance: on `[lo, hi]` the computed value
of a typed expression lies between its two endpoint evaluations. -/
theorem HasVar.endpoint_bounds {rnd : ℝ → ℝ} {S : Set ℝ} (hr : Monotone rnd) {e : Expr}
    {v : Var} (h : HasVar rnd S e v) {lo hi x : ℝ} (hlo : lo ∈ S) (hhi : hi ∈ S)
    (hx : x ∈ S) (h1 : lo ≤ x) (h2 : x ≤ hi) :
    min (eval rnd e lo) (eval rnd e hi) ≤ eval rnd e x ∧
      eval rnd e x ≤ max (eval rnd e lo) (eval rnd e hi) := by
  have hs := h.sem hr
  have a := hs lo hlo x hx h1
  have b := hs x hx hi hhi h2
  cases v
  · exact ⟨le_trans (min_le_left _ _) (show eval rnd e lo ≤ eval rnd e x from a),
      le_trans (show eval rnd e x ≤ eval rnd e hi from b) (le_max_right _ _)⟩
  · exact ⟨le_trans (min_le_right _ _) (show eval rnd e hi ≤ eval rnd e x from b),
      le_trans (show eval rnd e x ≤ eval rnd e lo from a) (le_max_left _ _)⟩
  · exact ⟨le_trans (min_le_left _ _) (le_of_eq (show eval rnd e lo = eval rnd e x from a)),
      le_trans (le_of_eq (show eval rnd e x = eval rnd e hi from b)) (le_max_right _ _)⟩

section SignFromEndpoints

variable {rnd : ℝ → ℝ} {S : Set ℝ} {e : Expr} {v : Var} {lo hi : ℝ}

/-- A `0 ≤ ·` side condition on `S ⊆ [lo, hi]` from two endpoint evaluations. -/
theorem HasVar.nonneg_of_endpoints (hr : Monotone rnd) (h : HasVar rnd S e v)
    (hS : S ⊆ Set.Icc lo hi) (hlo : lo ∈ S) (hhi : hi ∈ S)
    (e0 : 0 ≤ eval rnd e lo) (e1 : 0 ≤ eval rnd e hi) : ∀ x ∈ S, 0 ≤ eval rnd e x :=
  fun _ hx => le_trans (le_min e0 e1)
    (h.endpoint_bounds hr hlo hhi hx (hS hx).1 (hS hx).2).1

/-- A `0 < ·` side condition on `S ⊆ [lo, hi]` from two endpoint evaluations. -/
theorem HasVar.pos_of_endpoints (hr : Monotone rnd) (h : HasVar rnd S e v)
    (hS : S ⊆ Set.Icc lo hi) (hlo : lo ∈ S) (hhi : hi ∈ S)
    (e0 : 0 < eval rnd e lo) (e1 : 0 < eval rnd e hi) : ∀ x ∈ S, 0 < eval rnd e x :=
  fun _ hx => lt_of_lt_of_le (lt_min e0 e1)
    (h.endpoint_bounds hr hlo hhi hx (hS hx).1 (hS hx).2).1

/-- A `· ≤ 0` side condition on `S ⊆ [lo, hi]` from two endpoint evaluations. -/
theorem HasVar.nonpos_of_endpoints (hr : Monotone rnd) (h : HasVar rnd S e v)
    (hS : S ⊆ Set.Icc lo hi) (hlo : lo ∈ S) (hhi : hi ∈ S)
    (e0 : eval rnd e lo ≤ 0) (e1 : eval rnd e hi ≤ 0) : ∀ x ∈ S, eval rnd e x ≤ 0 :=
  fun _ hx => le_trans (h.endpoint_bounds hr hlo hhi hx (hS hx).1 (hS hx).2).2
    (max_le e0 e1)

/-- A `· < 0` side condition on `S ⊆ [lo, hi]` from two endpoint evaluations. -/
theorem HasVar.neg_of_endpoints (hr : Monotone rnd) (h : HasVar rnd S e v)
    (hS : S ⊆ Set.Icc lo hi) (hlo : lo ∈ S) (hhi : hi ∈ S)
    (e0 : eval rnd e lo < 0) (e1 : eval rnd e hi < 0) : ∀ x ∈ S, eval rnd e x < 0 :=
  fun _ hx => lt_of_le_of_lt (h.endpoint_bounds hr hlo hhi hx (hS hx).1 (hS hx).2).2
    (max_lt e0 e1)

end SignFromEndpoints

/-! ## Piecewise junction -/

/-- **Piecewise junction theorem.**  Two branches that are monotone on their
own sides of the breakpoint `b`, and ordered across it, glue to a monotone
function. -/
theorem piecewise_monotoneOn {f g : ℝ → ℝ} {S : Set ℝ} {b : ℝ}
    (hf : MonotoneOn f (S ∩ Set.Iio b)) (hg : MonotoneOn g (S ∩ Set.Ici b))
    (hj : ∀ x ∈ S, x < b → ∀ y ∈ S, b ≤ y → f x ≤ g y) :
    MonotoneOn (fun x => if x < b then f x else g x) S := by
  intro x hx y hy hxy
  show (if x < b then f x else g x) ≤ (if y < b then f y else g y)
  by_cases hxb : x < b
  · by_cases hyb : y < b
    · rw [if_pos hxb, if_pos hyb]
      exact hf ⟨hx, hxb⟩ ⟨hy, hyb⟩ hxy
    · rw [if_pos hxb, if_neg hyb]
      exact hj x hx hxb y hy (not_lt.mp hyb)
  · have hyb : ¬ y < b := fun h => hxb (lt_of_le_of_lt hxy h)
    rw [if_neg hxb, if_neg hyb]
    exact hg ⟨hx, not_lt.mp hxb⟩ ⟨hy, not_lt.mp hyb⟩ hxy

/-- **Single comparison.**  If `p` is the greatest point of `S` below `b` and
`q` the least point of `S` at or above `b`, the junction hypothesis follows from
the one inequality `f p ≤ g q`. -/
theorem junction_of_single_comparison {f g : ℝ → ℝ} {S : Set ℝ} {b p q : ℝ}
    (hf : MonotoneOn f (S ∩ Set.Iio b)) (hg : MonotoneOn g (S ∩ Set.Ici b))
    (hp : IsGreatest (S ∩ Set.Iio b) p) (hq : IsLeast (S ∩ Set.Ici b) q)
    (hpq : f p ≤ g q) :
    ∀ x ∈ S, x < b → ∀ y ∈ S, b ≤ y → f x ≤ g y := by
  intro x hx hxb y hy hby
  have h1 : f x ≤ f p := hf ⟨hx, hxb⟩ hp.1 (hp.2 ⟨hx, hxb⟩)
  have h2 : g q ≤ g y := hg hq.1 ⟨hy, hby⟩ (hq.2 ⟨hy, hby⟩)
  exact le_trans h1 (le_trans hpq h2)

/-- Piecewise junction from a single comparison at the two points adjacent to
the breakpoint. -/
theorem piecewise_monotoneOn_of_single_comparison {f g : ℝ → ℝ} {S : Set ℝ} {b p q : ℝ}
    (hf : MonotoneOn f (S ∩ Set.Iio b)) (hg : MonotoneOn g (S ∩ Set.Ici b))
    (hp : IsGreatest (S ∩ Set.Iio b) p) (hq : IsLeast (S ∩ Set.Ici b) q)
    (hpq : f p ≤ g q) :
    MonotoneOn (fun x => if x < b then f x else g x) S :=
  piecewise_monotoneOn hf hg (junction_of_single_comparison hf hg hp hq hpq)

/-! ## Instances

Each instance is derived from a typing derivation and the soundness theorem.
The displayed function is definitionally `eval rnd e` for the stated `e`. -/

section Instances

variable {rnd : ℝ → ℝ}

/-- `expm1` as a real function is monotone. -/
theorem expm1_monotone : Monotone (fun t : ℝ => Real.exp t - 1) :=
  fun _ _ h => sub_le_sub_right (Real.exp_le_exp.mpr h) 1

/-- `Real.sqrt` is monotone on all of `ℝ` (it is `0` on negative arguments). -/
theorem sqrt_monotone : Monotone Real.sqrt :=
  fun _ _ h => Real.sqrt_le_sqrt h

theorem rnd_nonneg (hr : Monotone rnd) (h0 : rnd 0 = 0) {t : ℝ} (ht : 0 ≤ t) : 0 ≤ rnd t := by
  have h := hr ht
  rwa [h0] at h

theorem one_le_rnd (hr : Monotone rnd) (h1 : rnd 1 = 1) {t : ℝ} (ht : 1 ≤ t) : 1 ≤ rnd t := by
  have h := hr ht
  rwa [h1] at h

/-- **Exponential CDF** `-expm1(-(lam * x))` with `0 ≤ lam`: monotone on `ℝ`
for every monotone rounding. -/
theorem exponential_cdf_monotone (hr : Monotone rnd) {lam : ℝ} (hlam : 0 ≤ lam) :
    Monotone (fun x => -(rnd (Real.exp (-(rnd (lam * x))) - 1))) := by
  have h : HasVar rnd Set.univ
      (.neg (.app (fun t => Real.exp t - 1) (.neg (.mul (.const lam) .var)))) .up :=
    HasVar.neg (HasVar.app_mono expm1_monotone
      (HasVar.neg (HasVar.const_mul_nonneg hlam HasVar.var)))
  exact monotoneOn_univ.mp (h.monotoneOn hr)

/-- **Logistic CDF** `1 / (1 + exp(-x))`: monotone on `ℝ` for every monotone
rounding fixing `0` and `1` (these give positivity of the computed
denominator). -/
theorem logistic_cdf_monotone (hr : Monotone rnd) (h0 : rnd 0 = 0) (h1 : rnd 1 = 1) :
    Monotone (fun x => rnd (1 / rnd (1 + rnd (Real.exp (-x))))) := by
  have hden : HasVar rnd Set.univ (.add (.const 1) (.app Real.exp (.neg .var))) .down :=
    HasVar.add (HasVar.sub_down (HasVar.const 1))
      (HasVar.app_mono Real.exp_monotone (HasVar.neg HasVar.var))
  have hpos : ∀ x ∈ (Set.univ : Set ℝ),
      0 < eval rnd (.add (.const 1) (.app Real.exp (.neg .var))) x := by
    intro x _
    show 0 < rnd (1 + rnd (Real.exp (-x)))
    have e0 : 0 ≤ rnd (Real.exp (-x)) := rnd_nonneg hr h0 (Real.exp_pos (-x)).le
    have e1 : 1 ≤ rnd (1 + rnd (Real.exp (-x))) := one_le_rnd hr h1 (by linarith)
    linarith
  have h : HasVar rnd Set.univ
      (.div (.const 1) (.add (.const 1) (.app Real.exp (.neg .var)))) .up :=
    HasVar.const_div_pos zero_le_one hden hpos
  exact monotoneOn_univ.mp (h.monotoneOn hr)

/-- **Gumbel CDF** `exp(-exp(-x))`: monotone on `ℝ` for every monotone rounding. -/
theorem gumbel_cdf_monotone (hr : Monotone rnd) :
    Monotone (fun x => rnd (Real.exp (-(rnd (Real.exp (-x)))))) := by
  have h : HasVar rnd Set.univ (.app Real.exp (.neg (.app Real.exp (.neg .var)))) .up :=
    HasVar.app_mono Real.exp_monotone
      (HasVar.neg (HasVar.app_mono Real.exp_monotone (HasVar.neg HasVar.var)))
  exact monotoneOn_univ.mp (h.monotoneOn hr)

/-- **Rayleigh CDF** `-expm1(-((x * x) * (1/2)))`: monotone on `[0, ∞)` for
every monotone rounding. -/
theorem rayleigh_cdf_monotoneOn (hr : Monotone rnd) :
    MonotoneOn (fun x => -(rnd (Real.exp (-(rnd (rnd (x * x) * (1 / 2)))) - 1)))
      (Set.Ici 0) := by
  have hsq : HasVar rnd (Set.Ici 0) (.mul .var .var) .up :=
    HasVar.mul HasVar.var HasVar.var
      (Contrib.nonneg (fun _ hx => Set.mem_Ici.mp hx))
      (Contrib.nonneg (fun _ hx => Set.mem_Ici.mp hx))
  have hhalf : (0 : ℝ) ≤ 1 / 2 := by norm_num
  have h : HasVar rnd (Set.Ici 0)
      (.neg (.app (fun t => Real.exp t - 1)
        (.neg (.mul (.mul .var .var) (.const (1 / 2)))))) .up :=
    HasVar.neg (HasVar.app_mono expm1_monotone
      (HasVar.neg (HasVar.mul_const_nonneg hhalf hsq)))
  exact h.monotoneOn hr

/-- **Student-t CDF, 2 degrees of freedom**, rewritten form
`1/2 + (1/2) * (1 / sqrt(1 + 2 / (x * x)))`: monotone on any set `S` of
nonnegative inputs on which the computed square `rnd (x * x)` is strictly
positive (no underflow to zero), for every monotone rounding fixing `0` and
`1`.

The hypothesis `hsq` is not implied by `rnd 0 = 0` and `rnd 1 = 1`, and it is
needed in this model.  Informal remark, not machine-checked: with
`rnd t = ⌊4 t⌋ / 4` and the convention `2 / 0 = 0`, the function evaluates to
`1` at `x = 1/10` and to `3/4` at `x = 1`.  In IEEE arithmetic `2 / 0` is an
infinity, which is outside the model. -/
theorem studentT2_cdf_monotoneOn (hr : Monotone rnd) (h0 : rnd 0 = 0) (h1 : rnd 1 = 1)
    {S : Set ℝ} (hS : ∀ x ∈ S, 0 ≤ x) (hsq : ∀ x ∈ S, 0 < rnd (x * x)) :
    MonotoneOn
      (fun x => rnd (1 / 2 + rnd ((1 / 2) *
        rnd (1 / rnd (Real.sqrt (rnd (1 + rnd (2 / rnd (x * x)))))))))
      S := by
  -- q = rnd (x * x) : up
  have hq : HasVar rnd S (.mul .var .var) .up :=
    HasVar.mul HasVar.var HasVar.var (Contrib.nonneg hS) (Contrib.nonneg hS)
  -- r = rnd (2 / q) : down
  have hr2 : HasVar rnd S (.div (.const 2) (.mul .var .var)) .down :=
    HasVar.const_div_pos zero_le_two hq hsq
  -- t = rnd (sqrt (rnd (1 + r))) : down
  have ht : HasVar rnd S
      (.app Real.sqrt (.add (.const 1) (.div (.const 2) (.mul .var .var)))) .down :=
    HasVar.app_mono sqrt_monotone (HasVar.add (HasVar.sub_down (HasVar.const 1)) hr2)
  -- t ≥ 1 > 0
  have htpos : ∀ x ∈ S, 0 < eval rnd
      (.app Real.sqrt (.add (.const 1) (.div (.const 2) (.mul .var .var)))) x := by
    intro x hx
    show 0 < rnd (Real.sqrt (rnd (1 + rnd (2 / rnd (x * x)))))
    have e0 : 0 ≤ rnd (2 / rnd (x * x)) :=
      rnd_nonneg hr h0 (div_nonneg zero_le_two (hsq x hx).le)
    have e1 : 1 ≤ rnd (1 + rnd (2 / rnd (x * x))) := one_le_rnd hr h1 (by linarith)
    have e2 : 1 ≤ Real.sqrt (rnd (1 + rnd (2 / rnd (x * x)))) := by
      have h := Real.sqrt_le_sqrt e1
      rwa [Real.sqrt_one] at h
    have e3 : 1 ≤ rnd (Real.sqrt (rnd (1 + rnd (2 / rnd (x * x))))) := one_le_rnd hr h1 e2
    linarith
  -- u = rnd (1 / t) : up
  have hu : HasVar rnd S
      (.div (.const 1)
        (.app Real.sqrt (.add (.const 1) (.div (.const 2) (.mul .var .var))))) .up :=
    HasVar.const_div_pos zero_le_one ht htpos
  have hhalf : (0 : ℝ) ≤ 1 / 2 := by norm_num
  have h : HasVar rnd S
      (.add (.const (1 / 2)) (.mul (.const (1 / 2))
        (.div (.const 1)
          (.app Real.sqrt (.add (.const 1) (.div (.const 2) (.mul .var .var))))))) .up :=
    HasVar.add (HasVar.sub_up (HasVar.const (1 / 2))) (HasVar.const_mul_nonneg hhalf hu)
  exact h.monotoneOn hr

/-- Student-t (2 d.o.f.) on `(0, ∞)`, with the no-underflow hypothesis on the
computed square stated explicitly. -/
theorem studentT2_cdf_monotoneOn_Ioi (hr : Monotone rnd) (h0 : rnd 0 = 0) (h1 : rnd 1 = 1)
    (hsq : ∀ x : ℝ, 0 < x → 0 < rnd (x * x)) :
    MonotoneOn
      (fun x => rnd (1 / 2 + rnd ((1 / 2) *
        rnd (1 / rnd (Real.sqrt (rnd (1 + rnd (2 / rnd (x * x)))))))))
      (Set.Ioi 0) :=
  studentT2_cdf_monotoneOn hr h0 h1 (fun _ hx => (Set.mem_Ioi.mp hx).le)
    (fun x hx => hsq x (Set.mem_Ioi.mp hx))

/-- Student-t (2 d.o.f.) on `[1, ∞)`: here `rnd 0 = 0` and `rnd 1 = 1` alone
discharge every positivity side condition. -/
theorem studentT2_cdf_monotoneOn_Ici_one (hr : Monotone rnd) (h0 : rnd 0 = 0)
    (h1 : rnd 1 = 1) :
    MonotoneOn
      (fun x => rnd (1 / 2 + rnd ((1 / 2) *
        rnd (1 / rnd (Real.sqrt (rnd (1 + rnd (2 / rnd (x * x)))))))))
      (Set.Ici 1) := by
  refine studentT2_cdf_monotoneOn hr h0 h1 ?_ ?_
  · intro x hx
    have hx1 : (1 : ℝ) ≤ x := Set.mem_Ici.mp hx
    linarith
  · intro x hx
    have hx1 : (1 : ℝ) ≤ x := Set.mem_Ici.mp hx
    have hxx : (1 : ℝ) ≤ x * x := by nlinarith
    have e : 1 ≤ rnd (x * x) := one_le_rnd hr h1 hxx
    linarith

end Instances

#print axioms Var.flip_flip
#print axioms Var.Rel.refl
#print axioms Var.Rel.trans
#print axioms Var.Rel.of_const
#print axioms Var.Rel.neg
#print axioms Var.Rel.add
#print axioms Var.Rel.emin
#print axioms Var.Rel.emax
#print axioms Var.Rel.map_monotoneOn
#print axioms Var.Rel.map_antitoneOn
#print axioms Var.Rel.round
#print axioms Var.Rel.mul_nonneg
#print axioms Var.Rel.mul_nonpos
#print axioms Var.Rel.inv_of_pos
#print axioms Var.Rel.inv_of_neg
#print axioms sem_up_iff
#print axioms sem_down_iff
#print axioms sem_const_iff
#print axioms Contrib.scale
#print axioms Contrib.inv
#print axioms Sem.id
#print axioms Sem.const
#print axioms Sem.of_const
#print axioms Sem.neg
#print axioms Sem.add
#print axioms Sem.emin
#print axioms Sem.emax
#print axioms Sem.round
#print axioms Sem.comp_monotoneOn
#print axioms Sem.comp_antitoneOn
#print axioms Sem.mul
#print axioms Sem.inv
#print axioms Sem.div
#print axioms HasVar.app_mono
#print axioms HasVar.app_anti
#print axioms HasVar.const_mul_nonneg
#print axioms HasVar.mul_const_nonneg
#print axioms HasVar.const_div_pos
#print axioms HasVar.sem
#print axioms soundness
#print axioms HasVar.monotoneOn
#print axioms HasVar.antitoneOn
#print axioms HasVar.eqOn
#print axioms endpoint_range_of_monotoneOn
#print axioms endpoint_range_of_antitoneOn
#print axioms HasVar.endpoint_bounds
#print axioms HasVar.nonneg_of_endpoints
#print axioms HasVar.pos_of_endpoints
#print axioms HasVar.nonpos_of_endpoints
#print axioms HasVar.neg_of_endpoints
#print axioms piecewise_monotoneOn
#print axioms junction_of_single_comparison
#print axioms piecewise_monotoneOn_of_single_comparison
#print axioms expm1_monotone
#print axioms sqrt_monotone
#print axioms rnd_nonneg
#print axioms one_le_rnd
#print axioms exponential_cdf_monotone
#print axioms logistic_cdf_monotone
#print axioms gumbel_cdf_monotone
#print axioms rayleigh_cdf_monotoneOn
#print axioms studentT2_cdf_monotoneOn
#print axioms studentT2_cdf_monotoneOn_Ioi
#print axioms studentT2_cdf_monotoneOn_Ici_one

end CdfVariance
