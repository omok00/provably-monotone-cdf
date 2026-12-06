import Mathlib.Data.Nat.Size
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

set_option autoImplicit false

namespace CdfProof

def decodedSignificand (e f : ℕ) : ℕ := if e = 0 then f else 2 ^ 52 + f
def decodedExponent (e : ℕ) : ℤ := if e = 0 then -1074 else (e : ℤ) - 1075

theorem decoded_significand_bound (e : ℕ) {f : ℕ} (hf : f < 2 ^ 52) :
    decodedSignificand e f < 2 ^ 53 := by
  simp only [decodedSignificand]
  norm_num at hf ⊢
  split <;> omega

theorem decoded_exponent_bound {e : ℕ} (he : e ≤ 2046) :
    -1074 ≤ decodedExponent e ∧ decodedExponent e ≤ 971 := by
  simp only [decodedExponent]
  split <;> omega

theorem fraction_field_bound (raw : ℕ) : raw % 2 ^ 52 < 2 ^ 52 :=
  Nat.mod_lt _ (by norm_num)

theorem finite_exponent_field_bound {raw : ℕ}
    (hraw : raw ≤ 0x7fefffffffffffff) : raw / 2 ^ 52 ≤ 2046 := by
  norm_num at hraw ⊢
  omega

theorem significand_square_bound {m : ℕ} (hm : m < 2 ^ 53) :
    m * m < 2 ^ 106 := by
  have hp := Nat.mul_lt_mul_of_pos_right hm (by norm_num : 0 < (2 : ℕ) ^ 53)
  have hq := Nat.mul_le_mul_left m (Nat.le_of_lt hm)
  norm_num at hp ⊢
  nlinarith

theorem midpoint_sum_same_exponent {a b : ℕ}
    (ha : a < 2 ^ 53) (hb : b < 2 ^ 53) : a + b < 2 ^ 54 := by
  norm_num at ha hb ⊢
  omega

theorem midpoint_sum_binade_boundary :
    ((2 : ℕ) ^ 53 - 1) + 2 * 2 ^ 52 = 2 ^ 54 - 1 := by norm_num

theorem midpoint_square_bound {s : ℕ} (hs : s < 2 ^ 54) :
    s * s < 2 ^ 108 := by
  have hp := Nat.mul_lt_mul_of_pos_right hs (by norm_num : 0 < (2 : ℕ) ^ 54)
  have hq := Nat.mul_le_mul_left s (Nat.le_of_lt hs)
  norm_num at hp ⊢
  nlinarith

theorem fits_unsigned_128 {a : ℕ} (ha : a < 2 ^ 108) : a < 2 ^ 128 := by
  norm_num at ha ⊢
  omega

theorem midpoint_sum_fits_unsigned_64 {s : ℕ} (hs : s < 2 ^ 54) :
    s < 2 ^ 64 := by
  norm_num at hs ⊢
  omega

/-- This formalizes the shift-size argument, not GCC's clz implementation. -/
theorem aligned_shift_length {la lb : ℕ} {ea eb : ℤ}
    (hla : 1 ≤ la) (hlb : lb ≤ 108)
    (htop : (la : ℤ) + ea = (lb : ℤ) + eb) (he : eb ≤ ea) :
    0 ≤ ea - eb ∧ ea - eb ≤ 107 ∧
      (la : ℤ) + (ea - eb) = (lb : ℤ) := by omega

theorem aligned_shift_fits {a la lb k : ℕ}
    (ha : a < 2 ^ la) (hlen : la + k = lb) (hlb : lb ≤ 108) :
    a <<< k < 2 ^ 108 := by
  rw [Nat.shiftLeft_eq_mul_pow]
  calc
    a * 2 ^ k < 2 ^ la * 2 ^ k :=
      Nat.mul_lt_mul_of_pos_right ha (by positivity)
    _ = 2 ^ lb := by rw [← pow_add, hlen]
    _ ≤ 2 ^ 108 := Nat.pow_le_pow_right (by norm_num) hlb

/-- A nonzero coefficient's top exponent decides comparisons without a shift.
Lengths here have their usual lower/upper power-of-two specification. -/
theorem scaled_lt_of_top_lt {a b la lb ea eb : ℕ}
    (ha : a < 2 ^ la) (hb : 2 ^ (lb - 1) ≤ b) (hlb : 0 < lb)
    (htop : la + ea < lb + eb) : a * 2 ^ ea < b * 2 ^ eb := by
  calc
    a * 2 ^ ea < 2 ^ la * 2 ^ ea :=
      Nat.mul_lt_mul_of_pos_right ha (by positivity)
    _ = 2 ^ (la + ea) := (pow_add _ _ _).symm
    _ ≤ 2 ^ ((lb - 1) + eb) := Nat.pow_le_pow_right (by norm_num) (by omega)
    _ = 2 ^ (lb - 1) * 2 ^ eb := pow_add _ _ _
    _ ≤ b * 2 ^ eb := Nat.mul_le_mul_right _ hb

theorem scaled_alignment_identity {a ea eb : ℕ} (he : eb ≤ ea) :
    (a <<< (ea - eb)) * 2 ^ eb = a * 2 ^ ea := by
  rw [Nat.shiftLeft_eq_mul_pow, mul_assoc, ← pow_add, Nat.sub_add_cancel he]

/-- Exponents and top exponents in the C++ comparator stay within signed int. -/
theorem exponent_int_safe {e : ℤ} (hlo : -1074 ≤ e) (hhi : e ≤ 971) :
    -2148 ≤ 2 * e ∧ 2 * e + 1 ≤ 1943 := by omega

theorem bisect_middle_interior {lo hi : ℕ} (hgap : 1 < hi - lo) :
    lo < lo + (hi - lo) / 2 ∧ lo + (hi - lo) / 2 < hi := by omega

theorem bisect_left_measure {lo hi : ℕ} (hgap : 1 < hi - lo) :
    (lo + (hi - lo) / 2) - lo < hi - lo := by omega

theorem bisect_right_measure {lo hi : ℕ} (hgap : 1 < hi - lo) :
    hi - (lo + (hi - lo) / 2) < hi - lo := by omega

theorem bisect_left_invariant {value : ℕ → ℝ} {lo hi : ℕ} {t : ℝ}
    (hgap : 1 < hi - lo) (hlo : value lo < t)
    (hmid : t < value (lo + (hi - lo) / 2)) :
    value lo < t ∧ t < value (lo + (hi - lo) / 2) ∧
      (lo + (hi - lo) / 2) - lo < hi - lo :=
  ⟨hlo, hmid, bisect_left_measure hgap⟩

theorem bisect_right_invariant {value : ℕ → ℝ} {lo hi : ℕ} {t : ℝ}
    (hgap : 1 < hi - lo) (hmid : value (lo + (hi - lo) / 2) < t)
    (hhi : t < value hi) :
    value (lo + (hi - lo) / 2) < t ∧ t < value hi ∧
      hi - (lo + (hi - lo) / 2) < hi - lo :=
  ⟨hmid, hhi, bisect_right_measure hgap⟩

end CdfProof
