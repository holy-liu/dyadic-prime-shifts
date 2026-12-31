import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-!
Finite steps in ZERO_TRANSLATION.md and MIDPOINT_SAMPLING.md.
No analytic estimate is assumed as a Lean axiom.
-/
set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace MidpointChecks
open Finset

/-- The reflected unit classes used earlier cannot meet on the diagonal. -/
theorem old_classes (n m : ℤ) (hn : n % 3 ≠ 0) (hs : (n+m) % 3 = 0) :
    n ≠ m := by omega

theorem common_center (n : ℤ) (i j : ℕ) :
    n+2^i+2^j-2^(j+1) = n-(2^j-2^i) ∧
    n+2^i+2^j-2^(i+1) = n+(2^j-2^i) := by
  rw [pow_succ, pow_succ]
  constructor <;> ring

/-- Removal of the local singular factor on the midpoint progression. -/
theorem column_factor (q : ℝ) (hq : 2 < q) :
    (q/(q-1))^2 / q / (1-1/(q-1)^2) = 1/(q-2) := by
  have h0 : q ≠ 0 := by linarith
  have h1 : q-1 ≠ 0 := by linarith
  have h2 : q-2 ≠ 0 := by linarith
  have h3 : 1-1/(q-1)^2 ≠ 0 := by
    intro he
    field_simp at he
    nlinarith [mul_pos (by linarith : 0 < q) (by linarith : 0 < q-2)]
  rw [div_eq_iff h3]
  field_simp
  ring

/-- Sum and sum of squares on the allowed residues with one selected residue. -/
theorem local_center (w m : ℝ) (hm : m*w = 1) :
    (1-w)+(m-1)*(-w) = 0 ∧ (1-w)^2+(m-1)*w^2 = 1-w := by
  constructor
  · linarith
  · nlinarith [congrArg (fun x : ℝ => x*w) hm]

/-- Absorb the correction for large primes dividing one output. -/
theorem flag_correction (t tq d : ℝ) :
    (tq-t)^2 ≤ 2*(tq-t+d)^2 + 2*d^2 := by
  nlinarith [sq_nonneg (tq-t+2*d)]

/-- The scalar cancellation at the last step of the dual estimate. -/
theorem dual_cancel (b k : ℝ) (hk : 0 ≤ k) (h : b^2 ≤ k*b) : b ≤ k := by
  by_contra! h'
  nlinarith [mul_pos (sub_pos.mpr h') (lt_of_le_of_lt hk h')]

variable {ι : Type*}

/-- Express a product of two local determinants as a single row-pair sum. -/
theorem row_identity (s : Finset ι) (p u q v : ι → ℝ) :
    (∑ i ∈ s, ∑ j ∈ s, (p i*u j-u i*p j)*(q i*v j-v i*q j)) =
    2*((∑ i ∈ s, p i*q i)*(∑ i ∈ s, u i*v i)
       -(∑ i ∈ s, p i*v i)*(∑ i ∈ s, u i*q i)) := by
  have hex :
      (∑ i ∈ s, ∑ j ∈ s, (p i*u j-u i*p j)*(q i*v j-v i*q j)) =
      (∑ i ∈ s, p i*q i)*(∑ i ∈ s, u i*v i)
      -(∑ i ∈ s, p i*v i)*(∑ i ∈ s, u i*q i)
      -(∑ i ∈ s, u i*q i)*(∑ i ∈ s, p i*v i)
      +(∑ i ∈ s, u i*v i)*(∑ i ∈ s, p i*q i) := by
    simp only [sum_mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
    apply sum_congr rfl
    intro i _
    apply sum_congr rfl
    intro j _
    ring
  rw [hex]
  ring

theorem diagonal_zero (p u q v : ℝ) :
    (p*u-u*p)*(q*v-v*q) = 0 := by ring

/-- Two mixed lower bounds force a negative determinant if the joint mass vanishes. -/
theorem determinant_bound (a b d f c M : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hd : 0 ≤ d) (hc : 0 ≤ c)
    (h1 : c ≤ a+b) (h2 : c ≤ a+d) (hf : f ≤ M) :
    a*f-b*d ≤ (M+2*c)*a-c^2 := by
  have hbd : c^2-2*c*a ≤ b*d := by
    by_cases h : a ≤ c
    · have hmul : (c-a)*(c-a) ≤ b*d := mul_le_mul
        (by linarith) (by linarith) (by linarith) hb
      nlinarith [sq_nonneg a]
    · nlinarith [mul_nonneg hb hd, mul_nonneg hc (by linarith : 0 ≤ a-c)]
  nlinarith [mul_le_mul_of_nonneg_left hf ha]

theorem signed_threshold : (0.2139 : ℝ)^2 = 0.04575321 := by norm_num

#print axioms old_classes
#print axioms common_center
#print axioms column_factor
#print axioms local_center
#print axioms flag_correction
#print axioms dual_cancel
#print axioms row_identity
#print axioms diagonal_zero
#print axioms determinant_bound
#print axioms signed_threshold
end MidpointChecks
