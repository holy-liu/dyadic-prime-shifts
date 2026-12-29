import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-!
Finite checks of the comparison with the signed sequence on composites.
All analytic estimates and all limiting arguments are outside this file.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace EvenChecks
open Finset
variable {ι : Type*}

theorem cutoff_cost (s t D : ℝ) (hD : 0 ≤ D)
    (h₁ : t ≤ s) (h₂ : -t ≤ s) :
    max (-t-D) 0 ≤ (s-t)/2 :=
  max_le (by linarith) (by linarith)

theorem orbit_subtraction (s : Finset ι) (x y : ι → ℝ) (a b : ℝ)
    (hx : ∑ i ∈ s, x i ^ 2 ≤ a) (hy : ∑ i ∈ s, y i ^ 2 ≤ b) :
    ∑ i ∈ s, (x i-y i)^2 ≤ 2*a+2*b := by
  calc
    _ ≤ ∑ i ∈ s, (2*x i^2+2*y i^2) :=
      sum_le_sum (fun i _ => by nlinarith [sq_nonneg (x i+y i)])
    _ ≤ _ := by rw [sum_add_distrib, ← mul_sum, ← mul_sum]; linarith

theorem two_local_factors (p x : ℝ) (hp : p ≠ 0) (hx : x ≠ 1) :
    (1 - (1-1/p)*x/(1-x))/(1-x) = 1+(x/p-x^2)/(1-x)^2 ∧
    1/p-(1-1/p)*x/(1-x) = (1/p-x)/(1-x) := by
  have hn : 1-x ≠ 0 := sub_ne_zero.mpr (Ne.symm hx)
  constructor <;> field_simp <;> ring

theorem squarefree_factor (p : ℝ) (hp : 1 < p) :
    -(1-1/p)*(1/p)/(1-1/p)^2 = -1/(p-1) := by
  have hp' : p ≠ 0 := by linarith
  have hm : p-1 ≠ 0 := by linarith
  have hx : 1-1/p ≠ 0 := by
    intro he
    field_simp at he
    linarith
  field_simp

theorem powersaving (d : ℝ) (hd : d ≤ 0.001) :
    1/2+7/20+1/8+2*d-(1-d) ≤ -0.022 ∧
    1/2+3/8+1/16+2*d-(1-d) ≤ -0.0595 := by
  constructor <;> linarith

theorem reflection (x z b : ℝ) :
    (2*z-x+b)^2 - x^2 = 4*(z^2-x*z)+2*b*(2*z-x)+b^2 := by
  ring

theorem pair_difference (d e x y : ℝ) :
    (d-x)*(e-y)-x*y = d*e-x*e-d*y := by
  ring

theorem main_term_cancellation (a b u v w : ℝ) :
    (4*a*b+u)-(2*a*b+v)-(2*a*b+w) = u-v-w := by ring

/-- Testing against the discrepancy itself gives its sum of squares. -/
theorem dual_square (s : Finset ι) (x : ι → ℝ) (B : ℝ)
    (h : ∀ w : ι → ℝ, (∑ i ∈ s, w i*x i)^2 ≤ B * ∑ i ∈ s, w i^2)
    (hB : 0 ≤ B) :
    ∑ i ∈ s, x i^2 ≤ B := by
  have h' := h x
  simp_rw [← pow_two] at h'
  apply le_of_not_gt
  intro hx
  rw [pow_two] at h'
  exact (not_lt.mpr h') (mul_lt_mul_of_pos_right hx (lt_of_le_of_lt hB hx))

theorem exceptional_card (s : Finset ι) (x : ι → ℝ) (B ε : ℝ)
    (h : ∑ i ∈ s, x i^2 ≤ B) (he : ∀ i ∈ s, ε^2 ≤ x i^2) :
    s.card * ε^2 ≤ B := by
  calc
    _ = ∑ _i ∈ s, ε^2 := by rw [sum_const, nsmul_eq_mul]
    _ ≤ _ := le_trans (sum_le_sum he) h

theorem sufficient_margin (P N E : ℝ)
    (hl : 0.0340617 < P+N-0.400274*E)
    (hu : N-0.400274*E ≤ 0.0340367) : 0.000025 < P := by
  linarith

#print axioms cutoff_cost
#print axioms orbit_subtraction
#print axioms two_local_factors
#print axioms squarefree_factor
#print axioms powersaving
#print axioms reflection
#print axioms pair_difference
#print axioms main_term_cancellation
#print axioms dual_square
#print axioms exceptional_card
#print axioms sufficient_margin

end EvenChecks
