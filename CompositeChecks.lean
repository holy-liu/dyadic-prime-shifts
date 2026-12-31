import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
Finite identities in COMPOSITE_COLUMNS.md and LOG_MARK.md.
The distribution estimates are outside this file.
-/
set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace CompositeChecks
open Finset
variable {ι : Type*}

/-- The exact endpoints for the fourth factor integral. -/
theorem thresholds :
    (1:ℝ)/8 + 4*(11/40) > 1 ∧ 4*(11/40:ℝ) > 1 ∧
    1-3*(11/40:ℝ) = 7/40 ∧ (1:ℝ)/8 < 7/40 ∧ (7:ℝ)/40 < 11/40 := by
  norm_num

/-- Retain half the short-factor mass when bounding the full mixed entry. -/
theorem mixed (a b s v t q c : ℝ) (hw : c ≤ v-t-q)
    (hv : v ≤ a+b-s/2+t+q) : c+s/2 ≤ a+b := by linarith

/-- A sharpened obstruction with separate short-factor counts at the two ends. -/
theorem defect (a b d f s t c : ℝ)
    (hs : 0 ≤ s) (ht : 0 ≤ t) (hc : 0 ≤ c)
    (h₁ : c+s/2 ≤ a+b) (h₂ : c+t/2 ≤ a+d) :
    a*f-b*d + c/2*(s+t)+s*t/4 ≤ a*(a+b+d+f)-c^2 := by
  have hmul : (c+s/2)*(c+t/2) ≤ (a+b)*(a+d) :=
    mul_le_mul h₁ h₂ (by linarith) (by linarith)
  nlinarith only [hmul]

theorem relaxed :
    (0.228:ℝ)^2 = 0.051984 ∧ -(0.051984:ℝ) < -0.04575321 ∧
    (0.228:ℝ)/2 = 0.114 := by norm_num

/-- Bilinear expansion before bounding the three discarded correlations. -/
theorem subtraction (s : Finset ι) (u v h k : ι → ℝ) :
    (∑ i ∈ s, (u i - h i)*(v i - k i)) =
    (∑ i ∈ s, u i*v i) - (∑ i ∈ s, h i*v i)
      - (∑ i ∈ s, u i*k i) + ∑ i ∈ s, h i*k i := by
  simp only [← sum_sub_distrib, ← sum_add_distrib]
  apply sum_congr rfl
  intro i _
  ring

/-- Error in a determinant, split with just one changed entry in each product. -/
theorem perturb (a b d f A B D F : ℝ) :
    (A*F-B*D)-(a*f-b*d) =
    (A-a)*F+a*(F-f)-(B-b)*D-b*(D-d) := by ring

/-- Doubling the marked component and adding three times the other component. -/
theorem shear (r z u v : ℝ) :
    r*(2*v+3*u)-(2*z+3*r)*u = 2*(r*v-z*u) := by ring

theorem triple_wedge (k l : ℝ) :
    2*(-l)-(-k)*2 = 2*(k-l) := by ring

theorem triple_term (r z u v : ℝ) :
    (2*(-3)-(-3)*2)*(r*v-z*u) = 0 := by ring

/-- Two rows on both sides. The normalization changes by a factor of four. -/
theorem both_sides (a b c d e f g h : ℝ) :
    (a*(2*d+3*c)-(2*b+3*a)*c)*(e*(2*h+3*g)-(2*f+3*e)*g)
      = 4*((a*d-b*c)*(e*h-f*g)) := by
  rw [shear, shear]
  ring

/-- The additive logarithms of the three prime factors, with one possible missing mark. -/
theorem log_mark (u v w a : ℝ) (ha : a = u+v+w) :
    8-(8*v+8*w) = 8*(1-a)+8*u ∧
    8-(8*u+8*v+8*w) = 8*(1-a) := by
  constructor <;> linarith

theorem mark_dominates (u : ℝ) :
    (1/8 ≤ u → 1 ≤ 8*u) ∧ (11/40 ≤ u → 2 ≤ 8*u) := by
  constructor <;> intro hu <;> linarith

/-- The row determinant must use the second coordinate somewhere. -/
theorem four_required (j k : ℕ) (r z u v : ℝ)
    (hz : j < 4 → z = 0) (hv : k < 4 → v = 0)
    (hne : r*v-z*u ≠ 0) : 4 ≤ j ∨ 4 ≤ k := by
  by_contra! h
  apply hne
  rw [hz h.1, hv h.2]
  ring

theorem log_threshold :
    2*(0.228:ℝ) = 0.456 ∧ (0.456:ℝ)^2 = 0.207936 := by norm_num

#print axioms log_mark
#print axioms mark_dominates
#print axioms four_required
#print axioms log_threshold
#print axioms thresholds
#print axioms mixed
#print axioms defect
#print axioms relaxed
#print axioms subtraction
#print axioms perturb
#print axioms shear
#print axioms triple_wedge
#print axioms triple_term
#print axioms both_sides
end CompositeChecks
