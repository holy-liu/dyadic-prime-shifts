import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp

import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset

/-!
Complementary divisors and mixed products of two signed composite sequences.
Only finite identities and inequalities are formalized here.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace OddFactorChecks
open Finset

theorem sum_closed_involution {ι : Type*} (s : Finset ι)
    (c : ι → ι) (hc : ∀ i ∈ s, c i ∈ s)
    (ht : ∀ i ∈ s, c (c i) = i) (f : ι → ℝ) :
    (∑ i ∈ s, f (c i)) = ∑ i ∈ s, f i := by
  refine sum_bij (fun i _ => c i) hc ?_ ?_ (fun i _ => rfl)
  · intro i hi j hj h
    exact (ht i hi).symm.trans ((congrArg c h).trans (ht j hj))
  · intro i hi
    exact ⟨c i, hc i hi, ht i hi⟩

theorem alternating_sum {ι : Type*} (s : Finset ι)
    (c : ι → ι) (hc : ∀ i ∈ s, c i ∈ s)
    (ht : ∀ i ∈ s, c (c i) = i) (a : ι → ℝ)
    (ha : ∀ i ∈ s, a (c i) = -a i) :
    (∑ i ∈ s, a i) = 0 := by
  have h := sum_closed_involution s c hc ht a
  have h' : (∑ i ∈ s, a (c i)) = -(∑ i ∈ s, a i) := by
    rw [← sum_neg_distrib]
    exact sum_congr rfl ha
  linarith

theorem even_cancellation {ι : Type*} (s : Finset ι)
    (c : ι → ι) (hc : ∀ i ∈ s, c i ∈ s)
    (ht : ∀ i ∈ s, c (c i) = i) (a w : ι → ℝ)
    (ha : ∀ i ∈ s, a (c i) = a i)
    (hw : ∀ i ∈ s, w i+w (c i) = 1)
    (hz : (∑ i ∈ s, a i) = 0) :
    (∑ i ∈ s, a i*w i) = 0 := by
  have h := sum_closed_involution s c hc ht (fun i => a i*w i)
  have h' : (∑ i ∈ s, a i*w i)+(∑ i ∈ s, a (c i)*w (c i)) = 0 := by
    rw [← sum_add_distrib]
    refine Eq.trans (sum_congr rfl ?_) hz
    intro i hi
    rw [ha i hi, ← mul_add, hw i hi, mul_one]
  linarith

theorem complementary_inputs (x y z : ℝ) (h : x+y=z) (hz : 0 < z) :
    y/z=1-x/z := by field_simp; linarith

theorem large_factor (x y t : ℝ) (h : t ≤ x) (hs : x+y ≤ 1) :
    y ≤ 1-t := by linarith

theorem at_most_two (x y z a : ℝ) (h : x+y+z=1) (ha : 1/3 < a) :
    x ≤ a ∨ y ≤ a ∨ z ≤ a := by
  by_contra! hn
  obtain ⟨h1,h2,h3⟩ := hn
  linarith

theorem three_factor_value (u v w : ℝ) :
    -(1-((1-u)+(1-v)+(1-w))+(u+v+w))=2*(1-u-v-w) := by ring

theorem three_factor_bounds (u v : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (h : u ≤ 1-v) : 0 ≤ 2*(1-u-v) ∧ 2*(1-u-v) ≤ 2 := by
  constructor <;> linarith

theorem balanced_values :
    (-(1-3):ℤ) = 2 ∧ (-(1-5+10):ℤ) = -6 ∧
    (-(1-7+21-35):ℤ) = 20 ∧ (-(1-9+36-84+126):ℤ) = -70 := by norm_num

theorem merge_pair (a b u v t : ℝ)
    (h1 : a ≤ u) (h2 : b ≤ v) (hs : a+b+u+v ≤ 1)
    (ht : 1/2 < t) : a+b < t := by linarith

theorem support_bound (t : ℝ) (ht : 1/2 < t) (hu : t < 6/11) :
    11 < 1/(2*t-1) := by
  rw [lt_div_iff₀ (show 0 < 2*t-1 by linarith)]
  linarith

theorem overlap_param (j : ℝ) (hj : 11 < j) :
    0 < 2/j ∧ 2/j < 1 := by
  have hp : 0 < j := by linarith
  exact ⟨div_pos (by norm_num) hp, (div_lt_one hp).mpr (by linarith)⟩

theorem overlap_identity (j : ℝ) (hj : 11 < j) :
    2/j*j+(1-2/j)*0=2 := by
  have hp : 0 < j := by linarith
  field_simp
  ring

theorem composite_pair (a b x y : ℝ) :
    (a-x)*(b-y)-a*b=x*y-a*y-x*b := by ring

theorem excess_diagonal (j : ℝ) (hj : 11 < j) :
    9 < (1-1-1+j)-1 := by linarith

theorem matched_diagonal (g : ℝ) : (g-1-1+2)-g = 0 := by ring

theorem cutoff_scale (x c l : ℝ) (hl : 0 < l) :
    (l*c-x)/l=c-x/l := by
  field_simp

theorem absolute_majorant (a b x y : ℝ)
    (ha : -x ≤ a) (ha' : a ≤ x) (hb : -y ≤ b) (hb' : b ≤ y) :
    -(x*y) ≤ a*b ∧ a*b ≤ x*y := by
  constructor
  · nlinarith only [mul_nonneg (sub_nonneg.mpr ha) (sub_nonneg.mpr hb),
                    mul_nonneg (sub_nonneg.mpr ha') (sub_nonneg.mpr hb')]
  · nlinarith only [mul_nonneg (sub_nonneg.mpr ha) (sub_nonneg.mpr hb'),
                    mul_nonneg (sub_nonneg.mpr ha') (sub_nonneg.mpr hb)]

theorem cross_difference (a b x y : ℝ) :
    a*b-x*y=(a-x)*b+x*(b-y) := by ring

theorem within_bound (a b c d : ℝ) :
    2*(a*c+b*d) ≤ a^2+b^2+c^2+d^2 ∧
    -2*(a*c+b*d) ≤ a^2+b^2+c^2+d^2 := by
  constructor <;> nlinarith [sq_nonneg (a-c), sq_nonneg (b-d),
    sq_nonneg (a+c), sq_nonneg (b+d)]

theorem capped_remainder (t y : ℝ) (ht : y^2 ≤ t^2) (hy : 0 < y) :
    t^2 ≤ t^4/y^2 := by
  rw [le_div_iff₀ (by exact pow_pos hy _)]
  nlinarith only [mul_le_mul_of_nonneg_left ht (sq_nonneg t)]

theorem energy_difference (x y : ℝ) :
    x^2-y^2=(x-y)*(x+y) := by ring

theorem tail_with_energy (a b e g : ℝ) :
    a-0.400274*e-(b-0.400274*g)=(a-b)-0.400274*(e-g) := by ring

theorem conditional_result (p n e : ℝ)
    (h : 0.1472557053 < p+n-0.44*e-0.085184*e^2)
    (he : 0 ≤ e) (hu : n-0.400274*e ≤ 0.0340367) :
    0.1132190053 < p := by nlinarith [sq_nonneg e]

end OddFactorChecks

#print axioms OddFactorChecks.sum_closed_involution
#print axioms OddFactorChecks.alternating_sum
#print axioms OddFactorChecks.even_cancellation
#print axioms OddFactorChecks.complementary_inputs
#print axioms OddFactorChecks.large_factor
#print axioms OddFactorChecks.at_most_two
#print axioms OddFactorChecks.three_factor_value
#print axioms OddFactorChecks.three_factor_bounds
#print axioms OddFactorChecks.balanced_values
#print axioms OddFactorChecks.merge_pair
#print axioms OddFactorChecks.support_bound
#print axioms OddFactorChecks.overlap_param
#print axioms OddFactorChecks.overlap_identity
#print axioms OddFactorChecks.composite_pair
#print axioms OddFactorChecks.excess_diagonal
#print axioms OddFactorChecks.matched_diagonal
#print axioms OddFactorChecks.cutoff_scale
#print axioms OddFactorChecks.absolute_majorant
#print axioms OddFactorChecks.cross_difference
#print axioms OddFactorChecks.within_bound
#print axioms OddFactorChecks.capped_remainder
#print axioms OddFactorChecks.energy_difference
#print axioms OddFactorChecks.tail_with_energy
#print axioms OddFactorChecks.conditional_result
