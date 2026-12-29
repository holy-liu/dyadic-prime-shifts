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
Finite steps for the local deletion argument and the five-factor sign cost.
The asymptotics, measure theory and analytic estimates are written separately.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace SignCostChecks
open Finset

theorem deletion_difference {ι : Type*} (s : Finset ι) (f g : ι → ℝ) (c : ℝ) :
    (c + ∑ i ∈ s, f i) - (c + ∑ i ∈ s, g i) = ∑ i ∈ s, (f i - g i) := by
  rw [sum_sub_distrib]
  ring

theorem diagonal_recovery {ι : Type*} (s : Finset ι) (f : ι → ℝ) (m : ℝ) :
    (s.card : ℝ) * m = (∑ i ∈ s, f i) - ∑ i ∈ s, (f i - m) := by
  rw [sum_sub_distrib, sum_const, nsmul_eq_mul]
  ring

theorem extension_margin (θ s m : ℝ) (h : s < 1-θ) (hm : 2*θ-1 < m) :
    max (2*θ-1) (θ-s) < 1-θ-s+m := by
  rw [max_lt_iff]
  constructor <;> linarith

theorem even_complement (θ t y e : ℝ)
    (hy : t-y < 1-θ) (he : 0 ≤ e) (hu : e < t-θ) :
    1+e-t < 1-θ ∧ θ < 1+e-t+y := by
  constructor <;> linarith

theorem balanced_coordinate (θ x a b : ℝ) (ha : a < 1-θ) (hb : b < 1-θ)
    (ht : 1 ≤ x+a+b) : 2*θ-1 < x := by linarith

theorem single_lower (x a b c d : ℝ) (hab : a+b < 5/11)
    (hcd : c+d < 5/11) (ht : 1 ≤ x+a+b+c+d) :
    1/11 < x := by linarith

theorem single_upper (x a b c d : ℝ) (ha : x+a < 5/11)
    (hb : x+b < 5/11) (hc : x+c < 5/11) (hd : x+d < 5/11)
    (ht : 1 ≤ x+a+b+c+d) : x < 3/11 := by linarith

theorem pair_lower (x y a b c : ℝ) (ha : a+b < 5/11)
    (hb : b+c < 5/11) (hc : a+c < 5/11) (ht : 1 ≤ x+y+a+b+c) :
    7/22 < x+y := by linarith

theorem triple_excluded (x y a b c : ℝ) (h : x+y < 5/11)
    (ht : 1 ≤ x+y+a+b+c) : 6/11 < a+b+c := by linarith

theorem separated_sizes : (3:ℝ)/11 < 7/22 ∧ (5:ℝ)/11 < 6/11 := by norm_num

theorem five_rows (a b c d : ℝ) :
    6*a = (a+5*b+10*d)-(10/3)*(a+3*b+c+3*d)+5*(a+b)+(10/3)*(a+c) := by
  ring

theorem weighted_rows {ι : Type*} (s : Finset ι) (w a b c d : ι → ℝ) :
    6 * (∑ i ∈ s, w i * a i) =
      ∑ i ∈ s, w i * ((a i+5*b i+10*d i) - (10/3)*(a i+3*b i+c i+3*d i)
        + 5*(a i+b i) + (10/3)*(a i+c i)) := by
  rw [mul_sum]
  refine sum_congr rfl ?_
  intro i _
  rw [← five_rows]
  ring

theorem cost_four (l : ℝ) : (10/3)*6*(2*l)/120=l/3 := by ring

theorem cost_two (l : ℝ) :
    5*(4*l^3)/120=l^3/6 ∧ (10/3)*(2*l)*(3*l^2)/120=l^3/6 := by
  constructor <;> ring

theorem log_majorant : (3:ℝ) < 1+11/10+(11/10)^2/2+
    (11/10)^3/6+(11/10)^4/24+(11/10)^5/120 := by norm_num

theorem parity_balance (e o m h : ℝ) (hs : e+o=m) (hd : e-o=h) :
    e = m/2+h/2 := by linarith

theorem paid_cost (q qe q5 q2 r4 m a err₁ err₂ : ℝ)
    (h5 : q5 ≤ q-qe) (h2 : q2 ≤ qe) (hr : r4 ≤ qe-m/2+err₂)
    (ha : a ≤ q5+(11/30)*r4+(1331/6000)*q2+err₁) :
    a+(823/2000)*qe+(11/60)*m ≤ q+err₁+(11/30)*err₂ := by
  linarith

theorem nonnegative_case (a qe m e : ℝ) (he : 0 ≤ qe)
    (h : a+(823/2000)*qe+(11/60)*m ≤ e) :
    m ≤ -60*a/11+60*e/11 := by linarith

theorem absolute_mass (p m q a e : ℝ) (h : a ≤ q+e) :
    p-m+2*a-2*e ≤ p-m+2*q := by linarith

theorem gap_coordinates (a b c d e : ℝ) :
    (a-b)+2*(b-c)+3*(c-d)+4*(d-e)+5*e=a+b+c+d+e := by ring

theorem largest_pair (a b c d e : ℝ) :
    a+b = (2/5)*(a+b+c+d+e)+(3/5)*((a-b)+2*(b-c))
         +(4/15)*(3*(c-d))+(1/10)*(4*(d-e)) := by ring

theorem slice_volume :
    ((5:ℝ)/11-2/5)^4/(24*(3/5)^2*(4/15)*(1/10))=9/234256 := by norm_num

theorem geometric_error (x : ℝ) (hl : 0 ≤ x) (hu : x ≤ 1/4) :
    0 ≤ 1/(1-x) - (1+x+x^2+x^3+x^4+x^5+x^6) ∧
    1/(1-x) - (1+x+x^2+x^3+x^4+x^5+x^6) ≤ x^6/3 := by
  have h : 0 < 1-x := by linarith
  constructor
  · rw [sub_nonneg, le_div_iff₀ h]
    nlinarith only [pow_nonneg hl 7]
  · rw [sub_le_iff_le_add, div_le_iff₀ h]
    nlinarith only [mul_nonneg (show 0 ≤ 1-4*x by linarith) (pow_nonneg hl 6)]

end SignCostChecks

#print axioms SignCostChecks.deletion_difference
#print axioms SignCostChecks.diagonal_recovery
#print axioms SignCostChecks.extension_margin
#print axioms SignCostChecks.even_complement
#print axioms SignCostChecks.balanced_coordinate
#print axioms SignCostChecks.single_lower
#print axioms SignCostChecks.single_upper
#print axioms SignCostChecks.pair_lower
#print axioms SignCostChecks.triple_excluded
#print axioms SignCostChecks.separated_sizes
#print axioms SignCostChecks.five_rows
#print axioms SignCostChecks.weighted_rows
#print axioms SignCostChecks.cost_four
#print axioms SignCostChecks.cost_two
#print axioms SignCostChecks.log_majorant
#print axioms SignCostChecks.parity_balance
#print axioms SignCostChecks.paid_cost
#print axioms SignCostChecks.nonnegative_case
#print axioms SignCostChecks.absolute_mass
#print axioms SignCostChecks.gap_coordinates
#print axioms SignCostChecks.largest_pair
#print axioms SignCostChecks.slice_volume
#print axioms SignCostChecks.geometric_error
