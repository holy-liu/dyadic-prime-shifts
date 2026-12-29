import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/-!
Scalar and finite checks used in the rational-arc argument.
The zero-density input and the limiting arguments are outside this file.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace ArcChecks
open Finset

theorem box_exponents (a b : ℝ) (ha : 0 ≤ a)
    (h : 2*a+b < 5/6) :
    9*a/4+3*b/2 < 1.25 ∧ 3*(a+b)/4 < 0.625 := by
  constructor <;> linarith

theorem density_slack :
    (1.27:ℝ)+0.65-2 = -0.08 ∧
    (0.01:ℝ)-0.08/2 = -0.03 ∧
    (0.01:ℝ)-1/2+(1.27-1) = -0.22 := by
  norm_num

theorem orbit_variance (r m k d : ℝ) (hr : 0 < r) (hk : 0 ≤ k)
    (hd : 0 ≤ d) (hm : m = r*k + d) :
    d*(k+1-m/r)^2+(r-d)*(k-m/r)^2 ≤ m := by
  have h : m/r = k+d/r := by
    rw [hm, add_div, mul_div_cancel_left₀ _ hr.ne']
  rw [h]
  have he : r*(d/r) = d := mul_div_cancel₀ _ hr.ne'
  have hl : 0 ≤ d * (d/r) := by positivity
  have hi : 0 ≤ r*k := by positivity
  nlinarith only [hm, hl, hi, he, congrArg (fun z : ℝ => z*(d/r)) he]

theorem negative_transfer (t u err : ℝ) (hu : 0 ≤ u) (he : 0 ≤ err)
    (h : u-t ≤ err) : max (-t) 0 ≤ err :=
  max_le (by linarith) he

theorem gram_identity {ι : Type*} (s : Finset ι) (x y : ι → ℝ) :
    ∑ i ∈ s, (x i+y i)^2 =
    ∑ i ∈ s, x i^2 + 2*(∑ i ∈ s, x i*y i) + ∑ i ∈ s, y i^2 := by
  rw [mul_sum, ← sum_add_distrib, ← sum_add_distrib]
  exact sum_congr rfl (fun i _ => by ring)

theorem large_extra (d q e l v w r : ℝ) (hd : 0 < d)
    (hr : 0 < r) (hq : q = l*w) (hv : q = d*v)
    (hb : l^2 ≤ (d*e)*r) (he' : e ≤ l) (hl : 0 < l)
    (hs : r^2 < v) : r < w := by
  have h1 : l ≤ d*r := by
    apply le_of_mul_le_mul_left _ hl
    have h2 := mul_le_mul_of_nonneg_left he' (le_of_lt hd)
    have h3 := mul_le_mul_of_nonneg_right h2 (le_of_lt hr)
    nlinarith only [hb,h3]
  by_contra h
  have h2 := mul_le_mul_of_nonneg_left (le_of_not_gt h) (le_of_lt hl)
  have h3 := mul_le_mul_of_nonneg_right h1 (le_of_lt hr)
  have h4 := mul_lt_mul_of_pos_left hs hd
  nlinarith only [hq,hv,h2,h3,h4]

theorem determinant_count (n k d : ℝ) (hd : 0 < d) (hk : k ≤ n/d) :
    2*k*d ≤ 2*n := by
  linarith only [(le_div_iff₀ hd).mp hk]

theorem tail_localization (g a b n m e f : ℝ) (h : n = g*a+m)
    (hw : a+b = 1) (hc : e = f) :
    n-0.400274*e = g+(m-g*b-0.400274*f) := by
  rw [h, hc, show a = 1-b by linarith]
  ring

theorem original_bound (n g rem : ℝ) (hg : g ≤ 0.009406093)
    (h : n = g+rem) (hr : rem ≤ 0.02463060) :
    n < 0.0340367 := by
  linarith

theorem simultaneous_bound (n g rem p : ℝ) (hg : g ≤ 0.00942988)
    (h : n = g+rem) (hr : rem ≤ 0.0246068)
    (hl : 0.0340617 ≤ p+n) :
    n < 0.0340367 ∧ 0.000025 < p := by
  constructor <;> linarith

end ArcChecks

#print axioms ArcChecks.box_exponents
#print axioms ArcChecks.density_slack
#print axioms ArcChecks.orbit_variance
#print axioms ArcChecks.negative_transfer
#print axioms ArcChecks.gram_identity
#print axioms ArcChecks.large_extra
#print axioms ArcChecks.determinant_count
#print axioms ArcChecks.tail_localization
#print axioms ArcChecks.original_bound
#print axioms ArcChecks.simultaneous_bound
