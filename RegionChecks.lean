import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp

/-!
Exponent inequalities for reciprocal sums and two divisor cutoffs.
The spectral estimate, the sieve argument, and analytic limits are external.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace RegionChecks

theorem mobius_split (z a b : ℝ) (hz : z*b=1) :
    2*a-z*a^2+z*(b-a)^2=b := by
  linear_combination (b-2*a)*hz

theorem reciprocal_change (q c x y k : ℝ)
    (hq : q ≠ 0) (hc : c ≠ 0) (h : x*c+y*q = 1+k*(c*q)) :
    x/q+y/c=1/(c*q)+k := by
  field_simp
  linarith

theorem reduced_numerator (d a b h j k : ℤ) :
    h*(j*(d*b)-k*(d*a)) = d*(h*(j*b-k*a)) := by ring

theorem reciprocal_pair (a b m n : ℤ) (h : a*m*n = b*(m+n)) :
    (a*m-b)*(a*n-b) = b^2 := by
  linear_combination a*h

theorem level_cost : -(1:ℝ)/2*(1-7/64)+1/4+7/64 = -11/128 := by norm_num

theorem dyadic_frequency (u v w : ℝ) (hw : 0 ≤ w)
    (h : u+v+2*w < 13/12) : u+v+w-1 < 1/12 := by linarith

theorem free_exponent (u v : ℝ) (h : v ≤ u) (hs : u+v ≤ 13/12) :
    3*v/2+u/3 ≤ 143/144 := by linarith

theorem lengths (u v w a : ℝ)
    (hw : 0 ≤ w) (hs : 1 ≤ u+v+w) (hu : u+w ≤ 7/12)
    (hv : v ≤ u) (ha : u/3 ≤ a) (ha' : a ≤ u/2) :
    u-a-v ≤ -1/36 ∧ 0 < u+a-v ∧ a ≤ u-a := by
  refine ⟨by linarith, ?_, by linarith⟩
  linarith

theorem lower_marker (u v w a : ℝ) (hv : v ≤ u) (ha : u/3 ≤ a)
    (hs : 1 ≤ u+v+w) (hc : u+v+2*w ≤ 13/12) :
    11/72 ≤ a := by linarith

theorem diagonal (u v w a : ℝ) (hw : 0 ≤ w)
    (h : u+v ≤ 13/12) (ha : 11/72 ≤ a) :
    u+v-(u+v+w-1+a)/2 ≤ 139/144 := by linarith

theorem zero_mode (u v : ℝ) (h : u+v ≤ 13/12) (hv : v ≤ u) :
    u+v-u/2 ≤ 13/16 := by linarith

theorem raw_spectral (a t v k p e : ℝ) :
    1-(t+a)-v+(k+t+a+v)-p +
      ((t+2*a-v)/2-t)/2+e =
    1+k-p-((t+a+v)-3*a)/4+e := by ring

theorem spectral_losses (u v w a h : ℝ)
    (ha : a ≤ 1/4) (hw : 0 ≤ w) (hs : u+v+2*w ≤ 13/12)
    (hh : h ≤ 2/3) :
    max (h+(u+v+w-1)-3*a) 0 ≤ 3*(1/4-a) ∧
    max (u+v-5*a) 0 ≤ 5*(1/4-a) := by
  constructor <;> apply max_le <;> linarith

theorem spectral_exponent (u v w a h : ℝ)
    (ha : a ≤ 1/4) (hw : 0 ≤ w) (hs : u+v+2*w < 13/12)
    (hh : h ≤ 2/3) :
    3*(u+v+a)/4+max (h+(u+v+w-1)-3*a) 0/8+
        7/128*max (u+v-5*a) 0 < 1-13/128*(1/4-a) := by
  obtain ⟨h₁,h₂⟩ := spectral_losses u v w a h ha hw hs.le hh
  linarith

theorem fraction_collision (u v w a : ℝ)
    (ha : 1/4 ≤ a) (hw : 0 ≤ w) (hu : u+w ≤ 7/12) :
    (u+v+w-1)+(u-a)-v ≤ -1/12 := by linarith

theorem fourth_algebra (u v w a : ℝ) :
    1-w-u-v+v+3/4*((u+v+w-1)+(u-a))+v/4+a/2 =
    (1-w+2*u+4*v-a)/4 := by ring

theorem fourth_second (u v w a : ℝ) :
    1-w-u-v+v+3/4*((u+v+w-1)+(u-a))+a =
    (1-w+3*(u+v)-u+a)/4 := by ring

theorem fourth_bounds (u v w a : ℝ)
    (ha : 1/4 ≤ a) (hw : 0 ≤ w) (hv : v ≤ u)
    (hm : a ≤ u/2) (hs : u+v < 13/12) :
    (1-w+2*u+4*v-a)/4 < 1 ∧
    (1-w+3*(u+v)-u+a)/4 < 191/192 := by
  constructor <;> linarith

theorem product_threshold (c : ℝ) : 2*c < 13/12 ↔ c < 13/24 := by
  constructor <;> intro h <;> linarith

theorem gain : (13:ℝ)/24-7/13 = 1/312 := by norm_num

theorem removed_rectangle (x y : ℝ) (hx : 1/2 ≤ x) (hy : 1/2 ≤ y)
    (hs : x+y < 13/12) : x < 7/12 ∧ y < 7/12 := by
  constructor <;> linarith

theorem diagonal_value (x y : ℝ) (hx : x ≤ 1) (hy : y ≤ 1)
    (h : 13/12 ≤ x+y) : (1-x)*(1-y) ≤ 121/576 := by
  have h₁ : 0 ≤ (1-x)+(1-y) := by linarith
  have h₂ : (1-x)+(1-y) ≤ 11/12 := by linarith
  nlinarith [sq_nonneg (x-y), mul_nonneg (sub_nonneg.mpr h₂)
    (show 0 ≤ 11/12+((1-x)+(1-y)) by linarith)]

theorem decay_gain : (121:ℝ)/576 < 36/169 := by norm_num

theorem singular_factor (p : ℝ) (hp : 2 < p) :
    (1-2/p)/(1-1/p)^2 = 1-1/(p-1)^2 := by
  have h1 : p-1 ≠ 0 := by linarith
  have h2 : p ≠ 0 := by linarith
  field_simp
  ring

theorem shared_factor (p : ℝ) (hp : 2 < p) :
    (1-1/p)/(1-1/p)^2 = (1-1/(p-1)^2)*((p-1)/(p-2)) := by
  have h : p-1 ≠ 0 := by linarith
  have h' : p-2 ≠ 0 := by linarith
  have h'' : p ≠ 0 := by linarith
  field_simp
  ring

theorem residual_covariance (a b l : ℝ) (ha : l ≤ a) (hb : l ≤ b) :
    min a b - min a l - min b l + min l l = min a b - l := by
  rw [min_eq_right ha, min_eq_right hb, min_self]
  ring

end RegionChecks

#print axioms RegionChecks.mobius_split
#print axioms RegionChecks.reciprocal_change
#print axioms RegionChecks.reduced_numerator
#print axioms RegionChecks.reciprocal_pair
#print axioms RegionChecks.level_cost
#print axioms RegionChecks.dyadic_frequency
#print axioms RegionChecks.free_exponent
#print axioms RegionChecks.lengths
#print axioms RegionChecks.lower_marker
#print axioms RegionChecks.diagonal
#print axioms RegionChecks.zero_mode
#print axioms RegionChecks.raw_spectral
#print axioms RegionChecks.spectral_losses
#print axioms RegionChecks.spectral_exponent
#print axioms RegionChecks.fraction_collision
#print axioms RegionChecks.fourth_algebra
#print axioms RegionChecks.fourth_second
#print axioms RegionChecks.fourth_bounds
#print axioms RegionChecks.product_threshold
#print axioms RegionChecks.gain
#print axioms RegionChecks.removed_rectangle
#print axioms RegionChecks.diagonal_value
#print axioms RegionChecks.decay_gain
#print axioms RegionChecks.singular_factor
#print axioms RegionChecks.shared_factor
#print axioms RegionChecks.residual_covariance
