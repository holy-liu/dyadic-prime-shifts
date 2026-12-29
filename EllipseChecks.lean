import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp

/-!
Finite inequalities for an extra divisor interval in the clipped test.
The spectral law, translate estimates and passage to limits are external.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace EllipseChecks

theorem partition_gain (a b u v : ℝ) (hu : 0 < u) (hv : 0 < v) :
    a^2/u+b^2/v-(a+b)^2/(u+v) = (v*a-u*b)^2/(u*v*(u+v)) := by
  have hh : 0 < u+v := by linarith
  field_simp
  ring

theorem partition_order (a b u v : ℝ) (hu : 0 < u) (hv : 0 < v) :
    (a+b)^2/(u+v) ≤ a^2/u+b^2/v := by
  apply sub_nonneg.mp
  rw [partition_gain a b u v hu hv]
  exact div_nonneg (sq_nonneg _) (mul_nonneg (mul_nonneg hu.le hv.le) (by linarith))

theorem one_interval (b c : ℝ) :
    (b^2/(1/24)+(c-b)^2/(1/2-1/24))/2 =
    c^2+144/11*(b-c/12)^2 := by ring

theorem residual_direction (r d : ℝ) (hd : 0 < d) (h : d < r) :
    0 < r-d ∧ r-d ≤ r := by constructor <;> linarith

theorem band_covariance (c u v : ℝ) (hu : u ≤ c) (hv : v ≤ c) :
    min c u-min c v=u-v := by rw [min_eq_right hu, min_eq_right hv]

theorem gram_residual (r d : ℝ) : r-2*d+d=r-d := by ring

theorem factor_clip (h d g v u s : ℝ) :
    (h-2*u)*d*g^2+u^2*g^2-2*u*s*g*v+s^2*v^2-
    ((d-u)*g+s*v)^2 = d*((h-d)*g^2-2*s*g*v) := by ring

theorem complete_clip (h d g v u s : ℝ) (hd : 0 ≤ d) (hh : d < h) :
    ((d-u)*g+s*v)^2 ≤
      (h-2*u)*d*g^2+u^2*g^2-2*u*s*g*v+s^2*h/(h-d)*v^2 := by
  have hp : 0 < h-d := by linarith
  apply le_of_mul_le_mul_right _ hp
  field_simp
  nlinarith only [mul_nonneg hd (sq_nonneg ((h-d)*g-s*v))]

theorem first_minimum (d u s m : ℝ) (hm : 0 < m) :
    d*m*s^2-2*u*d*s = d*m*(s-u/m)^2-d*u^2/m := by
  field_simp
  ring

theorem second_minimum (h x r a : ℝ) (hr : 0 < r) :
    (h-2*a)*x+r*a^2 = h*x-x^2/r+r*(a-x/r)^2 := by
  field_simp
  ring

theorem relax_radius (h x r v e : ℝ) (hr : 0 < r) (hv : r ≤ v)
    (he : 8*e ≤ h*x-x^2/r) : 8*e ≤ h*x-x^2/v := by
  have hp : 0 < v := by linarith
  have h' : x^2 / v ≤ x^2 / r := by
    field_simp
    nlinarith only [mul_nonneg (sq_nonneg x) (sub_nonneg.mpr hv)]
  linarith

theorem ellipse_form (h x r e : ℝ) (hr : 0 < r)
    (he : 8*e ≤ h*x-x^2/r) :
    (x-h*r/2)^2+8*r*e ≤ (h*r/2)^2 := by
  field_simp at he
  nlinarith

theorem axis_range (h x r e : ℝ) (hr : 0 < r)
    (hx : 0 < x) (he : 0 ≤ e) (h1 : 8*e ≤ h*x-x^2/r) :
    x ≤ h*r := by
  field_simp at h1
  apply le_of_mul_le_mul_right _ hx
  nlinarith [mul_nonneg hr.le he]

theorem linear_completion (h x r k : ℝ) (hr : 0 < r) (hk : 0 < k) :
    r*(1+k*h/4)^2/(2*k)-(x/2+k*(h*x-x^2/r)/8) =
    k/(8*r)*(x-r*(4+k*h)/(2*k))^2 := by
  field_simp
  ring

theorem linear_support (h x r e k : ℝ) (hr : 0 < r)
    (hk : 0 < k) (he : 8*e ≤ h*x-x^2/r) :
    x/2+k*e ≤ r*(1+k*h/4)^2/(2*k) := by
  have h1 := linear_completion h x r k hr hk
  have hn : 0 ≤ k/(8*r)*(x-r*(4+k*h)/(2*k))^2 :=
    mul_nonneg (div_nonneg hk.le (by linarith)) (sq_nonneg _)
  nlinarith only [h1, hn, mul_le_mul_of_nonneg_left he hk.le]

theorem rescale_axis (h r y : ℝ) (hr : 0 < r) :
    (h*(r*h*y)-(r*h*y)^2/r)/8 = r*h^2/8*y*(1-y) := by
  field_simp

theorem quartic (a d x k v b : ℝ) :
    b-a*x-k*(d*x*(1-x))-v*(d*x*(1-x))^2 =
    b+(-a-k*d)*x+(k*d-v*d^2)*x^2+2*v*d^2*x^3-v*d^2*x^4 := by ring

theorem secant_gap (x y t : ℝ) (hx : 0 < x) (hy : 0 < y)
    (ht : 0 ≤ t) (ht' : t ≤ 1) :
    1/((1-t)*x+t*y) ≤ (1-t)/x+t/y := by
  have hp : 0 < (1-t)*x+t*y := by
    rcases eq_or_lt_of_le ht with h | h
    · rw [← h]
      simpa using hx
    · exact add_pos_of_nonneg_of_pos (mul_nonneg (by linarith) hx.le) (mul_pos h hy)
  field_simp
  nlinarith only [mul_nonneg (mul_nonneg ht (sub_nonneg.mpr ht')) (sq_nonneg (x-y))]

theorem linear_product (a b c d : ℝ) :
    a*c+(a*(d-c)+c*(b-a))/2+(b-a)*(d-c)/3 =
    ((2*a+b)*c+(a+2*b)*d)/6 := by ring

theorem radius_bound :
    (1:ℝ)/2-1/(24*(10089/1000)*(395564804/1000000000)) <
    48955946/100000000 := by norm_num

theorem intercept_bound :
    (33191792:ℝ)/1000000000+5/2-(48955946/100000000)*
      (1+(400274/1000000)*(10089/1000)/4)^2/(2*(400274/1000000)) >
    6355284/100000000 := by norm_num

theorem zero_bound :
    (33191792:ℝ)/1000000000+5/2-(48955946/100000000)*(10089/1000)/2 >
    6360909/100000000 := by norm_num

theorem conditional_margin (p n e : ℝ)
    (h : 6355284/100000000 < p+n-400274/1000000*e)
    (hn : n-400274/1000000*e ≤ 340367/10000000) :
    2951614/100000000 < p := by linarith

theorem deleted_margin (p n e q : ℝ)
    (h : 6355284/100000000 < p+n-400274/1000000*e)
    (hn : n-q ≤ 333149/10000000)
    (hq : q-400274/1000000*e ≤ 3023794/100000000) :
    0 < p := by linarith

end EllipseChecks

#print axioms EllipseChecks.partition_gain
#print axioms EllipseChecks.partition_order
#print axioms EllipseChecks.one_interval
#print axioms EllipseChecks.residual_direction
#print axioms EllipseChecks.band_covariance
#print axioms EllipseChecks.gram_residual
#print axioms EllipseChecks.factor_clip
#print axioms EllipseChecks.complete_clip
#print axioms EllipseChecks.first_minimum
#print axioms EllipseChecks.second_minimum
#print axioms EllipseChecks.relax_radius
#print axioms EllipseChecks.ellipse_form
#print axioms EllipseChecks.axis_range
#print axioms EllipseChecks.linear_completion
#print axioms EllipseChecks.linear_support
#print axioms EllipseChecks.rescale_axis
#print axioms EllipseChecks.quartic
#print axioms EllipseChecks.secant_gap
#print axioms EllipseChecks.linear_product
#print axioms EllipseChecks.radius_bound
#print axioms EllipseChecks.intercept_bound
#print axioms EllipseChecks.zero_bound
#print axioms EllipseChecks.conditional_margin
#print axioms EllipseChecks.deleted_margin
