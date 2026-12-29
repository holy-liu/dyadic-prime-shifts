import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp

/-!
Finite steps for the restriction of centered dyadic multipliers.
No distribution theorem for primes or divisor sums is assumed in these lemmas.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace SiftedChecks

theorem class_factor (p : ℝ) (hp : 2 ≤ p) :
    (p-2)/(p-1) = 1-1/(p-1) := by
  have h : p-1 ≠ 0 := by linarith
  field_simp
  ring

theorem crt_left (z h u w q b c : ℤ) (hu : w*z*u=1+q*c) :
    z*(-h*u*w+b*q)+h=q*(z*b-h*c) := by
  linear_combination -h*hu

theorem crt_right (g z h r u w q v t : ℤ) (hv : g*z*q*v=1+w*t) :
    g*z*(-h*u*w+r*v*q)-r=w*(r*t-g*z*h*u) := by
  linear_combination r*hv

theorem variation_bound (a b w : ℝ) (hw : 0 ≤ w) (hw' : w ≤ 1) :
    2*w*a*b ≤ a^2+b^2 := by
  nlinarith only [mul_nonneg hw (sq_nonneg (a-b)),
    mul_nonneg (sub_nonneg.mpr hw') (add_nonneg (sq_nonneg a) (sq_nonneg b))]

theorem local_product_step (a b d e : ℝ)
    (hc : a ≤ b+e) (hb : b ≤ 1) (hd : 0 ≤ d) :
    a ≤ b*(1-d)+(e+d) := by
  nlinarith only [hc, mul_nonneg (sub_nonneg.mpr hb) hd]

theorem retained_factor (a b d e : ℝ)
    (hc : a ≤ b+e) (he : 0 ≤ e) (hd : 0 ≤ d) (hd' : d ≤ 1) :
    a*(1-d) ≤ b*(1-d)+e := by
  nlinarith [mul_le_mul_of_nonneg_right hc (sub_nonneg.mpr hd'),
    mul_nonneg he hd]

theorem prime_divisor_count (p s m y : ℝ) (hp : 0 < p) (hy : 0 < y)
    (h : s ≤ y/p+1) (hm : m ≤ s/y) : m ≤ 1/p+1/y := by
  have h1 := div_le_div_of_nonneg_right h hy.le
  have he : (y/p+1)/y=1/p+1/y := by
    field_simp
  linarith

theorem centering (a b c : ℝ) :
    a*b-c*b=(a-c)*b := by ring

theorem mixed_residual (a b c : ℝ) :
    a^2-(a-b)^2=2*a*b-b^2 ∧
    (a-b)*(a-c)=a^2-a*c-b*a+b*c := by constructor <;> ring

theorem residual_mass (t : ℝ) : 1-2*t+t=1-t := by ring

theorem real_shift_sum (y x d n : ℝ) (hx : 0 < x)
    (hy : 0 < y) (hd : 0 < d) :
    (y/d)*y*n/(x*y)=2*((y/(2*x))*n/d) := by
  field_simp

theorem one_sided_identity (t f q r : ℝ) (h : t+q=f+r) :
    t/2+q/2=(f+5)/2-5/2+r/2 := by linarith

theorem clip_chord (x : ℝ) (h : 0 ≤ x) (hh : x ≤ 10) :
    x^2 ≤ 10*x := by
  nlinarith [mul_nonneg h (sub_nonneg.mpr hh)]

theorem centered_norm (y a r : ℝ) (hr : 0 < r) :
    r^2*(y^2-2*(a/r)*y)+(a/r)^2*r^2=(r*y-a)^2 := by
  field_simp
  ring

theorem variance_charge (r m e z : ℝ) (hr : 0 ≤ r)
    (hm : m ≤ 20*z) (he : 4*e ≤ r*m-(2*z)^2) :
    e ≤ 5*r*z-z^2 := by
  nlinarith [mul_le_mul_of_nonneg_left hm hr]

theorem ellipse (e z : ℝ) (h : e ≤ 5*(5/11)*z-z^2) :
    e+(z-25/22)^2 ≤ (25/22)^2 := by linarith

theorem quadratic_charge (e z : ℝ) (he : 0 ≤ e)
    (h : e ≤ 5*(5/11)*z-z^2) :
    0.44*e+0.085184*e^2 ≤ z := by
  have h1 : 0.44*e ≤ z := by linarith [sq_nonneg z]
  have h2 : 0 ≤ z+0.44*e := by linarith
  nlinarith [mul_nonneg (sub_nonneg.mpr h1) h2]

theorem cost_identity (a m b : ℝ) :
    b*(a+m)/2-6/11*b*m/2=b*(a+5/11*m)/2 := by ring

theorem offset (b z : ℝ) :
    b/2*(z/2+5/11*(z/2)*(5/b+3/2)*4096/4095) =
    b*z/4*(1+5/11*(5/b+3/2)*4096/4095) := by ring

theorem lower_rounding (beta n : ℝ) (h : 1.278488746030 < beta)
    (hn : 0.0094060921048 < n) :
    0.1472557053 < beta-25/22+6/11*n := by linarith

theorem energy_replacement (e : ℝ) (h : 0 ≤ e) :
    0.400274*e ≤ 0.44*e+0.085184*e^2 := by
  nlinarith [sq_nonneg e]

theorem conditional_prime (p n e : ℝ)
    (h : 0.1472557053 < p+n-0.400274*e)
    (hu : n-0.400274*e ≤ 0.0340367) :
    0.1132190053 < p := by linarith

theorem deleted_upper (n r e : ℝ)
    (hn : n-r < 0.0312452623)
    (hr : r-0.400274*e ≤ 0.0027914377) :
    n-0.400274*e < 0.0340367 := by linarith

theorem deleted_positive (p n r k : ℝ)
    (h : 0.1472557053 < p+n-k)
    (hn : n-r < 0.0312452623) (hr : r-k ≤ 0.1160104430) :
    0 < p := by linarith

end SiftedChecks

#print axioms SiftedChecks.class_factor
#print axioms SiftedChecks.crt_left
#print axioms SiftedChecks.crt_right
#print axioms SiftedChecks.variation_bound
#print axioms SiftedChecks.local_product_step
#print axioms SiftedChecks.retained_factor
#print axioms SiftedChecks.prime_divisor_count
#print axioms SiftedChecks.centering
#print axioms SiftedChecks.mixed_residual
#print axioms SiftedChecks.residual_mass
#print axioms SiftedChecks.real_shift_sum
#print axioms SiftedChecks.one_sided_identity
#print axioms SiftedChecks.clip_chord
#print axioms SiftedChecks.centered_norm
#print axioms SiftedChecks.variance_charge
#print axioms SiftedChecks.ellipse
#print axioms SiftedChecks.quadratic_charge
#print axioms SiftedChecks.cost_identity
#print axioms SiftedChecks.offset
#print axioms SiftedChecks.lower_rounding
#print axioms SiftedChecks.energy_replacement
#print axioms SiftedChecks.conditional_prime
#print axioms SiftedChecks.deleted_upper
#print axioms SiftedChecks.deleted_positive
