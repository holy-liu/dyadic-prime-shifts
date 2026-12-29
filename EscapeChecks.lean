import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp

/-!
Algebra for localizing the shift tests and predicting the clipped tail.
The distribution estimates, the support approximation and the passage
to the limit are written arguments.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace EscapeChecks

theorem conditional_factor (c w y x p : ℝ)
    (hc : 0 < c) (hx : 0 < x) :
    c/2*(w*y^2/(x*c^2)*p) = (w/c)*y^2/(2*x)*p := by
  field_simp

theorem weighted_gram (s b m : ℝ) (hs : 0 ≤ s) (hb : 0 ≤ b) (hm : 0 ≤ m)
    (h : (2*s)^2 ≤ m*(b*s)) :
    4*s ≤ m*b := by
  rcases eq_or_lt_of_le hs with k | k
  · rw [← k]
    simpa only [mul_zero] using mul_nonneg hm hb
  · apply le_of_mul_le_mul_right _ k
    nlinarith

theorem shift_cost (a b k z : ℝ)
    (ha : 0 ≤ a) (hb : b ≤ k) (h : 4*z ≤ b*a) : 4*z ≤ k*a := by
  exact h.trans (mul_le_mul_of_nonneg_right hb ha)

theorem two_errors (a b : ℝ) : (a+b)^2 ≤ 2*(a^2+b^2) := by
  nlinarith [sq_nonneg (a-b)]

theorem absorb_error (a b e : ℝ) (h : (a-b)^2 ≤ e) :
    799/100*b^2 ≤ 7999/1000*a^2+8000*e := by
  have he := mul_le_mul_of_nonneg_left h (by norm_num : (0:ℝ) ≤ 8000)
  nlinarith [sq_nonneg (a+999*(a-b)), sq_nonneg a, sq_nonneg (a-b)]

theorem two_positions (u v x y : ℝ) :
    (u*x+v*y)^2+(u*y-v*x)^2 = (u^2+v^2)*(x^2+y^2) := by ring

theorem inner_outer (f h a b : ℝ) (hp : f+h ≥ 8*(a+b))
    (hf : f ≤ 8*a) : 8*b ≤ h := by linarith

theorem clip_law (t : ℝ) :
    t*max (-5) (min 5 t) = (max (-5) (min 5 t))^2 +
      5*(max (t-5) 0+max (-t-5) 0) := by
  rcases le_total t (-5) with h | h
  · rw [min_eq_right (by linarith : t ≤ 5), max_eq_left h,
        max_eq_right (by linarith : t-5 ≤ 0), max_eq_left (by linarith : 0 ≤ -t-5)]
    ring
  rcases le_total t 5 with h' | h'
  · rw [min_eq_right h', max_eq_right h, max_eq_right (by linarith : t-5 ≤ 0),
        max_eq_right (by linarith : -t-5 ≤ 0)]
    ring
  · rw [min_eq_left h', max_eq_right (by norm_num : (-5:ℝ) ≤ 5),
        max_eq_left (by linarith : 0 ≤ t-5), max_eq_right (by linarith : -t-5 ≤ 0)]
    ring

theorem defect_identity (t f p m u : ℝ) (h : t*f = f^2+5*(p+m)) :
    t^2 = (t-u*f)^2+(2*u-u^2)*f^2+10*u*(p+m) := by
  linear_combination 2*u*h

theorem cancel_target (a p b c g : ℝ) (h : a*g = 1) :
    p-b-a*(c+g*p) = -b-a*c := by
  linear_combination -p*h

theorem separate_mean (d c d0 c0 u : ℝ) :
    (d-u*c)^2 = (d0-u*c0)^2 + ((d-d0)-u*(c-c0))^2 +
      2*(d0-u*c0)*((d-d0)-u*(c-c0)) := by ring

theorem dual_square (p q d c u : ℝ) :
    (p*u^2+q)*(p*(d-u*c)^2+q*c^2) =
    p*q*d^2+((p*u^2+q)*c-p*u*d)^2 := by ring

theorem gram_cost (d c : ℝ) :
    3.69*d^2 ≤ 7.99*(d-7/6*c)^2+20*(7/6)*0.400274*c^2 := by
  have h := dual_square 7.99 (20*(7/6)*0.400274) d c (7/6)
  nlinarith [sq_nonneg ((7.99*(7/6)^2+20*(7/6)*0.400274)*c-7.99*(7/6)*d),
             sq_nonneg d]

theorem tail_energy (v h r n p b u z h0 n0 : ℝ)
    (hu : 0 ≤ u) (hp : 0 ≤ p)
    (he : v+b = r+(2*u-u^2)*(2*h-h0)+20*u*(n-n0/2+p)) :
    20*u*(n-z) ≤ v+2*(2*u-u^2)*(h0-h)-r-20*u*z +
      b-(2*u-u^2)*h0+10*u*n0 := by
  nlinarith [mul_nonneg hu hp]

theorem sufficient (n z q test budget a : ℝ)
    (ha : 0 < a) (h : a*(n-z-q) ≤ test-budget)
    (ht : test ≤ budget) : n-z ≤ q := by
  by_contra! hn
  have hx := mul_pos ha (show 0 < n-z-q by linarith)
  linarith

theorem rational_factor : (2:ℝ)*(2*(7/6)-(7/6)^2) = 35/18 := by norm_num

theorem rational_budget (h b n : ℝ)
    (hh : 1.6815317637 ≤ h) (hb : b ≤ 1.9218120558)
    (hn : n ≤ 0.0094060922) :
    0.3974624 < 20*(7/6)*(0.0340367-n/2)-b+35/36*h := by linarith

theorem inverse_budget (h b n a : ℝ)
    (hh : 1.6815317637 ≤ h) (hb : b ≤ 1.9218120558)
    (hn : n ≤ 0.0094060922) (hl : 1.08234961 ≤ a)
    (hu : a ≤ 1.08234962) :
    0.3833018 < 20*a*(0.0340367-n/2)-b+(2*a-a^2)*h := by
  have h1 : 0.99321853 ≤ 2*a-a^2 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hl) (sub_nonneg.mpr hu)]
  have h2 := mul_le_mul h1 hh (by norm_num) (show 0 ≤ 2*a-a^2 by linarith)
  have h3 := mul_le_mul hl (show 0.0340367-0.0094060922/2 ≤ 0.0340367-n/2 by linarith)
    (by norm_num) (show 0 ≤ a by linarith)
  linarith

theorem retained_gain (v h d e t : ℝ)
    (hd : 3.69*d ≤ 7.99*e+20*(7/6)*0.400274*t) :
    v+35/18*h-7.99*e-20*(7/6)*0.400274*t ≤ v+35/18*h-3.69*d := by
  linarith

end EscapeChecks

#print axioms EscapeChecks.conditional_factor
#print axioms EscapeChecks.weighted_gram
#print axioms EscapeChecks.shift_cost
#print axioms EscapeChecks.two_errors
#print axioms EscapeChecks.absorb_error
#print axioms EscapeChecks.two_positions
#print axioms EscapeChecks.inner_outer
#print axioms EscapeChecks.clip_law
#print axioms EscapeChecks.defect_identity
#print axioms EscapeChecks.cancel_target
#print axioms EscapeChecks.separate_mean
#print axioms EscapeChecks.dual_square
#print axioms EscapeChecks.gram_cost
#print axioms EscapeChecks.tail_energy
#print axioms EscapeChecks.sufficient
#print axioms EscapeChecks.rational_factor
#print axioms EscapeChecks.rational_budget
#print axioms EscapeChecks.inverse_budget
#print axioms EscapeChecks.retained_gain
