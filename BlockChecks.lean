import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-!
Finite steps for the full block of clipped shifts. The Fourier group counts,
Haar limits and analytic estimates on primes are written proofs.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace BlockChecks

theorem leftover_patterns (k singles excess : ℕ)
    (h : 2*k+excess+singles = 2*k+2) (hne : 0 < singles) :
    (singles = 2 ∧ excess = 0) ∨ (singles = 1 ∧ excess = 1) := by omega

theorem forced_band (k a b i j : ℕ) (hk : k % 2 = 1)
    (ha : 2*a+i = k+1) (hb : 2*b+j = k+1) (hs : i+j = 2) :
    (i = 2 ∧ j = 0) ∨ (i = 0 ∧ j = 2) := by omega

theorem opposite_signs (k p q : ℕ)
    (hp : k+p = k+1) (hq : k+q = k+1) : p = 1 ∧ q = 1 := by omega

theorem boundary_power (i K L : ℕ) (hl : i ≤ L)
    (h : ¬ ((i ≤ K ∧ i+1 ≤ K) ∨ (K < i ∧ i+1 ≤ L))) :
    i = K ∨ i = L := by omega

theorem power_as_difference (i : ℕ) : 2^(i+1)-2^i = (2:ℤ)^i := by
  rw [pow_succ]
  ring

theorem double_last (a b c m : ℕ) (ha : a ≤ m) (hb : b ≤ m)
    (hc : 2*m ≤ c) (he : a+b = c) : a = m ∧ b = m ∧ c = 2*m := by omega

theorem coefficient_cost (Y M n : ℝ) (hy : 0 < Y) :
    n*(M/Y^2)^2+4*(M/Y)^2 = M^2*(n/Y^4+4/Y^2) := by
  field_simp

theorem within_row_constants (b c z : ℝ) :
    2*(b*(1-(1+c/2)*z)) + (-b*z*c*(c+1)/2)
      = b/2*(4-z*(c^2+3*c+4)) := by ring

theorem fourth_conditional (r : ℝ) :
    (r/2)^2 - ((1+r)/2)/2 = (r^2-r-1)/4 := by ring

theorem fourth_tail_poly (r c : ℝ) :
    (r+c)*r*((r+c)^2-(r+c)-1) =
    r^4+(3*c-1)*r^3+(3*c^2-2*c-1)*r^2+(c^3-c^2-c)*r := by ring

theorem fourth_tail_mean (c : ℝ) :
    24+6*(3*c-1)+2*(3*c^2-2*c-1)+(c^3-c^2-c) =
    c^3+5*c^2+13*c+16 := by ring

theorem fourth_test (p u a : ℝ) (hu : 1.40682 ≤ u)
    (h : (u*p)^2 ≤ 2*a) : 0.98957*p^2 ≤ a := by
  have h₀ : (1.40682:ℝ)^2 ≤ u^2 := by nlinarith
  rw [mul_pow] at h
  nlinarith [mul_le_mul_of_nonneg_right h₀ (sq_nonneg p)]

def clip (x : ℝ) := min 5 (max (-5) x)

theorem clipped_product (x : ℝ) :
    x*clip x-(clip x)^2 = 5*(max (x-5) 0 + max (-x-5) 0) := by
  unfold clip
  rcases le_total x (-5) with h|h
  · rw [max_eq_left h, min_eq_right (by norm_num : (-5:ℝ) ≤ 5),
      max_eq_right (by linarith : x-5 ≤ 0), max_eq_left (by linarith : 0 ≤ -x-5)]
    ring
  · rw [max_eq_right h, max_eq_right (by linarith : -x-5 ≤ 0)]
    rcases le_total x 5 with k|k
    · rw [min_eq_right k, max_eq_right (by linarith : x-5 ≤ 0)]
      ring
    · rw [min_eq_left k, max_eq_left (by linarith : 0 ≤ x-5)]
      ring

theorem tail_difference (x : ℝ) :
    x = clip x + max (x-5) 0 - max (-x-5) 0 := by
  unfold clip
  rcases le_total x (-5) with h|h
  · rw [max_eq_left h, min_eq_right (by norm_num : (-5:ℝ) ≤ 5),
      max_eq_right (by linarith : x-5 ≤ 0), max_eq_left (by linarith : 0 ≤ -x-5)]
    ring
  · rw [max_eq_right h, max_eq_right (by linarith : -x-5 ≤ 0)]
    rcases le_total x 5 with k|k
    · rw [min_eq_right k, max_eq_right (by linarith : x-5 ≤ 0)]
      ring
    · rw [min_eq_left k, max_eq_left (by linarith : 0 ≤ x-5)]
      ring

theorem gaussian_cost (b z : ℝ) (hb : 0 < b) :
    b^2*(1-(1+5/b)*z)+10*(b*z/4) = b^2*(1-(1+(5/b)/2)*z) := by
  field_simp
  ring

theorem upper_estimate (u h h₀ n m a b v : ℝ)
    (ht : 5*b + (h₀+10*a) + u = h+5*(m+n))
    (hm : b+v*a ≤ m) :
    n ≤ (u+h₀-h)/5+(2-v)*a := by linarith

theorem requested_margin (u h h₀ e n : ℝ)
    (hu : u+h₀-h-2.00137*e ≤ 0.099749)
    (ht : n ≤ (u+h₀-h)/5+0.01408676) :
    n-0.400274*e < 0.0340367 := by linarith

theorem joint_clip (h h₀ x e r : ℝ) (hr : 0 < r)
    (he : e+x^2 ≤ r/4*(2*h-2*(1-r)*h₀)) :
    (1-r)*h₀ + 2/r*(e+x^2) ≤ h := by
  field_simp
  nlinarith

theorem complete_charge (r x e : ℝ) (hr : 0 < r) :
    2/r*(e+x^2) + 5*x = 2/r*(e+(x+5*r/4)^2)-25*r/8 := by
  field_simp
  ring

theorem split_obstruction (p u h h₀ m n a b x e r : ℝ)
    (hr : 0 < r)
    (ht : 5*b+h₀+10*a+u = h+5*(m+n))
    (hp : p = x+m-n) (hm : b+(1-r)*a ≤ m)
    (hh : (1-r)*h₀+2/r*(e+x^2) ≤ h) :
    5*b-r*(h₀+10*a+25/8)+2/r*(e+(x+5*r/4)^2) ≤ 5*p+u := by
  linarith [complete_charge r x e hr]

theorem positive_square (r q s : ℝ) (hq : 0 ≤ q)
    (hr : 3.9538093+4.019128*q ≤ r)
    (h : r^2 ≤ 3.8436242*s) :
    4.06715+8.2686*q+4.2026*q^2 < s := by
  have hc : (3.9538093+4.019128*q)^2 ≤ r^2 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hr)
      (show 0 ≤ r+(3.9538093+4.019128*q) by linarith)]
  nlinarith [sq_nonneg q]

theorem signed_margin (p u q : ℝ)
    (h : 3.953809+4.01912*q ≤ 5*p+u)
    (hu : u-4.01912*q ≤ 3.95) : 0.0007618 ≤ p := by linarith

end BlockChecks

#print axioms BlockChecks.leftover_patterns
#print axioms BlockChecks.forced_band
#print axioms BlockChecks.opposite_signs
#print axioms BlockChecks.boundary_power
#print axioms BlockChecks.power_as_difference
#print axioms BlockChecks.double_last
#print axioms BlockChecks.coefficient_cost
#print axioms BlockChecks.within_row_constants
#print axioms BlockChecks.fourth_conditional
#print axioms BlockChecks.fourth_tail_poly
#print axioms BlockChecks.fourth_tail_mean
#print axioms BlockChecks.fourth_test
#print axioms BlockChecks.clipped_product
#print axioms BlockChecks.tail_difference
#print axioms BlockChecks.gaussian_cost
#print axioms BlockChecks.upper_estimate
#print axioms BlockChecks.requested_margin
#print axioms BlockChecks.joint_clip
#print axioms BlockChecks.complete_charge
#print axioms BlockChecks.split_obstruction
#print axioms BlockChecks.positive_square
#print axioms BlockChecks.signed_margin
