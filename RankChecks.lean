import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-!
Finite algebra for the signed layer masses and the rank-by-rank clipped bound.
The real scalar identity for centering applies to each real and imaginary part.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace RankChecks
open Finset
variable {ι : Type*}

theorem two_signs (x : ℝ) : max x 0 + max (-x) 0 = |x| := by
  rcases le_total 0 x with h | h
  · rw [abs_of_nonneg h, max_eq_left h, max_eq_right (neg_nonpos.mpr h), add_zero]
  · rw [abs_of_nonpos h, max_eq_right h, max_eq_left (neg_nonneg.mpr h), zero_add]

theorem kernel_identity (p q : ℝ) :
    (1+(p+q)^2 - (1+(p-q)^2))^2 = 16*p^2*q^2 := by ring

theorem kernel_quotient (a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    (a/b + b/a)/2 - 1 = (a-b)^2/(2*a*b) := by
  field_simp
  ring

theorem series_step (x c : ℝ) (hx : 0 < x) (h : 3/2 ≤ x) (hc : 0 ≤ c)
    (k : ℕ) : c/(x^(k+2)) ≤ (4/9)*(c/x^k) := by
  have hh : c/x^(k+2) = (c/x^k)/x^2 := by rw [pow_add]; field_simp
  rw [hh]
  have h1 : 0 ≤ c/x^k := div_nonneg hc (pow_nonneg hx.le _)
  have h2 : 9/4 ≤ x^2 := by nlinarith
  rw [div_le_iff₀ (pow_pos hx 2)]
  nlinarith [mul_le_mul_of_nonneg_left h2 h1]

theorem geometric_leading :
    (8:ℝ)*(2/3)^3/(1-4/9) = 64/15 := by norm_num

theorem growth_ratio :
    (0:ℝ) < (4/3)^2/2 ∧ (4/3)^2/2 = (8:ℝ)/9 ∧ (8:ℝ)/9 < 1 := by norm_num

theorem minimum_factor (x w a : ℝ) (hx : 0 ≤ x) (hb : x ≤ a)
    (hw : x ≤ w) : x^2 ≤ a*w := by
  rw [sq]
  exact mul_le_mul hb hw hx (hx.trans hb)

theorem centered (s : Finset ι) (b z : ι → ℝ) (c x : ℝ)
    (hb : ∑ j ∈ s, b j = 1) (hz : ∑ j ∈ s, b j * z j = -c) :
    (∑ j ∈ s, b j * (z j+x)^2) =
        (∑ j ∈ s, b j * (z j+c)^2) + (c-x)^2 := by
  have hp : ∀ j, b j * (z j+x)^2 =
      b j * (z j+c)^2 + b j * z j * (2*(x-c)) + b j * (x^2-c^2) :=
    fun _ => by ring
  simp only [hp, sum_add_distrib, ← sum_mul, hb, hz]
  ring

theorem merged_lower (s : Finset ι) (b z : ι → ℝ) (c x : ℝ)
    (h : ∀ j ∈ s, 0 ≤ b j)
    (hb : ∑ j ∈ s, b j = 1) (hz : ∑ j ∈ s, b j * z j = -c) :
    (c-x)^2 ≤ ∑ j ∈ s, b j * (z j+x)^2 := by
  rw [centered s b z c x hb hz]
  exact le_add_of_nonneg_left (sum_nonneg fun j hj =>
    mul_nonneg (h j hj) (sq_nonneg _))

theorem two_groups (c d x y : ℝ) (hc : 0 < c) (hd : 0 < d) (hs : c+d = 1) :
    (x+c*y)^2/c + (-y-x+d*y)^2/d = (x+c*y)^2/(c*d) := by
  have hv : -y-x+d*y = -(x+c*y) := by
    nlinarith [congrArg (fun r : ℝ => r*y) hs]
  rw [hv, neg_sq]
  field_simp
  nlinarith [congrArg (fun r : ℝ => r*(x+c*y)^2) hs]

theorem variance (E Q v : ℝ) (h : E+(E+Q) ≤ v/8) :
    16*E+8*Q ≤ v := by linarith

theorem extra_slope (E Q : ℝ) :
    (0.400274:ℝ)*(E+Q/2) = 0.400274*E + 0.200137*Q := by ring

theorem second_group (t : ℝ) :
    (1-t) - (1-t)^2/2 = (1-t^2)/2 := by ring

theorem nuclear_norm (u v c x y : ℝ) (ht : x+y = u-v)
    (hd : x*y = c^2-u*v) (hx : 0 ≤ x) (hy : y ≤ 0) :
    (|x|+|y|)^2 = (u+v)^2-4*c^2 := by
  rw [abs_of_nonneg hx, abs_of_nonpos hy]
  nlinarith [congrArg (fun z : ℝ => z^2) ht]

theorem pure_error (t : ℝ) :
    (1/2+(1-t^2)/2)^2-4*((1-t)/2)^2 = 2*t-2*t^2+t^4/4 := by ring

theorem mixed_error (t : ℝ) :
    (5/2)^2 * (1/2) * (t - t^2/2) = (25/8)*(t-t^2/2) := by ring

theorem error_sizes (t : ℝ) (h : 0 ≤ t) (h' : t ≤ 1) :
    t - t^2/2 ≤ t ∧ 2*t-2*t^2+t^4/4 ≤ 2*t := by
  have h2 : t^2 ≤ 1 := by nlinarith
  constructor
  · nlinarith
  · nlinarith [mul_le_mul_of_nonneg_right h2 (sq_nonneg t)]

end RankChecks

#print axioms RankChecks.two_signs
#print axioms RankChecks.kernel_identity
#print axioms RankChecks.kernel_quotient
#print axioms RankChecks.series_step
#print axioms RankChecks.geometric_leading
#print axioms RankChecks.growth_ratio
#print axioms RankChecks.minimum_factor
#print axioms RankChecks.centered
#print axioms RankChecks.merged_lower
#print axioms RankChecks.two_groups
#print axioms RankChecks.variance
#print axioms RankChecks.extra_slope
#print axioms RankChecks.second_group
#print axioms RankChecks.nuclear_norm
#print axioms RankChecks.pure_error
#print axioms RankChecks.mixed_error
#print axioms RankChecks.error_sizes
