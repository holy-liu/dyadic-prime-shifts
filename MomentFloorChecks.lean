import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp

/-!
Finite steps for signed powers, class averages and even moments.
Analytic inputs and the integer period calculation are external.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace MomentFloorChecks

theorem paired_sign_fourth (x y : ℝ) :
    ((x+y)^4+(x-y)^4)/2 ≤ (x^2+3*y^2)^2 := by
  nlinarith only [sq_nonneg (y^2)]

theorem two_signs (a b : ℝ) :
    (a+b)^2 ≤ 2*(a^2+b^2) := by nlinarith [sq_nonneg (a-b)]

theorem binary_constant (m u v : ℝ) :
    (2*m-1)*(2*u)+v=(4*m-2)*u+v := by ring

theorem binomial_step (m j i : ℝ) (hm : 1 ≤ m) (hi : 0 ≤ i)
    (hj : i+1 ≤ j) : 2*m-2*i-1 ≤ (2*m-1)*(2*j-2*i-1) := by
  nlinarith [mul_nonneg (show 0 ≤ 2*m-1 by linarith)
    (show 0 ≤ 2*j-2*i-2 by linarith)]

theorem row_combination (a b c d : ℝ) :
    (a+b+c+d)^2 ≤ 4*(a^2+b^2+c^2+d^2) := by
  nlinarith only [sq_nonneg (a-b), sq_nonneg (a-c), sq_nonneg (a-d),
    sq_nonneg (b-c), sq_nonneg (b-d), sq_nonneg (c-d)]

theorem period_collision (p : ℝ) (hp : 2 < p) :
    p/(p-1)=(1-1/(p-1)^2)*((p-1)/(p-2)) := by
  have h1 : 0 < p-1 := by linarith
  have h2 : 0 < p-2 := by linarith
  field_simp
  ring

theorem period_distinct (p : ℝ) (hp : 2 < p) :
    p/(p-1)*((p-2)/(p-1))=1-1/(p-1)^2 := by
  have h1 : 0 < p-1 := by linarith
  field_simp
  ring

theorem discard_positive (a b : ℝ) (ha : 0 ≤ a) (hab : a ≤ b) :
    a^2 ≤ b^2 := by
  nlinarith only [mul_nonneg (sub_nonneg.mpr hab)
    (show 0 ≤ b+a by linarith)]

theorem class_normalization (c v w y : ℝ) (hv : 0 < v)
    (hc : c = w/v) (hw : 0 < w) :
    v*y/(w)*(c^2)=c*y := by
  rw [hc]
  field_simp

theorem total_normalization (c v w y : ℝ) (hv : 0 < v)
    (hc : c = w/v) (hw : 0 < w) :
    c/v*(w*y^2/c^2)=y^2 := by
  rw [hc]
  field_simp

theorem density_coupling (y z b : ℝ) :
    (y-z*b)^2-(y-b)^2=(1-z)*b*(2*y-(z+1)*b) := by ring

theorem sum_by_class (a b d r : ℝ) (h : a+b=d+r) (hb : 0 ≤ b) :
    a-r ≤ d := by linarith

theorem compression (m x a b : ℝ) (hm : 0 < m)
    (h : (2*(a-b))^2 ≤ m*x) : 4*(a-b)^2/m ≤ x := by
  rw [div_le_iff₀ hm]
  linarith

theorem rank_one (m a b x : ℝ) (hm : 0 < m)
    (h : ∀ t : ℝ, 0 ≤ m*t^2+2*a*b*t+x) :
    (a*b)^2/m ≤ x := by
  have hh := h (-(a*b)/m)
  have he : m*(-(a*b)/m)^2+2*a*b*(-(a*b)/m)+x=x-(a*b)^2/m := by
    field_simp
    ring
  rw [he] at hh
  exact sub_nonneg.mp hh

theorem fourth_support (t q : ℝ) :
    2*q*t^2-q^2 ≤ t^4 := by nlinarith only [sq_nonneg (t^2-q)]

theorem sixth_support (t q : ℝ) (hq : 0 ≤ q) :
    3*q^2*t^2-2*q^3 ≤ t^6 := by
  nlinarith only [mul_nonneg (sq_nonneg (t^2-q))
    (show 0 ≤ t^2+2*q by nlinarith)]

theorem eighth_support (t q : ℝ) :
    4*q^3*t^2-3*q^4 ≤ t^8 := by
  nlinarith only [mul_nonneg (sq_nonneg (t^2-q))
    (add_nonneg (sq_nonneg (t^2+q)) (mul_nonneg (show (0:ℝ) ≤ 2 by norm_num)
      (sq_nonneg q)))]

theorem sifted_value (x : ℝ) (h : 1.635895084790 < x) :
    14.39587674 < 4*x/(5/11) := by linarith

theorem first_floor (x b : ℝ) (h : 1.635895084790 < x)
    (hb : b ≤ 1.38629436112) (hp : 0 ≤ b) :
    12.64877487 < 4*x/(5/11)-(5/11)*2*b^2 := by
  have h1 := discard_positive _ _ hp hb
  linarith

theorem fourth_floor (x u : ℝ) (h : 1.635895084790 < x)
    (hu : u ≤ 1.38629436112^4) :
    415.63957 < (4*x)^2/(5/11)^3-(5/11)*24*u := by
  have h1 := discard_positive _ _ (show (0:ℝ) ≤ 1.635895084790 by norm_num) h.le
  rw [mul_pow]
  norm_num at h1 hu ⊢
  linarith

theorem sifted_sufficient (p b : ℝ) (hb : 1.278488746030 < b)
    (h : 4*(b-p)^2/(5/11) ≤ 13) : 0.06305765 < p := by
  by_contra! hn
  have h1 : 1.278488746030-0.06305765 ≤ b-p := by linarith
  linarith [discard_positive _ _ (by norm_num) h1]

theorem second_sufficient (p b u : ℝ) (hb : 1.278488746030 < b)
    (hu : u ≤ 1.38629436112^2)
    (h : 4*(b-p)^2/(5/11) ≤ 11+2*(5/11)*u) : 0.07493803 < p := by
  by_contra! hn
  have h1 : 1.278488746030-0.07493803 ≤ b-p := by linarith
  linarith [discard_positive _ _ (by norm_num) h1]

theorem eigenvalue_floor (a b : ℝ) (ha : 2.0665040307 < a)
    (hb : b ≤ 1.38629436112^2) (hp : 0 < b) :
    4.27672767 < 2*a/(b*(5/11))-5/11 := by
  rw [lt_sub_iff_add_lt, lt_div_iff₀ (show 0 < b*(5/11) by linarith)]
  linarith

end MomentFloorChecks

#print axioms MomentFloorChecks.paired_sign_fourth
#print axioms MomentFloorChecks.two_signs
#print axioms MomentFloorChecks.binary_constant
#print axioms MomentFloorChecks.binomial_step
#print axioms MomentFloorChecks.row_combination
#print axioms MomentFloorChecks.period_collision
#print axioms MomentFloorChecks.period_distinct
#print axioms MomentFloorChecks.discard_positive
#print axioms MomentFloorChecks.class_normalization
#print axioms MomentFloorChecks.total_normalization
#print axioms MomentFloorChecks.density_coupling
#print axioms MomentFloorChecks.sum_by_class
#print axioms MomentFloorChecks.compression
#print axioms MomentFloorChecks.rank_one
#print axioms MomentFloorChecks.fourth_support
#print axioms MomentFloorChecks.sixth_support
#print axioms MomentFloorChecks.eighth_support
#print axioms MomentFloorChecks.sifted_value
#print axioms MomentFloorChecks.first_floor
#print axioms MomentFloorChecks.fourth_floor
#print axioms MomentFloorChecks.sifted_sufficient
#print axioms MomentFloorChecks.second_sufficient
#print axioms MomentFloorChecks.eigenvalue_floor
