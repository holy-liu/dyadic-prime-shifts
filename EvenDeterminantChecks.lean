import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Finite steps in EVEN_DETERMINANT.md and EVEN_SIEVE.md. -/
set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace EvenDeterminantChecks

/-- Three complementary pairings after the singleton terms. -/
theorem four_pairs (a c d e : ℝ) (hac : a ≤ c) (hcd : c ≤ d) (hde : d ≤ e)
    (hs : a+c+d+e = 1) :
    1 - (|1-2*(a+c)| + |1-2*(a+d)| + |1-2*(a+e)|)
        = 4*min a (1/2-e) := by
  rw [abs_of_nonneg (show 0 ≤ 1-2*(a+c) by linarith),
      abs_of_nonneg (show 0 ≤ 1-2*(a+d) by linarith)]
  by_cases h : a+e ≤ 1/2
  · rw [abs_of_nonneg (show 0 ≤ 1-2*(a+e) by linarith), min_eq_left (by linarith)]
    linarith
  · rw [abs_of_nonpos (show 1-2*(a+e) ≤ 0 by linarith), min_eq_right (by linarith)]
    linarith

theorem six_sign : (1:ℝ)-6*(2/3)+15*(1/3) = 2 := by norm_num

/-- The two changes of basis in the signed table, without analytic errors. -/
theorem matrix (a x y f b : ℝ) :
    let eb := 2*b-x
    let be := 2*b-y
    let ek := eb-a
    let ke := be-a
    let kk := f-eb-be+a
    (a+x = 2*b-ek) ∧ (a+y = 2*b-ke) ∧
    (a+x+y+f = 4*b+kk) ∧
    (a*f-x*y = a*(4*b+kk)-(2*b-ek)*(2*b-ke)) := by
  dsimp
  exact ⟨by ring, by ring, by ring, by ring⟩

theorem weight_short (u a : ℝ) (ha : 0 < a) :
    2*a*min (1/2) (u/a) ≤ 2*u := by
  have h := mul_le_mul_of_nonneg_left (min_le_right (1/2:ℝ) (u/a)) ha.le
  rw [mul_div_cancel₀ _ ha.ne'] at h
  linarith

theorem two_marks (w v : ℝ) (hw : 1/2 ≤ w) (hv : 1/2 ≤ v) :
    1-w-v ≤ 0 := by linarith

theorem residual (u : ℝ) :
    2*u ≤ (4*u)^2 + max 0 (2*u-16*u^2) := by
  nlinarith only [le_max_right (0:ℝ) (2*u-16*u^2)]

theorem chord (t : ℝ) (h : 0 ≤ t) (ht : t ≤ 1/4) :
    1 ≤ (1+28*t/9)*(1-t)^2 := by
  have h1 : 0 ≤ t*(1-4*t)*(10-7*t) :=
    mul_nonneg (mul_nonneg h (by linarith)) (by linarith)
  linarith only [h1]

theorem upper_split (m b w z f : ℝ)
    (h : f ≤ 4*(1+b)+w) (h' : w ≤ 4*m+z) (hz : z ≤ 17/108) :
    f-4*b ≤ 4+4*m+17/108 := by linarith

theorem lower_split (w r p a b j : ℝ) (h : w ≥ r+j)
    (hr : r ≥ 0.6*(a-b)+0.4*(p-j)) (hj : 0 ≤ j) :
    w ≥ 0.6*(a-b)+0.4*p := by linarith

theorem failure (a f x y : ℝ) (ha : 0 ≤ a) (hf : f ≤ 11)
    (hx : 0.697/4 ≤ x) (hy : 0.697/4 ≤ y) :
    16*(a*f-x*y) ≤ 176*a-0.485809 := by
  have hxy := mul_le_mul hx hy (by norm_num) (by linarith : 0 ≤ x)
  nlinarith only [hxy, mul_le_mul_of_nonneg_left hf ha]

theorem threshold :
    (0.697:ℝ)^2 = 0.485809 ∧ (0.207936:ℝ) < 0.485809 := by norm_num

#print axioms four_pairs
#print axioms six_sign
#print axioms matrix
#print axioms weight_short
#print axioms two_marks
#print axioms residual
#print axioms chord
#print axioms upper_split
#print axioms lower_split
#print axioms failure
#print axioms threshold
end EvenDeterminantChecks
