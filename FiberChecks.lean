import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-!
Finite identities for prime fibers, the sign restriction and the four-power test.
The analytic progression, limiting measure and sieve estimates are separate.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace FiberChecks
open Finset
variable {ι : Type*}

theorem weighted_row (s : Finset ι) (a : ι → ι → ℝ) (w x : ι → ℝ) (c : ℝ)
    (ha : ∀ i j, 0 ≤ a i j) (hs : ∀ i j, a i j = a j i) (hw : ∀ i, 0 ≤ w i)
    (h : ∀ i ∈ s, (∑ j ∈ s, a i j * w j) ≤ c * w i) :
    (∑ i ∈ s, ∑ j ∈ s, a i j * w i * w j * x i * x j) ≤
      c * ∑ i ∈ s, (w i * x i)^2 := by
  let f : ι → ι → ℝ := fun i j => a i j * w i * w j * (x i)^2
  have he : (∑ i ∈ s, ∑ j ∈ s, f i j) ≤ c * ∑ i ∈ s, (w i*x i)^2 := by
    rw [mul_sum]
    refine sum_le_sum fun i hi => ?_
    have e : ∀ j, f i j = a i j * w j * (w i * (x i)^2) := by
      intro j
      dsimp [f]
      ring
    simp only [e, ← sum_mul]
    have h' := mul_le_mul_of_nonneg_right (h i hi) (mul_nonneg (hw i) (sq_nonneg (x i)))
    linarith
  have e' : (∑ i ∈ s, ∑ j ∈ s, f j i) = ∑ i ∈ s, ∑ j ∈ s, f i j := by
    rw [sum_comm]
  have e : (∑ i ∈ s, ∑ j ∈ s, a i j * w i * w j * x i * x j) ≤
      ∑ i ∈ s, ∑ j ∈ s, (f i j + f j i) / 2 := by
    refine sum_le_sum fun i _ => sum_le_sum fun j _ => ?_
    dsimp [f]
    rw [hs j i]
    linarith [mul_nonneg (mul_nonneg (mul_nonneg (ha i j) (hw i)) (hw j))
      (sq_nonneg (x i - x j))]
  simp only [div_eq_mul_inv, ← sum_mul, sum_add_distrib] at e
  linarith

theorem energy_split (s : Finset ι) (w a e : ι → ℝ) (x y r : ℝ) (hr : 0 < r)
    (ha : ∑ j ∈ s, w j * (a j)^2 = 1 - r)
    (hy : ∑ j ∈ s, w j * a j * e j = y) :
    (∑ j ∈ s, w j * (e j-a j*x)^2) + (y+r*x)^2/r =
      (∑ j ∈ s, w j * (e j)^2) + y^2/r + x^2 := by
  have h : ∀ j, w j * (e j-a j*x)^2 =
      w j * (e j)^2 - w j * a j * e j * (2*x) + w j * (a j)^2 * x^2 :=
    fun j => by ring
  simp only [h, sum_add_distrib, sum_sub_distrib, ← sum_mul, ha, hy]
  field_simp
  ring

theorem remainder (s : Finset ι) (w a u : ι → ℝ) (c r : ℝ)
    (ha : ∑ i ∈ s, w i * (a i)^2 = 1-r) :
    (∑ i ∈ s, w i * a i * (u i+a i*c)) =
      (∑ i ∈ s, w i * a i * u i) + (1-r)*c := by
  have h : ∀ i, w i * a i * (u i+a i*c) =
      w i * a i * u i + w i * (a i)^2 * c := fun i => by ring
  simp only [h, sum_add_distrib, ← sum_mul, ha]

theorem variance (E Q v : ℝ) (h : E+(Q+E) ≤ v/8) : 16*E+8*Q ≤ v := by
  linarith

theorem clip_norm (E Q c : ℝ) (hq : 0 ≤ Q)
    (h : 16*E+8*Q ≤ 25-(4*c)^2) : E+c^2 ≤ (5/4)^2 := by linarith

theorem threshold (x y : ℝ) (hx : -1 ≤ x) :
    (max (-1-y) 0)^2 ≤ (x-y)^2 := by
  rcases le_total (-1-y) 0 with h | h
  · rw [max_eq_right h, zero_pow (by decide : (2:ℕ) ≠ 0)]
    exact sq_nonneg _
  · rw [max_eq_left h]
    nlinarith

theorem positive_gap (s : Finset ι) (w a p : ι → ℝ) (z : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hp : ∀ i ∈ s, -1 ≤ p i) :
    2*z*(∑ i ∈ s, w i * a i * p i) - z^2*(∑ i ∈ s, w i * (a i)^2) +
       (∑ i ∈ s, w i * (max (-1-z*a i) 0)^2) ≤ ∑ i ∈ s, w i * (p i)^2 := by
  rw [mul_sum, mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
  refine sum_le_sum fun i hi => ?_
  linarith [mul_le_mul_of_nonneg_left (threshold (p i) (z*a i) (hp i hi)) (hw i hi)]

theorem mean_lower (s : Finset ι) (w x : ι → ℝ) (m t : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (ht : 0 < t) (hs : ∑ i ∈ s, w i = t)
    (hm : ∑ i ∈ s, w i * x i = m) :
    m^2/t ≤ ∑ i ∈ s, w i * (x i)^2 := by
  have h : 0 ≤ ∑ i ∈ s, w i * (x i - m/t)^2 :=
    sum_nonneg fun i hi => mul_nonneg (hw i hi) (sq_nonneg _)
  have he : ∀ i, w i * (x i - m/t)^2 = w i * (x i)^2 -
      w i * x i * (2*m/t) + w i * (m/t)^2 := fun i => by ring
  simp only [he, sum_add_distrib, sum_sub_distrib, ← sum_mul, hs, hm] at h
  field_simp at h ⊢
  nlinarith

theorem eight_center :
    (1:ℝ)-8*(3/4)+28*(1/2)-56*(1/4) = -5 := by norm_num

theorem triple_correction (x : ℝ) :
    -max (1-2*x) 0 - max (2*x-1) 0 = -(1-2*x)-2*max (2*x-1) 0 := by
  rcases le_total (2*x) 1 with h | h
  · rw [max_eq_left (by linarith : 0 ≤ 1-2*x), max_eq_right (by linarith : 2*x-1 ≤ 0)]
    ring
  · rw [max_eq_right (by linarith : 1-2*x ≤ 0), max_eq_left (by linarith : 0 ≤ 2*x-1)]
    ring

theorem four_set_correction (x : ℝ) :
    max (1-2*x) 0 + max (2*x-1) 0 = 2*|x-1/2| := by
  rcases le_total (2*x) 1 with h | h
  · rw [max_eq_left (by linarith : 0 ≤ 1-2*x), max_eq_right (by linarith : 2*x-1 ≤ 0),
        abs_of_nonpos (by linarith : x-1/2 ≤ 0)]
    ring
  · rw [max_eq_right (by linarith : 1-2*x ≤ 0), max_eq_left (by linarith : 0 ≤ 2*x-1),
        abs_of_nonneg (by linarith : 0 ≤ x-1/2)]
    ring

theorem tangent_bound (m x : ℝ) (hm : m ≤ 4) :
    (4-m)^2 - 2*(4-m)*(x-m) ≤ (max (4-x) 0)^2 := by
  rcases le_total x 4 with h | h
  · rw [max_eq_left (by linarith : 0 ≤ 4-x)]
    nlinarith [sq_nonneg (x-m)]
  · rw [max_eq_right (by linarith : 4-x ≤ 0)]
    nlinarith [mul_nonneg (sub_nonneg.mpr hm) (sub_nonneg.mpr h)]

theorem radius :
    56*(2:ℝ)*(16/175)^2 < 1 ∧ 24*(2:ℝ)*(16/175)^2 < 1 ∧
    (70*(5/16))^2*2*(2:ℝ)*(16/175)^2 = 16 := by norm_num

theorem density_moments (a : ℝ) :
    (1+7*a)+7*(1-a) = 8 ∧ (1+7*a)^2+7*(1-a)^2 = 8+56*a^2 := by
  constructor <;> ring

theorem cubic_sign (x a : ℝ) (h : x ≤ 1+7*a) :
    (x-1+a)^2*(x-1-7*a) ≤ 0 :=
  mul_nonpos_of_nonneg_of_nonpos (sq_nonneg _) (by linarith)

theorem local_factor (p r : ℝ) (hp : 2 < p) (hr : 0 < r) (hu : r ≤ p-1) :
    1 ≤ (p*(p-2)/(p-1)^2)*(1+1/((p-2)*r)) := by
  have h1 : 0 < p-1 := by linarith
  have h2 : 0 < p-2 := by linarith
  field_simp
  nlinarith

theorem low_subtraction (m a b : ℝ) :
    m-a*(a*b)-a*(a*b)+a^2*b = m-a^2*b := by ring

theorem diagonal (y k j t : ℝ) (hk : 0 < k) (hj : 0 < j) :
    2*y*(y*t/2)/(2*k*j) = y^2*t/(2*k*j) := by
  field_simp

theorem numeric_gap :
    4*(1.2784733159593:ℝ)^2*(2.0002284)-4*(0.69314718056)^2 > 11.155633 := by
  norm_num

end FiberChecks

#print axioms FiberChecks.weighted_row
#print axioms FiberChecks.energy_split
#print axioms FiberChecks.remainder
#print axioms FiberChecks.variance
#print axioms FiberChecks.clip_norm
#print axioms FiberChecks.threshold
#print axioms FiberChecks.positive_gap
#print axioms FiberChecks.mean_lower
#print axioms FiberChecks.eight_center
#print axioms FiberChecks.triple_correction
#print axioms FiberChecks.four_set_correction
#print axioms FiberChecks.tangent_bound
#print axioms FiberChecks.radius
#print axioms FiberChecks.density_moments
#print axioms FiberChecks.cubic_sign
#print axioms FiberChecks.local_factor
#print axioms FiberChecks.low_subtraction
#print axioms FiberChecks.diagonal
#print axioms FiberChecks.numeric_gap
