import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

import Mathlib.Data.Nat.GCD.Basic

/-!
The finite projection algebra and order grouping used in the center calculation.
Analytic estimates and the large integer calculation are checked separately.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace CellChecks
open Finset
variable {ι : Type*}

theorem order_index (k j t : ℕ) (hk : 0 < k) :
    Nat.lcm k j = k*t ↔ ∃ g : ℕ, g ∣ k ∧ j = g*t ∧ Nat.gcd (k/g) t = 1 := by
  constructor
  · intro h
    have he : j = Nat.gcd k j*t := by
      apply Nat.eq_of_mul_eq_mul_left hk
      calc
        k*j = Nat.gcd k j * Nat.lcm k j := (Nat.gcd_mul_lcm k j).symm
        _ = k*(Nat.gcd k j*t) := by rw [h]; ring
    refine ⟨Nat.gcd k j, Nat.gcd_dvd_left k j, he, ?_⟩
    have hg : 0 < Nat.gcd k j := Nat.gcd_pos_of_pos_left j hk
    have eq : j/Nat.gcd k j = t := by
      calc
        _ = (Nat.gcd k j*t)/Nat.gcd k j := congrArg (fun u => u / Nat.gcd k j) he
        _ = t := Nat.mul_div_cancel_left t hg
    rw [← eq]
    exact Nat.gcd_div_gcd_div_gcd_of_pos_left hk
  · rintro ⟨g, hd, h, hc⟩
    have hg : 0 < g := Nat.pos_of_dvd_of_pos hd hk
    have hf : g*(k/g) = k := Nat.mul_div_cancel' hd
    have hx : Nat.gcd k j = g := by
      calc
        Nat.gcd k j = Nat.gcd (g*(k/g)) (g*t) := by rw [hf, h]
        _ = g := by rw [Nat.gcd_mul_left, hc, mul_one]
    apply Nat.eq_of_mul_eq_mul_left hg
    calc
      g * Nat.lcm k j = k*j := by rw [← hx, Nat.gcd_mul_lcm]
      _ = g*(k*t) := by rw [h]; ring

theorem natural_square (n : ℕ) : n ≤ n^2 := by
  cases n with
  | zero => simp
  | succ m =>
    rw [sq]
    exact Nat.le_mul_of_pos_left _ (Nat.succ_pos m)

theorem weighted_diagonal (s : Finset ι) (a : ι → ℝ) (ha : ∀ i ∈ s, 0 ≤ a i) :
    ∑ i ∈ s, (a i)^2 ≤ (∑ i ∈ s, a i)^2 := by
  rw [sq, sum_mul]
  refine sum_le_sum fun i hi => ?_
  rw [sq]
  exact mul_le_mul_of_nonneg_left (single_le_sum ha hi) (ha i hi)

theorem projection_identity (x z a : ℝ) :
    (x-a-z)^2 = x^2 - 2*a*x + a^2 - 2*x*z + 2*a*z + z^2 := by ring

theorem conditional_floor (s : Finset ι) (p x z : ι → ℝ) (a d : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h1 : ∑ i ∈ s, p i = 1)
    (hx : ∑ i ∈ s, p i * x i = a) (hz : ∑ i ∈ s, p i * z i = 0)
    (hc : ∑ i ∈ s, p i * (x i * z i) = d/2)
    (hv : ∑ i ∈ s, p i * (z i)^2 = d/2) :
    a^2+d/2 ≤ ∑ i ∈ s, p i * (x i)^2 := by
  have h : 0 ≤ ∑ i ∈ s, p i * (x i - a - z i)^2 :=
    sum_nonneg fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)
  have e : ∀ i, p i * (x i-a-z i)^2 = p i * (x i)^2 -
      p i*x i*(2*a) + p i*a^2 - p i*(x i*z i)*2 + p i*z i*(2*a) +
      p i*(z i)^2 := fun i => by ring
  simp only [e, sum_add_distrib, sum_sub_distrib, ← sum_mul, h1, hx, hz, hc, hv] at h
  linarith

theorem local_max (m q d : ℝ) (hd : d ≤ q) (h : m^2 + d/2 ≤ q) :
    max 0 (m^2-d/2) ≤ q-d :=
  max_le (sub_nonneg.mpr hd) (by linarith)

theorem positive_correction (z r t : ℝ) :
    z + max (t*r-z) 0 = max z (t*r) := by
  rcases le_total (t*r) z with h | h
  · rw [max_eq_right (sub_nonpos.mpr h), add_zero, max_eq_left h]
  · rw [max_eq_left (sub_nonneg.mpr h), max_eq_right h]
    ring

theorem lower_after_choice (z lo r q t : ℝ)
    (hr : 0 ≤ r) (hl : lo ≤ z) (h : q ≤ t) :
    lo + max (q*r-lo) 0 ≤ max z (t*r) := by
  rw [positive_correction]
  exact max_le_max hl (mul_le_mul_of_nonneg_right h hr)

theorem affine_choice (z r l b t : ℝ) (hr : 0 ≤ r) (hl : l ≤ b) :
    z+(l*r-z)+(t-b)*r ≤ max z (t*r) := by
  apply le_trans _ (le_max_right _ _)
  linarith [mul_le_mul_of_nonneg_right hl hr]

theorem band_ratio (x y b : ℝ) (h : 0 < x+y) :
    b*(x^2+y^2)/(x+y)^2-b/2 = b*(x-y)^2/(2*(x+y)^2) := by
  field_simp
  ring

theorem split_identity (x y a d p h m b : ℝ) :
    x^2*a + 2*x*y*p + y^2*d -
        ((x+y)^2*h + m*(x-y)^2 - b*(x^2+y^2)) =
      (a-(h+m-b))*x^2 + (d-(h+m-b))*y^2 + 2*(p-(h-m))*x*y := by ring

theorem product_constraint (a d z : ℝ) (ha : 0 < a) (hd : 0 ≤ d)
    (h : ∀ x y : ℝ, 0 ≤ x → 0 ≤ y → 0 ≤ a*x^2+d*y^2-2*z*x*y) :
    (max z 0)^2 ≤ a*d := by
  rcases le_total z 0 with hz | hz
  · rw [max_eq_right hz, zero_pow (by decide : (2:ℕ) ≠ 0)]
    exact mul_nonneg ha.le hd
  · rw [max_eq_left hz]
    apply le_of_mul_le_mul_left _ ha
    linarith [h z a hz ha.le]

theorem mean_constraint (a d z : ℝ) (ha : 0 ≤ a) (hd : 0 ≤ d)
    (h : z^2 ≤ a*d) : 2*z ≤ a+d := by
  nlinarith [sq_nonneg (a-d)]

theorem fourth_lower (m h b : ℝ) (hb : 0 < b)
    (hm : h-b/2 ≤ m) : h/b ≤ 1/2+m/b := by
  field_simp
  linarith

theorem cutoff_square :
    (0.84616784:ℝ)^2 > 1.432/2 ∧
    (1.2796834948:ℝ)-0.69314718056*1.84616784 > 0.00001746 := by
  norm_num

theorem signed_constant :
    2*((1.2796834948:ℝ)/0.69314718056-1)^2-1 > 0.432085 := by norm_num

theorem pair_constants :
    1.2796834948-(0.69314718056:ℝ)/2 > 0.9331099 ∧
    (1.3027620727:ℝ)-0.69314718056 > 0.60961489 ∧
    2*(1.2796834948:ℝ)-0.69314718056 > 1.8662198 := by norm_num

end CellChecks

#print axioms CellChecks.order_index
#print axioms CellChecks.natural_square
#print axioms CellChecks.weighted_diagonal
#print axioms CellChecks.projection_identity
#print axioms CellChecks.conditional_floor
#print axioms CellChecks.local_max
#print axioms CellChecks.positive_correction
#print axioms CellChecks.lower_after_choice
#print axioms CellChecks.affine_choice
#print axioms CellChecks.band_ratio
#print axioms CellChecks.split_identity
#print axioms CellChecks.product_constraint
#print axioms CellChecks.mean_constraint
#print axioms CellChecks.fourth_lower
#print axioms CellChecks.cutoff_square
#print axioms CellChecks.signed_constant
#print axioms CellChecks.pair_constants
