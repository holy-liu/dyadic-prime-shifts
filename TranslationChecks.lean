import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/-!
Auxiliary finite results for the deletion argument and the balanced product.
No theorem here assumes or proves an asymptotic prime-pair estimate.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace TranslationChecks
open Finset

theorem nonzero_count_scale (y n c : ℝ) (hy : 0 < y) (h : n * c^2 ≤ y^2) :
    n * (c / y)^2 ≤ 1 := by
  rw [div_pow, ← mul_div_assoc, div_le_iff₀ (by positivity : 0 < y^2), one_mul]
  exact h

theorem mixed_fourth (a b c d : ℝ) :
    4 * (a*b*c*d) ≤ a^4 + b^4 + c^4 + d^4 := by
  nlinarith only [sq_nonneg (a*b-c*d), sq_nonneg (a^2-b^2), sq_nonneg (c^2-d^2)]

theorem energy_stability {ι : Type*} (S : Finset ι) (a b : ι → ℝ)
    (δ : ℝ) :
    δ * ((∑ i ∈ S, b i ^ 2) - ∑ i ∈ S, a i ^ 2) ≤
      δ^2 * (∑ i ∈ S, a i ^ 2) + (1+δ) * ∑ i ∈ S, (b i-a i)^2 := by
  rw [← sum_sub_distrib, mul_sum, mul_sum, mul_sum, ← sum_add_distrib]
  refine sum_le_sum fun i _ => ?_
  nlinarith only [sq_nonneg (δ*a i-(b i-a i))]

theorem ramp_nonneg (t : ℝ) : 0 ≤ max (t-5) 0 - max (t-10) 0 := by
  exact sub_nonneg.mpr (max_le_max (by linarith) (le_refl _))

theorem ramp_bounded (t : ℝ) : max (t-5) 0 - max (t-10) 0 ≤ 5 := by
  rw [sub_le_iff_le_add]
  exact max_le (by linarith [le_max_left (t-10) (0 : ℝ)])
    (by linarith [le_max_right (t-10) (0 : ℝ)])

theorem ramp_cancellation (b z : ℝ) (h : 0 < 5+2*b-z*(10+2*b)) :
    -(b/2*(5+2*b)*z) + ((5+2*b)/(5+2*b-z*(10+2*b))) *
      (b/2*(5+2*b)*z-b/2*(10+2*b)*z^2) = 0 := by
  rw [show b/2*(5+2*b)*z-b/2*(10+2*b)*z^2 =
      (5+2*b-z*(10+2*b)) * (b/2*z) by ring, ← mul_assoc, div_mul_cancel₀ _ h.ne']
  ring

theorem corrected_bound (n g a b e f η r : ℝ) (hg : 0 ≤ g) (ha : 0 ≤ a)
    (hb : n+a*g ≤ b+η) (he : f-e ≤ r) :
    n-0.400274*e ≤ b-0.400274*f+η+0.400274*r := by
  linarith only [mul_nonneg ha hg, hb, he]

theorem target_transfer (p n e b f η r : ℝ)
    (hl : 0.0340367 + r ≤ p+n-0.400274*e)
    (hu : n-0.400274*e ≤ b-0.400274*f+η)
    (ht : b-0.400274*f ≤ 0.0340367) :
    r-η ≤ p := by
  linarith only [hl, hu, ht]

theorem first_digit_unique (i j : ℕ) (x y : ℤ)
    (hx : Odd x) (hy : Odd y) (h : (2:ℤ)^i*x = 2^j*y) :
    i = j := by
  have aux : ∀ (a b : ℕ) (v w : ℤ), Odd v → (2:ℤ)^a*v = 2^b*w → ¬a < b := by
    intro a b v w hv he hab
    obtain ⟨k,rfl⟩ := Nat.exists_eq_add_of_le (Nat.succ_le_of_lt hab)
    rw [pow_add, pow_succ] at he
    have f : v = 2 * (2^k*w) := by
      apply mul_left_cancel₀ (show (2:ℤ)^a ≠ 0 by positivity)
      rw [he]
      ring
    obtain ⟨m,hm⟩ := hv
    omega
  exact le_antisymm (le_of_not_gt (aux j i y x hy h.symm)) (le_of_not_gt (aux i j x y hx h))

theorem geometric_remainder (v : ℝ) (h : v ≤ 1/8) :
    (4*v)^2 / (1-4*v) ≤ 32*v^2 := by
  rw [div_le_iff₀ (by linarith : 0 < 1-4*v)]
  nlinarith only [mul_nonneg (sq_nonneg v) (show 0 ≤ 1-8*v by linarith)]

theorem multiplier (v s p : ℝ) (hv : 0 < v) (hs : |s| ≤ 1)
    (he : |p-v*s| ≤ 32*v^2) :
    0 ≤ 1+p/(v*(1+32*v)) ∧
    |1+p/(v*(1+32*v))-(1+s)| ≤ 64*v := by
  have hd : 0 < v*(1+32*v) := by positivity
  rw [abs_le] at he hs
  have hl := mul_nonneg (sq_nonneg v) (show 0 ≤ 1+s by linarith)
  have hu := mul_nonneg (sq_nonneg v) (show 0 ≤ 1-s by linarith)
  have h3 : 0 ≤ v^3 := by positivity
  constructor
  · rw [add_comm, ← neg_le_iff_add_nonneg, le_div_iff₀ hd]
    nlinarith [mul_nonneg hv.le (show 0 ≤ 1+s by linarith)]
  · rw [show 1+p/(v*(1+32*v))-(1+s) = p/(v*(1+32*v))-s by ring, abs_le]
    constructor
    · rw [le_sub_iff_add_le, le_div_iff₀ hd]
      nlinarith
    · rw [sub_le_iff_le_add, div_le_iff₀ hd]
      nlinarith

theorem gram_split (x v a b d : ℝ) (hv : 0 ≤ v) (ha : a ≤ d)
    (hx : x ≤ 1+v*a+32*v^2*b) : x ≤ 1+v*d+32*v^2*b := by
  linarith only [hx, mul_le_mul_of_nonneg_left ha hv]

theorem center_tail (x m δ c : ℝ) (hm : |x| ≤ m) (hd : 0 < δ) (hc : 0 ≤ c) :
    -x ≤ (if m < δ then max (-x-c) 0 else 0) + c + m^2/δ := by
  split_ifs with h
  · linarith [le_max_left (-x-c) (0:ℝ), show 0 ≤ m^2/δ by positivity]
  · have h' : δ ≤ m := le_of_not_gt h
    have hm' : m ≤ m^2/δ := by
      rw [le_div_iff₀ hd]
      nlinarith
    linarith [(abs_le.mp hm).1]

theorem all_moments (b : ℝ) :
    b/2 + 2*b/3 + b/2 = 5*b/3 ∧
    -b^2 + b^2 + 0 = 0 ∧
    b^2/2 + b^2/3 - 5*b^2/6 = 0 := by
  constructor
  · ring
  constructor <;> ring

theorem all_margin (p d o e : ℝ)
    (hl : 1.2784733 ≤ p+d+o+e) (hd : d ≤ 5*(2*0.693148)/6)
    (ho : o ≤ 0.12322) : 0.000006 ≤ p+e := by
  linarith only [hl, hd, ho]

theorem tilted_moments_1024 :
    (256/341 : ℝ)*(1365/1024-1/1024) = 1 ∧
    (256/341 : ℝ)*(1365/1024+1/1024-2) = -(1/2) := by
  norm_num

theorem tilted_cost (b mass energy cross : ℝ) (hb : 0 < b)
    (hc : cross = b^2) (he : 2*b*mass = energy+b^2/2)
    (hle : cross ≤ energy) : 5*b/8 ≤ (b/2+mass)/2 := by
  apply le_of_mul_le_mul_left _ hb
  nlinarith only [hc, he, hle]

theorem tilted_margin (p d q e : ℝ)
    (hl : 1.2784733 ≤ p+d+q+e) (hd : d ≤ (1/2+256/341)*0.693148)
    (hq : q ≤ 0.4115) : 0.0000301 ≤ p+e := by
  linarith only [hl, hd, hq]

end TranslationChecks

#print axioms TranslationChecks.nonzero_count_scale
#print axioms TranslationChecks.mixed_fourth
#print axioms TranslationChecks.energy_stability
#print axioms TranslationChecks.ramp_nonneg
#print axioms TranslationChecks.ramp_bounded
#print axioms TranslationChecks.ramp_cancellation
#print axioms TranslationChecks.corrected_bound
#print axioms TranslationChecks.target_transfer
#print axioms TranslationChecks.first_digit_unique
#print axioms TranslationChecks.geometric_remainder
#print axioms TranslationChecks.multiplier
#print axioms TranslationChecks.gram_split
#print axioms TranslationChecks.center_tail
#print axioms TranslationChecks.all_moments
#print axioms TranslationChecks.all_margin
#print axioms TranslationChecks.tilted_moments_1024
#print axioms TranslationChecks.tilted_cost
#print axioms TranslationChecks.tilted_margin
