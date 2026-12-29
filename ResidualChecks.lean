import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/-!
Finite parts of the residual comparison and the signed fourth moment.
No asymptotic input about primes is formalized in this file.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace ResidualChecks
open Finset

def shiftClip (c t : ℝ) := min (2*c) (max 0 (t+c))

theorem ordered (c d t : ℝ) (h : c ≤ d) : shiftClip c t ≤ shiftClip d t :=
  min_le_min (by linarith) (max_le_max (le_refl _) (by linarith))

theorem clip_chord (t : ℝ) :
    shiftClip 5 t ^ 2 ≤ (0.0035:ℝ)^2 + (50/4.9965)*shiftClip 4.9965 t := by
  unfold shiftClip
  by_cases h₁ : t ≤ -4.9965
  · rw [max_eq_left (by linarith : t+4.9965 ≤ 0),
        min_eq_right (by norm_num : (0:ℝ) ≤ 2*4.9965)]
    have h : max 0 (t+5) ≤ (0.0035:ℝ) := max_le (by norm_num) (by linarith)
    rw [min_eq_right (by linarith : max 0 (t+5) ≤ 2*5)]
    nlinarith only [h, le_max_left 0 (t+5)]
  by_cases h₂ : t ≤ 4.9965
  · rw [max_eq_right (by linarith : 0 ≤ t+4.9965),
        min_eq_right (by linarith : t+4.9965 ≤ 2*4.9965),
        max_eq_right (by linarith : 0 ≤ t+5),
        min_eq_right (by linarith : t+5 ≤ 2*5)]
    nlinarith [mul_nonneg (by linarith : 0 ≤ t+4.9965)
      (by linarith : 0 ≤ 4.9965-t)]
  · rw [max_eq_right (by linarith : 0 ≤ t+4.9965),
        min_eq_left (by linarith : 2*4.9965 ≤ t+4.9965)]
    have h : 0 ≤ min (2*5) (max 0 (t+5)) := le_min (by norm_num) (le_max_left _ _)
    have hu : min (2*5) (max 0 (t+5)) ≤ (2*5:ℝ) := min_le_left _ _
    have hs := mul_self_le_mul_self h hu
    rw [sq (min _ _)]
    exact hs.trans (by norm_num)

theorem variance_identity {ι : Type*} (S : Finset ι) (w f : ι → ℝ) (m : ℝ)
    (hw : ∑ i ∈ S, w i = 1) (hm : ∑ i ∈ S, w i * f i = m) :
    ∑ i ∈ S, w i * (f i-m)^2 = ∑ i ∈ S, w i * f i ^ 2 - m^2 := by
  calc
    _ = ∑ i ∈ S, (w i * f i ^ 2 - 2*m*(w i * f i) + m^2*w i) := by
        refine sum_congr rfl fun i _ => ?_
        ring
    _ = _ := by
        rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, hm, hw]
        ring

theorem variance_bound (x z moment e : ℝ) (hx : 0 ≤ x) (hz : x ≤ z)
    (hm : moment ≤ (0.0035:ℝ)^2 + (50/4.9965)*x)
    (he : 16*e ≤ moment-z^2) :
    16*e ≤ (0.0035:ℝ)^2 + (50/4.9965)*x - x^2 := by
  nlinarith only [hx, hz, hm, he]

theorem residual_margin (x e : ℝ)
    (he : 16*e ≤ (0.0035:ℝ)^2 + (50/4.9965)*x - x^2) :
    -0.000001507 ≤ x/4 - 0.400274*e := by
  nlinarith only [he, sq_nonneg (x - ((50/4.9965:ℝ) - 4/0.400274)/2)]

theorem shifted_tail (p n x e : ℝ)
    (he : 16*e ≤ (0.0035:ℝ)^2 + (50/4.9965)*x - x^2)
    (hp : 1.2784733159593 + 0.0047149 + (x-4.9965)/4 ≤ p+n) :
    0.0340617 ≤ p+n-0.400274*e := by
  linarith only [hp, residual_margin x e he]

theorem moment_cancellation (a d m v w : ℝ)
    (hv : m*(v-1) = a/2) (hw : m*(1-w) = a*(d+1.5)) :
    -a*(d+2) + m*(v-w) = 0 ∧ a*(d+1) + m*(v+w-2) = 0 := by
  constructor <;> linarith only [hv, hw]

theorem diagonal_min (a d m w : ℝ)
    (hw : m*(1-w) = a*(d+1.5)) (hm : 0 ≤ m*w) :
    a*(d+2.5) ≤ a+m := by
  linarith only [hw, hm]

theorem target (p n small q e : ℝ) (hn : small ≤ n)
    (hl : 0.0340617 ≤ p+n-0.400274*e)
    (hu : n ≤ q+0.0335018) (hq : q-0.400274*e ≤ 0.000534) :
    small-0.400274*e ≤ 0.0340367 ∧ 0.0000259 ≤ p := by
  constructor <;> linarith only [hn, hl, hu, hq]

theorem laguerre_shift (u : ℝ) : u^2-4*u+2 = (u-2)^2-2 := by ring

theorem fourth_contractions (n : ℝ) : 4*(n-2)+2+2 = 4*n-4 := by ring

theorem jensen {ι : Type*} (S : Finset ι) (w f : ι → ℝ)
    (hw : ∀ i ∈ S, 0 ≤ w i) (hm : ∑ i ∈ S, w i = 1/2) :
    2*(∑ i ∈ S, w i*f i)^2 ≤ ∑ i ∈ S, w i*f i ^ 2 := by
  let m := ∑ i ∈ S, w i*f i
  have h : 0 ≤ ∑ i ∈ S, (w i * f i ^ 2 - 4*m*(w i*f i)+4*m^2*w i) := by
    refine sum_nonneg fun i hi => ?_
    nlinarith only [mul_nonneg (hw i hi) (sq_nonneg (f i-2*m))]
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, hm] at h
  dsimp only [m] at h
  linarith only [h]

theorem fourth_margin (u p q : ℝ)
    (ha : 1.2784733159593 ≤ p+0.693147181*u)
    (hq : 2*(u-1)^2-1 ≤ q) (hu : q ≤ 0.426) :
    0.0000373 ≤ p := by
  nlinarith only [ha, hq, hu, sq_nonneg (u-1.844393)]

theorem transfer (p q b d : ℝ)
    (hl : b ≤ p+q+d/2) (hb : 1.2784733159593 ≤ b)
    (hd : d ≤ 0.86694215) : 0.84500224 ≤ p+q := by
  linarith only [hl, hb, hd]

end ResidualChecks

#print axioms ResidualChecks.ordered
#print axioms ResidualChecks.clip_chord
#print axioms ResidualChecks.variance_identity
#print axioms ResidualChecks.variance_bound
#print axioms ResidualChecks.residual_margin
#print axioms ResidualChecks.shifted_tail
#print axioms ResidualChecks.moment_cancellation
#print axioms ResidualChecks.diagonal_min
#print axioms ResidualChecks.target
#print axioms ResidualChecks.laguerre_shift
#print axioms ResidualChecks.fourth_contractions
#print axioms ResidualChecks.jensen
#print axioms ResidualChecks.fourth_margin
#print axioms ResidualChecks.transfer
