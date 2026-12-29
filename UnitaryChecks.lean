import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.BigOperators.Group.Finset.Powerset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FieldSimp

/-!
The variables in the subset sums represent normalized logarithms of
whole prime-power blocks. No analytic distribution result is assumed here.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace UnitaryChecks
open Finset

variable {ι : Type*}

/-- Cancellation between subsets with and without a fixed element. -/
theorem signed_constant (s : Finset ι) (hs : s.Nonempty) (a : ℝ) :
    (∑ t ∈ s.powerset, (-1:ℝ)^t.card * a) = 0 := by
  classical
  obtain ⟨i, hi⟩ := hs
  rw [← insert_erase hi, sum_powerset_insert (notMem_erase i s), ← sum_add_distrib]
  apply sum_eq_zero
  intro t ht
  have : i ∉ t := fun h => notMem_erase i s (mem_powerset.mp ht h)
  rw [card_insert_of_notMem this, pow_succ]
  ring

/-- Only the change in the summand at one coordinate remains. -/
theorem signed_affine (s : Finset ι) (x : ι → ℝ) (hs : 2 ≤ s.card)
    (a b : ℝ) :
    (∑ t ∈ s.powerset, (-1:ℝ)^t.card * (a+b*∑ i ∈ t, x i)) = 0 := by
  classical
  obtain ⟨i, hi⟩ := card_pos.mp (show 0 < s.card by omega)
  have hne : (s.erase i).Nonempty := by
    rw [← card_pos, card_erase_of_mem hi]
    omega
  rw [← insert_erase hi, sum_powerset_insert (notMem_erase i s), ← sum_add_distrib]
  refine Eq.trans ?_ (signed_constant (s.erase i) hne (-b*x i))
  apply sum_congr rfl
  intro t ht
  have h : i ∉ t := fun h => notMem_erase i s (mem_powerset.mp ht h)
  rw [card_insert_of_notMem h, sum_insert h, pow_succ]
  ring

theorem flip_sign [DecidableEq ι] {s t : Finset ι} (h : t ⊆ s)
    (ho : (-1:ℝ)^s.card = -1) :
    (-1:ℝ)^(s \ t).card = -(-1:ℝ)^t.card := by
  have hc : (s \ t).card + t.card = s.card := by
    rw [card_sdiff_of_subset h, Nat.sub_add_cancel (card_le_card h)]
  have he : (-1:ℝ)^(s \ t).card * (-1:ℝ)^t.card = -1 := by
    rw [← pow_add, hc, ho]
  have hu : (-1:ℝ)^t.card * (-1:ℝ)^t.card = 1 := by
    rw [← mul_pow]
    norm_num
  calc
    _ = (-1:ℝ)^(s \ t).card * ((-1:ℝ)^t.card * (-1:ℝ)^t.card) := by rw [hu, mul_one]
    _ = _ := by rw [← mul_assoc, he, neg_one_mul]

theorem complement_sum (s : Finset ι) (x : ι → ℝ) (ht : ∑ i ∈ s, x i = 1)
    (ho : (-1:ℝ)^s.card = -1) :
    (∑ t ∈ s.powerset, (-1:ℝ)^t.card * max (1-2*∑ i ∈ t, x i) 0) =
    -(∑ t ∈ s.powerset, (-1:ℝ)^t.card * max (2*(∑ i ∈ t, x i)-1) 0) := by
  classical
  rw [← sum_neg_distrib]
  refine sum_bij' (fun t _ => s \ t) (fun t _ => s \ t)
    (fun _ _ => mem_powerset.mpr sdiff_subset)
    (fun _ _ => mem_powerset.mpr sdiff_subset)
    (fun _ h => Finset.sdiff_sdiff_eq_self (mem_powerset.mp h))
    (fun _ h => Finset.sdiff_sdiff_eq_self (mem_powerset.mp h)) ?_
  intro t h
  have hp := mem_powerset.mp h
  have hu := sum_sdiff (f := x) hp
  have he : 2*(∑ i ∈ s \ t, x i)-1 = 1-2*∑ i ∈ t, x i := by
    linarith only [hu, ht]
  rw [he, flip_sign hp ho, neg_mul, neg_neg]

/-- The parity cancellation, for any number of distinct prime factors. -/
theorem odd_blocks (s : Finset ι) (x : ι → ℝ) (ht : ∑ i ∈ s, x i = 1)
    (ho : (-1:ℝ)^s.card = -1) (hs : 2 ≤ s.card) :
    (∑ t ∈ s.powerset, (-1:ℝ)^t.card * max (1-2*∑ i ∈ t, x i) 0) = 0 := by
  have h := signed_affine s x hs 1 (-2)
  have h' : ∀ z : ℝ, (1+ -2*z) = max (1-2*z) 0 - max (2*z-1) 0 := by
    intro z
    rcases le_total (2*z) 1 with h1|h1
    · rw [max_eq_left (by linarith : 0 ≤ 1-2*z), max_eq_right (by linarith : 2*z-1 ≤ 0)]
      ring
    · rw [max_eq_right (by linarith : 1-2*z ≤ 0), max_eq_left (by linarith : 0 ≤ 2*z-1)]
      ring
  simp only [h', mul_sub, sum_sub_distrib] at h
  linarith only [h, complement_sum s x ht ho]

theorem two_blocks (x y : ℝ) (h : x+y=1) :
    1 - max (1-2*x) 0 - max (1-2*y) 0 + max (1-2*(x+y)) 0 =
    2*min x y := by
  rw [max_eq_right (by linarith : 1-2*(x+y) ≤ 0)]
  rcases le_total x y with h1|h1
  · rw [min_eq_left h1, max_eq_left (by linarith : 0 ≤ 1-2*x),
        max_eq_right (by linarith : 1-2*y ≤ 0)]
    linarith
  · rw [min_eq_right h1, max_eq_right (by linarith : 1-2*x ≤ 0),
        max_eq_left (by linarith : 0 ≤ 1-2*y)]
    linarith

theorem shorter_range (a g r d x : ℝ) (ha : a^2 ≤ g) (hg : 0 < g)
    (hd : d*a = g*r) (hx : d^2 ≤ 2*x) :
    g*r^2 ≤ 2*x := by
  apply le_of_mul_le_mul_left _ hg
  calc
    g*(g*r^2) = d^2*a^2 := by rw [← mul_pow, hd]; ring
    _ ≤ d^2*g := mul_le_mul_of_nonneg_left ha (sq_nonneg d)
    _ ≤ g*(2*x) := by rw [mul_comm]; exact mul_le_mul_of_nonneg_left hx hg.le

theorem local_averaging (z : ℝ) (hz : 1 < z) :
    1/(z-1) - 1/(z*(z-1)) = 1/z := by
  have hp : 0 < z := by linarith
  have hm : 0 < z-1 := by linarith
  field_simp

theorem euler_factor (z : ℝ) (hz : 1 < z) :
    (1-1/z)*(1-1/(z-1)^2) = 1-1/(z-1) := by
  have hp : 0 < z := by linarith
  have hm : 0 < z-1 := by linarith
  field_simp
  ring

theorem signed_transfer (m e b alpha err u : ℝ)
    (hm : |m+e-2*alpha*b| ≤ err) (ht : u = m-b) :
    |u+e| ≤ err + |(2*alpha-1)*b| := by
  have h : u+e = m+e-2*alpha*b+(2*alpha-1)*b := by rw [ht]; ring
  rw [h]
  exact (abs_add_le _ _).trans (add_le_add_left hm _)

end UnitaryChecks

#print axioms UnitaryChecks.signed_constant
#print axioms UnitaryChecks.signed_affine
#print axioms UnitaryChecks.flip_sign
#print axioms UnitaryChecks.complement_sum
#print axioms UnitaryChecks.odd_blocks
#print axioms UnitaryChecks.two_blocks
#print axioms UnitaryChecks.shorter_range
#print axioms UnitaryChecks.local_averaging
#print axioms UnitaryChecks.euler_factor
#print axioms UnitaryChecks.signed_transfer
