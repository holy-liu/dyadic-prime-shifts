import Mathlib.Data.Finset.Powerset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Nat.Choose.Basic

/-!
Finite steps in the factor rectangle argument. There are no asymptotic
prime estimates in this file.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace RectangleChecks
open Finset

variable {α β : Type*}

/-- Double the sieve weights to keep all counts integral.
The last hypothesis excludes a residual contribution of five or more factors. -/
theorem half_penalty (r s : ℕ) (hr : 1 ≤ r) (hs : s ≤ r)
    (hlarge : 5 ≤ r → 2 ≤ s) :
    2 ≤ s + (if r = 3 ∨ r = 4 then 2 - s else 0)
          + (if r ≤ 2 then 2 else 0) := by
  split <;> split <;> omega

/-- Removing vertices of large degree costs a second moment divided by the cutoff. -/
theorem trim_degree (S : Finset α) (d : α → ℕ) (D : ℕ) :
    D * (∑ a ∈ S.filter (fun a => D < d a), d a) ≤ ∑ a ∈ S, d a * d a := by
  rw [Finset.mul_sum, Finset.sum_filter]
  apply Finset.sum_le_sum
  intro a _
  split
  · next h => exact Nat.mul_le_mul_right _ h.le
  · exact Nat.zero_le _

variable [DecidableEq α]

/-- Count pairs of a column and a subset of its neighbors in two orders. -/
theorem count_stars (L : Finset α) (R : Finset β) (N : β → Finset α)
    (hN : ∀ b ∈ R, N b ⊆ L) (t : ℕ) :
    (∑ b ∈ R, (N b).card.choose t) =
    ∑ S ∈ L.powersetCard t, (R.filter (fun b => S ⊆ N b)).card := by
  have reduce (b : β) (hb : b ∈ R) :
      (L.powersetCard t).filter (fun S => S ⊆ N b) = (N b).powersetCard t := by
    ext S
    simp only [mem_filter, mem_powersetCard]
    exact ⟨fun h => ⟨h.2, h.1.2⟩, fun h => ⟨⟨h.1.trans (hN b hb), h.2⟩, h.1⟩⟩
  calc
    _ = ∑ b ∈ R, ∑ S ∈ L.powersetCard t, if S ⊆ N b then (1 : ℕ) else 0 := by
      apply Finset.sum_congr rfl
      intro b hb
      rw [← Finset.sum_filter, reduce b hb]
      simp
    _ = _ := by
      rw [Finset.sum_comm]
      apply Finset.sum_congr rfl
      intro S _
      rw [← Finset.sum_filter]
      simp

/-- A sufficient count of stars produces a complete rectangle of specified sizes. -/
theorem rectangle_of_stars (L : Finset α) (R : Finset β) (N : β → Finset α)
    (hN : ∀ b ∈ R, N b ⊆ L) (t k : ℕ)
    (h : L.card.choose t * (k - 1) < ∑ b ∈ R, (N b).card.choose t) :
    ∃ S ⊆ L, ∃ T ⊆ R, S.card = t ∧ T.card = k ∧ ∀ b ∈ T, S ⊆ N b := by
  rw [count_stars L R N hN t] at h
  have star : ∃ S ∈ L.powersetCard t, k ≤ (R.filter (fun b => S ⊆ N b)).card := by
    by_contra hno
    apply (Nat.not_le_of_lt h)
    calc
      _ ≤ ∑ _S ∈ L.powersetCard t, (k-1) := by
        apply Finset.sum_le_sum
        intro S hS
        have hm : ¬ k ≤ (R.filter (fun b => S ⊆ N b)).card :=
          fun hh => hno ⟨S,hS,hh⟩
        omega
      _ = _ := by simp
  obtain ⟨S,hS,hk⟩ := star
  obtain ⟨T,hT,he⟩ := Finset.exists_subset_card_eq hk
  obtain ⟨hl,hs⟩ := Finset.mem_powersetCard.mp hS
  exact ⟨S,hl,T,fun _ hb => (mem_filter.mp (hT hb)).1,hs,he,
    fun _ hb => (mem_filter.mp (hT hb)).2⟩

/-- A convenient form when the selected columns all have degree at least d. -/
theorem rectangle_of_degree (L : Finset α) (R : Finset β) (N : β → Finset α)
    (hN : ∀ b ∈ R, N b ⊆ L) (d t k : ℕ)
    (hd : ∀ b ∈ R, d ≤ (N b).card)
    (h : L.card.choose t * (k - 1) < R.card * d.choose t) :
    ∃ S ⊆ L, ∃ T ⊆ R, S.card = t ∧ T.card = k ∧ ∀ b ∈ T, S ⊆ N b := by
  apply rectangle_of_stars L R N hN t k
  apply lt_of_lt_of_le h
  calc
    _ = ∑ _b ∈ R, d.choose t := by simp
    _ ≤ _ := Finset.sum_le_sum fun b hb => Nat.choose_le_choose t (hd b hb)

#print axioms half_penalty
#print axioms trim_degree
#print axioms count_stars
#print axioms rectangle_of_stars
#print axioms rectangle_of_degree
end RectangleChecks
