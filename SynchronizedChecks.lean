import Mathlib.Data.Finset.Card
import Mathlib.Data.Finset.Prod
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Ring

/-!
Finite arguments in SYNCHRONIZED_TABLES.md. The distribution of primes
in the two-column calculation is an external analytic input.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace SynchronizedChecks
open Finset

variable {α β γ : Type*}

/-- Cap the lists before deleting bad centers. Each removed endpoint is
charged at most the cap, even when both endpoints of a pair disappear. -/
theorem trimmed_pair_cost (n x y : ℕ) (hx : x ≤ n) (hy : y ≤ n) :
    n * n ≤ (n-x)*(n-y) + n*(x+y) := by
  calc
    _ = (n-x+x)*(n-y+y) := by rw [Nat.sub_add_cancel hx, Nat.sub_add_cancel hy]
    _ ≤ (n-x+x)*(n-y+y) + x*y := Nat.le_add_right _ _
    _ = (n-x)*(n-y) + (n-x+x)*y + (n-y+y)*x := by ring
    _ = _ := by rw [Nat.sub_add_cancel hx, Nat.sub_add_cancel hy]; ring

/-- Counting all combinations in each pair of filtered lists. -/
theorem list_product_lower (labels : Finset α) (L : α → Finset β)
    (R : α → Finset γ) (m : ℕ)
    (hl : ∀ a ∈ labels, m ≤ (L a).card)
    (hr : ∀ a ∈ labels, m ≤ (R a).card) :
    labels.card * (m*m) ≤ ∑ a ∈ labels, ((L a) ×ˢ (R a)).card := by
  calc
    _ = ∑ _a ∈ labels, m*m := by simp
    _ ≤ _ := by
      refine sum_le_sum fun a ha => ?_
      rw [card_product]
      exact Nat.mul_le_mul (hl a ha) (hr a ha)

/-- Pairs with fewer than r labels have total mass at most r times
the size of the universe of possible pairs. -/
theorem low_degree_cost (pairs : Finset α) (hits : α → Finset β) (r : ℕ) :
    (∑ a ∈ pairs.filter (fun a => (hits a).card < r), (hits a).card)
      ≤ pairs.card * r := by
  rw [sum_filter]
  calc
    _ ≤ ∑ _a ∈ pairs, r := by
      refine sum_le_sum fun a _ => ?_
      split
      · next h => exact h.le
      · exact Nat.zero_le _
    _ = _ := by simp

/-- After taking pairs from one record, the two conditions can be
recombined on the full product of their projections. -/
theorem project_both [DecidableEq α] [DecidableEq β]
    (pairs : Finset (α × β)) (L : α → Prop) (R : β → Prop)
    (good : ∀ p ∈ pairs, L p.1 ∧ R p.2) :
    ∀ p ∈ (pairs.image Prod.fst) ×ˢ (pairs.image Prod.snd), L p.1 ∧ R p.2 := by
  intro p hp
  obtain ⟨ha,hb⟩ := mem_product.mp hp
  obtain ⟨x,hx,ex⟩ := mem_image.mp ha
  obtain ⟨y,hy,ey⟩ := mem_image.mp hb
  rw [← ex, ← ey]
  exact ⟨(good x hx).1, (good y hy).2⟩

/-- A type appearing on at least half the labels can be selected uniformly. -/
theorem select_type (H : Finset α) (P : α → Prop) [DecidablePred P]
    (r : ℕ) (h : 2*r ≤ H.card) :
    (∃ T ⊆ H, T.card = r ∧ ∀ i ∈ T, P i) ∨
    (∃ T ⊆ H, T.card = r ∧ ∀ i ∈ T, ¬ P i) := by
  by_cases hp : r ≤ (H.filter P).card
  · obtain ⟨T,ht,he⟩ := exists_subset_card_eq hp
    exact Or.inl ⟨T,fun _ hT => (mem_filter.mp (ht hT)).1,he,
      fun _ hT => (mem_filter.mp (ht hT)).2⟩
  · have hsum := card_filter_add_card_filter_not (s := H) P
    have hn : r ≤ (H.filter (fun i => ¬ P i)).card := by omega
    obtain ⟨T,ht,he⟩ := exists_subset_card_eq hn
    exact Or.inr ⟨T,fun _ hT => (mem_filter.mp (ht hT)).1,he,
      fun _ hT => (mem_filter.mp (ht hT)).2⟩

/-- Mirroring fixes the sum but leaves a translation in the difference. -/
theorem mirror (n m h : ℤ) :
    (n-h)+(m+h) = n+m ∧ (m+h)-(n-h) = m-n+2*h := by omega

/-- Doubling is an index translation on a difference of powers. -/
theorem twice_gap (i j : ℕ) :
    2 * ((2:ℤ)^j-2^i) = 2^(j+1)-2^(i+1) := by
  rw [pow_succ, pow_succ]
  ring

/-- On separated intervals, swapping the primes cannot identify two
of the displayed Goldbach representations. -/
theorem no_swap (n m R h g : ℤ) (hd : 2*R < m-n ∨ 2*R < n-m)
    (hh : -R ≤ h ∧ h ≤ R) (hg : -R ≤ g ∧ g ≤ R) :
    n-h ≠ m+g := by omega

#print axioms trimmed_pair_cost
#print axioms list_product_lower
#print axioms low_degree_cost
#print axioms project_both
#print axioms select_type
#print axioms mirror
#print axioms twice_gap
#print axioms no_swap
end SynchronizedChecks
