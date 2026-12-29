import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.BigOperators.Group.Finset.Powerset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FieldSimp

/-!
Inclusion-exclusion over the labels still to be drawn. The recurrence
proves the finite positivity and support statements for all ranks.
The prime distribution estimates and limits are separate written proofs.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace OccupancyChecks
open Finset
variable {ι : Type*} [DecidableEq ι]

def cover (s : Finset ι) (x : ι → ℝ) (r : ℕ) : ℝ :=
  ∑ t ∈ s.powerset, (-1:ℝ)^t.card * (1-∑ j ∈ t, x j)^r

theorem omit_label (s : Finset ι) (i : ι) (f : Finset ι → ℝ) :
    ∑ t ∈ (s.erase i).powerset, f t =
    ∑ t ∈ s.powerset, if i ∉ t then f t else 0 := by
  have he : (s.erase i).powerset = s.powerset.filter (fun t => i ∉ t) := by
    ext t
    rw [mem_powerset, mem_filter, mem_powerset]
    constructor
    · intro h
      exact ⟨fun _ hj => (mem_erase.mp (h hj)).2, fun hi => notMem_erase i s (h hi)⟩
    · rintro ⟨hs, hi⟩ j hj
      exact mem_erase.mpr ⟨fun h => hi (h ▸ hj), hs hj⟩
  rw [he, sum_filter]

theorem unused_mass {U t : Finset ι} (h : t ⊆ U) (x : ι → ℝ)
    (ht : ∑ i ∈ U, x i = 1) :
    (∑ i ∈ U, if i ∉ t then x i else 0) = 1-∑ i ∈ t, x i := by
  rw [← sum_filter]
  have he : U.filter (fun i => i ∉ t) = U \ t := by
    ext i
    rw [mem_filter, mem_sdiff]
  rw [he]
  exact eq_sub_of_add_eq ((sum_sdiff h).trans ht)

/-- Strip off the first draw. The set s lists only the missing labels. -/
theorem first_draw {U s : Finset ι} (hs : s ⊆ U) (x : ι → ℝ)
    (ht : ∑ i ∈ U, x i = 1) (r : ℕ) :
    cover s x (r+1) = ∑ i ∈ U, x i * cover (s.erase i) x r := by
  unfold cover
  simp_rw [omit_label, mul_sum]
  rw [sum_comm (s := U)]
  refine sum_congr rfl ?_
  intro t h
  have hm := unused_mass ((mem_powerset.mp h).trans hs) x ht
  rw [pow_succ, ← mul_assoc, ← hm, mul_sum]
  refine sum_congr rfl ?_
  intro i _
  by_cases hi : i ∈ t
  · simp [hi]
  · simp only [hi, not_false_eq_true, ite_true]
    ring

theorem no_draws (s : Finset ι) (x : ι → ℝ) :
    cover s x 0 = if s = ∅ then 1 else 0 := by
  by_cases hs : s = ∅
  · simp [hs, cover]
  rw [ite_eq_right hs]
  obtain ⟨i, hi⟩ := nonempty_iff_ne_empty.mpr hs
  unfold cover
  rw [← insert_erase hi, sum_powerset_insert (notMem_erase i s), ← sum_add_distrib]
  refine sum_eq_zero ?_
  intro t ht
  have h : i ∉ t := fun hi => notMem_erase i s (mem_powerset.mp ht hi)
  rw [card_insert_of_notMem h, pow_succ]
  ring

theorem cover_range {U s : Finset ι} (hs : s ⊆ U) (x : ι → ℝ)
    (hx : ∀ i ∈ U, 0 ≤ x i) (ht : ∑ i ∈ U, x i = 1) (r : ℕ) :
    0 ≤ cover s x r ∧ cover s x r ≤ 1 := by
  induction r generalizing s with
  | zero =>
    rw [no_draws]
    split <;> norm_num
  | succ r ih =>
    rw [first_draw hs x ht]
    constructor
    · exact sum_nonneg (fun i hi =>
        mul_nonneg (hx i hi) (ih ((erase_subset i s).trans hs)).1)
    · refine le_trans (sum_le_sum (g := x) ?_) ht.le
      intro i hi
      exact mul_le_of_le_one_right (hx i hi) (ih ((erase_subset i s).trans hs)).2

theorem last_draw_nonneg {U s : Finset ι} (hs : s ⊆ U) (x : ι → ℝ)
    (hx : ∀ i ∈ U, 0 ≤ x i) (ht : ∑ i ∈ U, x i = 1) (r : ℕ) :
    0 ≤ cover s x (r+1) - cover s x r := by
  rw [sub_nonneg]
  induction r generalizing s with
  | zero =>
    rw [no_draws]
    split
    · next h => simp [h, cover]
    · exact (cover_range hs x hx ht 1).1
  | succ r ih =>
    rw [first_draw hs x ht r, first_draw hs x ht (r+1)]
    exact sum_le_sum (fun i hi =>
      mul_le_mul_of_nonneg_left (ih ((erase_subset i s).trans hs)) (hx i hi))

theorem too_many_labels {U s : Finset ι} (hs : s ⊆ U) (x : ι → ℝ)
    (ht : ∑ i ∈ U, x i = 1) {r : ℕ} (hr : r < s.card) :
    cover s x r = 0 := by
  induction r generalizing s with
  | zero =>
    rw [no_draws, ite_eq_right (nonempty_iff_ne_empty.mp (card_pos.mp hr))]
  | succ r ih =>
    rw [first_draw hs x ht]
    apply sum_eq_zero
    intro i _
    have h : r < (s.erase i).card := by
      by_cases hi : i ∈ s
      · rw [card_erase_of_mem hi]
        omega
      · rw [erase_eq_of_notMem hi]
        omega
    rw [ih ((erase_subset i s).trans hs) h, mul_zero]

theorem one_label (i : ι) (x : ι → ℝ) (hx : x i = 1) (r : ℕ) :
    cover {i} x (r+1) = 1 := by
  rw [first_draw (U := {i}) (s := {i}) (by exact Subset.rfl) x (by simpa using hx) r]
  simp [hx, cover]

theorem complement_profile (s : Finset ι) (x : ι → ℝ) (ht : ∑ i ∈ s, x i = 1)
    (f : ℝ → ℝ) :
    (∑ t ∈ s.powerset, (-1:ℝ)^t.card * f (1-∑ i ∈ t, x i)) =
    (-1:ℝ)^s.card * ∑ t ∈ s.powerset, (-1:ℝ)^t.card * f (∑ i ∈ t, x i) := by
  rw [mul_sum]
  refine sum_bij' (fun t _ => s \ t) (fun t _ => s \ t)
    (fun _ _ => mem_powerset.mpr sdiff_subset)
    (fun _ _ => mem_powerset.mpr sdiff_subset)
    (fun _ h => Finset.sdiff_sdiff_eq_self (mem_powerset.mp h))
    (fun _ h => Finset.sdiff_sdiff_eq_self (mem_powerset.mp h)) ?_
  intro t h
  have hp := mem_powerset.mp h
  have he : ∑ i ∈ s \ t, x i = 1-∑ i ∈ t, x i :=
    eq_sub_of_add_eq ((sum_sdiff hp).trans ht)
  have hc : (s \ t).card + t.card = s.card := by
    rw [card_sdiff_of_subset hp, Nat.sub_add_cancel (card_le_card hp)]
  have hu : (-1:ℝ)^(s \ t).card * (-1:ℝ)^(s \ t).card = 1 := by
    rw [← mul_pow]
    norm_num
  have hs : (-1:ℝ)^s.card * (-1:ℝ)^(s \ t).card = (-1:ℝ)^t.card := by
    rw [← hc, pow_add, mul_right_comm, hu, one_mul]
  rw [he, ← mul_assoc, hs]

theorem correction (r a : ℝ) :
    (r-a)^2-2*(1-a)*(r-a) = r*(r-2)+1-(1-a)^2 := by ring

theorem mass_correction (q b a : ℝ) :
    q-2*a*(1-b)+a^2/2-2*(1-a)*(1-b-a/2) =
      q-2+2*b+a-a^2/2 := by ring

theorem next_mass (r : ℝ) (hr : 1 ≤ r) :
    (r+1)^2/(2*r+1)+r^2/(2*r-1)-(r+1) = r/(4*r^2-1) := by
  have h₁ : 2*r+1 ≠ 0 := by linarith
  have h₂ : 2*r-1 ≠ 0 := by linarith
  have h₃ : 4*r^2-1 ≠ 0 := by nlinarith
  symm
  apply (div_eq_iff h₃).mpr
  have ha : (r+1)^2/(2*r+1)*(4*r^2-1) = (r+1)^2*(2*r-1) := by
    rw [show 4*r^2-1 = (2*r+1)*(2*r-1) by ring, ← mul_assoc, div_mul_cancel₀ _ h₁]
  have hb : r^2/(2*r-1)*(4*r^2-1) = r^2*(2*r+1) := by
    rw [show 4*r^2-1 = (2*r-1)*(2*r+1) by ring, ← mul_assoc, div_mul_cancel₀ _ h₂]
  rw [sub_mul, add_mul, ha, hb]
  ring

theorem next_correction (c : ℝ) : (1+c)^2-2*c*(1+c) = 1-c^2 := by ring

#print axioms omit_label
#print axioms unused_mass
#print axioms first_draw
#print axioms no_draws
#print axioms cover_range
#print axioms last_draw_nonneg
#print axioms too_many_labels
#print axioms one_label
#print axioms complement_profile
#print axioms correction
#print axioms mass_correction
#print axioms next_mass
#print axioms next_correction

end OccupancyChecks
