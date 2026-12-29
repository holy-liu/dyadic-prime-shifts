import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
Finite calculations for the critical interval. Each element of the block domain
represents a full prime power. Analytic distribution estimates are separate.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace CriticalChecks
open Finset

variable {ι κ : Type*} [DecidableEq ι] [DecidableEq κ]

/-- Transpose the membership relation of a family of subsets. -/
def pattern (s : Finset κ) (d : κ → Finset ι) (p : ι) : Finset κ :=
  s.filter (fun j => p ∈ d j)

omit [DecidableEq κ] in
theorem pattern_subset (s : Finset κ) (d : κ → Finset ι) (p : ι) :
    pattern s d p ⊆ s := filter_subset _ _

theorem pattern_recover (s : Finset κ) (t : Finset ι) (d : κ → Finset ι)
    (hd : ∀ j ∈ s, d j ⊆ t) (j : κ) (hj : j ∈ s) :
    pattern t (pattern s d) j = d j := by
  ext p
  simp only [pattern, mem_filter, hj, true_and]
  exact ⟨fun h => h.2, fun h => ⟨hd j hj h, h⟩⟩

theorem pattern_injective (s : Finset κ) (t : Finset ι) (d e : κ → Finset ι)
    (hd : ∀ j ∈ s, d j ⊆ t) (he : ∀ j ∈ s, e j ⊆ t)
    (h : ∀ p ∈ t, pattern s d p = pattern s e p) :
    ∀ j ∈ s, d j = e j := by
  intro j hj
  rw [← pattern_recover s t d hd j hj, ← pattern_recover s t e he j hj]
  apply filter_congr
  intro p hp
  rw [h p hp]

theorem pattern_realizes (s : Finset κ) (t : Finset ι) (b : ι → Finset κ)
    (hb : ∀ p ∈ t, b p ⊆ s) :
    ∃ d : κ → Finset ι, (∀ j ∈ s, d j ⊆ t) ∧
      (∀ p ∈ t, pattern s d p = b p) :=
  ⟨pattern t b, fun j _ => pattern_subset t b j, pattern_recover t s b hb⟩

omit [DecidableEq κ] in
theorem pattern_weight (s : Finset κ) (t : Finset ι) (d : κ → Finset ι)
    (hd : ∀ j ∈ s, d j ⊆ t) (w : κ → ℝ) :
    (∏ j ∈ s, w j ^ (d j).card) = ∏ p ∈ t, ∏ j ∈ pattern s d p, w j := by
  calc
    _ = ∏ j ∈ s, ∏ p ∈ t, if p ∈ d j then w j else 1 := by
      apply prod_congr rfl
      intro j hj
      have hh : t.filter (fun p => p ∈ d j) = d j := by
        ext p
        rw [mem_filter]
        exact ⟨fun h => h.2, fun h => ⟨hd j hj h, h⟩⟩
      rw [← prod_filter, hh, prod_const]
    _ = _ := by
      rw [prod_comm]
      apply prod_congr rfl
      intro p _
      rw [← prod_filter]
      rfl

theorem common_sign (a b g : ℕ) :
    (-1:ℝ)^(g+a)*(-1:ℝ)^(g+b) = (-1:ℝ)^a*(-1:ℝ)^b := by
  have h : (-1:ℝ)^g * (-1:ℝ)^g = 1 := by rw [← mul_pow]; norm_num
  rw [pow_add, pow_add, mul_mul_mul_comm, h, one_mul]

/-- Survival probability and truncated inclusion-exclusion for a finite list. -/
def survive : List ℝ → ℝ
  | [] => 1
  | p :: l => (1-p) * survive l

def upper : List ℝ → ℕ → ℝ
  | [], _ => 1
  | _ :: _, 0 => 1
  | p :: l, k+1 => upper l (k+1) - p * upper l k

theorem survive_bounds (l : List ℝ) (h : ∀ p ∈ l, 0 ≤ p ∧ p ≤ 1) :
    0 ≤ survive l ∧ survive l ≤ 1 := by
  induction l with
  | nil => simp [survive]
  | cons p l ih =>
    obtain ⟨hp,hp'⟩ := h p (by simp)
    obtain ⟨hl,hl'⟩ := ih (fun a ha => h a (by simp [ha]))
    rw [survive]
    exact ⟨mul_nonneg (sub_nonneg.mpr hp') hl, by nlinarith [mul_nonneg hp hl]⟩

theorem bonferroni (l : List ℝ) (h : ∀ p ∈ l, 0 ≤ p ∧ p ≤ 1) (k : ℕ) :
    0 ≤ (-1:ℝ)^k * (upper l k - survive l) := by
  induction l generalizing k with
  | nil => simp [upper, survive]
  | cons p l ih =>
    cases k with
    | zero =>
      simpa only [pow_zero, one_mul, upper] using
        sub_nonneg.mpr (survive_bounds (p :: l) h).2
    | succ k =>
      have hl : ∀ a ∈ l, 0 ≤ a ∧ a ≤ 1 := fun a ha => h a (by simp [ha])
      have ha := ih hl (k+1)
      have hb := mul_nonneg (h p (by simp)).1 (ih hl k)
      rw [upper, survive, pow_succ]
      rw [pow_succ] at ha
      linarith only [ha,hb]

theorem even_upper (l : List ℝ) (h : ∀ p ∈ l, 0 ≤ p ∧ p ≤ 1) (k : ℕ) :
    survive l ≤ upper l (2*k) := by
  have b := bonferroni l h (2*k)
  rw [pow_mul] at b
  norm_num at b
  exact b

theorem support_square (s : Finset ι) (t : ι → ℝ) (b : Finset ι)
    (hb : ∀ i ∈ s, t i ≠ 0 → i ∈ b) :
    (∑ i ∈ s, |t i|)^2 ≤ (b.card:ℝ) * ∑ i ∈ s, (t i)^2 := by
  have h : (∑ i ∈ s, |t i|) = ∑ i ∈ s ∩ b, |t i| := by
    symm
    apply sum_subset inter_subset_left
    intro i hi hn
    have hz : t i = 0 := by
      by_contra he
      exact hn (mem_inter.mpr ⟨hi,hb i hi he⟩)
    simp [hz]
  rw [h]
  have h1 := sum_mul_sq_le_sq_mul_sq (s ∩ b) (fun _ => (1:ℝ)) (fun i => |t i|)
  simp only [one_mul, one_pow, sq_abs, sum_const, nsmul_eq_mul, mul_one] at h1
  refine h1.trans (mul_le_mul ?_ ?_ ?_ ?_)
  · exact Nat.cast_le.mpr (card_le_card inter_subset_right)
  · apply sum_le_sum_of_subset_of_nonneg inter_subset_left
    intro i _ _
    exact sq_nonneg _
  · exact sum_nonneg fun _ _ => sq_nonneg _
  · exact Nat.cast_nonneg _

theorem match_exponents (lam loglam logtwo : ℝ) (h : lam*logtwo=1) :
    2*(lam/2)-2-lam*(loglam-logtwo) = lam-1-lam*loglam := by
  linarith

theorem exponent_lower (lam loglam : ℝ)
    (h0 : 0 ≤ lam) (h1 : lam ≤ 1442696/1000000) (h2 : 366512/1000000 ≤ loglam) :
    86069/1000000 < 1-lam+lam*loglam := by
  nlinarith

theorem sieve_factors (s u v : ℝ) :
    (s^2+u)*(s^2+v) = s^4 + s^2*u + s^2*v + u*v := by ring

theorem pair_difference (mm mv a b c l e : ℝ)
    (h : mv = c-a-b+mm) (ha : |a-2*l| ≤ e) (hb : |b-2*l| ≤ e)
    (hc : |c-4*l| ≤ e) :
    |mv-mm| ≤ 3*e := by
  obtain ⟨ha1,ha2⟩ := abs_le.mp ha
  obtain ⟨hb1,hb2⟩ := abs_le.mp hb
  obtain ⟨hc1,hc2⟩ := abs_le.mp hc
  apply abs_le.mpr
  constructor <;> linarith

end CriticalChecks

#print axioms CriticalChecks.pattern_subset
#print axioms CriticalChecks.pattern_recover
#print axioms CriticalChecks.pattern_injective
#print axioms CriticalChecks.pattern_realizes
#print axioms CriticalChecks.pattern_weight
#print axioms CriticalChecks.common_sign
#print axioms CriticalChecks.survive_bounds
#print axioms CriticalChecks.bonferroni
#print axioms CriticalChecks.even_upper
#print axioms CriticalChecks.support_square
#print axioms CriticalChecks.match_exponents
#print axioms CriticalChecks.exponent_lower
#print axioms CriticalChecks.sieve_factors
#print axioms CriticalChecks.pair_difference
