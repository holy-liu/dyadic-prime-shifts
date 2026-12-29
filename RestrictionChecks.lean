import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp

import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset

/-!
Finite estimates for two divisor cutoffs restricted to an actual prime.
The analytic upper bounds themselves are external.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace RestrictionChecks
open Finset

theorem progression_frequency (w x g z q k : ℝ)
    (hw : 0 < w) (hg : 0 < g) (hz : 0 < z) (hq : 0 < q) :
    (x/(w*g*z*q))*(w*k)=x/(g*z*q)*k := by
  field_simp

theorem margin_free (s u v : ℝ) (hv : v ≤ u) (hs : u+v=s)
    (h : s < 12/11) : 3*v/2+u/3 < 1 := by linarith

theorem progression_margin (d e : ℝ) (hd : 0 < d) (he : 2*e < d/2) :
    -d+2*e+d/4 < 0 := by linarith

theorem short_rounding (c : ℝ) (hc : c ≤ 6/11) :
    1/8+c ≤ 59/88 ∧ 1/8+c < 1 := by constructor <;> linarith

theorem tail_scale (y q : ℝ) (hy : 0 < y) (hq : 0 < q) :
    1/q*(1/(y/q))=1/y := by field_simp

theorem local_factor (p : ℝ) (hp : 2 < p) :
    ((p-1)/(p-2))/(p/(p-1)) = 1+1/(p*(p-2)) := by
  have h0 : 0 < p := by linarith
  have h1 : 0 < p-1 := by linarith
  have h2 : 0 < p-2 := by linarith
  field_simp
  ring

theorem collision (f g : ℝ) (hf : 0 ≤ f) (hg : g ≤ 4) :
    f*g ≤ 4*f := by nlinarith

theorem frequency_gap (a b c d : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hab : a+b ≤ 4) (h : a^2-b^2=2*(d-c)) :
    a*b ≤ (a^2+b^2)/2-(c-d)^2/8 := by
  have hh : (a+b)^2 ≤ 16 := by nlinarith
  have eq : (a-b)^2*(a+b)^2=4*(c-d)^2 := by
    rw [← mul_pow]
    have hh' : (a-b)*(a+b)=2*(d-c) := by linarith
    rw [hh']
    ring
  nlinarith only [eq, mul_le_mul_of_nonneg_left hh (sq_nonneg (a-b))]

theorem cosine_expansion (a b : ℝ) :
    (a-b)^2=1+(2*a^2-1)/2+(2*b^2-1)/2-2*a*b := by ring

theorem logarithm_ratio (s t : ℝ) :
    (1+2*s)*(1+2*t) ≤ (1+s+t)^2 := by
  nlinarith only [sq_nonneg (s-t)]

theorem kernel_cross (a b c : ℝ) (h : b^2 ≤ a*c) :
    2*b ≤ a+c ∨ a+c < 0 := by
  by_cases hn : a+c < 0
  · exact Or.inr hn
  left
  by_contra! he
  nlinarith only [h, sq_nonneg (a-c),
    mul_pos (sub_pos.mpr he) (show 0 < 2*b+(a+c) by linarith)]

theorem integral_union (a b c : ℝ) (ha : 0 ≤ a) (hc : 0 ≤ c)
    (hb : b^2 ≤ a*c) : a+2*b+c ≤ 2*(a+c) := by
  rcases kernel_cross a b c hb with h|h <;> linarith

theorem gram_expansion {ι κ : Type*} (s : Finset ι) (u : Finset κ)
    (a : ι → ℝ) (f : ι → κ → ℝ) :
    (∑ p ∈ u, (∑ i ∈ s, a i*f i p)^2) =
      ∑ i ∈ s, ∑ j ∈ s, a i*a j*(∑ p ∈ u, f i p*f j p) := by
  simp only [sq, sum_mul, mul_sum]
  rw [sum_comm]
  refine sum_congr rfl fun i _ => ?_
  rw [sum_comm]
  exact sum_congr rfl fun j _ => sum_congr rfl fun p _ => by ring

theorem off_diagonal_cost {ι : Type*} (s : Finset ι) (a r : ι → ℝ)
    (f : ι → ι → ℝ) (d : ℝ) (hd : 0 ≤ d)
    (hh : ∀ i ∈ s, ∀ j ∈ s, f i j ≤ d * |a i| * |a j|)
    (hr : ∀ i ∈ s, 1 ≤ r i) :
    (∑ i ∈ s, ∑ j ∈ s, f i j) ≤ d*s.card*(∑ i ∈ s, r i*(a i)^2) := by
  have h1 : (∑ i ∈ s, |a i|)^2 ≤ s.card*(∑ i ∈ s, (a i)^2) := by
    simpa using sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) (fun i => |a i|)
  have h2 : (∑ i ∈ s, (a i)^2) ≤ ∑ i ∈ s, r i*(a i)^2 := by
    exact sum_le_sum fun i hi => le_mul_of_one_le_left (sq_nonneg _) (hr i hi)
  calc
    _ ≤ ∑ i ∈ s, ∑ j ∈ s, d * |a i| * |a j| :=
      sum_le_sum fun i hi => sum_le_sum fun j hj => hh i hi j hj
    _ = d*(∑ i ∈ s, |a i|)^2 := by
      simp only [← mul_sum, ← sum_mul, sq, mul_assoc]
    _ ≤ _ := by
      rw [mul_assoc]
      exact mul_le_mul_of_nonneg_left (h1.trans
        (mul_le_mul_of_nonneg_left h2 (Nat.cast_nonneg _))) hd

theorem dual_weighted {ι : Type*} (s : Finset ι) (a r : ι → ℝ)
    (hr : ∀ i ∈ s, 0 < r i) (c : ℝ) (hc : 0 ≤ c)
    (h : ∀ b : ι → ℝ, (∑ i ∈ s, b i*a i)^2 ≤ c*(∑ i ∈ s, r i*(b i)^2)) :
    (∑ i ∈ s, (a i)^2/r i) ≤ c := by
  have ha := h (fun i => a i/r i)
  have h1 : (∑ i ∈ s, a i/r i*a i) = ∑ i ∈ s, (a i)^2/r i := by
    refine sum_congr rfl fun i hi => ?_
    rw [div_mul_eq_mul_div, sq]
  have h2 : (∑ i ∈ s, r i*(a i/r i)^2) = ∑ i ∈ s, (a i)^2/r i := by
    refine sum_congr rfl fun i hi => ?_
    have hi' := hr i hi
    field_simp
  rw [h1,h2] at ha
  by_contra! hlt
  exact (not_lt.mpr ha) (by rw [sq]; exact mul_lt_mul_of_pos_right hlt (by linarith))

theorem dual_scale (y x r v : ℝ) (hx : 0 < x) (hr : 0 < r) :
    (y/(2*x)*v)^2/r=y^2/(4*x)*(v^2/(x*r)) := by
  field_simp
  ring

theorem shift_count {ι : Type*} (s : Finset ι) (a r : ι → ℝ) (t b : ℝ)
    (hr : ∀ i ∈ s, 0 < r i)
    (h : ∀ i ∈ s, t^2*r i ≤ (a i)^2)
    (he : (∑ i ∈ s, (a i)^2/r i) ≤ b) :
    s.card*t^2 ≤ b := by
  have h1 : (∑ _i ∈ s, t^2) ≤ ∑ i ∈ s, (a i)^2/r i :=
    sum_le_sum (fun i hi => (le_div_iff₀ (hr i hi)).mpr (h i hi))
  simpa using h1.trans he

theorem weighted_error (a b r : ℝ) (hr : 0 < r) :
    (a+b)^2/r ≤ 2*a^2/r+2*b^2/r := by
  rw [← add_div]
  exact div_le_div_of_nonneg_right (by nlinarith only [sq_nonneg (a-b)]) hr.le

theorem uniform_error (a r l : ℝ) (hr : 0 < r) (h : r ≤ l) :
    a^2 ≤ l*(a^2/r) := by
  rw [← mul_div_assoc, le_div_iff₀ hr]
  nlinarith [mul_le_mul_of_nonneg_left h (sq_nonneg a)]

theorem coefficient_energy (u v b l y : ℝ) (hl : 0 ≤ l) (hy : 0 < y)
    (hu : u ≤ y*l) (hv : v ≤ l^2/y^2) (hp : 0 ≤ v)
    (hb : b^2 ≤ u*v) : b^2 ≤ l^3/y := by
  have he : y*l*(l^2/y^2)=l^3/y := by field_simp
  exact hb.trans ((mul_le_mul hu hv hp (mul_nonneg hy.le hl)).trans_eq he)

end RestrictionChecks

#print axioms RestrictionChecks.progression_frequency
#print axioms RestrictionChecks.margin_free
#print axioms RestrictionChecks.progression_margin
#print axioms RestrictionChecks.short_rounding
#print axioms RestrictionChecks.tail_scale
#print axioms RestrictionChecks.local_factor
#print axioms RestrictionChecks.collision
#print axioms RestrictionChecks.frequency_gap
#print axioms RestrictionChecks.cosine_expansion
#print axioms RestrictionChecks.logarithm_ratio
#print axioms RestrictionChecks.kernel_cross
#print axioms RestrictionChecks.integral_union
#print axioms RestrictionChecks.gram_expansion
#print axioms RestrictionChecks.off_diagonal_cost
#print axioms RestrictionChecks.dual_weighted
#print axioms RestrictionChecks.dual_scale
#print axioms RestrictionChecks.shift_count
#print axioms RestrictionChecks.weighted_error
#print axioms RestrictionChecks.uniform_error
#print axioms RestrictionChecks.coefficient_energy
