import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.BigOperators.Group.Finset.Powerset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
Finite steps in the truncation at an even number of blocks.
The analytic bounds on integer sums are in the accompanying notes.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace EvenTailChecks
open Finset
variable {ι : Type*} [DecidableEq ι]

def alt (s : Finset ι) (u : Finset ι → ℝ) : ℝ :=
  ∑ t ∈ s.powerset, (-1:ℝ)^t.card * u t

theorem remove_constant (s : Finset ι) (hs : s.Nonempty) (u : Finset ι → ℝ) (c : ℝ) :
    alt s (fun t => u t - c) = alt s u := by
  obtain ⟨i, hi⟩ := hs
  have h : (∑ t ∈ s.powerset, (-1:ℝ)^t.card * c) = 0 := by
    rw [← insert_erase hi, sum_powerset_insert (notMem_erase i s), ← sum_add_distrib]
    apply sum_eq_zero
    intro t ht
    have he : i ∉ t := fun h => notMem_erase i s (mem_powerset.mp ht h)
    rw [card_insert_of_notMem he, pow_succ]
    ring
  simp only [alt, mul_sub, sum_sub_distrib, h, sub_zero]

theorem even_sign {s t : Finset ι} (ht : t ⊆ s) (he : (-1:ℝ)^s.card = 1) :
    (-1:ℝ)^(s \ t).card = (-1:ℝ)^t.card := by
  have h : (-1:ℝ)^(s \ t).card * (-1:ℝ)^t.card = 1 := by
    rw [← pow_add, card_sdiff_of_subset ht, Nat.sub_add_cancel (card_le_card ht), he]
  have k : (-1:ℝ)^t.card * (-1:ℝ)^t.card = 1 := by
    rw [← mul_pow]
    norm_num
  calc
    _ = (-1:ℝ)^(s \ t).card * ((-1:ℝ)^t.card * (-1:ℝ)^t.card) := by rw [k, mul_one]
    _ = _ := by rw [← mul_assoc, h, one_mul]

theorem paired_alt (s : Finset ι) (hs : s.Nonempty) (he : (-1:ℝ)^s.card = 1)
    (u : Finset ι → ℝ) (c : ℝ) :
    alt s (fun t => u t + u (s \ t) - c) = 2 * alt s u := by
  rw [remove_constant _ hs (fun t => u t + u (s \ t))]
  have h : alt s (fun t => u (s \ t)) = alt s u := by
    unfold alt
    refine sum_bij' (fun t _ => s \ t) (fun t _ => s \ t)
      (fun _ _ => mem_powerset.mpr sdiff_subset)
      (fun _ _ => mem_powerset.mpr sdiff_subset)
      (fun _ h => Finset.sdiff_sdiff_eq_self (mem_powerset.mp h))
      (fun _ h => Finset.sdiff_sdiff_eq_self (mem_powerset.mp h)) ?_
    intro t ht
    rw [even_sign (mem_powerset.mp ht) he]
  unfold alt at *
  simp only [mul_add, sum_add_distrib, h, two_mul]

/-- The error can be charged only to the subset pairs close to the cutoff. -/
theorem strip_charge (s : Finset ι) (hs : s.Nonempty) (he : (-1:ℝ)^s.card = 1)
    (u e : Finset ι → ℝ) (c : ℝ)
    (hb : ∀ t ∈ s.powerset, |u t + u (s \ t) - c| ≤ e t) :
    2 * |alt s u| ≤ ∑ t ∈ s.powerset, e t := by
  rw [← abs_of_pos (show (0:ℝ) < 2 by norm_num), ← abs_mul, ← paired_alt s hs he u c]
  unfold alt
  refine le_trans (abs_sum_le_sum_abs _ _) (sum_le_sum ?_)
  intro t ht
  rw [abs_mul, abs_pow, abs_neg, abs_one, one_pow, one_mul]
  exact hb t ht

theorem outside_strip (s : Finset ι) (hs : s.Nonempty) (he : (-1:ℝ)^s.card = 1)
    (u : Finset ι → ℝ) (c : ℝ)
    (hb : ∀ t ∈ s.powerset, u t + u (s \ t) = c) :
    alt s u = 0 := by
  have h := paired_alt s hs he u c
  have hz : alt s (fun t => u t + u (s \ t) - c) = 0 := by
    apply sum_eq_zero
    intro t ht
    simp only [hb t ht, sub_self, mul_zero]
  linarith only [h, hz]

theorem one_window (x d c : ℝ) (u : ℝ → ℝ)
    (hlo : ∀ t, t < 1/2-d → u t = c) (hhi : ∀ t, 1/2 < t → u t = 0)
    (hd : 0 ≤ d) (hw : d < |x-1/2|) : u x + u (1-x) = c := by
  rcases lt_abs.mp hw with hx|hx
  · rw [hhi _ (by linarith), hlo _ (by linarith), zero_add]
  · rw [hlo _ (by linarith), hhi _ (by linarith), add_zero]

/-- The four variables are the log masses in the four parts of two subsets. -/
theorem paired_widths (a b c d t : ℝ)
    (hab : |(a+b)-(c+d)| ≤ 2*t) (hac : |(a+c)-(b+d)| ≤ 2*t) :
    |a-d| ≤ 2*t ∧ |b-c| ≤ 2*t := by
  rw [abs_le] at hab hac
  constructor <;> rw [abs_le] <;> constructor <;> linarith

theorem large_pair (a b c d : ℝ) (ht : 1 ≤ a+b+c+d)
    (ha : |a-d| ≤ 1/4) (hb : |b-c| ≤ 1/4) :
    (1/8 ≤ a ∧ 1/8 ≤ d) ∨ (1/8 ≤ b ∧ 1/8 ≤ c) := by
  rw [abs_le] at ha hb
  rcases le_total (a+d) (b+c) with h|h
  · right
    constructor <;> linarith
  · left
    constructor <;> linarith

omit [DecidableEq ι] in
theorem marked_mass (s : Finset ι) (x : ι → ℝ) (w : ℝ)
    (ht : ∑ i ∈ s, x i = 1) :
    ∑ i ∈ s, x i * w = w := by
  rw [← sum_mul, ht, one_mul]

omit [DecidableEq ι] in
theorem center_cauchy (s : Finset ι) (u b : ι → ℝ)
    (h : ∀ i ∈ s, b i * |u i| = |u i|) :
    (∑ i ∈ s, |u i|)^2 ≤ (∑ i ∈ s, (b i)^2) * ∑ i ∈ s, (u i)^2 := by
  have hh := sum_mul_sq_le_sq_mul_sq s b (fun i => |u i|)
  rw [sum_congr rfl h] at hh
  simpa only [sq_abs] using hh

theorem rank_tail {r k : ℕ} (hk : r ≤ k) :
    (2:ℝ)^r * 2^k ≤ 4^k := by
  calc
    _ ≤ (2:ℝ)^k * 2^k := mul_le_mul_of_nonneg_right
      (pow_le_pow_right₀ (by norm_num : (1:ℝ) ≤ 2) hk) (pow_nonneg (by norm_num) _)
    _ = _ := by rw [← mul_pow]; norm_num

/-- The rounding loss is one power of z^d. -/
theorem list_rounding (v d : ℕ) (hd : 0 < d) (z : ℝ) (hz : 1 ≤ z) :
    z^v ≤ (z^d)^(v/d + 1) := by
  rw [← pow_mul]
  apply pow_le_pow_right₀ hz
  have hm := Nat.mod_add_div v d
  have hr := Nat.mod_lt v hd
  rw [Nat.mul_add, Nat.mul_one]
  omega

theorem list_exception (v d u : ℕ) (hd : 0 < d) (hu : u < d*v) :
    u < d^2*(v/d+1) := by
  have h : v < d*(v/d+1) := by
    have hm := Nat.mod_add_div v d
    have hr := Nat.mod_lt v hd
    rw [Nat.mul_add, Nat.mul_one]
    omega
  rw [sq, mul_assoc]
  exact lt_trans hu (Nat.mul_lt_mul_of_pos_left h hd)

theorem indicator_cost (l : ℝ) (h : 22314/100000 ≤ l) :
    51/50 * (5/4+1/1000) - 13/10*l < 986/1000 := by
  linarith

theorem two_divisor_cost (l : ℝ) (h : l ≤ 694/1000) :
    105/100 < 4-2*(51/50)-13/10*l := by
  linarith

theorem holder_exponents :
    let t := (2:ℝ)/8192
    1/100 < 104/100*(1-t)-8*t-51/50 ∧
      1/100 < 1-t-8*t-986/1000 := by
  norm_num

theorem cutoff_rates :
    (50:ℝ)/51/12/200 = 1/2448 ∧
    (1-50/51)/12/4 = (1:ℝ)/2448 ∧
    1/2448 < (693:ℝ)/1000 - (81/10)/12 := by
  norm_num

end EvenTailChecks

#print axioms EvenTailChecks.remove_constant
#print axioms EvenTailChecks.even_sign
#print axioms EvenTailChecks.paired_alt
#print axioms EvenTailChecks.strip_charge
#print axioms EvenTailChecks.outside_strip
#print axioms EvenTailChecks.one_window
#print axioms EvenTailChecks.paired_widths
#print axioms EvenTailChecks.large_pair
#print axioms EvenTailChecks.marked_mass
#print axioms EvenTailChecks.center_cauchy
#print axioms EvenTailChecks.rank_tail
#print axioms EvenTailChecks.list_rounding
#print axioms EvenTailChecks.list_exception
#print axioms EvenTailChecks.indicator_cost
#print axioms EvenTailChecks.two_divisor_cost
#print axioms EvenTailChecks.holder_exponents
#print axioms EvenTailChecks.cutoff_rates
