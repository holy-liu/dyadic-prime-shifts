import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
Finite inequalities for absolute truncation at one shift. The local distributions,
real logarithm inputs, asymptotic bounds and uniform constants are separate.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace AbsoluteChecks
open Finset

variable {ι : Type*}

theorem crossed_product (x y u v w t : ℝ) (hx : x^2 ≤ u*w) (hy : y^2 ≤ v*t) :
    |x*y|^2 ≤ (u*t)*(v*w) := by
  rw [sq_abs, mul_pow]
  calc
    _ ≤ (u*w)*(v*t) := mul_le_mul hx hy (sq_nonneg _) ((sq_nonneg _).trans hx)
    _ = _ := by ring

theorem two_tests (s : Finset ι) (x y u v w t : ι → ℝ)
    (hu : ∀ i ∈ s, 0 ≤ u i * t i) (hv : ∀ i ∈ s, 0 ≤ v i * w i)
    (hx : ∀ i ∈ s, (x i)^2 ≤ u i * w i) (hy : ∀ i ∈ s, (y i)^2 ≤ v i * t i) :
    (∑ i ∈ s, |x i * y i|)^2 ≤
       (∑ i ∈ s, u i * t i) * ∑ i ∈ s, v i * w i := by
  have h : (∑ i ∈ s, |x i * y i|) ≤
      ∑ i ∈ s, Real.sqrt (u i * t i) * Real.sqrt (v i * w i) := by
    apply sum_le_sum
    intro i hi
    rw [← Real.sqrt_mul (hu i hi)]
    exact Real.le_sqrt_of_sq_le (crossed_product _ _ _ _ _ _ (hx i hi) (hy i hi))
  have hh := sum_mul_sq_le_sq_mul_sq s (fun i => Real.sqrt (u i * t i))
    (fun i => Real.sqrt (v i * w i))
  have h1 : (∑ i ∈ s, Real.sqrt (u i * t i)^2) = ∑ i ∈ s, u i * t i :=
    sum_congr rfl fun i hi => Real.sq_sqrt (hu i hi)
  have h2 : (∑ i ∈ s, Real.sqrt (v i * w i)^2) = ∑ i ∈ s, v i * w i :=
    sum_congr rfl fun i hi => Real.sq_sqrt (hv i hi)
  rw [h1,h2] at hh
  exact (pow_le_pow_left₀ (sum_nonneg (fun _ _ => abs_nonneg _)) h 2).trans hh

theorem mixed_cost (q c a b d e : ℝ)
    (h1 : q ≤ c*a*e) (h2 : 0 ≤ b*d) :
    q*(b*d) ≤ c*(a*d)*(b*e) := by
  calc
    _ ≤ c*a*e*(b*d) := mul_le_mul_of_nonneg_right h1 h2
    _ = _ := by ring

theorem delete_product (x y x' y' : ℝ) :
    |x*y-x'*y'| ≤ |x-x'| * |y| + |x'| * |y-y'| := by
  rw [← abs_mul, ← abs_mul, show x*y-x'*y'=(x-x')*y+x'*(y-y') by ring]
  exact abs_add_le _ _

theorem discard_square (x u b : ℝ) (hx : x^2 ≤ u) (hb : 1 ≤ b) :
    x^2 ≤ u*b := by
  exact hx.trans (le_mul_of_one_le_right ((sq_nonneg _).trans hx) hb)

theorem two_residues (p q : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q) :
    1-p-q ≤ (1-p)*(1-q) := by
  nlinarith [mul_nonneg hp hq]

theorem one_residue (p a : ℝ) (hp : 0 ≤ p) (ha : a ≤ 1) :
    1-p ≤ 1-a*p := by
  nlinarith [mul_nonneg (sub_nonneg.mpr ha) hp]

theorem high_count (k shared outside H : ℝ) (he : k=shared+outside)
    (hk : 1.325*H < k) (hh : shared ≤ 0.0009*1.0204*H) (h : 0 ≤ H) :
    1.324*H < outside := by
  linarith

theorem large_shared {s t : Finset ι} (f : ι → ℝ) (h : t ⊆ s)
    (M : ℝ) (hb : ∀ i ∈ t, M ≤ f i) (hp : ∀ i ∈ s, 0 ≤ f i) :
    t.card * M ≤ ∑ i ∈ s, f i := by
  calc
    _ = ∑ _i ∈ t, M := by simp
    _ ≤ ∑ i ∈ t, f i := sum_le_sum hb
    _ ≤ _ := sum_le_sum_of_subset_of_nonneg h (fun i hi _ => hp i hi)

theorem ordinary_rank {k r : ℕ} (hr : r ≤ k) :
    (4:ℝ)^r * 4^k ≤ 16^k := by
  calc
    _ ≤ (4:ℝ)^k * 4^k := mul_le_mul_of_nonneg_right
      (pow_le_pow_right₀ (by norm_num : (1:ℝ) ≤ 4) hr) (pow_nonneg (by norm_num) _)
    _ = _ := by rw [← mul_pow]; norm_num

theorem low_exponent (l : ℝ) (h : l ≤ 0.693148) :
    0.02037 < 4 - 3*1.0204 - 1.325*l := by linarith

theorem high_exponent (l : ℝ) (h : 0.262364 ≤ l) :
    0.02074 < 1 - 1.0204*(1.3+0.0001) + 1.324*l := by linarith

theorem small_exponent :
    (0.01:ℝ) < 0.0204*0.495 ∧ (0.99:ℝ) = 2-1.01 := by norm_num

theorem rank_exponent (l : ℝ) (h : 0.980829 ≤ l) :
    0.056 < (25/9-0.0009)*l-8/3-0.0001 := by linarith

theorem diagonal_exponent (l : ℝ) (h : 0.693147 ≤ l) :
    1/5 < (25/9)*(2*l)-16.001/5 := by linarith

theorem combined_rates :
    (1/100:ℝ)/1.0204 = 25/2551 ∧
    (25:ℝ)/2551 < 0.495*(1-1/1.0204) ∧
    (25:ℝ)/2551 < 0.056/2 ∧
    (25:ℝ)/2551*(9/25) = 9/2551 ∧
    (1:ℝ)/10*(9/25) = 9/250 ∧
    (9:ℝ)/2551 > 8/2448 := by norm_num

end AbsoluteChecks

#print axioms AbsoluteChecks.crossed_product
#print axioms AbsoluteChecks.two_tests
#print axioms AbsoluteChecks.mixed_cost
#print axioms AbsoluteChecks.delete_product
#print axioms AbsoluteChecks.discard_square
#print axioms AbsoluteChecks.two_residues
#print axioms AbsoluteChecks.one_residue
#print axioms AbsoluteChecks.high_count
#print axioms AbsoluteChecks.large_shared
#print axioms AbsoluteChecks.ordinary_rank
#print axioms AbsoluteChecks.low_exponent
#print axioms AbsoluteChecks.high_exponent
#print axioms AbsoluteChecks.small_exponent
#print axioms AbsoluteChecks.rank_exponent
#print axioms AbsoluteChecks.diagonal_exponent
#print axioms AbsoluteChecks.combined_rates
