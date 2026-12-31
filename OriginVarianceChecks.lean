import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Two tests for the variance at an origin. The sieve estimates and limits
are separate from the finite comparison below. -/
set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace OriginVarianceChecks

theorem centered_cost (f q d t c : ℝ) :
    q*d^2 + 2*t*c*(f*d) - 2*t*(q*d) + (c^2-2*c)*t^2*f + t^2*q =
      (q-f)*(d-t)^2 + f*(d+(c-1)*t)^2 := by ring

theorem centered_nonneg (f q d t c : ℝ) (hf : 0 ≤ f) (hq : f ≤ q) :
    0 ≤ q*d^2 + 2*t*c*(f*d) - 2*t*(q*d) + (c^2-2*c)*t^2*f + t^2*q := by
  rw [centered_cost]
  exact add_nonneg (mul_nonneg (sub_nonneg.mpr hq) (sq_nonneg _))
    (mul_nonneg hf (sq_nonneg _))

theorem finite_variance {ι : Type*} (s : Finset ι) (f q d : ι → ℝ) (t c : ℝ)
    (hf : ∀ i ∈ s, 0 ≤ f i) (hq : ∀ i ∈ s, f i ≤ q i)
    (hc : 0 < c) (hF : ∑ i ∈ s, f i = 1) (hQ : ∑ i ∈ s, q i = c)
    (hd : ∑ i ∈ s, q i * d i = 0) :
    -2*t*(∑ i ∈ s, f i * d i) - (c-1)*t^2 ≤ (∑ i ∈ s, q i * (d i)^2)/c := by
  have h : 0 ≤ ∑ i ∈ s, (q i*(d i)^2 + 2*t*c*(f i*d i) - 2*t*(q i*d i) +
      (c^2-2*c)*t^2*f i + t^2*q i) :=
    Finset.sum_nonneg fun i hi => centered_nonneg _ _ _ _ _ (hf i hi) (hq i hi)
  simp only [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum,
    hF, hQ, hd] at h
  apply (le_div_iff₀ hc).2
  linarith

theorem class_residual {ι : Type*} (s : Finset ι) (q u : ι → ℝ) (b : ℝ)
    (hb : (∑ i ∈ s, q i*u i) = b*(∑ i ∈ s, q i)) :
    ∑ i ∈ s, q i*(u i-b) = 0 := by
  simp only [mul_sub, Finset.sum_sub_distrib, ← Finset.sum_mul, hb]
  ring

theorem conditioned_square (x x2 y y2 xy b d k : ℝ) :
    (x2-2*k*xy+k^2*y2) - 2*(b-k*d)*(x-k*y)+(b-k*d)^2 =
      (x2-2*b*x+b^2) - 2*k*(xy-b*y-d*x+b*d)+k^2*(y2-2*d*y+d^2) := by ring

theorem split_mass (c p v a b : ℝ) (hp : p*c = 1) (h : 0 < p)
    (hs : p^2*(a-b)^2 ≤ p*(1-p)*v) :
    (a-b)^2 ≤ (c-1)*v := by
  apply le_of_mul_le_mul_left _ (pow_pos h 2)
  calc
    _ ≤ p*(1-p)*v := hs
    _ = p^2*((c-1)*v) := by
      have eq : p^2*c = p := by calc
        _ = p*(p*c) := by ring
        _ = p := by rw [hp, mul_one]
      linarith [congrArg (fun z : ℝ => z * v) eq]

theorem two_means (p k β Γ e : ℝ) :
    (β-k*Γ)-(p-k*(e+Γ)) = β-p+k*e := by ring

theorem multiplier_interval (u : ℝ) (lo : -0.35435 ≤ u) (hi : u ≤ 1) :
    -2 ≤ 1-2.822*u ∧ 1-2.822*u ≤ 2 := by constructor <;> linarith

theorem two_shift_cost (k u : ℝ) (lo : -2 ≤ 1-k*u) (hi : 1-k*u ≤ 2) :
    (u-k*u^2)^2 ≤ 4*u^2 := by
  have h := mul_nonneg (sub_nonneg.mpr hi) (sub_nonneg.mpr lo)
  linarith [mul_nonneg h (sq_nonneg u)]

theorem interval_filter (u : ℝ) (lo : -0.35435 ≤ u) (hi : u ≤ 1) :
    (u-2.822*u^2)^2 ≤ 4*u^2 :=
  two_shift_cost _ _ (multiplier_interval u lo hi).1 (multiplier_interval u lo hi).2

theorem shift_slack (k u : ℝ) :
    4*u^2-(u-k*u^2)^2 = u^2*(1+k*u)*(3-k*u) := by ring

theorem inner_projection (e g p k β Γ : ℝ)
    (h : e = g + Γ) : β - k*Γ - (p-k*e) = β-p+k*g := by rw [h, two_means]

theorem localized_variance (s2 s3 s4 b2 b3 b4 k : ℝ) :
    (s2-2*k*s3+k^2*s4) - (b2-2*k*b3+k^2*b4) =
      (s2-b2)-2*k*(s3-b3)+k^2*(s4-b4) := by ring

theorem compare (v e w β p c C k l err loss : ℝ)
    (hk : 0 < k) (hl : 0 ≤ l) (hc : c ≤ C) (hw : w ≤ 4*e+loss)
    (hv : 2*(2*l/k)*(β-p+k*e) - (c-1)*(2*l/k)^2 - err ≤ v) :
    4*l/k*(β-(C-1)*l/k) - err - l*loss ≤ v-l*w+4*l/k*p := by
  have h1 := mul_le_mul_of_nonneg_left hw hl
  have h2 := mul_le_mul_of_nonneg_right hc (sq_nonneg (2*l/k))
  have h3 : 4*l/k*(β-(C-1)*l/k) =
      2*(2*l/k)*(β-p+k*e) - (C-1)*(2*l/k)^2 - 4*l*e + 4*l/k*p := by
    field_simp
    ring
  rw [h3]
  linarith

theorem beta_change (a b k t : ℝ) (h : a ≤ b) (hk : 0 ≤ k) :
    k*(a-t) ≤ k*(b-t) := mul_le_mul_of_nonneg_left (by linarith) hk

theorem coefficient_change (a b p : ℝ) (h : a ≤ b) (hp : 0 ≤ p) :
    a*p ≤ b*p := mul_le_mul_of_nonneg_right h hp

theorem square_margin :
    (4:ℝ)*1.20/2.822 ≤ 1.700922 ∧
    (0.0047587:ℝ) < 4*1.20/2.822*(1.278488746030-3*1.20/2.822) := by norm_num

theorem grouped_margin :
    (4:ℝ)*1.48/2.822 ≤ 2.097803 ∧
    (0.0079602:ℝ) < 4*1.48/2.822*(1.278488746030-(2/0.583-1)*1.48/2.822) := by
  norm_num

theorem equal_variances :
    (0.30533:ℝ) < 4/2.822*(1.278488746030-3/2.822) ∧
    (0.59136:ℝ) < 4/2.822*(1.278488746030-(2/0.583-1)/2.822) := by norm_num

theorem square_ratio : (1.20263:ℝ) < 2.822*1.278488746030/3 := by norm_num

theorem grouped_ratio : (1.48440:ℝ) < 2.822*1.278488746030/(2/0.583-1) := by
  norm_num

theorem positive_count (V W c l p a b : ℝ) (hc : 0 < c)
    (h : b ≤ V-l*W+c*p) (hu : V-l*W ≤ a) :
    (b-a)/c ≤ p := by
  apply (div_le_iff₀ hc).2
  linarith

theorem nonunit_square (p : ℝ) (hp : p ≠ 1) :
    (-1:ℝ)^2 = 1/(p-1)-(p-2)/(p-1)*(-1) := by
  have hn : p-1 ≠ 0 := sub_ne_zero.mpr hp
  field_simp
  ring

theorem unit_square (p : ℝ) (hp : p ≠ 1) :
    (1/(p-1))^2 = 1/(p-1)-(p-2)/(p-1)*(1/(p-1)) := by
  have hn : p-1 ≠ 0 := sub_ne_zero.mpr hp
  field_simp
  ring

theorem local_linear (p : ℝ) (h : 1 < p) :
    (1-1/p)*(2-(p-2)/(p-1)) = 1 := by
  have h0 : p ≠ 0 := by linarith
  have h1 : p-1 ≠ 0 := by linarith
  field_simp
  ring

theorem coprime_shift (p : ℝ) (h : 1 < p) :
    (1-1/(p-1))/(1-1/p) = 1-1/(p-1)^2 := by
  have h0 : p ≠ 0 := by linarith
  have h1 : p-1 ≠ 0 := by linarith
  have h2 : 1-1/p ≠ 0 := sub_ne_zero.mpr (ne_of_gt ((div_lt_iff₀ (by linarith : 0 < p)).2 (by linarith)))
  field_simp
  ring

theorem shared_shift (p : ℝ) (h : 1 < p) :
    1/(1-1/p) = 1+1/(p-1) := by
  have h0 : p ≠ 0 := by linarith
  have h1 : p-1 ≠ 0 := by linarith
  have h2 : 1-1/p ≠ 0 := sub_ne_zero.mpr (ne_of_gt ((div_lt_iff₀ (by linarith : 0 < p)).2 (by linarith)))
  field_simp
  ring

theorem square_expansion_size (j : ℝ) (hj : j ≤ 4) :
    2*(1/4+j/32) ≤ 3/4 := by linarith

theorem repeat_exponent (l j : ℤ) (h : l < j) :
    -2*(j-l)+(j-l) ≤ -1 := by omega

theorem two_pairings (a b c d : ℤ) :
    (b-a)+(d-c) = (d-a)+(b-c) := by ring

theorem optimal_positive_slope (a k : ℝ) (ha : 0 < a) (hk : 0 ≤ k) :
    4*k/(1+a*k)^2 ≤ 1/a := by
  have hd : 0 < (1+a*k)^2 := by positivity
  rw [div_le_div_iff₀ hd ha]
  linarith [sq_nonneg (1-a*k)]

theorem square_gap (p v w : ℝ)
    (h : (0.0047587:ℝ) ≤ v-1.20*w+1.700922*p) (hu : v ≤ 1.20*w) :
    0.002797 < p := by linarith

theorem grouped_gap (p v w : ℝ)
    (h : (0.0079602:ℝ) ≤ v-1.48*w+2.097803*p) (hu : v ≤ 1.48*w) :
    0.003794 < p := by linarith

#print axioms centered_cost
#print axioms centered_nonneg
#print axioms finite_variance
#print axioms class_residual
#print axioms conditioned_square
#print axioms split_mass
#print axioms two_means
#print axioms multiplier_interval
#print axioms two_shift_cost
#print axioms interval_filter
#print axioms shift_slack
#print axioms inner_projection
#print axioms localized_variance
#print axioms compare
#print axioms beta_change
#print axioms coefficient_change
#print axioms square_margin
#print axioms grouped_margin
#print axioms equal_variances
#print axioms square_ratio
#print axioms grouped_ratio
#print axioms positive_count
#print axioms nonunit_square
#print axioms unit_square
#print axioms local_linear
#print axioms coprime_shift
#print axioms shared_shift
#print axioms square_expansion_size
#print axioms repeat_exponent
#print axioms two_pairings
#print axioms optimal_positive_slope
#print axioms square_gap
#print axioms grouped_gap
end OriginVarianceChecks
