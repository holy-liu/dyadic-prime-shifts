import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Finite pieces of the estimates for simultaneous long walks.
The analytic statements, sieve estimates and limits are separate. -/
set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace LongWalkChecks

open Finset

theorem step_bound {ι : Type*} (s : Finset ι) (w a b : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) :
    2*(∑ i ∈ s, w i*(a i*b i)) ≤
      (∑ i ∈ s, w i*a i^2) + (∑ i ∈ s, w i*b i^2) := by
  rw [mul_sum, ← sum_add_distrib]
  exact sum_le_sum fun i hi => by
    linarith [mul_nonneg (hw i hi) (sq_nonneg (a i-b i))]

theorem mean_square {ι : Type*} (s : Finset ι) (w a : ι → ℝ) (m : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (h : ∑ i ∈ s, w i = 1)
    (hm : ∑ i ∈ s, w i*a i = m) :
    m^2 ≤ ∑ i ∈ s, w i*a i^2 := by
  have hv : 0 ≤ ∑ i ∈ s, (w i*a i^2 - 2*m*(w i*a i) + m^2*w i) :=
    sum_nonneg fun i hi => by linarith [mul_nonneg (hw i hi) (sq_nonneg (a i-m))]
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, h, hm] at hv
  linarith

theorem unit_variance {ι : Type*} (s : Finset ι) (x y : ι → ℝ) (a b : ℝ)
    (hu : ∀ i ∈ s, (x i)^2+(y i)^2=1)
    (hx : ∑ i ∈ s, x i = s.card*a) (hy : ∑ i ∈ s, y i = s.card*b) :
    (∑ i ∈ s, ((x i-a)^2 + (y i-b)^2)) = s.card*(1-(a^2+b^2)) := by
  calc
    _ = ∑ i ∈ s, (1+a^2+b^2 - 2*a*x i - 2*b*y i) :=
      sum_congr rfl fun i hi => by linarith [hu i hi]
    _ = _ := by
      rw [sum_sub_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, hx, hy,
        sum_const, nsmul_eq_mul]
      ring

theorem edge_cost (x y a : ℝ) : (x-y)^2 ≤ 2*(x-a)^2+2*(y-a)^2 := by
  linarith [sq_nonneg (x+y-2*a)]

theorem both_coordinates (x y z t a b : ℝ) :
    (x-y)^2+(z-t)^2 ≤ 2*((x-a)^2+(z-b)^2)+2*((y-a)^2+(t-b)^2) := by
  linarith [edge_cost x y a, edge_cost z t b]

theorem edge_sum {ι : Type*} (s : Finset ι) (w l r : ι → ℝ) (v : ℝ)
    (hw : ∀ i ∈ s, w i ≤ 2*l i+2*r i)
    (hl : ∑ i ∈ s, l i ≤ v) (hr : ∑ i ∈ s, r i ≤ v) :
    ∑ i ∈ s, w i ≤ 4*v := by
  have hh := sum_le_sum hw
  rw [sum_add_distrib, ← mul_sum, ← mul_sum] at hh
  linarith

theorem telescope (x d : ℕ → ℝ) (h : ∀ n, x (n+1) ≤ x n + d n) (k : ℕ) :
    x k ≤ x 0 + ∑ i ∈ range k, d i := by
  induction k with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ]
    linarith [h n]

theorem choose_length (x d : ℕ → ℝ) (h : ∀ n, x (n+1) ≤ x n + d n)
    (hd : ∀ n, 0 ≤ d n) (k H : ℕ) (hk : k ≤ H) :
    x k ≤ x 0 + ∑ i ∈ range H, d i := by
  apply le_trans (telescope x d h k)
  exact add_le_add_right (sum_le_sum_of_subset_of_nonneg (range_mono hk)
    (fun n _ _ => hd n)) _

theorem maximal_sum {ι : Type*} (s : Finset ι) (x d : ι → ℕ → ℝ) (k : ι → ℕ)
    (H : ℕ) (v : ℝ) (hk : ∀ i ∈ s, k i ≤ H)
    (h : ∀ i ∈ s, ∀ n, x i (n+1) ≤ x i n + d i n)
    (hd : ∀ i ∈ s, ∀ n, 0 ≤ d i n)
    (hv : ∀ n ∈ range H, ∑ i ∈ s, d i n ≤ v) :
    (∑ i ∈ s, x i (k i)) ≤ (∑ i ∈ s, x i 0) + H*v := by
  have hh := sum_le_sum (s := s) (fun i hi =>
    choose_length (x i) (d i) (h i hi) (hd i hi) (k i) H (hk i hi))
  rw [sum_add_distrib, sum_comm] at hh
  have hm := sum_le_sum hv
  rw [sum_const, card_range, nsmul_eq_mul] at hm
  linarith

theorem diff_energy (x y u v a t : ℝ) (ht : 0 < t)
    (ha : a = (x-y)^2+(u-v)^2) :
    (x^2+u^2)-(y^2+v^2) ≤ a/(2*t)+t*((x^2+u^2)+(y^2+v^2)) := by
  apply le_of_mul_le_mul_left _ (show 0 < 2*t by positivity)
  have he : 2*t*(a/(2*t)) = a := by field_simp
  rw [mul_add, he, ha]
  linarith [sq_nonneg ((x-y)-t*(x+y)), sq_nonneg ((u-v)-t*(u+v)),
    sq_nonneg (t*(x-y)), sq_nonneg (t*(u-v))]

theorem total_energy (e d w : ℝ) (hd : 0 < d) (hw : w ≤ d^2*e) :
    w/(2*d)+d*(e+e) ≤ (5/2)*d*e := by
  have hw' : w/(2*d) ≤ d*e/2 := by
    rw [div_le_iff₀ (by positivity : 0 < 2*d)]
    linarith
  linarith

theorem independent_sides (x y a b : ℝ) (hx : x = 2+a) (hy : y = 2+b) :
    x*y-4 = 2*a+2*b+a*b := by rw [hx, hy]; ring

theorem full_repairing {ι : Type*} (s : Finset ι) (a b c : ι → ℤ)
    (h : ∑ i ∈ s, b i = ∑ i ∈ s, c i) :
    (∑ i ∈ s, (b i-a i)) = (∑ i ∈ s, (c i-a i)) := by
  rw [sum_sub_distrib, sum_sub_distrib, h]

theorem two_halves (x a b : ℤ) :
    x - a + (a+b) = x + b := by ring

theorem four_corners (q a b c d : ℤ) :
    (q+b-a)+(q+d-c) = (q+d-a)+(q+b-c) := by ring

theorem density_gap : (0.797:ℝ) < 2-2.40001*0.501 := by norm_num

theorem small_height : (2.40001:ℝ)*0.4 < 1 := by norm_num

theorem first_energy : (0.110:ℝ) < (2-2.40001*0.501)*0.14 := by norm_num

theorem second_energy (η : ℝ) (h : 0 < η) :
    0.79*η < (2-2.40001*0.501)*η := by linarith

theorem high_density (σ : ℝ) (h : 0.86 ≤ σ) : 3/(3*σ-1) < 2 := by
  rw [div_lt_iff₀ (by linarith : 0 < 3*σ-1)]
  linarith

theorem near_scale (τ : ℝ) (h : 0 ≤ τ) :
    (1/2-τ)*(2+τ) ≤ 1-τ := by linarith [sq_nonneg τ]

theorem partition_loss (l r τ η : ℝ) (h : r-l ≤ τ*η/4) (hl : l ≤ 1-η)
    (ht : 0 < τ) (he : 0 < η) :
    (1-τ)*(1-l)-(1-r) < -(τ*η)/2 := by
  linarith [mul_le_mul_of_nonneg_left hl ht.le, mul_pos ht he]

theorem damping (s d k : ℝ) (hk : 1-2*s+2*d ≤ k) : 2*d ≤ k+2*s-1 := by
  linarith

theorem band_exponent (s d : ℝ) :
    (1.5-2*s+2*d)+(s+d-1) = 0.5-s+3*d := by ring

theorem first_band (s : ℝ) (h : 0.399 ≤ s) :
    0.5-s+3*0.001-0.110 ≤ -0.006 := by linarith

theorem second_band (s η : ℝ) (h : 1/2-2*(η/100) ≤ s) :
    0.5-s+3*(η/100)-0.79*η ≤ -0.74*η := by linarith

theorem endpoint_scale (δ k : ℝ) (h : k ≤ 1/2-δ) : k+1/2 ≤ 1-δ := by
  linarith

theorem sieve_local (a g : ℝ) (ha : 0 < a) (hg : g = a/(1-a)) :
    1/a = 1+1/g := by
  rw [hg, one_div, one_div, inv_div]
  field_simp
  ring

theorem sieve_diagonal {ι : Type*} (s : Finset ι) (g : ι → ℝ) (G : ℝ)
    (hg : ∀ i ∈ s, 0 < g i) (hG : G ≠ 0) (h : ∑ i ∈ s, g i = G) :
    (∑ i ∈ s, (1/g i)*(g i/G)^2) = 1/G := by
  calc
    _ = ∑ i ∈ s, g i/G^2 := sum_congr rfl fun i hi => by
      have hn : g i ≠ 0 := (hg i hi).ne'
      field_simp
    _ = _ := by simp only [div_eq_mul_inv, ← sum_mul, h]; field_simp

theorem sieve_truncation (t l e : ℝ) (hl : 0 < l)
    (h : 0.1*l*t ≤ e) (he : e ≤ 0.005*l) : t ≤ 1/20 := by
  apply le_of_mul_le_mul_left _ hl
  linarith

theorem sieve_range : (2:ℝ)*(1/10) < 1 := by norm_num

theorem sites (k : ℕ) : (2:ℕ)^(4*k) = 16^k := by rw [pow_mul]; rfl

theorem two_sided_multiplicity (k : ℕ) :
    (k*k)*(k*k) = k^4 := by ring

theorem deletion_cost (m z e : ℝ) (hz : 0 < z) (hm : m ≤ e*z) :
    m/z ≤ e := (div_le_iff₀ hz).mpr hm

theorem interpolation (a b c d : ℝ) (hb : 0 ≤ b) (hd : 0 ≤ d)
    (h1 : b^2 ≤ a*c) (h2 : c^2 ≤ b*d) :
    b^3 ≤ a^2*d := by
  rcases hb.eq_or_lt with he | he
  · rw [← he]
    simpa using mul_nonneg (sq_nonneg a) hd
  apply le_of_mul_le_mul_left _ he
  calc
    b*b^3 = (b^2)^2 := by ring
    _ ≤ (a*c)^2 := pow_le_pow_left₀ (sq_nonneg _) h1 2
    _ = a^2*c^2 := by ring
    _ ≤ a^2*(b*d) := mul_le_mul_of_nonneg_left h2 (sq_nonneg _)
    _ = _ := by ring

theorem fourth_moment {ι : Type*} (s : Finset ι) (x : ι → ℝ) :
    (∑ i ∈ s, x i^4)^3 ≤ (∑ i ∈ s, x i^2)^2 * (∑ i ∈ s, x i^8) := by
  apply interpolation _ _ (∑ i ∈ s, x i^6)
  · exact sum_nonneg fun i _ => by positivity
  · exact sum_nonneg fun i _ => by positivity
  · have h1 := sum_mul_sq_le_sq_mul_sq s x (fun i => x i^3)
    simpa only [show ∀ u : ℝ, u*u^3 = u^4 from fun u => by ring,
        show ∀ u : ℝ, (u^3)^2 = u^6 from fun u => by ring] using h1
  · have h2 := sum_mul_sq_le_sq_mul_sq s (fun i => x i^2) (fun i => x i^4)
    simpa only [show ∀ u : ℝ, u^2*u^4 = u^6 from fun u => by ring,
        show ∀ u : ℝ, (u^2)^2 = u^4 from fun u => by ring,
        show ∀ u : ℝ, (u^4)^2 = u^8 from fun u => by ring] using h2

theorem weighted_second {ι : Type*} (s : Finset ι) (w x : ι → ℝ) :
    (∑ i ∈ s, w i*x i^2)^6 ≤
      (∑ i ∈ s, w i^2)^3 * ((∑ i ∈ s, x i^2)^2 * (∑ i ∈ s, x i^8)) := by
  have h0 : 0 ≤ ∑ i ∈ s, w i^2 := sum_nonneg fun _ _ => sq_nonneg _
  have h := sum_mul_sq_le_sq_mul_sq s w (fun i => x i^2)
  simp only [show ∀ u : ℝ, (u^2)^2 = u^4 from fun u => by ring] at h
  calc
    _ = ((∑ i ∈ s, w i*x i^2)^2)^3 := by ring
    _ ≤ ((∑ i ∈ s, w i^2)*(∑ i ∈ s, x i^4))^3 :=
      pow_le_pow_left₀ (sq_nonneg _) h 3
    _ ≤ _ := by
      rw [mul_pow]
      exact mul_le_mul_of_nonneg_left (fourth_moment s x) (pow_nonneg h0 _)

#print axioms step_bound
#print axioms mean_square
#print axioms unit_variance
#print axioms edge_cost
#print axioms both_coordinates
#print axioms edge_sum
#print axioms telescope
#print axioms choose_length
#print axioms maximal_sum
#print axioms diff_energy
#print axioms total_energy
#print axioms independent_sides
#print axioms full_repairing
#print axioms two_halves
#print axioms four_corners
#print axioms density_gap
#print axioms small_height
#print axioms first_energy
#print axioms second_energy
#print axioms high_density
#print axioms near_scale
#print axioms partition_loss
#print axioms damping
#print axioms band_exponent
#print axioms first_band
#print axioms second_band
#print axioms endpoint_scale
#print axioms sieve_local
#print axioms sieve_diagonal
#print axioms sieve_truncation
#print axioms sieve_range
#print axioms sites
#print axioms two_sided_multiplicity
#print axioms deletion_cost
#print axioms interpolation
#print axioms fourth_moment
#print axioms weighted_second
end LongWalkChecks
