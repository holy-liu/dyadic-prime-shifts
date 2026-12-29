import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-!
Finite steps in the far negative phase estimate. The pressure computation,
Fourier integrals and zero density estimates are separate written arguments.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace FarPhaseChecks

theorem least_power (i j k l : ℕ) (hij : i ≤ j) (hkl : k ≤ l)
    (h : 2^i + 2^j = 2^k + 2^l) : k ≤ i := by
  by_contra hk
  obtain ⟨u,rfl⟩ : ∃ u, j = i + u := Nat.exists_eq_add_of_le hij
  obtain ⟨v,hv⟩ : ∃ v, k = i + (v+1) := by
    obtain ⟨v,hv⟩ := Nat.exists_eq_add_of_le (show i+1 ≤ k by omega)
    exact ⟨v, by omega⟩
  obtain ⟨w,hw⟩ : ∃ w, l = i + (w+1) := by
    obtain ⟨w,hw⟩ := Nat.exists_eq_add_of_le (show i+1 ≤ l by omega)
    exact ⟨w, by omega⟩
  rw [hv,hw,pow_add 2 i u,pow_add 2 i (v+1),pow_add 2 i (w+1)] at h
  have h0 : 0 < (2:ℕ)^i := Nat.pow_pos (by decide)
  have e : (1:ℕ)+2^u=2^(v+1)+2^(w+1) := by
    apply Nat.eq_of_mul_eq_mul_left h0
    rw [Nat.mul_add,Nat.mul_one,Nat.mul_add]
    exact h
  rw [pow_succ,pow_succ] at e
  cases u with
  | zero =>
    have hp : 0 < (2:ℕ)^v := Nat.pow_pos (by decide)
    have hq : 0 < (2:ℕ)^w := Nat.pow_pos (by decide)
    rw [pow_zero] at e
    omega
  | succ u =>
    rw [pow_succ] at e
    omega

theorem ordered_pair (i j k l : ℕ) (hij : i ≤ j) (hkl : k ≤ l)
    (h : 2^i + 2^j = 2^k + 2^l) : i=k ∧ j=l := by
  have h₁ := least_power i j k l hij hkl h
  have h₂ := least_power k l i j hkl hij h.symm
  have e : i = k := by omega
  subst k
  have hp : (2:ℕ)^j=2^l := by omega
  exact ⟨rfl, (pow_right_strictMono₀ (by decide : (1:ℕ)<2)).injective hp⟩

theorem pair_alternatives (i j k l : ℕ)
    (h : 2^i + 2^j = 2^k + 2^l) : (i=k ∧ j=l) ∨ (i=l ∧ j=k) := by
  rcases le_total i j with hi | hi <;> rcases le_total k l with hk | hk
  · exact .inl (ordered_pair _ _ _ _ hi hk h)
  · rw [Nat.add_comm (2^k)] at h
    exact .inr (ordered_pair _ _ _ _ hi hk h)
  · rw [Nat.add_comm (2^i)] at h
    exact .inr (ordered_pair _ _ _ _ hi hk h).symm
  · rw [Nat.add_comm (2^i), Nat.add_comm (2^k)] at h
    exact .inl (ordered_pair _ _ _ _ hi hk h).symm

theorem remove_wrap (m x y : ℕ) (hx : x ≤ m) (hy : y ≤ m)
    (px : 0 < x) (py : 0 < y) (h : x%m=y%m) : x=y := by
  rcases lt_or_eq_of_le hx with hx | hx <;> rcases lt_or_eq_of_le hy with hy | hy
  · rwa [Nat.mod_eq_of_lt hx,Nat.mod_eq_of_lt hy] at h
  · rw [Nat.mod_eq_of_lt hx,hy,Nat.mod_self] at h
    omega
  · rw [hx,Nat.mod_self,Nat.mod_eq_of_lt hy] at h
    omega
  · exact hx.trans hy.symm

theorem period_dot (a b x y : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    0 ≤ a*x*(b*x)+a*y*(b*y) := by
  rw [show a*x*(b*x)+a*y*(b*y) = a*b*(x^2+y^2) by ring]
  exact mul_nonneg (mul_nonneg ha hb) (add_nonneg (sq_nonneg _) (sq_nonneg _))

theorem gap_band (x y e : ℝ) (h : x+y < 0.8-8*e) :
    x < 0.4-4*e ∨ y < 0.4-4*e := by
  rcases lt_or_ge x (0.4-4*e) with hx | hx
  · exact Or.inl hx
  · exact Or.inr (by linarith)

theorem middle_mean (q x y c : ℝ) (hq : 0 ≤ q) (hu : q ≤ 1)
    (hy : c < y) (h : q*x+(1-q)*y < c) : x < c := by
  by_contra! hx
  nlinarith [mul_nonneg hq (sub_nonneg.mpr hx),
    mul_nonneg (sub_nonneg.mpr hu) (sub_nonneg.mpr hy.le)]

theorem low_block_fraction (p b c m : ℝ)
    (hd : 0 < b+m) (h : p*(-m)+(1-p)*b ≤ c) :
    (b-c)/(b+m) ≤ p := by
  apply (div_le_iff₀ hd).mpr
  linarith

theorem pressure_exponents (e : ℝ) (h : 0 < e) :
    (5/2)*(0.4-e) < 1 ∧ (5/2)*(0.6+e) > 1.5 ∧ (6:ℝ)*0.29 > 1.5 := by
  refine ⟨?_,?_,?_⟩ <;> linarith

theorem record_placement (s j : ℝ) (hs : 0.1332 ≤ s)
    (ht : s ≤ 0.2) (hl : 0 ≤ j) (hj : j ≤ s) :
    s-j ≤ 0.25 ∧ s+0.3-2*j ≥ s-j+0.1 ∧
    s+j ≤ 0.5 ∧ s+0.3 ≤ 0.5 ∧ 0.25 ≤ s+0.3 := by
  refine ⟨?_,?_,?_,?_,?_⟩ <;> linarith

theorem overlap_order (s j : ℝ) : s+0.3-2*j ≤ s+j ↔ 0.3 ≤ 3*j := by
  constructor <;> intro h <;> linarith

theorem cone_square (p q b c d u v t : ℝ) :
    4*t*(t-(u*b+v*c-p*u^2-q*v^2-d*u*v)) =
      (2*t-u*b-v*c)^2 + (4*t*p-b^2)*u^2 +
      2*(2*t*d-b*c)*u*v + (4*t*q-c^2)*v^2 := by ring

theorem cone_positive (a b d u v : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hu : 0 ≤ u) (hv : 0 ≤ v) (hs : 0 < u+v)
    (h : 0 ≤ d ∨ d^2 < a*b) : 0 < a*u^2 + 2*d*u*v + b*v^2 := by
  rcases eq_or_lt_of_le hv with hv0 | hv0
  · subst v
    simp only [mul_zero, zero_pow (by decide : (2:ℕ) ≠ 0), add_zero] at hs ⊢
    exact mul_pos ha (pow_pos hs _)
  rcases h with h | h
  · have : 0 ≤ 2*d*u*v :=
      mul_nonneg (mul_nonneg (mul_nonneg (by norm_num) h) hu) hv
    linarith [mul_nonneg ha.le (sq_nonneg u),mul_pos hb (pow_pos hv0 2)]
  · apply pos_of_mul_pos_right _ ha.le
    have h₀ := mul_pos (sub_pos.mpr h) (pow_pos hv0 2)
    linarith [sq_nonneg (a*u+d*v)]

theorem density_range (a b : ℝ) (ha : a ≤ b) (hb : b ≤ 0.1332)
    (hw : b-a ≤ 0.00001) :
    6*b < 1 ∧ 2*b+(0.7-a+0.00002) ≤ 0.83323 ∧
      2.40001*(2*b+0.7-a+0.00002) < 2 ∧ 0.7-a+0.00002 ≥ 0.5 := by
  refine ⟨?_,?_,?_,?_⟩ <;> linarith

theorem matrix_relation (t s a b : ℝ) (ha : a ≠ 0) :
    (s*(b-1)-t*(a-1))/a = s*(b/a-1)+(s-t)*(1-1/a) := by
  field_simp
  ring

theorem short_saving (m : ℝ) (hm : 1/5 ≤ m) (hu : m ≤ 7/20) :
    -m ≤ -1/5 ∧ (m+1/4-1)/2 ≤ -1/5 ∧
      3*m-1 ≤ 2*m-1/2 ∧ 2*(1-7/20)-1-1/2 ≤ -(1:ℝ)/5 := by
  refine ⟨?_,?_,?_,?_⟩ <;> linarith

theorem grouping_contradiction (z p a b c d : ℝ)
    (h : z+p+a+b+c+d ≤ 1) (hp : 7/20 < z+p)
    (ha : 7/40 ≤ a) (hb : 7/40 ≤ b) (hc : 7/40 ≤ c) (hd : 7/40 ≤ d) :
    False := by linarith

end FarPhaseChecks

#print axioms FarPhaseChecks.least_power
#print axioms FarPhaseChecks.ordered_pair
#print axioms FarPhaseChecks.pair_alternatives
#print axioms FarPhaseChecks.remove_wrap
#print axioms FarPhaseChecks.period_dot
#print axioms FarPhaseChecks.gap_band
#print axioms FarPhaseChecks.middle_mean
#print axioms FarPhaseChecks.low_block_fraction
#print axioms FarPhaseChecks.pressure_exponents
#print axioms FarPhaseChecks.record_placement
#print axioms FarPhaseChecks.overlap_order
#print axioms FarPhaseChecks.cone_square
#print axioms FarPhaseChecks.cone_positive
#print axioms FarPhaseChecks.density_range
#print axioms FarPhaseChecks.matrix_relation
#print axioms FarPhaseChecks.short_saving
#print axioms FarPhaseChecks.grouping_contradiction
