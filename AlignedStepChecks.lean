import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Finite estimates for the divisor projections and aligned prime pairs.
Distribution estimates, density arguments and spectral limits are separate. -/
set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace AlignedStepChecks

theorem shared_pair (p q a b c d : ℤ) (he : q = p+(c-a)+(d-b)) :
    p+(d-a)+(c-b)=q ∧ (p+(c-a))+(p+(d-b))=p+q := by
  constructor <;> linarith

theorem bin_capacity {j l r : ℝ} (hj : 1 ≤ j) (hl : 0.02*j ≤ l)
    (hw : r-l ≤ 0.0002) (hs : l ≤ r) (hi : r ≤ 0.105) :
    let t := 0.12499+r
    let z := t+0.437+0.01*j-l
    0.54 ≤ z ∧ z ≤ 0.616 ∧ 2*z-1+0.00005 ≤ t ∧
      t ≤ 0.2321 ∧ 0.2321 ≤ 0.2321+0.638*(0.616-z) := by
  dsimp
  constructor
  · linarith
  · have hj' : j ≤ 5.25 := by linarith
    have hz : 0.12499+r+0.437+0.01*j-l ≤ 0.616 := by linarith
    exact ⟨hz,by linarith,by linarith,by linarith⟩

theorem short_capacity :
    (0.54:ℝ) ≤ 0.12499+0.437 ∧ (0.12499:ℝ)+0.437 ≤ 0.616 ∧
      (2:ℝ)*(0.12499+0.437)-1+0.00005 ≤ 0.12499 ∧
      (4:ℝ)*2*0.12499<1 ∧ (6:ℝ)*2*0.08<1 ∧ (2:ℝ)*0.487<1 := by norm_num

theorem indicator_square (p u : ℝ) (h : u^2=u) :
    (1-p*u)^2 = 1+p*(p-2)*u := by
  linarith only [congrArg (fun x : ℝ => p^2*x) h]

theorem orthogonal_difference {p z zz : ℝ}
    (hp : p=1) (hz : z=zz) : p-2*z+zz=1-zz := by linarith

theorem first_visit {l w : ℝ} (hl : 0<l)
    (h : (0.01*l)^2 ≤ w*(0.01*(l+l^2))) : 0.01*l/(1+l) ≤ w := by
  apply (div_le_iff₀ (show 0<(1:ℝ)+l by linarith)).mpr
  by_contra! e
  nlinarith only [h,mul_lt_mul_of_pos_left e hl]

theorem projection {a z L N : ℝ} (ha : 0<a) (hn : 0≤N)
    (h : (a*L)^2 ≤ (1-z)*(a*N)) (hc : 1-z≤4.37*a) :
    L^2 ≤ 4.37*N := by
  by_contra! e
  linarith only [h,mul_le_mul_of_nonneg_right hc (mul_nonneg ha.le hn),
    mul_lt_mul_of_pos_left e (sq_pos_of_pos ha)]

theorem weighted_square {L N C : ℝ} (h : L^2 ≤ C*N) (hc : 0<C) :
    2*L-N ≤ C := by
  have ht := sq_nonneg (C-L)
  by_contra! e
  nlinarith only [h,ht,mul_lt_mul_of_pos_left e hc]

theorem mass_costs :
    (1:ℝ)-0.45434 < 4.37*0.12499 ∧
    (1:ℝ)-0.08=11.5*0.08 ∧ (1:ℝ)-3/8=5*(1/8) := by norm_num

theorem closed_walk_four {v e : ℤ} (hn : v<4) (ht : v≤e+1) :
    4-e-4*(4-v)≤-1 := by
  linarith

theorem closed_walk_six {v e : ℤ} (hn : v<6)
    (ht : v≤e+1) (hg : v=e+1 → v≤4) :
    6-e-2*(6-v)≤-1 := by
  by_cases h : v=e+1
  · linarith [hg h]
  · have : v<e+1 := lt_of_le_of_ne ht h
    linarith

theorem spectral_test (x : ℝ) (m : ℕ) :
    2*(1-(1-x^2)^m)-(1-(1-x^2)^m)^2 = 1-(1-x^2)^(2*m) := by
  rw [Nat.mul_comm 2 m, pow_mul]
  ring

theorem geometric {x : ℝ} (hy : x≤1) (m : ℕ) :
    ((m:ℝ)+1)*x*(1-x)^m ≤ 1-(1-x)^(m+1) := by
  induction m with
  | zero => simp
  | succ m ih =>
    push_cast
    rw [pow_succ (1-x) (m+1), pow_succ (1-x) m]
    rw [pow_succ] at ih
    have h1 : 0 ≤ ((m:ℝ)+1)*x^2*(1-x)^m := by
      have hh : 0≤1-x := by linarith
      positivity
    linarith

theorem low_loss {i a : ℝ} (h : i^2 ≤ a*i) (ha : 0≤a) :
    i≤a := by
  by_contra! he
  linarith only [h,mul_lt_mul_of_pos_right he (lt_of_le_of_lt ha he)]

theorem real_two {u v : ℝ} (h : v^2≤(0.442+0.08*u)^2) :
    -0.197 < u^2-v^2 := by
  linarith only [h,sq_nonneg ((1-0.08^2)*u-0.442*0.08)]

theorem negative_three {u v : ℝ} (hu : -0.3672≤u) (h : u≤0) :
    -0.157 < u^3-3*u*v^2 := by
  have ha : 0 ≤ u^2-0.3672*u+0.3672^2 := by nlinarith [sq_nonneg u]
  linarith only [mul_nonneg (show 0≤u+0.3672 by linarith) ha,
    mul_nonpos_of_nonpos_of_nonneg h (sq_nonneg v)]

theorem left_three {u v : ℝ} (hu : 0≤u) (h : u≤0.34)
    (hv : v^2≤(0.5126-0.22*u)^2) :
    -0.157 < u^3-3*u*v^2 := by
  have hd : 0≤0.34-u := by linarith
  have ha : 0≤1.548528-0.8548*(0.34-u) := by linarith
  linarith only [hd,mul_le_mul_of_nonneg_left hv hu,
    mul_nonneg ha (sq_nonneg (0.34-u))]

theorem right_three {u v : ℝ} (h : 0.34≤u)
    (hv : v^2≤(0.6149-0.52*u)^2) :
    -0.157 < u^3-3*u*v^2 := by
  have hd : 0≤u-0.34 := by linarith
  have ha : 0≤2.111064+0.1888*(u-0.34) := by linarith
  linarith only [hd,mul_le_mul_of_nonneg_left hv (show 0≤u by linarith),
    mul_nonneg ha (sq_nonneg (u-0.34))]

theorem signed_three {u v : ℝ} (hu : -0.3672≤u)
    (h : u^2+v^2≤0.638^2) :
    -0.157 < u*(u^2+v^2) := by
  have ha : 0≤u^2+v^2 := add_nonneg (sq_nonneg u) (sq_nonneg v)
  linarith only [h,mul_le_mul_of_nonneg_right hu ha]

theorem pair_margins :
    (1:ℝ)-4.37*0.197=0.13911 ∧ (1:ℝ)-4.37*0.157=0.31391 ∧
    (1:ℝ)-4.37*0.638^4>0.2759 ∧
    (1:ℝ)-5*0.197=0.015 ∧ (1:ℝ)-5*0.638^4>0.17 := by norm_num

theorem combined_cost {D E l a x : ℝ} (h : -l*x≤D)
    (hs : -a≤E) (hl : 0≤l) (hx : x≤4.37) :
    1-l*4.37-a≤1+D+E := by
  linarith [mul_le_mul_of_nonneg_left hx hl]

theorem weighted_margins :
    (4.37:ℝ)*0.3672^2/(1-2*0.3672)<2.219 ∧
    (2.219:ℝ)/(1+3*2.219)<0.29 := by norm_num

#print axioms shared_pair
#print axioms bin_capacity
#print axioms short_capacity
#print axioms indicator_square
#print axioms orthogonal_difference
#print axioms first_visit
#print axioms projection
#print axioms weighted_square
#print axioms mass_costs
#print axioms closed_walk_four
#print axioms closed_walk_six
#print axioms spectral_test
#print axioms geometric
#print axioms low_loss
#print axioms real_two
#print axioms negative_three
#print axioms left_three
#print axioms right_three
#print axioms signed_three
#print axioms pair_margins
#print axioms combined_cost
#print axioms weighted_margins
end AlignedStepChecks
