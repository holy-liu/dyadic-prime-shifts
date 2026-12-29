import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-!
Finite parts of the Gram matrix and negative tail tests.
The analytic distribution estimates, series bounds and limits are written proofs.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace MatrixChecks

theorem binary_gap (a b c : ℕ) (hab : a < b) :
    2^a+2^b ≠ (2:ℕ)^c := by
  have hp : 0 < (2:ℕ)^a := Nat.pow_pos (by decide)
  have ht : (2:ℕ)^a < 2^b := Nat.pow_lt_pow_right (by decide) hab
  by_cases h : c ≤ b
  · have hm : (2:ℕ)^c ≤ 2^b := Nat.pow_le_pow_right (by decide) h
    omega
  · have hm : (2:ℕ)^(b+1) ≤ 2^c := Nat.pow_le_pow_right (by decide) (by omega)
    rw [pow_succ] at hm
    omega

theorem binary_sum (a b c : ℕ) (h : 2^a+2^b = (2:ℕ)^c) :
    a = b ∧ c = a+1 := by
  have he : a = b := by
    by_contra ne
    rcases lt_or_gt_of_ne ne with hlt | hgt
    · exact binary_gap a b c hlt h
    · exact binary_gap b a c hgt (by omega)
  subst b
  have eq : (2:ℕ)^(a+1) = 2^c := by rw [pow_succ]; omega
  refine ⟨rfl, ?_⟩
  by_contra ne
  rcases lt_or_gt_of_ne ne with hlt | hgt
  · have : (2:ℕ)^c < 2^(a+1) := Nat.pow_lt_pow_right (by decide) hlt
    omega
  · have : (2:ℕ)^(a+1) < 2^c := Nat.pow_lt_pow_right (by decide) hgt
    omega

theorem split_residues (q u v x y : ℕ) (hu : q ∣ u) (hv : q ∣ v)
    (hx : x < q) (hy : y < q) (he : u+x = v+y) : x = y ∧ u = v := by
  have e := congrArg (fun i => i % q) he
  change (u+x) % q = (v+y) % q at e
  rw [Nat.add_mod, Nat.add_mod v, Nat.mod_eq_zero_of_dvd hu,
    Nat.mod_eq_zero_of_dvd hv, zero_add, zero_add, Nat.mod_mod, Nat.mod_mod,
    Nat.mod_eq_of_lt hx, Nat.mod_eq_of_lt hy] at e
  omega

theorem cross_triple (K i j k a b c : ℕ) (hi : i ≤ K) (hj : j ≤ K) (hk : k ≤ K)
    (ha : K < a) (hb : K < b) (hc : K < c)
    (he : 2^a+2^b+2^k = (2:ℕ)^c+(2^i+2^j)) :
    i = j ∧ k = i+1 ∧ a = b ∧ c = a+1 := by
  have h1 : (2:ℕ)^(K+1) ∣ 2^a+2^b :=
    dvd_add (pow_dvd_pow 2 ha) (pow_dvd_pow 2 hb)
  have h2 : (2:ℕ)^(K+1) ∣ 2^c := pow_dvd_pow 2 hc
  have h3 : (2:ℕ)^k < 2^(K+1) := Nat.pow_lt_pow_right (by decide) (by omega)
  have h4 : (2:ℕ)^i+2^j < 2^(K+1) := by
    have h5 : (2:ℕ)^i ≤ 2^K := Nat.pow_le_pow_right (by decide) hi
    have h6 : (2:ℕ)^j ≤ 2^K := Nat.pow_le_pow_right (by decide) hj
    have h7 : 0 < (2:ℕ)^k := Nat.pow_pos (by decide)
    have h8 : (2:ℕ)^(K+1) = 2^K*2 := pow_succ _ _
    by_contra bad
    have hf : (2:ℕ)^(K+1) = 2^i+2^j := by omega
    have h9 : (2:ℕ)^(K+1) ∣ 2^k := by
      rw [← hf] at he
      have hd : (2:ℕ)^(K+1) ∣ 2^a+2^b+2^k := by
        rw [he]
        exact dvd_add h2 (dvd_refl _)
      exact (Nat.dvd_add_iff_right h1).mpr hd
    have := Nat.le_of_dvd h7 h9
    omega
  obtain ⟨hlo,hhi⟩ := split_residues _ _ _ _ _ h1 h2 h3 h4 he
  obtain ⟨e1,e2⟩ := binary_sum i j k hlo.symm
  exact ⟨e1,e2,binary_sum a b c hhi⟩

theorem local_square_factor (p : ℝ) (hp : 2 < p) :
    ((p-1)/(p-2))^2 = 1+(2*p-3)/(p-2)^2 := by
  have hn : p-2 ≠ 0 := by linarith
  field_simp
  ring

theorem local_mean (p : ℝ) (hp : 2 < p) :
    1 ≤ p*(p-2)/(p-1)^2*(1+1/((p-2)*(p-1))) := by
  have h1 : 0 < p-1 := by linarith
  have h2 : 0 < p-2 := by linarith
  field_simp
  linarith

theorem square_saving (u v : ℝ) (hu : 1 ≤ u) (h : u^2 ≤ v) :
    1 ≤ v := by nlinarith

theorem gram_constant (r v m : ℝ) (hr : 0 < r)
    (h : ∀ x : ℝ, 0 ≤ r*x^2+2*v*x+m) : v^2/r ≤ m := by
  have hv := h (-v/r)
  field_simp at hv ⊢
  nlinarith

theorem charge_vector (b r v a : ℝ)
    (h : v^2/r ≤ a+r*(2*b^2)) :
    v^2/r-2*b^2*r ≤ a := by linarith

theorem eigenvalue (z r : ℝ) (hz : 2.0665040307 ≤ z)
    (h : 2*z ≤ 0.4976203*1.921812056*(r+0.4976203)) :
    3.82410 < r := by linarith

theorem inverse_bound (w h : ℝ) (hgram : 0 ≤ 4*w-8*w+2*h) :
    2*w ≤ h := by linarith

theorem tail_charge (m n b a t h h₀ n₀ r z : ℝ)
    (ht : a+5*b+r*t = h+5*(m+n))
    (ha : t = h₀+10*n₀) (hm : b+r*n₀ ≤ m)
    (hw : r*h₀+2*z ≤ h) : 5*n ≤ a-2*z+5*r*n₀ := by
  subst t
  linarith

theorem inverse_target (n e w : ℝ) (h : 5*n ≤ w) (hu : w-5*0.400274*e ≤ 0.1701835) :
    n-0.400274*e ≤ 0.0340367 := by linarith

theorem moment_four (r u v w : ℝ) (hu : u^2 ≤ r*v)
    (hv : v^2 ≤ r*w) : u^4 ≤ r^3*w := by
  have h1 := mul_le_mul_of_nonneg_left hv (sq_nonneg r)
  have h2 := pow_le_pow_left₀ (sq_nonneg u) hu 2
  nlinarith

theorem failure_two (b u : ℝ) (hb : 1.278488746030 ≤ b)
    (h : (2*b)^2 ≤ 0.4976203*(u+1.912665384)) :
    11.226135 < u := by nlinarith

theorem failure_four (b u : ℝ) (hb : 1.278488746030 ≤ b)
    (h : (2*b)^4 ≤ 0.4976203^3*(u+44.109400707)) :
    302.7978 < u := by
  have h1 : 2*(1.278488746030:ℝ) ≤ 2*b := by linarith
  have h2 := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 2*1.278488746030) h1 4
  linarith

def offset (r : ℝ) := 20*r-3*r^2
def cost (r : ℝ) := 32*r^2*(r-5)

theorem quartic_identity (x r : ℝ) :
    (x^2-offset r)^2-cost r/2*(x-5) =
      (x-r)^2*((x+r)^2+8*r*(r-5)) := by
  unfold offset cost
  ring

theorem quartic_majorant (x r : ℝ) (h : 5 < r) :
    cost r/2*max (x-5) 0 ≤ (x^2-offset r)^2 := by
  rcases le_total (x-5) 0 with hx|hx
  · rw [max_eq_right hx, mul_zero]
    exact sq_nonneg _
  · rw [max_eq_left hx]
    have hp : 0 ≤ 8*r*(r-5) := mul_nonneg (by linarith) (by linarith)
    have hi := mul_nonneg (sq_nonneg (x-r)) (add_nonneg (sq_nonneg (x+r)) hp)
    linarith [quartic_identity x r]

theorem pure_fourth (x : ℝ) :
    max (x-5) 0 ≤ 27/32000*x^4 := by
  have h := quartic_majorant x (20/3) (by norm_num)
  unfold cost offset at h
  linarith

theorem moment_combination (r b d u v : ℝ) :
    (r*24*b^4+v)-2*d*(r*2*b^2+u)+d^2*r =
      r*(24*b^4-4*d*b^2+d^2)+(v-2*d*u) := by ring

theorem first_parameters : offset (20/3) = 0 ∧ cost (20/3) = 64000/27 := by
  norm_num [offset, cost]

theorem second_parameters : 2*offset 6.565 = 4.00465 ∧ cost 6.565 = 2158.409188 := by
  norm_num [offset, cost]

theorem first_target (n e u : ℝ) (he : 0 ≤ e)
    (hn : n ≤ 0.023334084+27/64000*u) (hu : u-948.79762*e ≤ 25.369) :
    n-0.400274*e < 0.0340367 := by linarith

theorem second_target (n e u v : ℝ) (he : 0 ≤ e)
    (hn : n ≤ 0.022537140+(v-4.00465*u)/2158.409188)
    (hu : v-4.00465*u-863.95507*e ≤ 24.820) :
    n-0.400274*e < 0.0340367 := by
  have h1 : n-0.022537140 ≤ (v-4.00465*u)/2158.409188 := by linarith only [hn]
  have h2 := (le_div_iff₀ (by norm_num : (0:ℝ) < 2158.409188)).mp h1
  linarith only [h2, he, hu]

end MatrixChecks

#print axioms MatrixChecks.binary_gap
#print axioms MatrixChecks.binary_sum
#print axioms MatrixChecks.split_residues
#print axioms MatrixChecks.cross_triple
#print axioms MatrixChecks.local_square_factor
#print axioms MatrixChecks.local_mean
#print axioms MatrixChecks.square_saving
#print axioms MatrixChecks.gram_constant
#print axioms MatrixChecks.charge_vector
#print axioms MatrixChecks.eigenvalue
#print axioms MatrixChecks.inverse_bound
#print axioms MatrixChecks.tail_charge
#print axioms MatrixChecks.inverse_target
#print axioms MatrixChecks.moment_four
#print axioms MatrixChecks.failure_two
#print axioms MatrixChecks.failure_four
#print axioms MatrixChecks.quartic_identity
#print axioms MatrixChecks.quartic_majorant
#print axioms MatrixChecks.pure_fourth
#print axioms MatrixChecks.moment_combination
#print axioms MatrixChecks.first_parameters
#print axioms MatrixChecks.second_parameters
#print axioms MatrixChecks.first_target
#print axioms MatrixChecks.second_target
