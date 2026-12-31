import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Finite identities and scalar implications in the common-origin argument.
The sieve estimates, graph counts and asymptotic limits are separate inputs. -/
set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace PrimeGridChecks

theorem sieve_levels :
    (0.498 : ℝ) + 1/1000 < 1/2 ∧
    2 < (0.498 : ℝ) / (1/8) ∧ (0.498 : ℝ) / (1/8) < 4 ∧
    1 < (0.498 - 7/24 : ℝ) / (1/8) ∧
    (0.498 - 1/8 : ℝ) / (1/8) < 3 := by norm_num

theorem four_impossible (s a b c d : ℝ) (hs : 0 < s)
    (ha : 1/8 ≤ a) (hb : 7/24 ≤ b) (hc : 7/24 ≤ c) (hd : 7/24 ≤ d) :
    1 < s+a+b+c+d := by linarith

theorem loss_in_last_factor (w t : ℝ) (hw : 1/8 ≤ w) (ht : t ≤ 1/1000) :
    1/(w-t) ≤ (125/124)/w := by
  have hp : 0 < w - t := by linarith
  have hw' : 0 < w := by linarith
  field_simp
  linarith

theorem switched_margin {f g t e : ℝ} (h : 0.179 < f-g-4*(125/124)*t)
    (he : e ≤ 0.009) : 0.17 < f-g-4*(125/124)*t-e := by linarith

theorem high_order_congruence (p u : ℕ) (h : p = 1+2*(8*u)) :
    p % 16 = 1 := by omega

theorem saving : (3/16 : ℝ) + 1/16 = 1/4 := by norm_num

theorem one_collision (p : ℝ) (hp : 2 < p) :
    (1-2/p)/(1-1/p)^3 ≤ 1/(1-1/p) := by
  have hp0 : 0 < p := by linarith
  have hd : 0 < 1-1/p := by
    rw [sub_pos, div_lt_iff₀ hp0]
    linarith
  rw [div_le_div_iff₀ (by positivity) hd]
  calc
    _ ≤ (1-1/p)^2 * (1-1/p) := by
      apply mul_le_mul_of_nonneg_right _ hd.le
      nlinarith only [sq_nonneg (1/p), show 2/p = 2*(1/p) by ring]
    _ = _ := by ring

theorem two_centers (y i j : ℤ) :
    y+j = (y+(j-i))+i ∧ y-i = (y+(j-i))-j := by omega

theorem linked_centers (y i j c w t u : ℤ)
    (h : i+j = w*t) (h' : y+j = c+w*u) :
    y-i = c+w*(u-t) := by
  rw [mul_sub]
  omega

theorem reflected_rectangle (y i k j l : ℤ) :
    let z := y+(j-i)+(l-k)
    (y+(j-i) = z-(l-k)) ∧ (y+(j-k) = z-(l-i)) ∧
    (y+(l-i) = z-(j-k)) ∧ (y+(l-k) = z-(j-i)) := by
  dsimp
  omega

theorem cross_obstructions (y i j a b : ℤ) :
    (y+j-a)-(y+(j-i)) = i-a ∧ (y-i+b)-(y+(j-i)) = b-j := by omega

theorem square_loss {u v k l : ℝ} (hu : 0 < u) (hv : 0 < v)
    (h : l^2 ≤ k*(u+u^2/v)) : (l/u)^2 ≤ k*(1/u+1/v) := by
  rw [div_pow, div_le_iff₀ (by positivity)]
  calc
    _ ≤ _ := h
    _ = _ := by field_simp

theorem second_cost (r q m b t : ℝ) (hr : 0 < r) (hb : 0 < b) :
    let u := r^2*q*m/b
    let v := r^3*q^2*m^2/b^2*t
    v = u^2*(t/r) := by
  dsimp
  field_simp

theorem two_losses {n e f a : ℝ} (ha : 0 < a) (h : a ≤ n)
    (he : e^2 ≤ (a/4)^2) (hf : f^2 ≤ (a/4)^2) :
    a/2 ≤ n-e-f := by
  have le : e ≤ a/4 := by nlinarith
  have lf : f ≤ a/4 := by nlinarith
  linarith

theorem star_cost (a b : ℝ) : (a+b)^2 ≤ 2*(a^2+b^2) := by
  nlinarith [sq_nonneg (a-b)]

theorem walk_exponent (v e : ℕ) (h : v ≤ e+1) : (v : ℤ)-e-1 ≤ 0 := by omega

theorem cycle_exponent (v e : ℕ) (h : v ≤ e) : (v : ℤ)-e-1 ≤ -1 := by omega

theorem greedy_retention {total chosen cost : ℝ} (hc : 0 < cost)
    (h : total ≤ chosen * cost) : total / cost ≤ chosen :=
  (div_le_iff₀ hc).mpr h

theorem dense_origins {total heavy upper bound small : ℝ}
    (hu : 0 < upper) (hl : bound ≤ total)
    (h : total ≤ small + heavy * upper) (hs : small ≤ bound/2) :
    bound/(2*upper) ≤ heavy := by
  rw [div_le_iff₀ (by positivity)]
  linarith

theorem common_fraction {avg good bad gain : ℝ} (h : gain ≤ avg)
    (he : avg ≤ good+bad) (hb : bad ≤ gain/2) :
    gain/2 ≤ good := by linarith

theorem separated {a b t : ℝ} (ha : t^3 ≤ a) (ht : 0 < t)
    (hw : a/t < b-a) : t^2 < b-a := by
  apply lt_of_le_of_lt _ hw
  rw [le_div_iff₀ ht]
  linarith

#print axioms sieve_levels
#print axioms four_impossible
#print axioms loss_in_last_factor
#print axioms switched_margin
#print axioms high_order_congruence
#print axioms saving
#print axioms one_collision
#print axioms two_centers
#print axioms linked_centers
#print axioms reflected_rectangle
#print axioms cross_obstructions
#print axioms square_loss
#print axioms second_cost
#print axioms two_losses
#print axioms star_cost
#print axioms walk_exponent
#print axioms cycle_exponent
#print axioms greedy_retention
#print axioms dense_origins
#print axioms common_fraction
#print axioms separated
end PrimeGridChecks
