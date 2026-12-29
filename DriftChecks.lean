import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-!
Algebra of the density correction. The distribution of primes, the series
of local means, and the limiting assertions are written arguments.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace DriftChecks

theorem reciprocal (x y : ℝ) (hy : 0 < y) (hx : 0 ≤ x) :
    y/(y+x) = 1-x/y+x^2/(y*(y+x)) := by
  have ht : 0 < y+x := by linarith
  field_simp
  ring

theorem variance_translate (m v : ℝ) :
    (1-2*m+v)-(1-m)^2 = v-m^2 := by ring

theorem variance_log (b : ℝ) :
    2*b^2-4*b+2-(2*b-1)^2 = 1-2*b^2 := by ring

theorem variance_bound (b : ℝ) (hp : 0 ≤ b) (hb : b ≤ 0.69314718056) :
    0.0390939721 < 1-2*b^2 := by nlinarith

theorem equal_terms (l m b : ℝ) :
    m-2*(l*b)+l*b = m-l*b := by ring

theorem old_correction (y m a b c : ℝ) :
    2*y^3*(m-a^2*b)-2*y^3*(m-c*b) = 2*y*(y^2*(c-a^2))*b := by ring

theorem drift_constant (b v : ℝ) (hb : 1.0030886610 ≤ b)
    (hv : 0.0390939721 ≤ v) : 0.07842944 < 2*v*b := by
  have h : 0 ≤ v-0.0390939721 := by linarith
  have k : 0 ≤ b-1.0030886610 := by linarith
  nlinarith [mul_nonneg h k]

theorem lower_combination (x a : ℝ) :
    -(a^2)/4 ≤ x^4-a*x^2 := by
  nlinarith [sq_nonneg (x^2-a/2)]

theorem old_lower (y a c u v u₀ v₀ e C d : ℝ)
    (h₄ : d*y ≤ v₀-v) (h₂ : a*(u₀-u)+c*e ≤ C)
    (hl : -C ≤ v-a*u) : d*y-2*C ≤ v₀-a*u₀-c*e := by linarith

theorem precision_loss (y a b k : ℝ) (hy : 0 < y)
    (h : |a-b| ≤ k/y^3) : |y^3*(a-b)| ≤ k := by
  rw [abs_mul, abs_of_pos (pow_pos hy _)]
  rw [mul_comm]
  exact (le_div_iff₀ (pow_pos hy 3)).mp h

theorem cyclic_fold (q a b : ℕ) (h : q ≠ 0) :
    (a*q+b) % (q-1) = (a+b) % (q-1) := by
  obtain ⟨k,rfl⟩ := Nat.exists_eq_succ_of_ne_zero h
  simp only [Nat.succ_sub_one, Nat.mul_succ, add_assoc]
  rw [add_comm (a*k), Nat.add_mul_mod_self_right]

end DriftChecks

#print axioms DriftChecks.reciprocal
#print axioms DriftChecks.variance_translate
#print axioms DriftChecks.variance_log
#print axioms DriftChecks.variance_bound
#print axioms DriftChecks.equal_terms
#print axioms DriftChecks.old_correction
#print axioms DriftChecks.drift_constant
#print axioms DriftChecks.lower_combination
#print axioms DriftChecks.old_lower
#print axioms DriftChecks.precision_loss
#print axioms DriftChecks.cyclic_fold
