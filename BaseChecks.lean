import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-!
Finite checks for the projection at the starting point, the local second
moment and the numerical implication from the sifted statistic. Estimates
on progressions and the iterated limits are written proofs.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace BaseChecks

theorem mixed_square (m b : ℝ) : m-b-b+b = m-b := by ring

theorem unit_factor (p : ℝ) (hp : 2 < p) :
    p/(p-1)*((p-2)/(p-1)) = 1-1/(p-1)^2 := by
  have h : p-1 ≠ 0 := by linarith
  field_simp
  ring

theorem survival_normalization (p : ℝ) (hp : 2 < p) :
    p/(p-1) = (1-1/(p-1)^2)*((p-1)/(p-2)) := by
  have h : p-1 ≠ 0 := by linarith
  have k : p-2 ≠ 0 := by linarith
  field_simp
  ring

theorem maximum_shared (p : ℝ) (hp : 2 < p) :
    ((p-1)/(p-2))^2*((p-2)/(p-1)) = 1+1/(p-2) := by
  have h : p-1 ≠ 0 := by linarith
  have k : p-2 ≠ 0 := by linarith
  field_simp
  ring

theorem distinct_factor (p : ℝ) (hp : 2 < p) :
    (p-1)*(p-3)/(p-2)^2 ≤ 1 := by
  have h : 0 < (p-2)^2 := pow_pos (by linarith) _
  rw [div_le_iff₀ h]
  nlinarith

theorem half_loss (z : ℝ) (h : z < 1/2) : 1 ≤ 4*(z-1)^2 := by nlinarith

theorem class_projection (m y c n r : ℝ)
    (hy : 0 < y) (hc : 0 < c) (hn : 0 < n)
    (h : 2*(c/y*r)^2 ≤ 1/(2*n)+c/y*m) :
    y/c*m ≥ 2*r^2-y^2/(2*c^2*n) := by
  field_simp at h ⊢
  nlinarith

theorem negative_offset (u d : ℝ) (h : u ≤ -d) (hd : 0 ≤ d) :
    2*d^2 ≤ 2*u^2 := by nlinarith

theorem restricted_size (m y c n : ℝ)
    (hm : 0 < m) (hc : 0 < c) (hn : 0 < n)
    (hh : m*y^2 ≤ n*c^2) :
    y^2/(2*c^2*n) ≤ 1/(2*m) := by
  field_simp
  linarith

theorem average_scale (y c n d r : ℝ)
    (hd : 0 < d) (hc : 0 < c) (hn : 0 < n) :
    c^2*n^2/d^2*(2*r^2-y^2/(2*c^2*n)) =
      8*(c*n/(2*d)*r)^2-y^2*n/(2*d^2) := by
  field_simp
  ring

theorem cost_mean (d c y b : ℝ) (hd : 0 < d) (hc : 0 < c) :
    y^2*(2*d*b/c)/(2*d^2) = y^2/d*b/c := by
  field_simp

theorem conditional_projection (s t m v : ℝ) (h : (s-t)^2 ≤ v)
    (hs : 0 ≤ s) (ht : t ≤ m) : t^2-2*m*s ≤ v := by
  nlinarith [mul_le_mul_of_nonneg_right ht hs, sq_nonneg s]

theorem orbit_mean (a d : ℝ) :
    (2/3)*(a-d)+(1/3)*a = a-2*d/3 := by ring

theorem orbit_var (a d : ℝ) :
    (2/3)*((a-d)-(a-2*d/3))^2+(1/3)*(a-(a-2*d/3))^2 =
      2/9*d^2 := by ring

theorem max_orbit (a b t : ℝ)
    (ht : 31*a/30 ≤ t) (hb : t-b = 31*a/30*(2/75)) :
    t ≤ 75/73*b := by linarith

theorem variance_gain (a : ℝ) (h : 1.2437344452 < a) :
    0.0005872779 < 2/9*(31*a/750)^2 := by nlinarith

theorem sifted_failure (b v : ℝ)
    (hb : 1.278488746030 ≤ b) (hv : 0.0005872779 ≤ v) :
    13.080966 < 8*(b^2+v) := by nlinarith

theorem sifted_counter (b v p : ℝ)
    (hb : 1.278488746030 ≤ b) (hv : 0.0005872779 ≤ v)
    (hp : p ≤ 0.00385) :
    13 < 8*(b^2+v)-16*(75/73)*b*p := by
  have h1 : 0 ≤ b := by linarith
  have h2 := mul_le_mul_of_nonneg_left hp h1
  nlinarith [sq_nonneg (b-1.278488746030)]

theorem sifted_target (b v p : ℝ)
    (hb : 1.278488746030 ≤ b) (hv : 0.0005872779 ≤ v)
    (h : 8*(b^2+v)-16*(75/73)*b*p ≤ 13) : 0.00385 < p := by
  apply lt_of_not_ge
  intro hn
  exact (not_lt_of_ge h) (sifted_counter b v p hb hv hn)

end BaseChecks

#print axioms BaseChecks.mixed_square
#print axioms BaseChecks.unit_factor
#print axioms BaseChecks.survival_normalization
#print axioms BaseChecks.maximum_shared
#print axioms BaseChecks.distinct_factor
#print axioms BaseChecks.half_loss
#print axioms BaseChecks.class_projection
#print axioms BaseChecks.negative_offset
#print axioms BaseChecks.restricted_size
#print axioms BaseChecks.average_scale
#print axioms BaseChecks.cost_mean
#print axioms BaseChecks.conditional_projection
#print axioms BaseChecks.orbit_mean
#print axioms BaseChecks.orbit_var
#print axioms BaseChecks.max_orbit
#print axioms BaseChecks.variance_gain
#print axioms BaseChecks.sifted_failure
#print axioms BaseChecks.sifted_counter
#print axioms BaseChecks.sifted_target
