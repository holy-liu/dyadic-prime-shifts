import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring


/-! Finite inequalities for starts with few edges and joint label tests.
Spectral estimates, prime distribution, polynomial certificates and limits
are treated separately. -/
set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace SaturatedChecks

open Finset

theorem sign_doubling (r : ℝ) :
    3*(1+2*r) = (1+2*r)^2 - 2*((2*r^2-1)-r) := by ring

theorem triangle_energy (x y z : ℝ) :
    (x+y+z)^2 = x^2+y^2+z^2+2*(x*y+y*z+z*x) := by ring

theorem four_differences (a b c d : ℤ) :
    (c-a)+(d-b) = (d-a)+(c-b) := by ring

theorem grid_corner (n a b c d : ℤ) :
    (n+(c-a))+(n+(d-b)) = (n+(d-a))+(n+(c-b)) := by ring

theorem common_vertex (n i j : ℤ) :
    n+j = n+(j-i)+i ∧ n-i = n+(j-i)-j := by constructor <;> ring

theorem real_imaginary {x y r s : ℝ}
    (hxy : 0 ≤ x*y) (hr : r^2 ≤ 1/4) (hs : s^2 ≤ 1/4) :
    -(x*y+r*s) ≤ 1/4 := by
  nlinarith [sq_nonneg (r+s)]

theorem two_radii (x y r s : ℝ) :
    (x^2+r^2)*(y^2+s^2) = (x*y+r*s)^2 + (x*s-r*y)^2 := by ring

theorem radius_bound {X Y m r : ℝ} (hx : X ≤ m) (hm : 0 < m)
    (hr : m ≤ r) (hxy : r^2 ≤ X*Y) (hX : 0 ≤ X) :
    m^2+r^2 ≤ m*(X+Y) := by
  have hY : 0 ≤ Y := by
    by_contra! hh
    nlinarith [mul_nonpos_of_nonneg_of_nonpos hX hh.le]
  have hy : m ≤ Y := by
    by_contra! he
    nlinarith only [mul_nonneg (sub_nonneg.mpr hr) (show 0 ≤ r+m by linarith),
      hxy, mul_lt_mul_of_pos_left he hm, mul_le_mul_of_nonneg_right hx hY]
  nlinarith only [hxy, mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr hy)]

theorem positive_range {u d : ℝ} (hu : 0 ≤ u) (hv : u ≤ 0.638) (hd : u ≤ d) :
    u^2 ≤ (1+2*u)*(0.727*d-0.446*u) := by
  have h : u ≤ 0.281*(1+2*u) := by linarith
  nlinarith only [mul_le_mul_of_nonneg_left h hu,
    mul_le_mul_of_nonneg_left hd (show 0 ≤ 1+2*u by linarith)]

theorem small_negative {r d : ℝ} (hr : 0 ≤ r) (hv : r ≤ 0.25001) (hd : r ≤ d) :
    r^2 ≤ (1-2*r)*(0.727*d+0.446*r) := by
  have h : r ≤ 1.173*(1-2*r) := by linarith
  nlinarith only [mul_le_mul_of_nonneg_left h hr,
    mul_le_mul_of_nonneg_left hd (show 0 ≤ 1-2*r by linarith)]

theorem cubic_identity (r : ℝ) :
    (1-2*r)*(0.727*(0.25001+r)^2 - 2*0.25001*0.281*r)-2*0.25001*r^2 =
    0.00006330366867986 + (0.35435-r)*(0.5708152972984
          - 1.76471254*(0.35435-r)) + 1.454*(0.35435-r)^3 := by ring

theorem large_negative {r d : ℝ} (hr : 0.25001 ≤ r) (hv : r ≤ 0.35435)
    (hd : 0.25001^2+r^2 ≤ 2*0.25001*d) :
    r^2 ≤ (1-2*r)*(0.727*d+0.446*r) := by
  have ht : 0 ≤ 0.35435-r := by linarith
  have hs : 0 ≤ 0.5708152972984 - 1.76471254*(0.35435-r) := by linarith
  have hc := cubic_identity r
  have hp := mul_le_mul_of_nonneg_left hd (show 0 ≤ 1-2*r by linarith)
  linarith only [hc, hp, mul_nonneg ht hs, pow_nonneg ht 3]

theorem local_saving {t : ℝ} (ht : 0 ≤ t) (hu : t ≤ 1) :
    t^2/(1+2*t) = t/3 - t*(1-t)/(3+6*t) ∧
    0 ≤ t*(1-t)/(3+6*t) := by
  have h : 0 < 1+2*t := by linarith
  have k : 0 < 3+6*t := by linarith
  constructor
  · field_simp
    ring
  · exact div_nonneg (mul_nonneg ht (sub_nonneg.mpr hu)) k.le

theorem cost {d u p β r : ℝ}
    (hd : d ≤ 0.69315+2.416*β) (hu : u = p-β) (hp : 0 ≤ p)
    (hb : β ≤ 1.304)
    (hr : r ≤ (β-1)/3 - 1/48 - 5/1152 - 7/1053) :
    0.727*d - 0.446*u + r < 3.45 := by
  linarith

theorem prime_band_cost {β : ℝ} (h : β ≤ 1.304) :
    2*0.69315+3.416*β < 5.841 := by linarith

theorem centered_cost (v a x : ℝ) :
    v-a^2 + 2*(x-a^2) = v-3*a^2+2*x := by ring

theorem zero_edges {a : ℝ} (h : a^2 ≤ 3.45*(a-3*a^2)) :
    a ≤ 69/227 := by
  by_contra! k
  nlinarith [mul_pos (show 0 < a by linarith) (sub_pos.mpr k)]

theorem many_neighbors {a y : ℝ} (ha : 0.31 ≤ a)
    (h : (a-y)^2 ≤ 3.45*(a-3*a^2)) :
    0.036 < y := by
  by_contra! k
  have h1 : 0.274 ≤ a-y := by linarith
  nlinarith only [h, sq_nonneg (a-0.31), ha,
    mul_nonneg (sub_nonneg.mpr h1) (show 0 ≤ a-y+0.274 by linarith)]

theorem average_square {ι : Type*} (s : Finset ι) (w a : ι → ℝ) (m : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (h : ∑ i ∈ s, w i = 1)
    (hm : ∑ i ∈ s, w i*a i = m) :
    m^2 ≤ ∑ i ∈ s, w i*a i^2 := by
  have hv : 0 ≤ ∑ i ∈ s, (w i*a i^2 - 2*m*(w i*a i) + m^2*w i) :=
    sum_nonneg fun i hi => by linarith [mul_nonneg (hw i hi) (sq_nonneg (a i-m))]
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, h, hm] at hv
  linarith

theorem wrong_row {r t z w : ℝ} (hr : r ≤ 1) (ht : 0 ≤ t)
    (hw : 0 ≤ w) : r*t ≤ t ∧ r*w+t*z ≤ w+t*z := by
  constructor
  · nlinarith only [mul_nonneg (sub_nonneg.mpr hr) ht]
  · nlinarith only [mul_nonneg (sub_nonneg.mpr hr) hw]

theorem joint_error {ι : Type*} (s : Finset ι) (t z : ι → ℝ) :
    (∑ i ∈ s, t i*z i)^2 ≤
        (∑ i ∈ s, t i^2)*(∑ i ∈ s, z i^2) :=
  sum_mul_sq_le_sq_mul_sq s t z

theorem balance {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (k : ℕ) :
    a^k*b^k ≤ ((a+b)/2)^(2*k) := by
  rw [← mul_pow, pow_mul]
  exact pow_le_pow_left₀ (mul_nonneg ha hb) (by nlinarith [sq_nonneg (a-b)]) k

theorem convex_test {f t c p e : ℝ}
    (hf : 0 ≤ f) (h : f ≤ t) (hc : 0 ≤ c) (he : 0 ≤ e)
    (ht : c*t^2+p*t ≤ e) :
    c*f^2+p*f ≤ e := by
  by_cases hp : c*t+p ≤ 0
  · have h1 : c*f+p ≤ 0 := by linarith [mul_le_mul_of_nonneg_left h hc]
    linarith only [he, mul_nonpos_of_nonneg_of_nonpos hf h1]
  · have h1 : 0 ≤ c*t+p := by linarith
    linarith only [ht, mul_le_mul_of_nonneg_right h h1,
      mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left h hc) hf]

theorem eliminate_y {a b t v x z y r e : ℝ} (ha : 0 ≤ a)
    (h0 : (a-y)^2 ≤ 3.45*(v-3*a^2+2*x)) (hy : y ≤ b+t)
    (hv : v+2*x+r*z ≤ a+e) :
    (3*3.45+1)*a^2 ≤ 3.45*(a+e) + 2*a*b + (2*a*t-3.45*r*z) := by
  linarith only [h0, hv, mul_le_mul_of_nonneg_left hy ha, sq_nonneg y]

theorem absorb {a t z r : ℝ} (hr : 0 < r)
    (ht : t^2 ≤ 5.841*z) :
    2*a*t-3.45*r*z ≤ (5.841/(3.45*r))*a^2 := by
  rw [div_mul_eq_mul_div, le_div_iff₀ (by positivity)]
  have h := mul_le_mul_of_nonneg_left ht (sq_nonneg (3.45*r))
  linarith only [h, sq_nonneg (5.841*a-3.45*r*t)]

theorem linear_bound {a b d e m : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hd : 0 < d) (hm : d*m^2 > m+e) (hm' : 1 < d*m)
    (hc : 2 < 0.178*3.45*d)
    (h : d*a^2 ≤ a+e+40*a*b/69) :
    a ≤ m+0.178*b := by
  by_contra! he
  have h1 : m < a := by linarith
  have h2 : d*(a-m) > 40*b/69 := by
    linarith only [mul_lt_mul_of_pos_left he hd, mul_le_mul_of_nonneg_right hc.le hb]
  have h3 := mul_le_mul_of_nonneg_left h2.le ha
  have h4 := mul_lt_mul_of_pos_right hm' (sub_pos.mpr h1)
  linarith only [hm, h, h3, h4]

theorem first_area {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b)
    (h : (3+1/3.45-5.841/(3.45^2*16))*a^2 ≤ a+0.00018+40*a*b/69) :
    a ≤ 0.307006+0.178*b :=
  linear_bound ha hb (by norm_num) (by norm_num) (by norm_num) (by norm_num) h

theorem second_area {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b)
    (h : (3+1/3.45-5.841/(3.45^2*60))*a^2 ≤ a+0.000000001+40*a*b/69) :
    a ≤ 0.304723+0.178*b :=
  linear_bound ha hb (by norm_num) (by norm_num) (by norm_num) (by norm_num) h

theorem joint_union {a b : ℝ} (ha : a ≤ 1) (hb : b ≤ 1) :
    1-a*b ≤ (1-a)+(1-b) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr ha) (sub_nonneg.mpr hb)]

theorem missed_tests {t : ℝ} (ht : 0 ≤ t) (hu : t ≤ 1) (k : ℕ) :
    1-t^k ≤ k*(1-t) := by
  induction k with
  | zero => norm_num
  | succ k ih =>
    rw [pow_succ, Nat.cast_succ]
    have h := pow_le_one₀ ht hu (n := k)
    linarith only [ih, mul_nonneg (sub_nonneg.mpr hu) (sub_nonneg.mpr h)]

theorem union_norm : (1 : ℝ) < 2*0.693147*0.722 := by norm_num

theorem four_margins :
    1-(3.25648 : ℝ)*0.307006 > 0.000241 ∧
    1-(3.2571 : ℝ)*0.307006 > 0.0000507 ∧
    1-(3.279 : ℝ)*0.304723 > 0.000813 ∧
    1-(3.2795 : ℝ)*0.304723 > 0.0006609 := by norm_num

theorem two_costs :
    (0.722 : ℝ)*(20+0.178*3.2571) < 14.86 ∧
    (0.722 : ℝ)*(64+0.178*3.2795) < 46.63 := by norm_num

theorem equal_populations {o e : ℝ} (he : e ≠ 0) :
    o+o/e*e = 2*o := by
  field_simp
  ring

#print axioms sign_doubling
#print axioms triangle_energy
#print axioms four_differences
#print axioms grid_corner
#print axioms common_vertex
#print axioms real_imaginary
#print axioms two_radii
#print axioms radius_bound
#print axioms positive_range
#print axioms small_negative
#print axioms cubic_identity
#print axioms large_negative
#print axioms local_saving
#print axioms cost
#print axioms prime_band_cost
#print axioms centered_cost
#print axioms zero_edges
#print axioms many_neighbors
#print axioms average_square
#print axioms wrong_row
#print axioms joint_error
#print axioms balance
#print axioms convex_test
#print axioms eliminate_y
#print axioms absorb
#print axioms linear_bound
#print axioms first_area
#print axioms second_area
#print axioms joint_union
#print axioms missed_tests
#print axioms union_norm
#print axioms four_margins
#print axioms two_costs
#print axioms equal_populations
end SaturatedChecks
