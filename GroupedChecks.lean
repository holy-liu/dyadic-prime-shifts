import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp

/-!
Grouped frequencies in the two-divisor correlation.
These are finite algebraic steps. The spectral, counting and limiting
arguments are in the accompanying notes.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace GroupedChecks

theorem split_gcd (x y a b g : ℤ) :
    a*(g*y)-b*(g*x)=g*(a*y-b*x) := by ring

theorem determinant_step (x y a b i j u : ℤ)
    (h : a*y-b*x=u) (h' : i*y-j*x=u) :
    (a-i)*y=(b-j)*x := by
  linear_combination h-h'

theorem recover_product (x y a b v : ℤ)
    (h : a*y-b*x=v) : a*y-v=b*x := by linarith

theorem count_exponent (g m k : ℝ) (hg : 0 ≤ g) (h : g ≤ m) (hk : 2*k ≤ m) :
    k-m+g/2 ≤ 0 ∧ -g/2 ≤ 0 := by constructor <;> linarith

theorem spectral_split (s t h u n : ℝ) :
    2*s+2*t-h-u-n=(2*t-h-u)+(2*s-n) := by ring

theorem phase_cost (a z d : ℝ) (hd : 0 ≤ d) :
    (7/32)*(z+d+a) ≤ d/2+(7/32)*(z+a) := by linarith

theorem large_multiplier (a z d : ℝ) (ha : a ≤ 0) :
    (d+a)/2+7/32*z ≤ d/2+7/32*(z+a) := by linarith

theorem monotone_piece (x y r : ℝ) (h : x ≤ y) :
    x+(7/32)*max 0 (r-x) ≤ y+(7/32)*max 0 (r-y) := by
  rcases le_total 0 (r-x) with h1 | h1
  · rw [max_eq_right h1]
    linarith [le_max_right (0:ℝ) (r-y)]
  · rw [max_eq_left h1]
    linarith [le_max_left (0:ℝ) (r-y)]

theorem grouped_exponent (u v a k : ℝ) :
    u+v+((u+a-v)/2-(u-a)-k/2)/2 =
    3*(u+v+a)/4-k/4 := by ring

theorem geometry (u v w a : ℝ) (hw : 0 ≤ w)
    (hu : u+w ≤ 13/22) (hv : v ≤ u)
    (hk : 1 ≤ u+v+w) (hs : u+v+2*w ≤ 12/11)
    (ha : 1-v-w ≤ 3*a) :
    5/33 ≤ a ∧ u-a-v ≤ -1/66 ∧ 0 < u+a-v ∧ u+v+w-1 ≤ 1/11 := by
  have h5 : 5/33 ≤ a := by linarith
  exact ⟨h5, by linarith, by linarith, by linarith⟩

theorem small_cofactor (u v w r : ℝ) (hr : r ≤ u+v+w-1) :
    1-v-w ≤ u-r := by linarith

theorem free_term (u v : ℝ) (hv : v ≤ u) (hs : u+v < 12/11) :
    3*v/2+u/3 < 1 := by linarith

theorem elementary (u v w a : ℝ)
    (hv : v ≤ u) (hw : 0 ≤ w) (hs : u+v ≤ 12/11) (ha : 5/33 ≤ a) :
    u+v-(a+(u+v+w-1))/2 ≤ 32/33 ∧ u+v-u/2 ≤ 9/11 := by
  constructor <;> linarith

theorem ungrouped (s k a : ℝ) (hs : s ≤ 12/11)
    (hk : k ≤ 1/11) (ha : a ≤ 2/9) :
    3*(s+a)/4 + max 0 (6/11+k-3*a)/8 + 7/128*max 0 (s-5*a) < 1 := by
  have h1 : max 0 (6/11+k-3*a) ≤ 3*(2/9-a) :=
    max_le (by linarith) (by linarith)
  have h2 : max 0 (s-5*a) ≤ 5*(2/9-a) :=
    max_le (by linarith) (by linarith)
  linarith

theorem frequency_range (a k : ℝ) (ha : 2/9 ≤ a) (hk : k ≤ 1/11) :
    k-a/2 ≤ -2/99 := by linarith

theorem grouped (s u k a : ℝ) (hs : s < 12/11) (hu : u ≤ 13/22)
    (hk : 0 ≤ k) (hk' : s-1 ≤ k) (ha : a ≤ 3/11) :
    3*(s+a)/4-k/4+max 0 (6/11-2*a)/8 +
    7/128*max 0 (2*(u-a)-k-3*a) < 1 := by
  have ht : max 0 (6/11-2*a) ≤ 2*(3/11-a) :=
    max_le (by linarith) (by linarith)
  have hb : max 0 (2*(u-a)-k-3*a) ≤ 5*(3/11-a) :=
    max_le (by linarith) (by linarith)
  linarith

theorem fourth (u v w a : ℝ) (hv : v ≤ u) (hw : 0 ≤ w)
    (hu : u+w ≤ 13/22) (hs : u+v < 12/11)
    (ha : 3/11 ≤ a) (ht : a ≤ u/2) :
    u+v+w-1+u-a-v ≤ -1/11 ∧
    (1-w+2*u+4*v-a)/4 < 1 ∧ (1-w+3*(u+v)-u+a)/4 < 1 := by
  exact ⟨by linarith, by linarith, by linarith⟩

theorem defect_rectangle (x y : ℝ) (hx : 1/2 ≤ x)
    (hy : 1/2 ≤ y) (hs : x+y < 12/11) :
    x < 13/22 ∧ y < 13/22 := by constructor <;> linarith

theorem support_product (x y : ℝ) (hx : x ≤ 1)
    (hy : y ≤ 1) (hs : 12/11 ≤ x+y) :
    (1-x)*(1-y) ≤ 25/121 := by
  have h : 0 ≤ 2-x-y := by linarith
  nlinarith only [sq_nonneg (x-y), mul_nonneg
    (show 0 ≤ 10/11-(2-x-y) by linarith)
    (show 0 ≤ 10/11+(2-x-y) by linarith)]

theorem one_band (b c : ℝ) :
    (b^2/(1/22)+(c-b)^2/(1/2-1/22))/2 =
    c^2+121/10*(b-c/11)^2 := by ring

theorem radius_bound :
    (1:ℝ)/2-1/(22*(100965/10000)*(382476497/1000000000)) <
    48822932/100000000 := by norm_num

theorem linear_margin :
    (33191792:ℝ)/1000000000+5/2-(48822932/100000000)*
      (1+(400274/1000000)*(100965/10000)/4)^2/(2*(400274/1000000)) >
    6842290/100000000 := by norm_num

theorem conditional_margin (p n e : ℝ)
    (h : 6842290/100000000 < p+n-400274/1000000*e)
    (hn : n-400274/1000000*e ≤ 340367/10000000) :
    3438620/100000000 < p := by linarith

end GroupedChecks

#print axioms GroupedChecks.split_gcd
#print axioms GroupedChecks.determinant_step
#print axioms GroupedChecks.recover_product
#print axioms GroupedChecks.count_exponent
#print axioms GroupedChecks.spectral_split
#print axioms GroupedChecks.phase_cost
#print axioms GroupedChecks.large_multiplier
#print axioms GroupedChecks.monotone_piece
#print axioms GroupedChecks.grouped_exponent
#print axioms GroupedChecks.geometry
#print axioms GroupedChecks.small_cofactor
#print axioms GroupedChecks.free_term
#print axioms GroupedChecks.elementary
#print axioms GroupedChecks.ungrouped
#print axioms GroupedChecks.frequency_range
#print axioms GroupedChecks.grouped
#print axioms GroupedChecks.fourth
#print axioms GroupedChecks.defect_rectangle
#print axioms GroupedChecks.support_product
#print axioms GroupedChecks.one_band
#print axioms GroupedChecks.radius_bound
#print axioms GroupedChecks.linear_margin
#print axioms GroupedChecks.conditional_margin
