import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Finite steps in the asymmetric transfer and the argument for marked paths.
The limits and sieve estimates are written separately. -/
set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace AsymmetricChecks

open Finset

theorem reverse_offsets (n a b : ℤ) :
    let y := n+a+b
    y-b=n+a ∧ y-a=n+b ∧ y-a-b=n := by
  dsimp
  exact ⟨by ring, by ring, by ring⟩

theorem crossed (y x x' t t' : ℤ) :
    (y+x+t)+(y+x'+t')=(y+x+t')+(y+x'+t) := by ring

theorem diagonal {ι : Type*} [DecidableEq ι] (s : Finset ι)
    (w : ι → ι → ℝ) :
    (∑ i ∈ s, ∑ j ∈ s, w i j) =
        (∑ i ∈ s, w i i) + ∑ i ∈ s, ∑ j ∈ s.erase i, w i j := by
  rw [← sum_add_distrib]
  exact sum_congr rfl fun i hi => (add_sum_erase s (w i) hi).symm

theorem expand_column {ι : Type*} (s : Finset ι)
    (f a : ι → ℝ) (v : ℝ) :
    v*(∑ i ∈ s, f i*a i)^2 =
      ∑ i ∈ s, ∑ j ∈ s, f i*f j*(v*a i*a j) := by
  rw [sq, sum_mul, mul_sum]
  refine sum_congr rfl fun i _ => ?_
  rw [mul_sum, mul_sum]
  exact sum_congr rfl fun j _ => by ring

theorem paid_vertex {x a w : ℝ} (ha : 0≤a) (hw : 0<w)
    (h : |x|≤a*w) : x^2/w≤a^2*w := by
  apply (div_le_iff₀ hw).mpr
  have hs := mul_le_mul h h (abs_nonneg x) (mul_nonneg ha hw.le)
  rw [← sq, sq_abs] at hs
  linarith

theorem centered_square {x t : ℝ} (h : 0≤x) (g : x≤t) (ht : 1≤t) :
    (x-1)^2 ≤ t*(1+x) := by
  linarith [mul_le_mul_of_nonneg_right g h]

theorem repeated_vertex {v t : ℝ} (h : 0≤v) (g : v≤t) :
    v^2≤t*v := by linarith [mul_le_mul_of_nonneg_right g h]

theorem row_power {a : ℤ} (h : 1≤a) : 2-2*a≤0 := by linarith

theorem column_power {b : ℤ} (h : 2≤b) : 3-2*b≤-1 := by linarith

theorem bounded_column_power {b : ℤ} (h : 1≤b) : 2-2*b≤0 := by linarith

theorem short_column : (3:ℤ)-2*1=1 ∧ (2:ℤ)-2*1=0 := by norm_num

theorem center_cancellation (a b c d : ℝ) :
    (a-1)*(b-1)*(c-1)*(d-1) =
      a*b*c*d - (a*b*c+a*b*d+a*c*d+b*c*d)
        + (a*b+a*c+a*d+b*c+b*d+c*d) - (a+b+c+d) + 1 := by ring

theorem two_stops {k i u l r : ℤ} (hu : 0<u) (hu' : u<k) (hne : i≠u)
    (hl : l<i) (hr : i<r) (hl' : l=0 ∨ |i-u|≤|l-u|)
    (hr' : r=k ∨ |i-u|≤|r-u|) :
    1≤i-l ∧ 1≤r-i ∧ (2≤i-l ∨ 2≤r-i) := by
  refine ⟨by omega, by omega, ?_⟩
  by_cases e : i<u
  · right
    by_contra h
    have hz : r≤u := by omega
    rw [abs_of_nonpos (show i-u≤0 by omega),
        abs_of_nonpos (show r-u≤0 by omega)] at hr'
    omega
  · left
    by_contra h
    have hz : u≤l := by omega
    rw [abs_of_nonneg (show 0≤i-u by omega),
        abs_of_nonneg (show 0≤l-u by omega)] at hl'
    omega

theorem one_free_position {k m : ℤ} (hm : m≤k-2) :
    k≤2*k-2-m ∧ k+1≤2*k-1-m := by omega

theorem move_root (p a t : ℤ) :
    let n := p+a
    n-a=p ∧ n+(t-a)=p+t := by
  dsimp
  exact ⟨by ring, by ring⟩

theorem delete_one (u v l : ℝ) : u*l*v-u*v=(l-1)*u*v := by ring

theorem truncate {x t b : ℝ} (hb : 0<b) (hx : |x|≤t) (h : b≤|x|) :
    |x|≤t^2/b := by
  apply (le_div_iff₀ hb).mpr
  rw [sq]
  exact mul_le_mul hx (le_trans h hx) hb.le (le_trans (abs_nonneg x) hx)

theorem merged_exponents {c d : ℤ} (hc : 1≤c) (hd : 2*d≤c) :
    d-c≤-1 := by omega

theorem tree_collision {l : ℤ} (h : 1≤l) : -2*l+l≤-1 := by linarith

theorem path_exponents (k m : ℤ) :
    2*k-(2+m)=(2*k-1-m)-1 ∧
    4*k-(3+2*m)=2*(2*k-1-m)-1 ∧
    4*k-(3+2*m)-1=(4*k-3-2*m)-1 := by
  exact ⟨by ring, by ring, by ring⟩

theorem four_steps : 2*(4:ℤ)-2-2=4 ∧ 2*(4:ℤ)-1-2=5 := by norm_num

theorem choices {a b r t k h : ℝ} (h₀ : 0≤t) (h₁ : t≤a)
    (h₂ : a^2≤r*(2*k*(2*h-1)*b)) :
    t^2≤r*(2*k*(2*h-1)*b) := by
  apply le_trans _ h₂
  rw [sq, sq]
  exact mul_le_mul h₁ h₁ h₀ (le_trans h₀ h₁)

#print axioms reverse_offsets
#print axioms crossed
#print axioms diagonal
#print axioms expand_column
#print axioms paid_vertex
#print axioms centered_square
#print axioms repeated_vertex
#print axioms row_power
#print axioms column_power
#print axioms bounded_column_power
#print axioms short_column
#print axioms center_cancellation
#print axioms two_stops
#print axioms one_free_position
#print axioms move_root
#print axioms delete_one
#print axioms truncate
#print axioms merged_exponents
#print axioms tree_collision
#print axioms path_exponents
#print axioms four_steps
#print axioms choices
end AsymmetricChecks
