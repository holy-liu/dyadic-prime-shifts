import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Algebra for simultaneous incoming and outgoing prime paths.
The Fourier comparisons, polygon enumeration and sieve estimates are separate. -/
set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace PrimePathChecks

theorem min_balance (l r : ℝ) :
    min l r = (l+r)/2 - |l-r|/2 := by
  rcases le_total l r with h | h
  · rw [min_eq_left h,abs_of_nonpos (sub_nonpos.mpr h)]
    ring
  · rw [min_eq_right h,abs_of_nonneg (sub_nonneg.mpr h)]
    ring

theorem signed_edge (r l x : ℝ) (hx : |x| ≤ 1) :
    min l r ≤ (l+r)/2 - x*(r-l)/2 := by
  rw [min_balance,abs_sub_comm]
  have h1 := mul_le_mul_of_nonneg_right hx (abs_nonneg (r-l))
  have h2 := le_abs_self (x*(r-l))
  rw [abs_mul] at h2
  linarith

theorem cubic_components (u v : ℝ) :
    (u^2-v^2)*u-(2*u*v)*v = u^3-3*u*v^2 ∧
    (u^2-v^2)*v+(2*u*v)*u = v*(3*u^2-v^2) := by
  constructor <;> ring

theorem imaginary_square (u v : ℝ) :
    2*v^2 = (u^2+v^2)-(u^2-v^2) := by ring

theorem imaginary_square_bound (u v d : ℝ) (hd : u^2+v^2 ≤ d^2) :
    (2*u*v)^2 ≤ 4*d^2*v^2 := by
  linarith only [mul_le_mul_of_nonneg_right hd (sq_nonneg v), sq_nonneg (v^2)]

theorem imaginary_cube_bound (u v d : ℝ) (hd : u^2+v^2 ≤ d^2) :
    (v*(3*u^2-v^2))^2 ≤ 9*(d^2)^2*v^2 := by
  have h1 : 0 ≤ 3*d^2-(3*u^2-v^2) := by linarith [sq_nonneg v]
  have h2 : 0 ≤ 3*d^2+(3*u^2-v^2) := by linarith [sq_nonneg v,sq_nonneg u]
  linarith only [mul_nonneg (mul_nonneg h1 h2) (sq_nonneg v)]

theorem mixed_bound (x y d v : ℝ) (hd : d^2 ≤ 1)
    (hx : x^2 ≤ 4*d^2*v^2) (hy : y^2 ≤ 9*(d^2)^2*v^2) :
    (0.29*x+0.71*y)^2 ≤ 9*d^2*v^2 := by
  have h := mul_le_mul_of_nonneg_right hd (show 0 ≤ d^2*v^2 by positivity)
  linarith only [hx,hy,h,sq_nonneg (x-y),sq_nonneg (d*v)]

theorem mixed_division (t d v : ℝ) (hd : 0 < d) (hu : d ≤ 1)
    (h : t^2 ≤ 9*d^2*v^2) :
    t^2/d ≤ 9*v^2 := by
  rw [div_le_iff₀ hd]
  linarith only [h,mul_le_mul_of_nonneg_right hu (show 0 ≤ d*v^2 by positivity)]

theorem determinant_identity (a b c x y : ℝ) :
    4*a*(a*x^2+b*x*y+c*y^2) = (2*a*x+b*y)^2+(4*a*c-b^2)*y^2 := by ring

theorem determinant_test (a b c x y : ℝ) (ha : 0 < a) (hd : b^2 ≤ 4*a*c) :
    0 ≤ a*x^2+b*x*y+c*y^2 := by
  have h : 0 ≤ 4*a*(a*x^2+b*x*y+c*y^2) := by
    rw [determinant_identity]
    exact add_nonneg (sq_nonneg _) (mul_nonneg (sub_nonneg.mpr hd) (sq_nonneg _))
  exact nonneg_of_mul_nonneg_right h (by positivity : 0 < 4*a)

theorem imaginary_product (g h s t : ℝ) :
    (g*s+h*t)^2+(h*s-g*t)^2=(g^2+h^2)*(s^2+t^2) := by ring

theorem hermitian_test (a b c g h s t : ℝ) (ha : 0 < a) (hd : b^2 ≤ 4*a*c) :
    0 ≤ a*(g^2+h^2)+c*(s^2+t^2)+b*(h*s-g*t) := by
  linarith only [determinant_test a b c h s ha hd,determinant_test a b c g (-t) ha hd]

theorem blossom_first (a b t : ℝ) :
    (1-t)*a+t*b =
    ((1-t)^3*(3*a)+3*t*(1-t)^2*(2*a+b)+
      3*t^2*(1-t)*(a+2*b)+t^3*(3*b))/3 := by ring

theorem blossom_second (a b x y t : ℝ) :
    ((1-t)*a+t*b)*((1-t)*x+t*y) =
    (1-t)^3*a*x+t*(1-t)^2*(a*x+a*y+b*x)+
      t^2*(1-t)*(b*y+a*y+b*x)+t^3*b*y := by ring

theorem blossom_third (a b t : ℝ) :
    ((1-t)*a+t*b)^3 =
    (1-t)^3*a^3+3*t*(1-t)^2*(a^2*b)+
      3*t^2*(1-t)*(a*b^2)+t^3*b^3 := by ring

theorem quad_scale (a u v t : ℝ) :
    a+0.29*t*u+0.71*t^2*v =
    (1-t)^2*a+2*t*(1-t)*(a+0.145*u)+t^2*(a+0.29*u+0.71*v) := by ring

theorem convex_subdivision (a b c t : ℝ) :
    (1-t/2)^2*a+2*(t/2)*(1-t/2)*b+(t/2)^2*c =
    (1-t)^2*a+2*t*(1-t)*((a+b)/2)+t^2*((a+2*b+c)/4) := by ring

theorem cubic_subdivision (a b c d t : ℝ) :
    (1-t/2)^3*a+3*(t/2)*(1-t/2)^2*b+3*(t/2)^2*(1-t/2)*c+(t/2)^3*d =
    (1-t)^3*a+3*t*(1-t)^2*((a+b)/2)+3*t^2*(1-t)*((a+2*b+c)/4)+
    t^3*((a+3*b+3*c+d)/8) := by ring

theorem mean_budget (p h b lf sf ls ss t e : ℝ)
    (h1 : lf ≤ 0.69315+2.416*b+e) (h2 : sf ≤ p-b+e)
    (h3 : ls ≤ 2*0.69315+3.416*b+e) (h4 : ss ≤ p)
    (h5 : 0.29*1.0524+0.71*1.0124 ≤ h+t+e)
    (h6 : t ≤ 0.214*lf+0.213*sf+0.063*ls+0.062*ss+e)
    (h7 : b ≤ 1.304) :
    0.111250472 ≤ h+0.275*p+2.49*e := by linarith

theorem path_threshold (p h : ℝ)
    (hp : p ≤ 0.4) (ht : 0.11125 < h+0.275*p) :
    0.00125 < h := by linarith

theorem deletion_bound (a e t : ℝ) (he : 0 ≤ e) (ht : 0 < t)
    (h : t ≤ e) (ha : a ≤ e) :
    a ≤ e^2/t := by
  rw [le_div_iff₀ ht]
  exact (mul_le_mul_of_nonneg_right ha ht.le).trans (by
    rw [sq]
    exact mul_le_mul_of_nonneg_left h he)

theorem choice_of_length (x y c : ℝ) (h : c ≤ 0.29*x+0.71*y) :
    c ≤ x ∨ c ≤ y := by
  by_contra! hbad
  linarith [hbad.1,hbad.2]

theorem remove_bad_sets (s b m : ℝ) (hb : b ≤ s/2)
    (hm : s-b ≤ m) : s/2 ≤ m := by linarith

theorem path_switch (p q r a b c d : ℤ)
    (h1 : p = q+a+b) (h2 : r = p+c+d) :
    r-q = a+c+b+d ∧ q+a+c = p-b+c ∧ q+b+d = p-a+d ∧
    (q+a+c)+(q+b+d) = q+r := by omega

theorem second_pairing (p i k j l : ℤ) :
    let q := p+(j-i)+(l-k)
    q = p+(l-i)+(j-k) ∧ p+(j-i)+(p+(l-k)) = p+q ∧
    p+(l-i)+(p+(j-k)) = p+q := by
  dsimp
  omega

#print axioms min_balance
#print axioms signed_edge
#print axioms cubic_components
#print axioms imaginary_square
#print axioms imaginary_square_bound
#print axioms imaginary_cube_bound
#print axioms mixed_bound
#print axioms mixed_division
#print axioms determinant_identity
#print axioms determinant_test
#print axioms imaginary_product
#print axioms hermitian_test
#print axioms blossom_first
#print axioms blossom_second
#print axioms blossom_third
#print axioms quad_scale
#print axioms convex_subdivision
#print axioms cubic_subdivision
#print axioms mean_budget
#print axioms path_threshold
#print axioms deletion_bound
#print axioms choice_of_length
#print axioms remove_bad_sets
#print axioms path_switch
#print axioms second_pairing
end PrimePathChecks
