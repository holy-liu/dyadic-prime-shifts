import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Finite estimates for three prescribed signs. Numerical cell certificates
and prime distribution arguments are independent of this file. -/
set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace SignedPathChecks

theorem one_orientation (x y a b : ℝ) (hx : |x| ≤ a) (hy : |y| ≤ b) :
    0 ≤ a*b-x*y+x*b-a*y := by
  have h := mul_nonneg (show 0 ≤ a+x by linarith [(abs_le.mp hx).1])
    (show 0 ≤ b-y by linarith [(abs_le.mp hy).2])
  linarith

theorem auxiliary_product (x y s t u v : ℝ) :
    u*((x+s)*(x-s)+(y+t)*(y-t))-v*((y+t)*(x-s)-(x+s)*(y-t)) =
      u*(x^2+y^2-(s^2+t^2))+2*v*(y*s-x*t) := by ring

theorem imaginary_remainder (x y s t f g u v : ℝ) :
    f*(x^2+y^2)+g*(y*s-x*t)-
      (u*(x^2+y^2-(s^2+t^2))+2*v*(y*s-x*t)) =
    (f-u)*(x^2+y^2)+u*(s^2+t^2)+(g-2*v)*(y*s-x*t) := by ring

theorem oriented_cube (u v : ℝ) :
    (u^3-3*u*v^2)-u*(u^2+v^2) = -4*u*v^2 ∧
    (3*u^2*v-v^3)-v*(u^2+v^2) = 2*v*(u^2-v^2) := by
  constructor <;> ring

theorem orbit_square (u v : ℝ) (h : 0 ≤ 1-(u^2+v^2))
    (hp : (u-(u^2-v^2))^2+(v-2*u*v)^2 ≤ (1-(u^2+v^2))^2) :
    (3-2*u)*(u^2+v^2) ≤ 1 ∧ 0 ≤ 1-(u^2+v^2) := by
  exact ⟨by linarith only [hp],h⟩

theorem sign_diagonal_room (u : ℝ) (hl : -1/2 ≤ u) (hu : u ≤ 1) :
    0.073 < (0.0475+0.048*u)*(3-2*u) := by
  linarith only [hl,hu,mul_nonneg (sub_nonneg.mpr hl) (sub_nonneg.mpr hu)]

theorem sign_diagonal (u r : ℝ) (hl : -1/2 ≤ u) (hu : u ≤ 1)
    (hr : (3-2*u)*r ≤ 1) : 0 < 0.0475+0.048*u-0.073*r := by
  have hi : 0 < 3-2*u := by linarith
  apply pos_of_mul_pos_right _ hi.le
  linarith only [hr,sign_diagonal_room u hl hu]

theorem third_components (r c s : ℝ) (hc : c^2+s^2 = 1) :
    (r*c)^3-3*(r*c)*(r*s)^2 = r^3*(4*c^3-3*c) ∧
    3*(r*c)^2*(r*s)-(r*s)^3 = r^3*s*(4*c^2-1) := by
  constructor
  · linarith only [congrArg (fun x : ℝ => r^3*c*x) hc]
  · linarith only [congrArg (fun x : ℝ => r^3*s*x) hc]

theorem uniform_scale (a b c s : ℝ) :
    a+b*s+c*s^2=(1-s)^2*a+2*s*(1-s)*(a+b/2)+s^2*(a+b+c) := by ring

theorem boundary_scale (a b c d t : ℝ) :
    a+b*t+c*t^2+d*t^3=(1-t)^3*a+3*t*(1-t)^2*(a+b/3)+
      3*t^2*(1-t)*(a+2*b/3+c/3)+t^3*(a+b+c+d) := by ring

theorem small_middle (x y : ℝ) (hx : 0.4 ≤ x) (hy : y ≤ 1) :
    0.008*x^2 ≤ 0.095*x^2 - 0.104*x*y/3 := by
  have hxy : y ≤ 2.5*x := by linarith
  linarith only [mul_le_mul_of_nonneg_left hxy (show 0 ≤ x by linarith), sq_nonneg x]

theorem large_middle (x y : ℝ) :
    0.57*x*y ≤ (x^2+y^2/3)/2 := by
  linarith only [sq_nonneg (x-0.57*y),sq_nonneg y]

theorem middle_budgets :
    (0.008:ℝ) * 0.015 > 0.008^2 ∧
    (0.038:ℝ) * 0.011 > 0.016^2 ∧
    (0.062:ℝ) * 0.0235 > 0.024^2 ∧
    (0.19:ℝ)*0.57-2*0.104/3 > 0.038 ∧
    (0.0475:ℝ)*0.57-0.016 > 0.011 := by norm_num

theorem matrix_floor (x y a b c : ℝ)
    (hx : 0 ≤ x) (ha : x ≤ a) (hy : 0 ≤ y) (hc : y ≤ c)
    (hp : b^2 < x*y) : b^2 < a*c := by
  exact lt_of_lt_of_le hp (mul_le_mul ha hc hy (hx.trans ha))

theorem ternary_floor (x y z s : ℝ) (hs : 0 ≤ s) (hu : s ≤ 1)
    (hx : 0 < x) (hy : 0 < y) (hz : 0 < z) :
    0 < (1-s)^2*x+2*s*(1-s)*y+s^2*z := by
  have hab : 0 ≤ 2*s*(1-s)*y := by
    have := sub_nonneg.mpr hu
    positivity
  rcases lt_or_eq_of_le hs with h | h
  · have h1 : 0 < s^2*z := by positivity
    linarith only [h1,hab,mul_nonneg (sq_nonneg (1-s)) hx.le]
  · subst s
    simpa using hx

theorem direction_norm (a b : ℝ) :
    (2*a*b)^2+(a^2-b^2)^2 = (a^2+b^2)^2 := by ring

theorem trig_lower_pivot (c : ℝ) (hc : -1 ≤ c) :
    -1 ≤ 4*c^3-3*c := by
  linarith only [mul_nonneg (show 0 ≤ 1+c by linarith) (sq_nonneg (2*c-1))]

theorem trig_upper_pivot (c : ℝ) (hc : c ≤ 1) :
    4*c^3-3*c ≤ 1 := by
  linarith only [mul_nonneg (sub_nonneg.mpr hc) (sq_nonneg (2*c+1))]

theorem two_density_budgets (a b : ℝ) (hb : b ≤ 0.1665)
    (h : b-a ≤ 0.00001) :
    2*b+(0.6665-a+0.00002) ≤ 0.83303 ∧
    (6*b+2*0.0001*(0.6665-a+0.00002))*(1+0.0001) < 1 := by
  constructor <;> linarith

theorem entropy_budget :
    (0.665:ℝ)/4 < 0.1665 ∧ (2.40001:ℝ)*0.83303 < 2 ∧
    (0.665:ℝ)/2 < 0.4 := by norm_num

theorem sharpened_fourth (b x y : ℝ) (hb : b < 1.304) (hd : 0.1915 ≤ x)
    (h : x+y ≤ b) : y < 1.113 := by linarith

theorem triple_budget (p h b f s u g t e : ℝ)
    (hb : b ≤ 1.304) (hf : f ≤ 0.69315+2.416*b+e)
    (hs : s ≤ 2*0.69315+3.416*b+e) (hu : u ≤ p-b+e)
    (hg : 1.0124 ≤ g) (ht : t ≤ 1.113)
    (hh : (1-0.073)*g-0.048*t ≤ h+0.19*f+0.104*u+0.0475*s+e) :
    0.01296385 ≤ h+0.104*p+1.3415*e := by linarith

theorem mixed_budget (p h b f s u v g t e : ℝ)
    (hb : b ≤ 1.304) (hf : f ≤ 0.69315+2.416*b+e)
    (hs : s ≤ 2*0.69315+3.416*b+e) (hu : p-b-e ≤ u) (hv : -p ≤ v)
    (hg : 1.0124 ≤ g) (ht : t ≤ 1.113)
    (hh : g-0.075*t ≤ h+0.11*f-0.106*u+0.032*s-0.030*v+e) :
    0.180999012 ≤ h-0.076*p+1.248*e := by linarith

theorem three_positive (p h : ℝ)
    (hp : p ≤ 0.12) (hh : 0.01296 < h+0.104*p) :
    0.00048 < h := by linarith

theorem mixed_positive (p h : ℝ)
    (hp : 0 ≤ p) (hh : 0.18099 < h-0.076*p) :
    0.18099 < h := by linarith

theorem mixed_switch (a b c i j k p q : ℤ)
    (h : q-p = (a-i)+(b-j)-(c-k)) :
    q-p = (b-i)+(a-j)-(c-k) ∧
    q = p+(a-i)+(b-c)+(k-j) ∧
    q = p+(b-j)+(a-c)+(k-i) := by omega

#print axioms one_orientation
#print axioms auxiliary_product
#print axioms imaginary_remainder
#print axioms oriented_cube
#print axioms orbit_square
#print axioms sign_diagonal_room
#print axioms sign_diagonal
#print axioms third_components
#print axioms uniform_scale
#print axioms boundary_scale
#print axioms small_middle
#print axioms large_middle
#print axioms middle_budgets
#print axioms matrix_floor
#print axioms ternary_floor
#print axioms direction_norm
#print axioms trig_lower_pivot
#print axioms trig_upper_pivot
#print axioms two_density_budgets
#print axioms entropy_budget
#print axioms sharpened_fourth
#print axioms triple_budget
#print axioms mixed_budget
#print axioms three_positive
#print axioms mixed_positive
#print axioms mixed_switch
end SignedPathChecks
