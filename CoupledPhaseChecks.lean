import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Finite parts of the two-record and synchronized phase estimates.
The entropy chain rule, interval certificate and prime estimates are separate. -/
set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace CoupledPhaseChecks

open Finset

theorem projection_square (u v r A B : ℝ) :
    (r-2*A*u-2*B*v)^2 =
      r^2-4*A*(r*u)-4*B*(r*v)+4*A^2*u^2+4*B^2*v^2+8*A*B*(u*v) := by ring

theorem projection {ι : Type*} (s : Finset ι) (w r a d : ι → ℝ)
    (t x y A B : ℝ) (hw : ∀ i ∈ s, 0 ≤ w i)
    (ha : ∑ i ∈ s, w i*(a i)^2 = (1+t)/2)
    (hd : ∑ i ∈ s, w i*(d i)^2 = (1-t)/2)
    (had : ∑ i ∈ s, w i*(a i*d i) = 0)
    (hx : ∑ i ∈ s, w i*(r i*a i) = x)
    (hy : ∑ i ∈ s, w i*(r i*d i) = y) :
    4*(A*x+B*y)-2*A^2*(1+t)-2*B^2*(1-t) ≤ ∑ i ∈ s, w i*(r i)^2 := by
  have h : 0 ≤ ∑ i ∈ s, (w i*(r i)^2-4*A*(w i*(r i*a i))-4*B*(w i*(r i*d i))+
      4*A^2*(w i*(a i)^2)+4*B^2*(w i*(d i)^2)+8*A*B*(w i*(a i*d i))) := by
    apply sum_nonneg
    intro i hi
    linarith only [mul_nonneg (hw i hi) (sq_nonneg (r i-2*A*a i-2*B*d i))]
  simp only [sum_add_distrib, sum_sub_distrib, ← mul_sum, ha, hd, had, hx, hy] at h
  linarith

theorem linear_cost {x w m f z p c : ℝ} (hw : w ≤ x) (hp : 0 ≤ p)
    (hc : 0 ≤ c) (hf : f ≤ z+p*(m^2-x)) :
    c*f ≤ c*(z+p*(m^2-w)) := by
  apply mul_le_mul_of_nonneg_left _ hc
  exact le_trans hf (by linarith [mul_le_mul_of_nonneg_left hw hp])

theorem two_updates {A D U V W : ℝ} (hi : D+U ≤ V) (ho : A+V ≤ W) :
    A+D+U ≤ W := by linarith

theorem midpoint_lift {a b u v d t : ℝ} (hu : d ≤ u) (hv : d ≤ v)
    (ht : t-(a+b)/2 ≤ d) : t ≤ (a+u+b+v)/2 := by linarith

theorem cycle_bound {ι : Type*} (s : Finset ι) (g c e u v : ι → ℝ)
    (M : ℝ) (h : ∀ i ∈ s, g i+c i+e i+v i-u i ≤ M)
    (hr : ∑ i ∈ s, v i = ∑ i ∈ s, u i) :
    (∑ i ∈ s, g i)+(∑ i ∈ s, c i)+(∑ i ∈ s, e i) ≤ s.card*M := by
  have ht := sum_le_sum h
  simp only [sum_add_distrib, sum_sub_distrib, sum_const, nsmul_eq_mul, hr] at ht
  linarith

theorem half_angle_error :
    (1.004 : ℝ)*(22/7)^2/(8*240^2) < 0.000022 ∧
    (1:ℝ)+(0.08)^2 ≤ 1.004^2 := by norm_num

theorem mean_angle (x y : ℝ) :
    (y-0.08*x)^2+(x+0.08*y)^2=(1+0.08^2)*(x^2+y^2) := by ring

theorem charge0 {H g : ℝ} (h : g+0.223*H ≤ 0.5455) (hg : 0.3672 ≤ g) :
    H < 0.8 := by linarith

theorem charge1 {H g : ℝ} (h : g+0.260*H ≤ 0.6342) (hg : 0.442 ≤ g) :
    H < 0.8 := by linarith

theorem charge_radius {H m : ℝ} (h : H ≤ 2-2*0.941*m) (hm : 0.638 ≤ m) :
    H < 0.8 := by linarith

theorem word_record {a b s : ℝ} (ha : 4*s ≤ a) (hb : 4*s ≤ b) :
    4*s ≤ (a+b)/2 := by linarith

theorem weighted_charge {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (p : ι → ℝ) (q : κ → ℝ) (g C : ι → κ → ℝ) (x : ι → ℝ) (y : κ → ℝ)
    (h₁ : ∀ i ∈ s, 0 ≤ p i) (h₂ : ∀ j ∈ t, 0 ≤ q j)
    (h₃ : ∑ i ∈ s, p i = 1) (h₄ : ∑ j ∈ t, q j = 1)
    (l u : ℝ) (hl : 0 ≤ l)
    (h : ∀ i ∈ s, ∀ j ∈ t, g i j + l*(x i+y j) ≤ C i j)
    (hr : 4*u ≤ (∑ i ∈ s, p i*x i)+(∑ j ∈ t, q j*y j)) :
    (∑ i ∈ s, p i*(∑ j ∈ t, q j*g i j)) ≤
      (∑ i ∈ s, p i*(∑ j ∈ t, q j*C i j))-4*u*l := by
  have hinner (i : ι) (hi : i ∈ s) :
      (∑ j ∈ t, q j*g i j)+l*x i+l*(∑ j ∈ t, q j*y j) ≤
        ∑ j ∈ t, q j*C i j := by
    have hh : (∑ j ∈ t, (q j*g i j + q j*(l*x i) + l*(q j*y j))) ≤
        ∑ j ∈ t, q j*C i j := by
      apply sum_le_sum
      intro j hj
      linarith only [mul_le_mul_of_nonneg_left (h i hi j hj) (h₂ j hj)]
    rw [sum_add_distrib, sum_add_distrib, ← sum_mul, ← mul_sum, h₄, one_mul] at hh
    exact hh
  have ho : (∑ i ∈ s, (p i*(∑ j ∈ t, q j*g i j)+l*(p i*x i)+
      p i*(l*(∑ j ∈ t, q j*y j)))) ≤ ∑ i ∈ s, p i*(∑ j ∈ t, q j*C i j) := by
    apply sum_le_sum
    intro i hi
    linarith only [mul_le_mul_of_nonneg_left (hinner i hi) (h₁ i hi)]
  rw [sum_add_distrib, sum_add_distrib, ← mul_sum, ← sum_mul, h₃, one_mul] at ho
  linarith only [ho,mul_le_mul_of_nonneg_left hr hl]

theorem vertex_average {ι : Type*} (s : Finset ι) (p : ι → ℝ)
    (K : ι → ι → ℝ) (M : ℝ) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hs : ∑ i ∈ s, p i = 1)
    (h : ∀ i ∈ s, ∀ j ∈ s, (K i j+K j i)/2 ≤ M) :
    (∑ i ∈ s, ∑ j ∈ s, p i*p j*K i j) ≤ M := by
  have hsum : (∑ i ∈ s, ∑ j ∈ s, (p i*p j*K i j+p j*p i*K j i))
      ≤ ∑ i ∈ s, ∑ j ∈ s, p i*(p j*(2*M)) := by
    apply sum_le_sum
    intro i hi
    apply sum_le_sum
    intro j hj
    linarith only [mul_le_mul_of_nonneg_left (h i hi j hj) (mul_nonneg (hp i hi) (hp j hj))]
  have hswap : (∑ i ∈ s, ∑ j ∈ s, p j*p i*K j i) =
      ∑ i ∈ s, ∑ j ∈ s, p i*p j*K i j := by rw [sum_comm]
  simp only [sum_add_distrib, hswap, ← mul_sum, ← sum_mul, hs, one_mul] at hsum
  linarith

theorem record_margin0 :
    (1416847909:ℝ)/3906250000 < 0.3628 ∧ (0.3628:ℝ)<0.3672 := by norm_num

theorem record_margin1 :
    (86094797:ℝ)/195312500 < 0.4409 ∧ (0.4409:ℝ)<0.442 := by norm_num

theorem middle_real {x y a d : ℝ} (ha : 0 ≤ a) (hd : 0 ≤ d) :
    0 ≤ a*x*(d*x)+a*y*(d*y) := by
  linarith [mul_nonneg (mul_nonneg ha hd) (sq_nonneg x),
    mul_nonneg (mul_nonneg ha hd) (sq_nonneg y)]

theorem middle_imaginary (x y a d : ℝ) :
    a*y*(d*x)-a*x*(d*y) = 0 := by ring

theorem block_exponents :
    (0.941:ℝ)*0.35>0.32 ∧ (0.32:ℝ)/2>0.15 ∧ (0.99:ℝ)*0.15>0.14 := by norm_num

theorem double_displacement (a b c d n : ℤ) :
    n+(b-a)+(d-c)=n+(d-a)+(b-c) := by ring

theorem signed_pair (x y : ℝ) :
    x^2-y^2=(x+y)*(x-y) ∧ x^2+y^2-(x^2-y^2)=2*y^2 := by
  constructor <;> ring

#print axioms projection_square
#print axioms projection
#print axioms linear_cost
#print axioms two_updates
#print axioms midpoint_lift
#print axioms cycle_bound
#print axioms half_angle_error
#print axioms mean_angle
#print axioms charge0
#print axioms charge1
#print axioms charge_radius
#print axioms word_record
#print axioms weighted_charge
#print axioms vertex_average
#print axioms record_margin0
#print axioms record_margin1
#print axioms middle_real
#print axioms middle_imaginary
#print axioms block_exponents
#print axioms double_displacement
#print axioms signed_pair
end CoupledPhaseChecks
