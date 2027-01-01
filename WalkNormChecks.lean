import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Finite estimates for sampling a vector of walks at a single prime.
The analytic estimates and the integer polynomial check are separate. -/
set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace WalkNormChecks

open Finset

theorem prime_projection {ι : Type*} (s : Finset ι) (a b : ι → ℝ) :
    (∑ i ∈ s, a i*b i)^2 ≤
       (∑ i ∈ s, a i^2)*(∑ i ∈ s, b i^2) :=
  sum_mul_sq_le_sq_mul_sq s a b

theorem composite_part (a b t : ℝ) :
    (a-t*b)^2 = a^2-2*t*(a*b)+t^2*b^2 := by ring

theorem covariance_subtraction {θ e f g x : ℝ} (hθ : 0<θ)
    (he : 0<e) (h : (θ*e*x)^2≤θ*(1-θ)*(e*g-e^2*f)) :
    θ*e*x^2≤(1-θ)*(g-e*f) := by
  apply le_of_mul_le_mul_left _ (mul_pos hθ he)
  linarith only [h]

theorem remove_theta {t θ d a : ℝ} (hh : t≤θ) (hd : 0≤d) (ha : 0≤a)
    (h : θ*a≤(1-θ)*d) : t*a≤(1-t)*d := by
  exact le_trans (mul_le_mul_of_nonneg_right hh ha) (le_trans h
    (mul_le_mul_of_nonneg_right (by linarith) hd))

theorem coefficients :
    (8.001:ℝ)*0.12499>1 ∧ (8.001:ℝ)*(1-0.45434)<4.37 ∧
      (8.001:ℝ)>4.37 := by norm_num

theorem numerical_variance {f g x : ℝ} (hg : 0≤g)
    (h : 0.45434*0.12499*x^2≤(1-0.45434)*(g-0.12499*f)) :
    f-x^2≤8.001*(g-x^2/4.37) := by
  rw [show (4.37:ℝ)=437/100 by norm_num]
  field_simp
  linarith [sq_nonneg x]

theorem shift_mean (e m a s C : ℝ) (hs : s≠0) :
    C*(e-2*a*m+s*a^2) -
       (C*(e-m^2/s)+(m-s*a)^2) = (C/s-1)*(m-s*a)^2 := by
  field_simp
  ring

theorem shifted_cost {x e m a s C : ℝ} (hs : 0<s) (hc : s≤C)
    (hx : x≤C*(e-m^2/s)) :
    x+(m-s*a)^2≤C*(e-2*a*m+s*a^2) := by
  have ht := mul_nonneg (sub_nonneg.mpr ((one_le_div hs).mpr hc)) (sq_nonneg (m-s*a))
  linarith only [hx,ht,shift_mean e m a s C hs.ne']

theorem raw_cost {x e m s C : ℝ} (hs : 0<s) (hc : s≤C)
    (hx : x≤C*(e-m^2/s)) : x+m^2≤C*e := by
  simpa using shifted_cost (a:=0) hs hc hx

theorem mixed_square (x y : ℝ) :
    -x*y ≤ 3*x^2+y^2/12 := by linarith only [sq_nonneg (y+6*x)]

theorem form_bound {q r w : ℝ} (h : 0≤r+12*w+36*q) :
    -w≤3*q+r/12 := by linarith

theorem finite_form {ι : Type*} (s : Finset ι) (x y : ι → ℝ) :
    -(∑ i ∈ s, x i*y i)≤3*(∑ i ∈ s, x i^2)+(∑ i ∈ s, y i^2)/12 := by
  rw [← sum_neg_distrib, mul_sum, div_eq_mul_inv, sum_mul, ← sum_add_distrib]
  exact sum_le_sum fun i _ => by simpa only [div_eq_mul_inv, neg_mul] using mixed_square (x i) (y i)

theorem pointwise {x b m w q r : ℝ} (hw : x=b+m+w)
    (h : 0≤r+12*w+36*q) (hq : 3*q-m≤0.387) :
    -x≤-b+0.387+r/12 := by linarith [form_bound h]

theorem average_certificate {u b h r : ℝ} (hu : u≤-b+0.387+r/12)
    (hr : r≤8.001*h) (hh : (8.001/12)*h-b≤0.548) :
    u≤0.935 := by linarith

theorem cap {x t : ℝ} (h : 0≤t) (h1 : x≤1) :
    x≤t+(if t≤x then (1:ℝ) else 0) := by
  split <;> linarith

theorem comparison_sum {ι : Type*} (s : Finset ι) (w v : ι → ℝ)
    (hw : ∀ i ∈ s, 0≤w i) (h : ∀ i ∈ s, v i≤0.548) :
    (∑ i ∈ s, w i*v i)≤(∑ i ∈ s, w i)*0.548 := by
  rw [sum_mul]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hw i hi)

theorem disjoint_comparison {a b t : ℝ} (h1 : a≤b) (h2 : b≤0.02*t)
    (ht : 0<t) : a<t/16 := by linarith

theorem changing_bits {a b t : ℝ} (h1 : 2*a≤b)
    (h2 : b≤4*(1-t)) (ht : 0.99≤t) : a≤0.02 := by linarith

theorem radius_cost {x : ℝ} (hx : 0.638≤x) (k : ℝ) (hk : 0<k) :
    1/k≤x/(0.638*k) := by
  apply (div_le_div_iff₀ hk (by positivity)).mpr
  linarith [mul_le_mul_of_nonneg_right hx hk.le]

theorem series_term (r : ℝ) (n : ℕ) :
    r^n*((n:ℝ)+1-n*r)-r^(n+1)*(n+2-((n:ℝ)+1)*r) =
       ((n:ℝ)+1)*r^n*(1-r)^2 := by
  rw [pow_succ]
  ring

theorem tail_cost :
    let r : ℝ := 0.638^2
    8.001*4.37*r^11*(12-11*r)/(1-r)^2<0.0381 := by
  norm_num

theorem bad_tail {q : ℝ} (h : q*0.99^2≤0.0381) :
    q<0.039 := by linarith

theorem simultaneous {a b g : ℝ} (h1 : 1-0.935≤a+0.01)
    (h2 : b≤0.039) (h3 : a-b≤g) : 0.015<g := by linarith

theorem marked_proportion {x y : ℝ} (hx : 0.015<x) (hy : y≤0.005) :
    0.01<x-y := by linarith

theorem normalized_mark {x y : ℝ} (hx : 0.01≤x)
    (hy : |x-y|≤0.005) : 0.005≤y := by linarith [(abs_le.mp hy).2]

theorem mixed_degree (k l j : ℕ) (h : k+2*l≤20) (g : j≤l) :
    k+2*j≤20 := by omega

theorem positive_average {ι : Type*} (s : Finset ι) (w v : ι → ℝ)
    (hw : ∀ i ∈ s, 0≤w i) (h : ∀ i ∈ s, 0<v i)
    (hi : ∃ i ∈ s, 0<w i) :
    0 < ∑ i ∈ s, w i*v i := by
  obtain ⟨i,his,hw'⟩ := hi
  exact sum_pos' (fun j hj => mul_nonneg (hw j hj) (h j hj).le)
    ⟨i,his,mul_pos hw' (h i his)⟩

#print axioms prime_projection
#print axioms composite_part
#print axioms covariance_subtraction
#print axioms remove_theta
#print axioms coefficients
#print axioms numerical_variance
#print axioms shift_mean
#print axioms shifted_cost
#print axioms raw_cost
#print axioms mixed_square
#print axioms form_bound
#print axioms finite_form
#print axioms pointwise
#print axioms average_certificate
#print axioms cap
#print axioms comparison_sum
#print axioms disjoint_comparison
#print axioms changing_bits
#print axioms radius_cost
#print axioms series_term
#print axioms tail_cost
#print axioms bad_tail
#print axioms simultaneous
#print axioms marked_proportion
#print axioms normalized_mark
#print axioms mixed_degree
#print axioms positive_average
end WalkNormChecks
