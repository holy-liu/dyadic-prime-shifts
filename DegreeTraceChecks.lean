import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Some finite steps in the sieve transfer, two middle positions and
the density estimate for rough starts. The growing traces and analytic
sieve estimates are not formalized here. -/
set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace DegreeTraceChecks

open Finset

theorem two_positions (p a b : ℤ) :
    let y := p+a
    let q := p+a+b
    y-a=p ∧ y+b=q ∧ y-a+b=p+b ∧ y+(p+b)=p+q := by
  dsimp
  constructor
  · ring
  exact ⟨by ring, by ring, by ring⟩

theorem actual_degree {n p u d : ℝ} (hn : 0<n) (hp : 0<p)
    (hd : d=max 1 (u/(n*p))) : 1≤d ∧ u≤d*(n*p) := by
  constructor
  · rw [hd]
    exact le_max_left _ _
  · apply (div_le_iff₀ (mul_pos hn hp)).mp
    rw [hd]
    exact le_max_right _ _

theorem pay_for_child {n p u d : ℝ} (hp : 0<p) (hd : 1≤d)
    (hu : u≤d*(n*p)) : u/(d*p)≤n := by
  apply (div_le_iff₀ (mul_pos (show 0<d by linarith) hp)).mpr
  linarith

theorem tree_loss (l e k : ℤ) :
    (1+k)*(l-1)-e-k*l=-(e+1-l)-k := by ring

theorem shape_choices (s e l : ℤ) :
    2*s-(l-1)=(2*s-e)+(e+1-l) := by ring

theorem root_scaling (s l e : ℤ) :
    (l-1)+(e+1-l)-2*s=e-2*s := by ring

theorem cost_repeated {p q : ℝ} (hp : 0<p) (hpq : p≤q) (a b : ℕ) :
    p^a * p^b ≤ p^a * q^b := by
  exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hp.le hpq b) (pow_nonneg hp.le a)

theorem singleton (a b c : ℝ) :
    (a-b)*c = a*c-b*c ∧ a*c-a*c=0 := by
  constructor <;> ring

theorem four_repetitions {l e : ℤ} (h : (l=3 ∧ e=2) ∨ (l=2 ∧ e=1)) :
    -4*(4-l)+(4-e)<0 := by
  rcases h with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> norm_num

theorem weight_once {f w v : ℝ} (hw : 0<w) (hf : 0≤f) (hu : f≤v*w) :
    f^2/w≤v*f := by
  apply (div_le_iff₀ hw).mpr
  linarith only [mul_le_mul_of_nonneg_right hu hf]

theorem normalized_pair {a b c d u v : ℝ} (ha : 0≤a) (hb : 0≤b)
    (hu : a≤u*c) (hv : b≤v*d) : a*b≤u*v*(c*d) := by
  have ht := mul_le_mul hu hv hb (le_trans ha hu)
  linarith only [ht]

theorem degree_tail {a b : ℝ} : 2*a*b≤a^2+b^2 := by
  linarith only [sq_nonneg (a-b)]

theorem repeated_powers {x t : ℝ} (ht : 0<t) (h : t≤x) :
    t^2*x^2≤x^4 := by
  have he : 0≤x := le_trans ht.le h
  linarith only [mul_le_mul_of_nonneg_right
    (mul_le_mul h h ht.le he) (sq_nonneg x)]

theorem shared_count {c d : ℤ}
    (h : (c=1 ∧ d≤0) ∨ (c=2 ∧ d≤1) ∨ (c=3 ∧ d≤1) ∨ (c=4 ∧ d≤3)) :
    d-c≤-1 := by
  rcases h with ⟨h,g⟩|⟨h,g⟩|⟨h,g⟩|⟨h,g⟩ <;> linarith

theorem matching_bound {d b t r h : ℝ} (ht : 0<t) (hd : t≤d) (hb : 0≤b)
    (hh : 1≤h) (hr : d^2 ≤ r*(4*(2*h-1)*b)) :
    t^2≤r*(4*(2*h-1)*b) := by
  have := mul_nonneg (show 0≤2*h-1 by linarith) hb
  nlinarith

theorem square_gap (f w g δ : ℝ) :
    (1-2*δ)*f+δ^2*w-(2*(f-δ*w)*g-w*g^2)
       = f*(g+δ-1)^2+(w-f)*(g+δ)^2 := by ring

theorem rough_square {f w : ℝ} (g δ : ℝ) (hf : 0≤f) (hw : f≤w) :
    2*(f-δ*w)*g-w*g^2 ≤ (1-2*δ)*f+δ^2*w := by
  apply sub_nonneg.mp
  rw [square_gap]
  exact add_nonneg (mul_nonneg hf (sq_nonneg _))
    (mul_nonneg (sub_nonneg.mpr hw) (sq_nonneg _))

theorem spectral_square {s κ u d f v g : ℝ}
    (hs : s^2=1+κ*u) (hg : s*g=s*(1-s)*f+d*v) :
    s^2*(2*f*g-g^2) = s^2*(-κ*u*f^2+2*d*f*v)-d^2*v^2 := by
  linarith only [congrArg (fun a : ℝ => a^2) hg,
    congrArg (fun a : ℝ => 2*s*f*a) hg,
    congrArg (fun a : ℝ => s^2*f^2*a) hs]

theorem rational_factor (a u κ : ℝ) :
    a^2*(1+κ*u)-u^2*(1-κ*a) = (a+u)*(a-u+κ*a*u) := by ring

theorem worst_real {u κ : ℝ} (hu : -0.3672≤u) (hv : u≤1)
    (hk : 1.99≤κ) (hl : κ≤2) :
    u^2/(1+κ*u) ≤ 0.3672^2/(1-κ*0.3672) := by
  have hp : 0≤κ := by linarith
  have ha : 0<1+κ*u := by nlinarith [mul_le_mul_of_nonneg_left hu hp]
  have hb : 0<1-κ*0.3672 := by linarith
  apply (div_le_div_iff₀ ha hb).mpr
  apply sub_nonneg.mp
  rw [rational_factor]
  have ht : 0≤1-κ*0.3672 := hb.le
  exact mul_nonneg (by linarith) (by linarith [mul_le_mul_of_nonneg_left hv ht])

theorem optimize {M δ C : ℝ}
    (h : ∀ d : ℝ, -2*(M-δ^2)+2*d*(C-δ)-2.219*d^2≤δ-δ^2) :
    (δ-C)^2 ≤ 2.219*(δ-3*δ^2+2*M) := by
  have he := h ((C-δ)*(1000/2219))
  linarith only [he]

theorem dense_gap :
    (0.29:ℝ)^2-2.219*(0.29-3*0.29^2)=0.0004437 ∧
    (2.219:ℝ)/(1+3*2.219)<0.28981 := by norm_num

theorem density {δ : ℝ} (hd : 0≤δ) (h : δ^2≤2.219*(δ-3*δ^2)) :
    δ<0.28981 := by
  by_contra! he
  nlinarith [mul_le_mul_of_nonneg_left he hd]

#print axioms two_positions
#print axioms actual_degree
#print axioms pay_for_child
#print axioms tree_loss
#print axioms shape_choices
#print axioms root_scaling
#print axioms cost_repeated
#print axioms singleton
#print axioms four_repetitions
#print axioms weight_once
#print axioms normalized_pair
#print axioms degree_tail
#print axioms repeated_powers
#print axioms shared_count
#print axioms matching_bound
#print axioms square_gap
#print axioms rough_square
#print axioms spectral_square
#print axioms rational_factor
#print axioms worst_real
#print axioms optimize
#print axioms dense_gap
#print axioms density
end DegreeTraceChecks
