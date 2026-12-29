import Mathlib.Basic.Real.Basic
import Mathlib.Data.List.Forall2
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-!
Finite implications for the two-profile divisor sum, including an arbitrary
list of cell widths. The estimates for primes in progressions, the integer
tables and the limit passages are separate from this file.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace WindowChecks

def PrefixBound : ℝ → List ℝ → Prop
  | k, [] => 0 ≤ k
  | k, z :: zs => 0 ≤ z ∧ 2*z ≤ k ∧ PrefixBound (k-z) zs

def Packs : ℝ → ℝ → List ℝ → Prop
  | a, c, [] => 0 ≤ a ∧ 0 ≤ c
  | a, c, z :: zs => (z ≤ a ∧ Packs (a-z) c zs) ∨
                     (z ≤ c ∧ Packs a (c-z) zs)

theorem two_group_packing (xs : List ℝ) (a c : ℝ)
    (ha : 0 ≤ a) (hc : 0 ≤ c) (hp : PrefixBound (a+c) xs) :
    Packs a c xs := by
  induction xs generalizing a c with
  | nil => exact ⟨ha,hc⟩
  | cons z zs ih =>
    rw [PrefixBound] at hp
    obtain ⟨_, hz, rest⟩ := hp
    rw [Packs]
    rcases le_or_gt z a with h | h
    · left
      refine ⟨h, ih (a-z) c (by linarith) hc ?_⟩
      rwa [show a-z+c = a+c-z by ring]
    · right
      have he : z ≤ c := by linarith
      refine ⟨he, ih a (c-z) ha (by linarith) ?_⟩
      rwa [show a+(c-z) = a+c-z by ring]

theorem smaller_cells (xs ys : List ℝ) (k l : ℝ)
    (h : List.Forall₂ (fun x y : ℝ => 0 ≤ x ∧ x ≤ y) xs ys)
    (hk : k ≤ l) (hp : PrefixBound k ys) : PrefixBound l xs := by
  induction h generalizing k l with
  | nil =>
    rw [PrefixBound] at hp ⊢
    exact le_trans hp hk
  | @cons x y xs ys hxy _ ih =>
    rw [PrefixBound] at hp ⊢
    exact ⟨hxy.1, by linarith [hp.2.1,hxy.2],
      ih (k-y) (l-x) (by linarith [hxy.2]) hp.2.2⟩

theorem first_group (z p : ℝ) (hp : p < 0.109)
    (hs : z ≤ p) (hl : 0.109 ≤ p+z) :
    0.109 ≤ p+z ∧ p+z ≤ 0.218 := by constructor <;> linarith

theorem outside_capacities (k b d : ℝ)
    (hk : 0.336 ≤ k-b) (hd : 0.000001 ≤ d) (hu : d ≤ 1/3+0.000001) :
    0 ≤ d-0.000001 ∧ 0 ≤ k-b-d+0.000001 ∧
      (d-0.000001)+(k-b-d+0.000001)=k-b := by
  refine ⟨by linarith, by linarith, ?_⟩
  ring

theorem convolution_lengths (d a b c k y : ℝ)
    (ha : a ≤ d-0.000001) (hc : c ≤ k-b-d+0.000001)
    (h₁ : 2*k-b ≤ 0.999) (h₂ : y*(7/32)+2*k+3*b ≤ 1.999)
    (h₃ : (39/16)*k+(17/8)*b ≤ 1.999) :
    a < d-0.00000025 ∧ 2*d+b+2*c < 1-8*0.00000025 ∧
    y*(7/32)+d+a+5*b+2*c < 2-15*0.00000025 ∧
    (7/16)*(d+c-b)+d+a+5*b+2*c < 2-15*0.00000025 := by
  refine ⟨?_,?_,?_,?_⟩ <;> linarith

theorem window_support (s lo hi l r t g : ℝ)
    (hl : lo ≤ s) (hu : s ≤ hi) (ha : 1/2-lo ≤ l) (hb : r ≤ g-hi)
    (hx : l < t) (hy : t ≤ r) : 1/2 < s+t ∧ s+t ≤ g := by
  constructor <;> linarith

theorem upper_two_cells (x y : ℝ) (hx : x ≤ 0.243)
    (hy : x+2*y ≤ 0.604) : x+y ≤ 0.4235 := by linarith

theorem third_cell (x y z : ℝ) (h : x+y+2*z ≤ 0.604)
    (hx : y ≤ x) (hy : z ≤ y) : z ≤ 0.151 := by linarith

theorem short_product (p z r : ℝ) (hp : p < 0.061) (hz : z < 0.061)
    (ha : 0.061 ≤ p+z) (hr : p+z-0.001 < r) (hu : r ≤ p+z) :
    0.060 < r ∧ r ≤ 0.151 := by constructor <;> linarith

theorem completion_exponent (u d c g : ℝ) :
    2*(-1+0.0003+g+u+d+c)+c/2-d =
    -2+0.0006+(g+u+d)+(5/2)*(g+c)+u-(3/2)*g := by ring

theorem completion_slack (a b u g : ℝ) (hg : 0 ≤ g)
    (h : (a ≤ 0.536 ∧ b ≤ 0.536 ∧ u ≤ 0.123) ∨
      (a ≤ 0.528 ∧ b ≤ 0.528 ∧ u ≤ 0.151)) :
    -2+0.0006+a+(5/2)*b+u-(3/2)*g ≤ -0.0004 := by
  rcases h with ⟨ha,hb,hu⟩ | ⟨ha,hb,hu⟩ <;> linarith

theorem completion_diagonal (h u : ℝ)
    (p : (h ≤ 0.0723 ∧ 0.073 ≤ u) ∨ (h ≤ 0.0563 ∧ 0.060 ≤ u)
      ∨ (h-u ≤ -1+0.0003+0.4575+0.528)) :
    h-u ≤ -0.0007 := by
  rcases p with ⟨hp,hq⟩ | ⟨hp,hq⟩ | hp <;> linarith

theorem completion_periods (h c : ℝ) (hh : h ≤ 0.0723) (hc : 0.9998-0.536 ≤ c) :
    2*h-c/2 < -0.08 := by linarith

theorem correction_support (c d e a b t : ℝ)
    (hd : c+d+a+t ≤ 0.536) (he : c+e+b+t ≤ 0.536)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (ht : 0 ≤ t) (hl : 1 ≤ c+d+e+t)
    (hs : 1 < c+d+e+t ∨ c+d+a+t < 0.536) :
    0.464 ≤ d ∧ 0.464 ≤ e ∧ c+a+b < 0.072 := by
  refine ⟨by linarith,by linarith,?_⟩
  rcases hs with h | h <;> linarith

theorem share_identity (m b : ℝ) (hb : 0 < b) :
    m*(m/b) = m^2/b ∧ (m/b)^2*b = m^2/b := by
  constructor <;> field_simp

theorem share_lower (m b x t : ℝ)
    (hb : 0 < b) (hub : b ≤ m+0.000293966) (hm : x ≤ m)
    (hx : t ≤ 2*x) (ht : 0 ≤ t) (hp : t*(x+0.000293966) < x^2) :
    1/2+t < 1/2+m^2/b := by
  refine add_lt_add_right ?_ _
  apply (lt_div_iff₀ hb).mpr
  nlinarith [mul_le_mul_of_nonneg_left hub ht,
    mul_nonneg (sub_nonneg.mpr hm) (sub_nonneg.mpr hx), sq_nonneg (m-x)]

theorem central_share (m b : ℝ) (hb : 0 < b)
    (hu : b ≤ m+0.000293966) (hm : 0.002644333 ≤ m) :
    0.5023797 < 1/2+m^2/b := by
  rw [show (0.5023797:ℝ) = 1/2+0.0023797 by norm_num]
  exact share_lower _ _ _ _ hb hu hm (by norm_num) (by norm_num) (by norm_num)

theorem full_share (m b : ℝ) (hb : 0 < b)
    (hu : b ≤ m+0.000293966) (hm : 0.001658569 ≤ m) :
    0.5014088 < 1/2+m^2/b := by
  rw [show (0.5014088:ℝ) = 1/2+0.0014088 by norm_num]
  exact share_lower _ _ _ _ hb hu hm (by norm_num) (by norm_num) (by norm_num)

theorem energy_charge (m x e : ℝ) (hm : 0 ≤ m) (hu : m ≤ 1-0.5023797)
    (hx : 0 ≤ x) (he : 4*e ≤ m^2*(10*x-x^2)) :
    0.401912*e ≤ m*x/2 := by
  have h : 5*(0.401912:ℝ)*m ≤ 1 := by linarith
  nlinarith [mul_le_mul_of_nonneg_right h (mul_nonneg hm hx), sq_nonneg (m*x)]

theorem centered_inequality (m z e : ℝ)
    (hu : m ≤ 1-0.5023797) (hz : 0 ≤ z)
    (he : e ≤ 5*m*z-z^2) :
    0.401912*e + 0.401912*z^2 ≤ z := by
  nlinarith [mul_le_mul_of_nonneg_right hu hz]

theorem nonlinear_charge (e z : ℝ) (he : 0 ≤ e)
    (h : 0.401912*e+0.401912*z^2 ≤ z) :
    0.401912*e+0.064922*e^2 ≤ z := by
  have hp : 0.401912*e ≤ z := by linarith [sq_nonneg z]
  have hb : 0 ≤ z+0.401912*e := by linarith
  nlinarith [mul_nonneg (sub_nonneg.mpr hp) hb,sq_nonneg e]

theorem quadratic_ceiling (m z e : ℝ) (hm : 0 ≤ m)
    (hu : m ≤ 1-0.5023797) (he : e ≤ 5*m*z-z^2) :
    e ≤ 1.24405075^2 := by
  nlinarith [sq_nonneg (z-5*m/2),
    mul_nonneg (sub_nonneg.mpr hu) (show 0 ≤ 1-0.5023797+m by linarith)]

theorem two_margins :
    0.0391634-(0.0333149:ℝ) ≥ 0.0058485 ∧
    (0.0333149:ℝ)+0.0007218 ≤ 0.0340367 ∧
    (0.0391634:ℝ)-0.0340367 ≥ 0.0051267 := by norm_num

end WindowChecks

#print axioms WindowChecks.two_group_packing
#print axioms WindowChecks.smaller_cells
#print axioms WindowChecks.first_group
#print axioms WindowChecks.outside_capacities
#print axioms WindowChecks.convolution_lengths
#print axioms WindowChecks.window_support
#print axioms WindowChecks.upper_two_cells
#print axioms WindowChecks.third_cell
#print axioms WindowChecks.short_product
#print axioms WindowChecks.completion_exponent
#print axioms WindowChecks.completion_slack
#print axioms WindowChecks.completion_diagonal
#print axioms WindowChecks.completion_periods
#print axioms WindowChecks.correction_support
#print axioms WindowChecks.share_identity
#print axioms WindowChecks.share_lower
#print axioms WindowChecks.central_share
#print axioms WindowChecks.full_share
#print axioms WindowChecks.energy_charge
#print axioms WindowChecks.centered_inequality
#print axioms WindowChecks.nonlinear_charge
#print axioms WindowChecks.quadratic_ceiling
#print axioms WindowChecks.two_margins
