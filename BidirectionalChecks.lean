import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Selected algebra for the doubling polygon, prime comparison and four origins.
The dynamic bound, polynomial on edges, sieve and limits are separate arguments. -/
set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace BidirectionalChecks

noncomputable def energy (x r y s : ℝ) :=
  (386/1000 : ℝ)*((x+y)^2+(r+s)^2)+2*((x*y+r*s)^2-(x*s-y*r)^2)

theorem cos_lower (x y : ℝ) (h : 0 ≤ 2*y + 2*x + 1/2) (he : 2*y-1 = x) :
    -1/2 ≤ x := by linarith

theorem polarization (x r y s : ℝ) :
    energy x r y s / 2 =
    (x*y+r*s)^2-(x*s-y*r)^2+
    (386/1000)*((x^2+r^2+y^2+s^2)/2+(x*y+r*s)) := by
  unfold energy
  ring

theorem norm_identity (x r y s : ℝ) :
    (x^2+r^2)*((x+y)^2+(r+s)^2) =
    (x*s-y*r)^2 + (x^2+r^2+x*y+r*s)^2 := by ring

theorem symmetry (x r y s : ℝ) : energy x r y s = energy y s x r := by
  unfold energy
  ring

theorem small_radius (x r y s : ℝ) (h : 2*(x^2+r^2) ≤ 386/1000) :
    0 ≤ energy x r y s := by
  unfold energy
  have ha : 0 ≤ (x+y)^2+(r+s)^2 := by positivity
  linarith only [mul_le_mul_of_nonneg_right h ha, norm_identity x r y s,
    sq_nonneg (x^2+r^2+x*y+r*s), sq_nonneg (x*y+r*s)]

theorem radius_equality (x r y s : ℝ) (h : 2*(x^2+r^2) ≤ 386/1000)
    (he : energy x r y s ≤ 0) : x^2+r^2 = 0 := by
  unfold energy at he
  have ha : 0 ≤ (x+y)^2+(r+s)^2 := by positivity
  have hi := mul_le_mul_of_nonneg_right h ha
  have h1 : (x*y+r*s)^2 = 0 := by
    linarith only [he,hi,norm_identity x r y s,
      sq_nonneg (x^2+r^2+x*y+r*s),sq_nonneg (x*y+r*s)]
  have h2 : (x^2+r^2+x*y+r*s)^2 = 0 := by
    linarith only [he,hi,norm_identity x r y s,h1,sq_nonneg (x^2+r^2+x*y+r*s)]
  have h3 := (sq_eq_zero_iff.mp h1)
  have h4 := (sq_eq_zero_iff.mp h2)
  linarith

theorem perpendicular_pair (x r y s t : ℝ) :
    energy x r (y-r*t) (s+x*t)+energy x r (y+r*t) (s-x*t) =
    2*energy x r y s+2*t^2*(x^2+r^2)*(386/1000-2*(x^2+r^2)) := by
  unfold energy
  ring

theorem boundary_test (x r y s t : ℝ) (ht : 0 < t)
    (h : 386/1000 < 2*(x^2+r^2)) :
    energy x r (y-r*t) (s+x*t) < energy x r y s ∨
    energy x r (y+r*t) (s-x*t) < energy x r y s := by
  have hr : 0 < x^2+r^2 := by linarith
  have hp : 0 < 2*t^2*(x^2+r^2) := by positivity
  have hn := mul_neg_of_pos_of_neg hp (sub_neg.mpr h)
  by_contra! hbad
  linarith only [hbad.1, hbad.2, hn, perpendicular_pair x r y s t]

theorem bernstein_identity (a b c t : ℝ) :
    (1-t)^2*a + 2*t*(1-t)*(2*b-(a+c)/2)+t^2*c =
    a*(1-t)*(1-2*t)+4*b*t*(1-t)+c*t*(2*t-1) := by ring

theorem bernstein_floor (a b c t m : ℝ) (ht : 0 ≤ t) (hu : t ≤ 1)
    (ha : m ≤ a) (hb : m ≤ b) (hc : m ≤ c) :
    m ≤ (1-t)^2*a + 2*t*(1-t)*b + t^2*c := by
  have hn := sub_nonneg.mpr hu
  have hp : 0 ≤ 2*t*(1-t) := by positivity
  linarith only [mul_le_mul_of_nonneg_left ha (sq_nonneg (1-t)),
    mul_le_mul_of_nonneg_left hb hp, mul_le_mul_of_nonneg_left hc (sq_nonneg t)]

theorem paired_cap :
    (((2/0.588 : ℝ) + 2/0.583)/2 < 3.416) := by norm_num

theorem factor_room (t v u : ℝ) (h : 2*t+u ≤ 1) (hv : t ≤ v) :
    3*t ≤ 1+v-u := by linarith

theorem third_power (n a b c t : ℝ) (ha : a ≤ n)
    (hc : c ≤ t-n-b) :
    2*(7/32)*(n+c-b)+n+a+5*b+2*c ≤
    (2+2*(7/32))*t+(3-4*(7/32))*b := by linarith

theorem interpolation_charge :
    (80:ℝ)/(8*(2*512)^2) < 0.00001 := by norm_num

theorem comparison (d g gamma beta p u ell : ℝ)
    (hd : d ≤ 2*ell+3.416*beta) (hg : g = d+p-ell-2*beta)
    (h : 0 ≤ u-gamma+0.386*g) :
    gamma-0.386*(ell+1.416*beta) ≤ u+0.386*p := by linarith

theorem margin (gamma beta ell : ℝ) (h : 1.0524 ≤ gamma)
    (hb : beta ≤ 1.304) (he : ell ≤ 0.69315) :
    0.072108996 ≤ gamma-0.386*(ell+1.416*beta) := by linarith

theorem simultaneous (p u : ℝ) (h : 0.0721 < u+0.386*p) (hp : p ≤ 0.18) :
    0.00262 < u := by linarith

theorem four_origins (p i k j l q : ℤ) (h : q = p+(j-i)+(l-k)) :
    let a := p+(j-i)
    let b := p+(l-i)
    let c := p+(j-k)
    let d := p+(l-k)
    a+d = p+q ∧ b+c = p+q ∧
    a+(l-k) = q ∧ b+(j-k) = q ∧ c+(l-i) = q ∧ d+(j-i) = q ∧
    b-a = l-j ∧ c-a = i-k ∧ d-a = i-k+(l-j) := by
  dsimp
  omega

theorem equal_shift (p q h y : ℤ) (hp : p = y-h) (hq : q = y+h) :
    q-p = 2*h := by omega

theorem prime_tail (b t : ℝ) (ht : 0 < t) (h : t ≤ b) :
    b ≤ b^2 / t := by
  rw [le_div_iff₀ ht]
  nlinarith

theorem origin_tail (e t : ℝ) (ht : 0 < t) (h : t ≤ e) :
    e^2 ≤ e^3 / t := by
  rw [le_div_iff₀ ht]
  linarith only [mul_le_mul_of_nonneg_left h (sq_nonneg e)]

theorem prune_cost (n m a b c d : ℝ)
    (h : n ≤ m + a + b + c + d)
    (ha : a ≤ n/8) (hb : b ≤ n/8) (hc : c ≤ n/8) (hd : d ≤ n/8) :
    n/2 ≤ m := by linarith

theorem multiplier_budget (e d r k : ℝ) (he : 0 < e)
    (hd : d*r < e/4) (hk : k < e/4) :
    1-e < 1-d*r-k := by linarith

theorem collision_unique (p h m n : ℤ) (hp : 0 < p)
    (hc : m*p+h = n*p+h) : m = n := by
  have h' : m*p = n*p := by omega
  exact mul_right_cancel₀ hp.ne' h'

#print axioms cos_lower
#print axioms polarization
#print axioms norm_identity
#print axioms symmetry
#print axioms small_radius
#print axioms radius_equality
#print axioms perpendicular_pair
#print axioms boundary_test
#print axioms bernstein_identity
#print axioms bernstein_floor
#print axioms paired_cap
#print axioms factor_room
#print axioms third_power
#print axioms interpolation_charge
#print axioms comparison
#print axioms margin
#print axioms simultaneous
#print axioms four_origins
#print axioms equal_shift
#print axioms prime_tail
#print axioms origin_tail
#print axioms prune_cost
#print axioms multiplier_budget
#print axioms collision_unique
end BidirectionalChecks
