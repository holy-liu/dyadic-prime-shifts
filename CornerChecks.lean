import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Finite identities and inequalities in THREE_CORNERS.md and PRIME_TREES.md. -/
set_option autoImplicit false
set_option relaxedAutoImplicit false
open Finset

namespace CornerChecks

def gap (a b : ℤ) := b - a

theorem rectangle (a b c d : ℤ) :
    gap a d + gap c b = gap a b + gap c d := by
  unfold gap
  ring

theorem origins (n a b c d : ℤ) :
    let p := n+a-c
    let q := n+b-d
    let r := p+q-n
    let y := n - gap a d
    let z := n + gap c b
    n = y + gap a d ∧ q = y + gap a b ∧ p = y + gap c d ∧ r = y + gap c b ∧
    n = z - gap c b ∧ q = z - gap c d ∧ p = z - gap a b ∧ r = z - gap a d := by
  dsimp [gap]
  repeat' apply And.intro
  all_goals ring

theorem opposite_classes (n a b c d t W u v : ℤ)
    (ha : n+a = t+u*W) (hb : n+b = t+v*W) :
    n+a-c = t-c+u*W ∧ n+b-d = t-d+v*W ∧
      n-gap a d = t-d+u*W ∧ n+gap c b = t-c+v*W := by
  unfold gap
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

theorem resample (J N d : ℝ) (h : 0 < J) :
    J * (1/(N*d) / J) = 1/(N*d) := by
  rw [mul_div_cancel₀ _ h.ne']

theorem reciprocal (J L : ℝ) (hJ : 0 < J) (hL : 0 < L) :
    J * (1 / (J/L)) = L := by
  field_simp

theorem cancel_degrees (u v a b N k l : ℝ)
    (hu : 0 < u) (hv : 0 < v) (ha : 0 < a) (hb : 0 < b)
    (hN : 0 < N) (hk : 0 < k) (hl : 0 < l) :
    1/(N*k*u*l*v) * ((u/a)*(v/b)) = 1/(N*k*l*a*b) := by
  field_simp

theorem tangent (x y g : ℝ) (hx : 0 < x) (hy : 0 < y) (hg : 0 ≤ g) :
    3*g^2 ≤ x*y + g^3/x + g^3/y := by
  let s := Real.sqrt (x*y)
  have hs : 0 ≤ s := Real.sqrt_nonneg _
  have hsq : s^2 = x*y := Real.sq_sqrt (by positivity)
  have hsm : 2*s ≤ x+y := by
    by_contra! h
    have ht := mul_pos (sub_pos.mpr h) (show 0 < 2*s+(x+y) by positivity)
    nlinarith only [ht, hsq, sq_nonneg (x-y)]
  have hpos : 0 ≤ s*(s-g)^2*(s+2*g) := by positivity
  have hterm : 0 ≤ g^3*(x+y-2*s) :=
    mul_nonneg (pow_nonneg hg _) (sub_nonneg.mpr hsm)
  have hpol : 3*g^2*(x*y) ≤ (x*y)^2 + g^3*y + g^3*x := by
    rw [← hsq]
    linarith only [hpos,hterm]
  field_simp
  linarith only [hpol]

theorem flag_tangent (z u v a b g : ℝ) (hz : z = 0 ∨ z = 1)
    (hu : 0 < u) (hv : 0 < v) (ha : 0 < a) (hb : 0 < b) (hg : 0 ≤ g) :
    3*g^2*z ≤ a*b*(z*u*v) + (g^3/a)*(1/u) + (g^3/b)*(1/v) := by
  rcases hz with rfl | rfl
  · simp only [mul_zero, zero_mul, zero_add]
    positivity
  · have h := tangent (a*u) (b*v) g (mul_pos ha hu) (mul_pos hb hv) hg
    rw [← div_div, ← div_div] at h
    simp only [mul_one_div, mul_one, one_mul]
    linarith only [h]

/-- The finite shared-prime inequality, with arbitrary dependence of the two degrees. -/
theorem joint {ι : Type*} (S : Finset ι) (w z u v : ι → ℝ)
    (hw : ∀ i ∈ S, 0 ≤ w i) (hz : ∀ i ∈ S, z i = 0 ∨ z i = 1)
    (hu : ∀ i ∈ S, 0 < u i) (hv : ∀ i ∈ S, 0 < v i)
    (a b g : ℝ) (ha : 0 < a) (hb : 0 < b) (hg : 0 ≤ g)
    (ea : ∑ i ∈ S, w i * (1/u i) = a) (eb : ∑ i ∈ S, w i * (1/v i) = b)
    (eg : ∑ i ∈ S, w i * z i = g) :
    g^3 ≤ a*b*(∑ i ∈ S, w i * (z i * u i * v i)) := by
  have h : (∑ i ∈ S, 3*g^2*(w i*z i)) ≤
      ∑ i ∈ S, (a*b*(w i*(z i*u i*v i)) + (g^3/a)*(w i*(1/u i)) +
          (g^3/b)*(w i*(1/v i))) := by
    refine sum_le_sum fun i hi => ?_
    have hi' := mul_le_mul_of_nonneg_left
      (flag_tangent (z i) (u i) (v i) a b g (hz i hi) (hu i hi) (hv i hi) ha hb hg)
      (hw i hi)
    linarith only [hi']
  simp only [sum_add_distrib, ← mul_sum, ea, eb, eg,
    div_mul_cancel₀ _ ha.ne', div_mul_cancel₀ _ hb.ne'] at h
  linarith only [h]

theorem union_bound (a b i s : ℝ) (h : a+b-i ≤ s) : a+b ≤ s+i := by
  linarith

theorem separation (a b s : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (h : a+b ≤ s) : 4*a*b ≤ s^2 := by
  nlinarith only [sq_nonneg (a-b),
    mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ s+(a+b) by linarith)]

theorem four (a b g T s : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hT : 0 ≤ T)
    (h : a+b ≤ s) (hj : g^3 ≤ a*b*T) : 4*g^3 ≤ s^2*T := by
  linarith only [hj, mul_le_mul_of_nonneg_right (separation a b s ha hb h) hT]

theorem balance (a b s T g : ℝ) (k : ℕ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hT : 0 ≤ T)
    (h : a+b ≤ s) (hj : g^(2*k+1) ≤ (a*b)^k*T) :
    4^k*g^(2*k+1) ≤ (s^2)^k*T := by
  have he : 4*(a*b) ≤ s^2 := by linarith only [separation a b s ha hb h]
  have hp := pow_le_pow_left₀ (show 0 ≤ 4*(a*b) by positivity) he k
  rw [mul_pow] at hp
  exact (mul_le_mul_of_nonneg_left hj (by positivity : 0 ≤ (4:ℝ)^k)).trans
    (by rw [← mul_assoc]; exact mul_le_mul_of_nonneg_right hp hT)

theorem signed_cancel (a b c : ℝ) : (a-(a+a)/2)*b*c = 0 := by ring

theorem support_identity {ι : Type*} (S : Finset ι) (J : ι → ℝ) (L : ℝ)
    (h : ∀ i ∈ S, 0 < J i) (hL : 0 < L) :
    ∑ i ∈ S, J i * (1 / (J i / L)) = S.card * L := by
  calc
    _ = ∑ _i ∈ S, L := sum_congr rfl (fun i hi => reciprocal _ _ (h i hi) hL)
    _ = _ := by simp

theorem positive_overlap (a b g T u s : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hT : 0 ≤ T) (h : a+b-u ≤ s) (hj : g^3 ≤ a*b*T)
    (hs : s^2*T < 4*g^3) : 0 < u := by
  by_contra! hn
  exact (not_lt.mpr (four a b g T s ha hb hT (by linarith) hj)) hs

#print axioms support_identity
#print axioms positive_overlap
#print axioms rectangle
#print axioms origins
#print axioms opposite_classes
#print axioms resample
#print axioms reciprocal
#print axioms cancel_degrees
#print axioms tangent
#print axioms flag_tangent
#print axioms joint
#print axioms union_bound
#print axioms separation
#print axioms four
#print axioms balance
#print axioms signed_cancel
end CornerChecks
