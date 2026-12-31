import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Finite checks for a periodic spectral cutoff and two prime directions.
The frequency measures, sieve estimates, and limits are outside this file. -/
set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace PeriodicCenterChecks

noncomputable def tau : ℝ := 125/256
noncomputable def radius : ℝ := 638/1000
noncomputable def first : ℝ := radius * (1 + tau^2)
noncomputable def second : ℝ := 2 * radius * tau

theorem weighted_square (x y p q t : ℝ) :
    (x^2 + y^2)*((1+t)^2*p^2+(1-t)^2*q^2) -
      ((1+t)*x*p+(1-t)*y*q)^2 = ((1+t)*y*p-(1-t)*x*q)^2 := by ring

theorem mix_bound (b x y p q : ℝ)
    (hb : 0 ≤ b) (h1 : 2*b ≤ x*p) (h2 : 2*b ≤ y*q)
    (h : x^2 + y^2 ≤ 4*radius ∨ x^2 ≤ 14/10) :
    4*b^2 ≤ radius*((1+tau)^2*p^2+(1-tau)^2*q^2) := by
  have hrad : 0 ≤ radius := by unfold radius; norm_num
  have hc : 0 ≤ (1+tau)^2*p^2+(1-tau)^2*q^2 := by positivity
  rcases h with h | h
  · have hp : 0 ≤ 1 + tau := by unfold tau; norm_num
    have hq : 0 ≤ 1 - tau := by unfold tau; norm_num
    have hx : 4*b ≤ (1+tau)*x*p + (1-tau)*y*q := by
      linarith only [mul_le_mul_of_nonneg_left h1 hp, mul_le_mul_of_nonneg_left h2 hq]
    have hs := pow_le_pow_left₀ (by positivity : (0:ℝ) ≤ 4*b) hx 2
    linarith only [hs, mul_le_mul_of_nonneg_right h hc, weighted_square x y p q tau,
      sq_nonneg ((1+tau)*y*p-(1-tau)*x*q)]
  · have ht : x^2 ≤ radius*(1+tau)^2 := by
      apply le_trans h
      unfold radius tau
      norm_num
    have hs := pow_le_pow_left₀ (by positivity : (0:ℝ) ≤ 2*b) h1 2
    have hn : 0 ≤ radius*(1-tau)^2*q^2 := by positivity
    linarith only [hs, mul_le_mul_of_nonneg_right ht (sq_nonneg p), hn]

section Hilbert
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
local notation "ip" => inner ℂ

theorem cross_reversal (H : E →ₗ[ℂ] E)
    (hH : ∀ x y, ip (H x) y = ip x (H y)) (v w : E) :
    (ip v (H w)).im = -(ip w (H v)).im := by
  have h : (ip v (H w)).im = -(ip (H w) v).im := inner_im_symm (𝕜 := ℂ) v (H w)
  rw [hH] at h
  exact h

theorem diagonal_real (H : E →ₗ[ℂ] E)
    (hH : ∀ x y, ip (H x) y = ip x (H y)) (v : E) :
    (ip v (H v)).im = 0 := by linarith only [cross_reversal H hH v v]

theorem crossed_column (H : E →ₗ[ℂ] E)
    (hH : ∀ x y, ip (H x) y = ip x (H y)) (v w : E) :
    (ip (v-w) (H (v+w))).im = -2 * (ip w (H v)).im := by
  rw [map_add, inner_sub_left, inner_add_right, inner_add_right,
    Complex.sub_im, Complex.add_im, Complex.add_im, diagonal_real H hH v,
    diagonal_real H hH w, cross_reversal H hH v w]
  ring

theorem column_size (H : E →ₗ[ℂ] E)
    (hH : ∀ x y, ip (H x) y = ip x (H y)) (v w : E) :
    2 * |(ip w (H v)).im| ≤ ‖v-w‖ * ‖H (v+w)‖ ∧
    2 * |(ip w (H v)).im| ≤ ‖v+w‖ * ‖H (v-w)‖ := by
  have h : |(ip (v-w) (H (v+w))).im| = 2 * |(ip w (H v)).im| := by
    rw [crossed_column H hH, abs_mul, abs_neg, abs_of_pos (by norm_num : (0:ℝ) < 2)]
  rw [← h]
  constructor
  · exact (Complex.abs_im_le_norm _).trans (norm_inner_le_norm (𝕜 := ℂ) _ _)
  · rw [← hH (v-w) (v+w), mul_comm]
    exact (Complex.abs_im_le_norm _).trans (norm_inner_le_norm (𝕜 := ℂ) _ _)

theorem plus_identity (v w : E) :
    ‖v+w‖^2 = ‖v‖^2 + 2*(ip v w).re + ‖w‖^2 :=
  norm_add_sq (𝕜 := ℂ) v w

theorem minus_identity (v w : E) :
    ‖v-w‖^2 = ‖v‖^2 - 2*(ip v w).re + ‖w‖^2 :=
  norm_sub_sq (𝕜 := ℂ) v w

theorem hermitian_joint_bound (H : E →ₗ[ℂ] E)
    (hH : ∀ x y, ip (H x) y = ip x (H y)) (v w : E)
    (h : (‖v‖^2 + ‖w‖^2)/2 ≤ radius ∨
      (‖v‖^2 + ‖w‖^2)/2 - (ip w v).re ≤ 7/10) :
    (ip w (H v)).im ^ 2 ≤
      first * ((‖H v‖^2 + ‖H w‖^2)/2) + second * (ip (H w) (H v)).re := by
  have hr : (ip v w).re = (ip w v).re := inner_re_symm (𝕜 := ℂ) v w
  have hR : (ip (H v) (H w)).re = (ip (H w) (H v)).re :=
    inner_re_symm (𝕜 := ℂ) (H v) (H w)
  have hcase : ‖v-w‖^2 + ‖v+w‖^2 ≤ 4*radius ∨ ‖v-w‖^2 ≤ 14/10 := by
    rw [minus_identity, plus_identity]
    rcases h with h | h
    · left; linarith
    · right; linarith
  obtain ⟨h1, h2⟩ := column_size H hH v w
  have key := mix_bound _ _ _ _ _ (abs_nonneg _) h1 h2 hcase
  rw [sq_abs, map_add, map_sub, plus_identity, minus_identity, hR] at key
  unfold first second
  linarith only [key]

end Hilbert


theorem product_real (a b : ℂ) :
    ((a + Complex.I*b) * (a - Complex.I*b)).re =
      a.re^2 + b.re^2 - a.im^2 - b.im^2 := by
  simp only [Complex.mul_re, Complex.add_re, Complex.sub_re, Complex.mul_im,
    Complex.add_im, Complex.sub_im, Complex.I_re, Complex.I_im]
  ring

theorem mix_energy (a b : ℂ) :
    (a + Complex.I*b).re^2 + (a + Complex.I*b).im^2 +
    (a - Complex.I*b).re^2 + (a - Complex.I*b).im^2 =
    2*(a.re^2 + a.im^2 + b.re^2 + b.im^2) := by
  simp only [Complex.mul_re, Complex.add_re, Complex.sub_re, Complex.mul_im,
    Complex.add_im, Complex.sub_im, Complex.I_re, Complex.I_im]
  ring

theorem marked_cost (u x : ℝ)
    (hu : u ≤ 23614/10000) (hx : x ≤ 21123/100000) :
    u + (325/100)*x < 30479/10000 := by linarith

theorem coverage (a : ℝ)
    (h : 1 - 2/100000 ≤ (23614/10000)*a + 21123/100000) :
    334/1000 < a := by linarith

theorem three_supports (a b c ab bc ac : ℝ)
    (ha : 334/1000 < a) (hb : 334/1000 < b) (hc : 334/1000 < c)
    (ht : a+b+c ≤ 1+ab+bc+ac) :
    1/1500 < ab ∨ 1/1500 < bc ∨ 1/1500 < ac := by
  by_cases x : 1/1500 < ab
  · exact Or.inl x
  by_cases y : 1/1500 < bc
  · exact Or.inr (Or.inl y)
  exact Or.inr (Or.inr (by linarith))

theorem cell_price (v a b c d e : ℝ) (hv : v ≤ 2354847/10^6)
    (ha : a ≤ 5481/10^6) (hb : b ≤ 3/10^8) (hc : c ≤ 519/10^6)
    (hd : d ≤ 401/10^6) (he : e ≤ 147/10^6) :
    v+a+b+c+d+e < 23614/10^4 := by linarith

theorem repair_cost (u v : ℝ)
    (hu : u ≤ 211099679/10^9) (hv : v ≤ 127179/10^9) :
    u+v < 21123/10^5 := by linarith

theorem quadratic_price_interior (t w r : ℝ) (hw : 0 < w) :
    t*r - w*r^2 ≤ t^2/(4*w) := by
  rw [le_div_iff₀ (by positivity : 0 < 4*w)]
  linarith only [sq_nonneg (t - 2*w*r)]

theorem quadratic_price_boundary (t w r : ℝ)
    (hw : 0 ≤ w) (ht : 2*w ≤ t) (hr : r ≤ 1) :
    t*r - w*r^2 ≤ t-w := by
  linarith only [mul_nonneg (sub_nonneg.mpr ht) (sub_nonneg.mpr hr),
    mul_nonneg hw (sq_nonneg (1-r))]

theorem tangent_left (a b : ℝ) :
    (1-a*b)*(1-a^2) + (a+b)*2*a = (1+a*b)*(1+a^2) := by ring

theorem tangent_arc (a b t : ℝ) (ha : a ≤ t) (hb : t ≤ b) :
    (1+a*b)*(1+t^2) ≤ (1-a*b)*(1-t^2)+(a+b)*2*t := by
  linarith only [mul_nonneg (sub_nonneg.mpr ha) (sub_nonneg.mpr hb)]

theorem full_word (x y a b : ℝ)
    (h : radius ≤ (x+y)/2)
    (ha : a ≤ 1 - 941/1000*x) (hb : b ≤ 1 - 941/1000*y) :
    (a+b)/4 < 1/5 := by
  unfold radius at h
  linarith

theorem block_word (x a : ℝ)
    (h : 6378/10000 ≤ x) (ha : a ≤ 1-941/1000*x) :
    a < 3999/10000 := by linarith

theorem small_odd_part : (3999/10000:ℝ)*(5/2) < 1 := by norm_num

theorem final_accounting (S V variance error cost mass : ℝ)
    (hs : S ≥ 1+variance-cost-error)
    (hc : cost ≤ first*mass+second*(V-1))
    (hm : mass ≤ 2048/1000) :
    78391/16000000 ≤ S+(319/512)*V-variance+error := by
  unfold first second radius tau at hc
  linarith

theorem local_alternative (s v : ℝ)
    (h : 489/100000 ≤ s+(319/512)*v) :
    3/1000 < s ∨ 3/1000 < v := by
  by_cases hs : 3/1000 < s
  · exact Or.inl hs
  exact Or.inr (by linarith)

theorem opposite_gap_rectangle (p i k j l : ℤ) :
    p+(j-i)+(l-k) = p+(l-i)+(j-k) := by ring

theorem complementary_sum (p i k j l : ℤ) :
    (p+(j-i))+(p+(l-k)) = p+(p+(l-i)+(j-k)) := by ring

theorem example_residues :
    (1049791:ℕ) % 30 = 1 ∧ (1050031:ℕ) % 30 = 1 ∧
    (1050811:ℕ) % 30 = 1 ∧ (1051051:ℕ) % 30 = 1 := by norm_num

#print axioms weighted_square
#print axioms mix_bound
#print axioms cross_reversal
#print axioms diagonal_real
#print axioms crossed_column
#print axioms column_size
#print axioms plus_identity
#print axioms minus_identity
#print axioms hermitian_joint_bound
#print axioms PeriodicCenterChecks.product_real
#print axioms PeriodicCenterChecks.mix_energy
#print axioms PeriodicCenterChecks.marked_cost
#print axioms PeriodicCenterChecks.coverage
#print axioms PeriodicCenterChecks.three_supports
#print axioms PeriodicCenterChecks.cell_price
#print axioms PeriodicCenterChecks.repair_cost
#print axioms PeriodicCenterChecks.quadratic_price_interior
#print axioms PeriodicCenterChecks.quadratic_price_boundary
#print axioms PeriodicCenterChecks.tangent_left
#print axioms PeriodicCenterChecks.tangent_arc
#print axioms PeriodicCenterChecks.full_word
#print axioms PeriodicCenterChecks.block_word
#print axioms PeriodicCenterChecks.small_odd_part
#print axioms PeriodicCenterChecks.final_accounting
#print axioms PeriodicCenterChecks.local_alternative
#print axioms PeriodicCenterChecks.opposite_gap_rectangle
#print axioms PeriodicCenterChecks.complementary_sum
#print axioms PeriodicCenterChecks.example_residues
end PeriodicCenterChecks
