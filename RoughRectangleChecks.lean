import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Selection of rows, separate prediction and rectangle margins.
The integer certificate for the area is in SevenPointChecks. -/
set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace RoughRectangleChecks

theorem rectangle (y i k j l : ℤ) :
    (y-i-j)+(y-k-l) = (y-i-l)+(y-k-j) := by ring

theorem common_center (x i k j : ℤ) :
    (x+i)-i-j = (x+k)-k-j := by ring

theorem double_step (i k : ℕ) :
    (2:ℤ)^(k+1)-2^(i+1) = 2*(2^k-2^i) := by
  simp only [pow_succ]
  ring

theorem choose_row (a b : ℝ) :
    (if a ≤ 1-b then a else 1-b) = min a (1-b) := by
  split
  · exact (min_eq_left (by assumption)).symm
  · exact (min_eq_right (by linarith)).symm

theorem choose_label (a b c d : ℝ) (t : Bool) :
    (if t then min a (1-b) else min c (1-d)) ≤
      max (min a (1-b)) (min c (1-d)) := by
  cases t
  · exact le_max_right _ _
  · exact le_max_left _ _

theorem label_signal (a b h : ℝ) (ha : 1-h ≤ a) (hb : h ≤ b) :
    0 ≤ (2*a-1)+(2*b-1) := by linarith

theorem opposite_signal (a b h : ℝ) (ha : a ≤ 1-h) (hb : b ≤ h) :
    0 ≤ -((2*a-1)+(2*b-1)) := by linarith

theorem corrected_score (score corr j : ℝ) (hc : 0 ≤ corr) (hj : j ≤ 0)
    (h : 12*score+3*corr ≤ 16+j) : score/2 ≤ 2/3 := by linarith

theorem denominator (s m err : ℝ)
    (h : 155584*s ≤ 106480*m+14*err) :
    s ≤ (605/884)*m+(14/155584)*err := by linarith

theorem missed_term (n : ℕ) (t : ℝ) (hle : t ≤ 1) :
    (1+(n:ℝ)*t)*(1-t)^n ≤ 1 := by
  induction n with
  | zero => norm_num
  | succ n ih =>
    push_cast
    rw [pow_succ]
    have h : (1+((n:ℝ)+1)*t)*(1-t) ≤ 1+(n:ℝ)*t := by
      have h0 : 0 ≤ ((n:ℝ)+1)*t^2 := by positivity
      linarith
    have hw := mul_le_mul_of_nonneg_right h (pow_nonneg (sub_nonneg.mpr hle) n)
    linarith

theorem missed_hits (n : ℕ) (t : ℝ) (ht : 0 < t) (hle : t ≤ 1) :
    (n:ℝ)*(1-t)^n ≤ 1/t := by
  apply (le_div_iff₀ ht).2
  linarith [missed_term n t hle, pow_nonneg (sub_nonneg.mpr hle) n]

theorem training_cost (d L : ℝ) (hd : 1 ≤ d) (hL : L ≤ 7/10) :
    8*L*d+16*L ≤ 18*d := by nlinarith

theorem two_losses (c row col p gap : ℝ) (h : 2 ≤ c+row+col)
    (hr : row ≤ p) (hc : col ≤ gap) : 2 ≤ c+p+gap := by linarith

theorem residue_cost (L P φ A B : ℝ) (hL : 0 < L) :
    4*L*φ*A * (P/(8*L^2)) + 4*L*φ*(2*B)*(P/(8*L^2)) =
      φ/(2*L)*(A+2*B)*P := by
  field_simp
  ring

theorem positive_rectangle (area value err supp c w g : ℝ)
    (h : 2 ≤ value+err) (hw : 0 ≤ w) (hc : 0 ≤ c)
    (hg : area ≤ g) (hv : w*value-c*area ≤ supp) :
    2*w-g*c ≤ supp+w*err := by
  linarith [mul_le_mul_of_nonneg_left h hw, mul_le_mul_of_nonneg_left hg hc]

theorem signed_rectangle (area value err supp c repair g : ℝ)
    (h : 2 ≤ value+err) (hc : 0 ≤ c) (hg : area ≤ g)
    (hv : value-2*repair-c*area ≤ supp) :
    2-2*repair-g*c ≤ supp+err := by
  linarith [mul_le_mul_of_nonneg_left hg hc]

theorem ratio_test (P C c k gap : ℝ) (hk : 0 < k)
    (h : c ≤ C+k*P) (hc : C ≤ c-gap) : gap/k ≤ P := by
  apply (div_le_iff₀ hk).2
  linarith

theorem rough_five : (0.078731:ℝ) < 2-605/884*2.807275 := by norm_num

theorem rough_fifth_layer : (0.001874:ℝ) < 2-605/884*2.919575 := by norm_num

theorem equal_parity (c : ℝ) (hc : 0 < c) (hu : c ≤ 1.406093) :
    0.05360 < 2/c-2*(605/884) := by
  have h : (0.05360+2*(605/884)) * c < 2 := by linarith
  linarith [(lt_div_iff₀ hc).2 h]

theorem positive_marked : (0.29504:ℝ) < 2-605/884*(2.279977409+0.21123) := by norm_num

theorem signed_marked : (0.01714:ℝ) < 2-605/884*2.279977409-2*0.21123 := by norm_num

theorem directional_alternative (a v r : ℝ)
    (ha : a ≤ 605/884) (hv : 2-0.000001 ≤ v+r) :
    0.020 < v-2.3614*a ∨ 0.36388 < r := by
  by_cases h : 0.020 < v-2.3614*a
  · exact Or.inl h
  · exact Or.inr (by linarith)

theorem budget_fraction : (0.86:ℝ)*(2*0.21123) < 0.36388 := by norm_num

theorem common_bands :
    (0.12848:ℝ) < 2-2/3*2.807275 ∧
    (0.05361:ℝ) < 2-2/3*2.919575 ∧
    (0.05755:ℝ) < 2-2/3*2.279977409-2*0.21123 := by norm_num

theorem cycle_gap :
    (2:ℝ)/3 < 41/60 ∧ (605:ℝ)/884-41/60 < 0.00106 := by norm_num

theorem sorted_powers (a b c d : ℕ) (hab : a ≤ b) (hcd : c ≤ d)
    (h : (2:ℕ)^a + 2^b = 2^c + 2^d) : a = c ∧ b = d := by
  have le2 (u v : ℕ) (hu : u ≤ v) : (2:ℕ)^u ≤ 2^v :=
    Nat.pow_le_pow_right (by decide) hu
  have step (u v : ℕ) (hu : u < v) : (2:ℕ)^u * 2 ≤ 2^v := by
    simpa only [pow_succ] using le2 (u+1) v hu
  have ha : 0 < (2:ℕ)^a := by positivity
  have hc : 0 < (2:ℕ)^c := by positivity
  have eq : b = d := by
    rcases lt_trichotomy b d with hlt|heq|hgt
    · have u := step b d hlt
      have v := le2 a b hab
      omega
    · exact heq
    · have u := step d b hgt
      have v := le2 c d hcd
      omega
  subst d
  constructor
  · rcases lt_trichotomy a c with hlt|heq|hgt
    · have u := step a c hlt
      omega
    · exact heq
    · have u := step c a hgt
      omega
  · rfl

theorem two_powers (a b c d : ℕ)
    (h : (2:ℕ)^a + 2^b = 2^c + 2^d) : a = c ∨ a = d := by
  rcases le_total a b with hab|hba
  · rcases le_total c d with hcd|hdc
    · exact Or.inl (sorted_powers a b c d hab hcd h).1
    · rw [add_comm (2^c)] at h
      exact Or.inr (sorted_powers a b d c hab hdc h).1
  · rw [add_comm (2^a)] at h
    rcases le_total c d with hcd|hdc
    · exact Or.inr (sorted_powers b a c d hba hcd h).2
    · rw [add_comm (2^c)] at h
      exact Or.inl (sorted_powers b a d c hba hdc h).2

theorem held_out (marked : ℕ → Prop) (a b c d : ℕ)
    (ha : marked a) (hc : ¬ marked c) (hd : ¬ marked d) :
    (2:ℕ)^a + 2^b ≠ 2^c + 2^d := by
  intro h
  rcases two_powers a b c d h with rfl|rfl
  · exact hc ha
  · exact hd ha

#print axioms rectangle
#print axioms common_center
#print axioms double_step
#print axioms choose_row
#print axioms choose_label
#print axioms label_signal
#print axioms opposite_signal
#print axioms corrected_score
#print axioms denominator
#print axioms missed_term
#print axioms missed_hits
#print axioms training_cost
#print axioms two_losses
#print axioms residue_cost
#print axioms positive_rectangle
#print axioms signed_rectangle
#print axioms ratio_test
#print axioms rough_five
#print axioms rough_fifth_layer
#print axioms equal_parity
#print axioms positive_marked
#print axioms signed_marked
#print axioms directional_alternative
#print axioms budget_fraction
#print axioms common_bands
#print axioms cycle_gap
#print axioms sorted_powers
#print axioms two_powers
#print axioms held_out
end RoughRectangleChecks
