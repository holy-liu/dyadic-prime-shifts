import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Finite estimates from FIXED_CORNERS.md. -/
set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace FixedCornerChecks

def discrete (x : ℝ) : Prop := x = 1 ∨ x = 2 ∨ x = 3 ∨ x = 4 ∨ 5 ≤ x

theorem positive_integral (m : ℕ) (hm : 1 ≤ m) : discrete (m : ℝ) := by
  have h : m = 1 ∨ m = 2 ∨ m = 3 ∨ m = 4 ∨ 5 ≤ m := by omega
  rcases h with rfl|rfl|rfl|rfl|h
  · unfold discrete
    norm_num
  · unfold discrete
    norm_num
  · unfold discrete
    norm_num
  · unfold discrete
    norm_num
  · right; right; right; right
    exact_mod_cast h

theorem ge_one {x : ℝ} (h : discrete x) : 1 ≤ x := by
  rcases h with h|h|h|h|h <;> linarith

theorem split2 {x : ℝ} (h : discrete x) (h1 : 1 < x) : 2 ≤ x := by
  rcases h with h|h|h|h|h <;> linarith

theorem split3 {x : ℝ} (h : discrete x) (h2 : 2 < x) : 3 ≤ x := by
  rcases h with h|h|h|h|h <;> linarith

theorem split4 {x : ℝ} (h : discrete x) (h3 : 3 < x) : 4 ≤ x := by
  rcases h with h|h|h|h|h <;> linarith

theorem consecutive34 {x : ℝ} (h : discrete x) : 0 ≤ (x-3)*(x-4) := by
  rcases h with h|h|h|h|h
  · rw [h]; norm_num
  · rw [h]; norm_num
  · rw [h]; norm_num
  · rw [h]; norm_num
  · exact mul_nonneg (by linarith) (by linarith)

theorem nonnegative45 (x z : ℝ) (h : discrete x) (hz : 4 ≤ z) (hz' : z ≤ 5) :
    0 ≤ (x-z)*(x-4) ∧ 0 ≤ (x-z)*(x-5) := by
  rcases h with h|h|h|h|h
  · constructor <;> exact mul_nonneg_of_nonpos_of_nonpos (by linarith) (by linarith)
  · constructor <;> exact mul_nonneg_of_nonpos_of_nonpos (by linarith) (by linarith)
  · constructor <;> exact mul_nonneg_of_nonpos_of_nonpos (by linarith) (by linarith)
  · constructor <;> exact mul_nonneg_of_nonpos_of_nonpos (by linarith) (by linarith)
  · constructor <;> exact mul_nonneg (by linarith) (by linarith)

theorem degree30 (x y : ℝ) (hx : discrete x) (hy : discrete y) (ho : x ≤ y) :
    12 ≤ (x-1)*(y-1)+12/x+12/y := by
  have x1 := ge_one hx
  have y1 := ge_one hy
  have yp : 0 < y := by linarith
  rcases x1.eq_or_lt with h|h
  · rw [← h]
    linarith [show 0 < (12:ℝ)/y by positivity]
  rcases (split2 hx h).eq_or_lt with h2|h2
  · rw [← h2]
    field_simp
    linarith only [consecutive34 hy]
  have x3 := split3 hx h2
  have y3 : 3 ≤ y := by linarith
  have aux : ∀ z : ℝ, 3 ≤ z → 10-2*z ≤ 12/z := by
    intro z h3
    apply (le_div_iff₀ (by linarith : 0 < z)).mpr
    linarith only [mul_nonneg (sub_nonneg.mpr h3) (show 0 ≤ z-2 by linarith)]
  linarith only [aux x x3, aux y y3,
    mul_nonneg (sub_nonneg.mpr x3) (sub_nonneg.mpr y3)]

noncomputable def price210 (x : ℝ) : ℝ := if x = 1 then 20 else if x = 2 then 56/5 else 24/x

theorem large210 {x : ℝ} (h : 3 ≤ x) : price210 x = 24/x := by
  simp only [price210, ite_eq_right (show x ≠ 1 by linarith), ite_eq_right (show x ≠ 2 by linarith)]

theorem degree210 (x y : ℝ) (hx : discrete x) (hy : discrete y) (ho : x ≤ y) :
    20 ≤ (x-1)*(y-1)+price210 x+price210 y := by
  have x1 := ge_one hx
  have yp : 0 < y := by linarith
  rcases x1.eq_or_lt with h|h
  · have hy' : 0 < price210 y := by unfold price210; split_ifs <;> positivity
    rw [← h, show price210 1 = 20 by simp [price210]]
    linarith
  have x2 := split2 hx h
  have y2 := split2 hy (by linarith)
  rcases x2.eq_or_lt with h2|h2
  · rw [← h2, show price210 2 = 56/5 by norm_num [price210]]
    rcases y2.eq_or_lt with h3|h3
    · rw [← h3]; norm_num [price210]
    rw [large210 (split3 hy h3)]
    field_simp
    linarith only [(nonnegative45 y (24/5) hy (by norm_num) (by norm_num)).2]
  have x3 := split3 hx h2
  have y3 : 3 ≤ y := by linarith
  rw [large210 x3, large210 y3]
  have aux : ∀ z : ℝ, 3 ≤ z → discrete z → 14-2*z ≤ 24/z := by
    intro z h3 hd
    apply (le_div_iff₀ (by linarith : 0 < z)).mpr
    linarith only [consecutive34 hd]
  linarith only [aux x x3 hx, aux y y3 hy,
    mul_nonneg (sub_nonneg.mpr x3) (sub_nonneg.mpr y3)]

noncomputable def priceBig (x : ℝ) : ℝ := if x = 1 then 27 else if x = 2 then 16 else 36/x

theorem largeBig {x : ℝ} (h : 3 ≤ x) : priceBig x = 36/x := by
  simp only [priceBig, ite_eq_right (show x ≠ 1 by linarith), ite_eq_right (show x ≠ 2 by linarith)]

theorem degreeBig (x y : ℝ) (hx : discrete x) (hy : discrete y) (ho : x ≤ y) :
    27 ≤ (x-1)*(y-1)+priceBig x+priceBig y := by
  have x1 := ge_one hx
  have yp : 0 < y := by linarith
  rcases x1.eq_or_lt with h|h
  · have hy' : 0 < priceBig y := by unfold priceBig; split_ifs <;> positivity
    rw [← h, show priceBig 1 = 27 by simp [priceBig]]
    linarith
  have x2 := split2 hx h
  have y2 := split2 hy (by linarith)
  rcases x2.eq_or_lt with h2|h2
  · rw [← h2, show priceBig 2 = 16 by norm_num [priceBig]]
    rcases y2.eq_or_lt with h3|h3
    · rw [← h3]; norm_num [priceBig]
    rw [largeBig (split3 hy h3)]
    field_simp
    linarith only [sq_nonneg (y-6)]
  have x3 := split3 hx h2
  have y3 : 3 ≤ y := by linarith
  rw [largeBig x3, largeBig y3]
  rcases x3.eq_or_lt with h3|h3
  · rw [← h3]
    field_simp
    linarith only [(nonnegative45 y (9/2) hy (by norm_num) (by norm_num)).1]
  have x4 := split4 hx h3
  have y4 : 4 ≤ y := by linarith
  have aux : ∀ z : ℝ, 4 ≤ z → discrete z → 21-3*z ≤ 36/z := by
    intro z h4 hd
    apply (le_div_iff₀ (by linarith : 0 < z)).mpr
    linarith only [consecutive34 hd]
  linarith only [aux x x4 hx, aux y y4 hy,
    mul_nonneg (sub_nonneg.mpr x4) (sub_nonneg.mpr y4)]

theorem cost_join (b k u v fu fv fuv : ℝ) (h : 2 ≤ u*v)
    (hk : 0 ≤ k) (hbk : b ≤ 2*k) (hf : fuv ≤ fu+fv) :
    (b-fu)+(b-fv) ≤ b-fuv+k*(u*v) := by
  linarith only [hbk,hf,mul_le_mul_of_nonneg_left h hk]

theorem cost_single (b k f1 f2 : ℝ) (h : k = b-2*f1+f2) :
    (b-f1)+(b-f1) = b-f2+k := by linarith

theorem local_weight (q t : ℝ) (hq : 1 < q) (ht : 0 < t) :
    (t/q)*(q/(q-1))*((t-1)/t) + ((q-t)/q)*(q/(q-1)) = 1 := by
  have hqp : 0 < q := by linarith
  have hqm : 0 < q-1 := by linarith
  field_simp
  ring

theorem implication30 (T P : ℝ) (h : 1.709762 ≤ T+37.855079*P)
    (hu : T ≤ 1.52) : 0.005 < P := by linarith

theorem implication210 (T P : ℝ) (h : 1.970942 ≤ T+244.744668*P)
    (hu : T ≤ 1.27) : 0.00286 < P := by linarith

theorem root_defect (v : ℝ) :
    v^3-1-3/2*(v^2-1) = (v-1)^2*(v+1/2) := by ring

theorem root_ratio (v : ℝ) (hv : 0 ≤ v) :
    (v+1)^2 / (v+1/2) ≤ v+2 := by
  rw [div_le_iff₀ (by positivity : 0 < v+1/2)]
  linarith

theorem root_stability (a b d m T : ℝ) (h : a^2+b^2 ≤ T)
    (hs : 8*m^2 ≤ (a+b)^2) (hm : d^2 ≤ 3*(m-1)) :
    4*(1+d^2/3)^2 ≤ T := by
  have he : 1+d^2/3 ≤ m := by linarith
  have hn : 0 ≤ 1+d^2/3 := by positivity
  have hh := mul_self_le_mul_self hn he
  linarith only [hh,hs,h,sq_nonneg (a-b)]

#print axioms root_defect
#print axioms root_ratio
#print axioms root_stability
#print axioms positive_integral
#print axioms ge_one
#print axioms split2
#print axioms split3
#print axioms split4
#print axioms consecutive34
#print axioms nonnegative45
#print axioms degree30
#print axioms large210
#print axioms degree210
#print axioms largeBig
#print axioms degreeBig
#print axioms cost_join
#print axioms cost_single
#print axioms local_weight
#print axioms implication30
#print axioms implication210
end FixedCornerChecks
