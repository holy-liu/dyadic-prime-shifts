import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Finite steps in JOINT_CHANNELS.md and MARKED_SQUARE.md. -/
set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace JointChannelChecks

def tent (a b t : ℝ) := max 0 (min a (min t (a+b-t)))

/-- Two successive differences of a positive part. -/
theorem hinge (a b t : ℝ) (ha : 0 ≤ a) (hab : a ≤ b) :
    max 0 t - max 0 (t-a) - max 0 (t-b) + max 0 (t-a-b) = tent a b t := by
  unfold tent
  by_cases h0 : t ≤ 0
  · rw [max_eq_left h0, max_eq_left (show t-a ≤ 0 by linarith),
        max_eq_left (show t-b ≤ 0 by linarith),
        max_eq_left (show t-a-b ≤ 0 by linarith),
        min_eq_left (show t ≤ a+b-t by linarith),
        min_eq_right (show t ≤ a by linarith), max_eq_left h0]
    ring
  rw [max_eq_right (show 0 ≤ t by linarith)]
  by_cases h1 : t ≤ a
  · rw [max_eq_left (show t-a ≤ 0 by linarith),
        max_eq_left (show t-b ≤ 0 by linarith),
        max_eq_left (show t-a-b ≤ 0 by linarith),
        min_eq_left (show t ≤ a+b-t by linarith), min_eq_right h1,
        max_eq_right (show 0 ≤ t by linarith)]
    ring
  rw [max_eq_right (show 0 ≤ t-a by linarith)]
  by_cases h2 : t ≤ b
  · rw [max_eq_left (show t-b ≤ 0 by linarith),
        max_eq_left (show t-a-b ≤ 0 by linarith),
        min_eq_left (show a ≤ min t (a+b-t) from le_min (by linarith) (by linarith)),
        max_eq_right ha]
    ring
  rw [max_eq_right (show 0 ≤ t-b by linarith),
      min_eq_right (show a+b-t ≤ t by linarith),
      min_eq_right (show a+b-t ≤ a by linarith)]
  by_cases h3 : t ≤ a+b
  · rw [max_eq_left (show t-a-b ≤ 0 by linarith),
        max_eq_right (show 0 ≤ a+b-t by linarith)]
    ring
  · rw [max_eq_right (show 0 ≤ t-a-b by linarith),
        max_eq_left (show a+b-t ≤ 0 by linarith)]
    ring

theorem complement (a b t : ℝ) : tent a b (a+b-t) = tent a b t := by
  unfold tent
  rw [sub_sub_cancel, min_comm (a+b-t) t]

theorem six_partition (singles pairs : ℝ) :
    2*(0-singles+2*pairs-singles+0) = 4*(pairs-singles) := by ring

theorem one_mark (w : ℝ) :
    1-1/2-max 0 (w-1/2) = 1-max (1/2) w := by
  rcases le_total w (1/2) with h|h
  · rw [max_eq_left (sub_nonpos.mpr h), max_eq_left h]
    ring
  · rw [max_eq_right (sub_nonneg.mpr h), max_eq_right h]
    ring

theorem many_marks (k : ℝ) (hk : 2 ≤ k) :
    1-k/2+max 0 (k/2-1) = 0 := by
  rw [max_eq_right (show 0 ≤ k/2-1 by linarith)]
  ring

/-- A scalar consequence of the two-profile square comparison. -/
theorem gram (m n u z : ℝ)
    (h : ∀ t : ℝ, m+2*t*n+t^2*u ≤ 4+2*t*z+4*t^2)
    (hu : 0 ≤ u) : m+(z-n)^2/4 ≤ 4 := by
  have hv := mul_nonneg (sq_nonneg ((n-z)/4)) hu
  linarith only [h ((n-z)/4), hv]

theorem determinant (a f x y : ℝ) :
    a*(a+x+y+f)-(a+x)*(a+y) = a*f-x*y := by ring

/-- The two directional deviations are measured in common and opposite signs. -/
theorem energies (u v : ℝ) :
    ((u+v)/2)^2+((u-v)/2)^2 = (u^2+v^2)/2 := by ring

theorem simultaneous (x y c l r : ℝ)
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hl : x+l ≤ c) (hr : y+r ≤ c) :
    x*y + ((x-y)/2)^2 ≤ (c-(l+r)/2)^2 := by
  have h : (x+y)/2 ≤ c-(l+r)/2 := by linarith
  have h0 : 0 ≤ (x+y)/2 := by linarith
  nlinarith only [mul_self_le_mul_self h0 h]

theorem tail_window (a t x p n c g v w z : ℝ)
    (hid : a+x = 2+t+p-n) (hl : c+p+n ≤ x+v*a)
    (hu : x+w*a+p+n+z ≤ g) :
    c-2+(1-v)*a+2*n ≤ t ∧ t ≤ g-2+(1-w)*a-2*p-z := by
  constructor <;> linarith

theorem forced_product (x y c p n : ℝ)
    (hc : 0 ≤ c) (hp : 0 ≤ p) (hn : 0 ≤ n)
    (hx : c+p ≤ x) (hy : c+n ≤ y) :
    c^2+c*(p+n)+p*n ≤ x*y := by
  nlinarith only [mul_le_mul hx hy (by linarith : 0 ≤ c+n) (by linarith : 0 ≤ x)]

theorem constants :
    (0.7214:ℝ)^2 = 0.52041796 ∧ (0.485809:ℝ) < 0.52041796 ∧
    16*(3.53296:ℝ)^2 < 199.709 := by norm_num

/-- Rank-one parity perturbation in the P,B table. -/
theorem parity_table (b d : ℝ) :
    16*((1-d)*((1-d)*b^2)-((1+d)*b)*((1+d)*b)) = -64*d*b^2 := by ring

theorem parity_interval (d : ℝ) (hd : 0 ≤ d) (he : d ≤ 1) :
    0 ≤ 1-d ∧ 0 ≤ 1+d ∧ 1+d ≤ 2 := by
  constructor
  · linarith
  constructor <;> linarith

theorem parity_examples (b : ℝ) (hb : 1.38 < b) :
    -64*(1/250)*b^2 < -0.485809 ∧ -64*(1/200)*b^2 < -0.52041796 := by
  have h : 1.38^2 < b^2 := by
    nlinarith only [mul_pos (sub_pos.mpr hb) (show 0 < b+1.38 by linarith)]
  constructor <;> linarith only [h]

#print axioms parity_table
#print axioms parity_interval
#print axioms parity_examples
#print axioms hinge
#print axioms complement
#print axioms six_partition
#print axioms one_mark
#print axioms many_marks
#print axioms gram
#print axioms determinant
#print axioms energies
#print axioms simultaneous
#print axioms tail_window
#print axioms forced_product
#print axioms constants
end JointChannelChecks
