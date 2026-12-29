import Mathlib

/-!
Finite inequalities for the research note "Prime pairs at differences of powers of two".
The hypotheses of the analytic reductions remain external to this file.
The three groups cover the layer calculation, shift counts and Fourier clipping.
-/

set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace DyadicChecks
open Finset

/-! ## Layer bounds and the integer sum -/

theorem hh_polarize (x y a d : ℝ) :
    -(x*a+y*d) ≤ ((x-a)^2+(y-d)^2)/4 := by
  nlinarith only [sq_nonneg (x+a), sq_nonneg (y+d)]

theorem hh_entropy (s r h : ℝ)
    (hr : r^2 ≤ s) (hh : s+0.426*h ≤ 0.85392) :
    h/2 ≤ 1-(r^2-0.00192)/0.852 := by
  rw [le_sub_comm, div_le_iff₀ (by norm_num : (0:ℝ) < 0.852)]
  linarith

theorem hh_ratio (x a r p q : ℝ) (ha : 0 ≤ a) (h : r*(2*x-r) = a)
    (hq : r*q ≤ p) (ht : 0 < r) :
    r*p ≤ 2*x*p-a*q := by
  have hn : 0 ≤ 2*x-r := nonneg_of_mul_nonneg_right (h.symm ▸ ha) ht
  rw [← h]
  linarith only [mul_le_mul_of_nonneg_left hq hn]

theorem hh_mask (t h j k : ℝ) (ht : 0 < t)
    (hj : 2*t < j) (hh : h < 4*t) (hk : k ≤ h-j) :
    k < 2*t ∧ 2*t < j ∧ 0 < j := by
  exact ⟨by linarith, hj, by linarith⟩

theorem hh_word (s h t : ℝ) (hs : s+0.223*h ≤ 0.545522)
    (ht : 1/6 ≤ t) (hc : 0.099522+0.892*t < s) :
    h/4 < 2*t ∧ 2*t < 1-h/2 := by constructor <;> linarith

theorem hh_schur {ι : Type*} (A : Finset ι) (f : ι → ℝ) (K : ι → ι → ℝ)
    (hK : ∀ i ∈ A, ∀ j ∈ A, 0 ≤ K i j)
    (hs : ∀ i ∈ A, ∀ j ∈ A, K i j = K j i) :
    ∑ i ∈ A, ∑ j ∈ A, f i*f j*K i j ≤
      ∑ i ∈ A, f i^2*(∑ j ∈ A, K i j) := by
  have sym : ∑ i ∈ A, ∑ j ∈ A, f j^2*K i j =
      ∑ i ∈ A, f i^2*(∑ j ∈ A, K i j) := by
    rw [sum_comm]
    apply sum_congr rfl
    intro i hi
    rw [mul_sum]
    exact sum_congr rfl fun j hj => by rw [hs j hj i hi]
  have twice : ∑ i ∈ A, ∑ j ∈ A, 2*(f i*f j*K i j) ≤
      ∑ i ∈ A, ∑ j ∈ A, (f i^2*K i j + f j^2*K i j) := by
    refine sum_le_sum (fun i hi => sum_le_sum (fun j hj => ?_))
    linarith only [mul_nonneg (sq_nonneg (f i-f j)) (hK i hi j hj)]
  simp only [← mul_sum, sum_add_distrib] at twice
  linarith only [sym, twice]

theorem hh_positive_mass (m v q a d : ℝ) (hm : m^2 ≤ d*q)
    (hd : 0 ≤ d) (hq : q ≤ a*v) (hv : 0 ≤ v) (ha : 0 ≤ a) :
    2*m-v ≤ a*d := by
  have g : m^2 ≤ (a*d)*v := by
    linarith only [hm, mul_le_mul_of_nonneg_left hq hd]
  by_contra! h
  have x : 0 ≤ v+a*d := add_nonneg hv (mul_nonneg ha hd)
  nlinarith only [g, mul_pos (sub_pos.mpr h) (show 0 < 2*m+v+a*d by linarith only [x,h]),
    sq_nonneg (v-a*d)]

theorem hh_slice (s p q w : ℝ) (hp : p ≤ q) (hw : 0 ≤ w) :
    w*max (s-p) 0 ≤ (q-p)*(if p < s then w else 0) + w*max (s-q) 0 := by
  split
  · rename_i h
    rw [max_eq_left (by linarith : 0 ≤ s-p)]
    linarith only [mul_le_mul_of_nonneg_left (le_max_left (s-q) 0) hw]
  · rename_i h
    rw [max_eq_right (by linarith : s-p ≤ 0), max_eq_right (by linarith : s-q ≤ 0)]
    simp

def hhCost (p : ℕ) : List (ℕ × ℕ) → ℕ
  | [] => 0
  | (q,m) :: t => (q-p)*m + hhCost q t

def hhBounds (E : ℕ → ℝ) (p : ℕ) : List (ℕ × ℕ) → Prop
  | [] => E p ≤ 0
  | (q,m) :: t => E p ≤ (↑((q-p)*m) : ℝ) + E q ∧ hhBounds E q t

theorem hh_telescope (E : ℕ → ℝ) (p : ℕ) (l : List (ℕ × ℕ))
    (h : hhBounds E p l) : E p ≤ (hhCost p l : ℝ) := by
  induction l generalizing p with
  | nil => simpa [hhCost] using (show E p ≤ 0 from h)
  | cons a t ih =>
    rcases a with ⟨q,m⟩
    rw [hhBounds] at h
    rw [hhCost, Nat.cast_add]
    exact h.1.trans (add_le_add_right (ih q h.2) _)

def hhTable : List (ℕ × ℕ) :=
   [(141356, 4123000), (144855, 3594476), (148363, 3442978), (151879, 3300827),
    (155408, 3135237), (158950, 3047194), (162508, 3014660), (166080, 2960741),
    (169671, 2928666), (173283, 2881621), (176914, 2849973), (180571, 2818289),
    (184252, 2776634), (187963, 2745352), (191704, 2707266), (195481, 2676297),
    (199296, 2640772), (203153, 2606853), (207059, 2576239), (211021, 2543610),
    (215053, 2513061), (219185, 2481372), (223443, 2450279), (227703, 2420049),
    (231963, 2389621), (236223, 2359621), (240483, 2330105), (244743, 2300863),
    (248190, 2272171), (248934, 2024755), (251164, 1996583), (253394, 1967888),
    (255624, 1938549), (257854, 1908430), (260084, 1877384), (262314, 1845249),
    (264544, 1811846), (266774, 1776969), (269004, 1740387), (271234, 1701829),
    (273464, 1660985), (275694, 1617475), (277924, 1570846), (280154, 1520535),
    (282383, 1468300), (284614, 1416424), (286844, 1364940), (289074, 1313866),
    (291304, 1263218), (293534, 1213007), (295764, 1163230), (297994, 1113887),
    (300224, 1064973), (302454, 1016484), (304684, 968432), (306914, 920852),
    (309144, 873822), (311374, 827495), (313604, 782126), (315834, 738135),
    (318064, 696154), (320294, 657116), (322522, 622342)]

theorem hh_total : hhCost 0 hhTable = 974207096998 := by decide

theorem hh_contribution (E : ℕ → ℝ) (h : hhBounds E 0 hhTable) :
    E 0 / 10^12 < 0.97421 := by
  have ht := hh_telescope E 0 hhTable h
  rw [hh_total] at ht
  norm_num at ht
  linarith

theorem hh_gap (x y z : ℝ) (h : 1+x+y ≤ z)
    (hx : -0.97421 < x) : 0.02579 < z-y := by linarith

/-! ## Finite sets of shifts and multiplicities -/

theorem ps_gram {ι : Type*} [DecidableEq ι] (S : Finset ι)
    (f : ι → ι → ℝ) (a b : ℝ)
    (hd : ∀ i ∈ S, f i i ≤ a)
    (ho : ∀ i ∈ S, ∀ j ∈ S, i ≠ j → f i j ≤ b) (hb : 0 ≤ b) :
    (∑ i ∈ S, ∑ j ∈ S, f i j) ≤ S.card*a + (S.card : ℝ)^2*b := by
  calc
    _ ≤ ∑ i ∈ S, ∑ j ∈ S, ((if j = i then a else 0) + b) := by
      refine sum_le_sum (fun i hi => sum_le_sum (fun j hj => ?_))
      by_cases h : j = i
      · subst j
        simpa using (hd i hi).trans (le_add_of_nonneg_right hb)
      · simpa [h] using ho i hi j hj (Ne.symm h)
    _ = _ := by
      simp only [sum_add_distrib, sum_ite_eq', sum_const, nsmul_eq_mul]
      rw [sum_congr (s₂ := S) (g := fun _ => a) rfl
        (show ∀ i ∈ S, (if i ∈ S then a else 0) = a from fun _ h => by simp [h])]
      rw [sum_const, nsmul_eq_mul]
      ring

theorem ps_number (n c k d : ℝ) (hn : 0 < n) (hd : 0 < d)
    (h : (n*d)^2 ≤ k*n+c*n^2) (hs : c ≤ d^2/2) :
    n ≤ 2*k/d^2 := by
  rw [le_div_iff₀ (by positivity)]
  apply le_of_mul_le_mul_left _ hn
  linarith only [h,mul_le_mul_of_nonneg_right hs (sq_nonneg n)]

theorem ps_low (a b c e : ℝ) (ha : 0 ≤ a)
    (hb : b ≤ 0.97421) (hc : -0.0002 ≤ c) (he : -0.0002 ≤ e) :
    0.0253 < 1+a-b+c+e := by linarith

theorem ps_pattern (a b c d e : ℝ)
    (ha : a ≥ -0.0001) (hb : b ≤ 0.97421)
    (hc : c ≥ -0.0001) (hd : d ≥ -0.0002) (he : e ≥ -0.0002) :
    0.025 < 1+a-b+c+d+e := by linarith

theorem ps_bad {ι : Type*} (J : Finset ι) (E : Finset ℤ)
    (A : Finset ℕ) (P : ι → ℕ → ℤ) (k : ℕ)
    (h : ∀ j ∈ J, ∀ w ∈ E, (A.filter fun n => P j n = w).card ≤ k) :
    (A.filter fun n => ∃ j ∈ J, P j n ∈ E).card ≤ J.card*(E.card*k) := by
  let Q := fun j => E.biUnion (fun w => A.filter fun n => P j n = w)
  have sub : (A.filter fun n => ∃ j ∈ J, P j n ∈ E) ⊆ J.biUnion Q := by
    intro n hn
    obtain ⟨ha,j,hj,hq⟩ := mem_filter.mp hn
    exact mem_biUnion.mpr ⟨j,hj,mem_biUnion.mpr ⟨P j n,hq,mem_filter.mpr ⟨ha,rfl⟩⟩⟩
  calc
    _ ≤ (J.biUnion Q).card := card_le_card sub
    _ ≤ ∑ j ∈ J, (Q j).card := card_biUnion_le
    _ ≤ ∑ _j ∈ J, E.card*k := by
      refine sum_le_sum (fun j hj => ?_)
      calc
        _ ≤ ∑ w ∈ E, (A.filter fun n => P j n = w).card := card_biUnion_le
        _ ≤ ∑ _w ∈ E, k := sum_le_sum (fun w hw => h j hj w hw)
        _ = _ := by simp
    _ = _ := by simp

theorem ps_dilate (D G J : Finset ℕ) (hJ : ∀ j ∈ J, 0 < j)
    (h : ∀ d ∈ D, ∃ j ∈ J, d*j ∈ G) :
    D.card ≤ J.card*G.card := by
  let Q := fun j => D.filter (fun d => d*j ∈ G)
  have sub : D ⊆ J.biUnion Q := by
    intro d hd
    obtain ⟨j,hj,hg⟩ := h d hd
    exact mem_biUnion.mpr ⟨j,hj,mem_filter.mpr ⟨hd,hg⟩⟩
  calc
    _ ≤ (J.biUnion Q).card := card_le_card sub
    _ ≤ ∑ j ∈ J, (Q j).card := card_biUnion_le
    _ ≤ ∑ _j ∈ J, G.card := by
      refine sum_le_sum (fun j hj => ?_)
      exact card_le_card_of_injOn (fun d => d*j)
        (fun _ hd => (mem_filter.mp hd).2)
        (fun _ _ _ _ he => Nat.eq_of_mul_eq_mul_right (hJ j hj) he)
    _ = _ := by simp

theorem ps_survive (n k g a b : ℕ)
    (h : n ≤ 2*k*g) (h' : g ≤ a+b) (h'' : 4*k*b ≤ n) :
    n ≤ 4*k*a := by
  have h₀ := Nat.mul_le_mul_left (2*k) h'
  nlinarith only [h,h₀,h'']

theorem ps_fejer (w u v : ℝ) (hw : 0 ≤ w) (hv : 0 ≤ v) (hv' : v ≤ 1) :
    -(w*(u*v)) ≤ w*max (-u) 0 := by
  rw [← mul_neg]
  apply mul_le_mul_of_nonneg_left _ hw
  by_cases h : 0 ≤ u
  · exact (neg_nonpos.mpr (mul_nonneg h hv)).trans (le_max_right _ _)
  · have h' : 0 ≤ -u := by linarith
    rw [← neg_mul]
    exact (mul_le_of_le_one_right h' hv').trans (le_max_left _ _)

theorem ps_many (p c : ℝ) (hl : 0.0253 ≤ c) (hu : c ≤ 0.001+5*p) :
    0.0048 < p := by linarith

theorem ps_common {ι κ : Type*} (S : Finset ι) (A : Finset κ) (f : ι → κ → ℝ)
    (d : ℝ) (h : (∑ i ∈ S, ∑ j ∈ A, f i j ^ 2) < S.card*d^2) :
    ∃ i ∈ S, ∀ j ∈ A, |f i j| < |d| := by
  by_contra! hn
  have h' : ∑ _i ∈ S, d^2 ≤ ∑ i ∈ S, ∑ j ∈ A, f i j^2 := by
    refine sum_le_sum (fun i hi => ?_)
    obtain ⟨j,hj,hf⟩ := hn i hi
    have e := pow_le_pow_left₀ (abs_nonneg d) hf 2
    rw [sq_abs,sq_abs] at e
    exact e.trans (single_le_sum (f := fun j => f i j^2) (fun _ _ => sq_nonneg _) hj)
  rw [sum_const,nsmul_eq_mul] at h'
  exact h.not_ge h'

/-! ## Clipping and the off-zero correction -/

theorem cb_clip (x d : ℝ) (hd : 0 ≤ d) :
    x = min d (max (-d) x) + max (x-d) 0 - max (-x-d) 0 := by
  rcases le_total x (-d) with hl|hl
  · rw [max_eq_left hl, min_eq_right (by linarith : -d ≤ d),
        max_eq_right (by linarith : x-d ≤ 0), max_eq_left (by linarith : 0 ≤ -x-d)]
    ring
  rw [max_eq_right hl, max_eq_right (by linarith : -x-d ≤ 0)]
  rcases le_total x d with hh|hh
  · rw [min_eq_right hh, max_eq_right (by linarith : x-d ≤ 0)]
    ring
  rw [min_eq_left hh, max_eq_left (by linarith : 0 ≤ x-d)]
  ring

theorem cb_clamp (x d : ℝ) (hd : 0 ≤ d) :
    |min d (max (-d) x)| ≤ d := by
  rw [abs_le]
  exact ⟨le_min (by linarith) (le_max_left _ _), min_le_left _ _⟩

theorem cb_off {ι : Type*} (H : Finset ι) (a : ι → ℝ) (b : ℝ) (hb : 0 ≤ b)
    (f : ι → ι → ℝ) (hf : ∀ i ∈ H, ∀ j ∈ H, f i j ≤ b * |a i| * |a j|) :
    (∑ i ∈ H, ∑ j ∈ H, f i j) ≤ b * H.card * (∑ i ∈ H, a i ^ 2) := by
  have hs : (∑ i ∈ H, |a i|)^2 ≤ H.card * (∑ i ∈ H, a i ^ 2) := by
    simpa using sum_mul_sq_le_sq_mul_sq H (fun _ => (1:ℝ)) (fun i => |a i|)
  calc
    _ ≤ ∑ i ∈ H, ∑ j ∈ H, b * |a i| * |a j| :=
        sum_le_sum fun i hi => sum_le_sum fun j hj => hf i hi j hj
    _ = b * (∑ i ∈ H, |a i|)^2 := by
        simp only [← mul_sum, ← sum_mul, sq, mul_assoc]
    _ ≤ _ := by rw [mul_assoc]; exact mul_le_mul_of_nonneg_left hs hb

theorem cb_dual {ι : Type*} (H : Finset ι) (v : ι → ℝ) (c : ℝ)
    (h : ∀ a : ι → ℝ, (∑ i ∈ H, a i * v i)^2 ≤ c * (∑ i ∈ H, a i^2)) :
    (∑ i ∈ H, v i^2) ≤ c ∨ (∑ i ∈ H, v i^2) = 0 := by
  have hh := h v
  simp only [← sq] at hh
  have hn : 0 ≤ ∑ i ∈ H, v i^2 := sum_nonneg (fun _ _ => sq_nonneg _)
  rcases hn.eq_or_lt with he|ht
  · exact Or.inr he.symm
  left
  rw [sq] at hh
  exact le_of_mul_le_mul_right hh ht

theorem cb_nozero (n k p : ℕ) (h : 2*k ≤ n-1) (hp : n=2*p) (hn : 0<n) :
    k+1 ≤ p := by omega

theorem cb_shell (x y r : ℝ) (h : x^2 + y ≤ r^2) :
    y ≤ 2*r*(x+r) := by nlinarith only [h,sq_nonneg (x+r)]

theorem cb_combine (p n q x y : ℝ)
    (hq : 1.278473+0.500343*0.693147*0.02714/2 ≤ q)
    (hid : p+n = q+x) (hy : 0 ≤ y)
    (hb : x^2+y ≤ (5*(1-0.500343)/2)^2) :
    0.0340367+0.400274*y < p+n := by
  have hl := cb_shell x y _ hb
  linarith

theorem cb_signed (p a x n q c y : ℝ)
    (ha : a ≤ 0.974207096998)
    (hid : p = 1-a+x+q-n) (hc : 0 < c)
    (hb : x^2+y ≤ (c/2)^2) :
    0.025792903002 - c/2 + y/c ≤ p+n-q := by
  have hl := cb_shell x y _ hb
  rw [← le_sub_iff_add_le', div_le_iff₀ hc]
  nlinarith only [hl, mul_le_mul_of_nonneg_right ha hc.le,
                  congrArg (fun z : ℝ => z*c) hid]

theorem cb_sample (p a x n q y : ℝ)
    (ha : a ≤ 0.974207096998)
    (hid : p = 1-a+x+q-n)
    (hb : x^2+y ≤ (0.05/2)^2) :
    0.0007929 + 20*y < p+n-q := by
  have hl := cb_shell x y _ hb
  linarith only [ha, hid, hl]

theorem cb_flat (x y d D : ℝ) (h : x^2+y ≤ d^2) (hu : x ≤ -D)
    (hD : 0 ≤ D) : y ≤ d^2-D^2 := by
  nlinarith only [h, mul_nonneg (sub_nonneg.mpr hu) (show 0 ≤ D-x by linarith)]

theorem cb_gap (z w m : ℝ) (hz : z^2 ≤ m*w) (hw : w ≤ z)
    (hz' : 0 < z) (hm : 0 ≤ m) : z ≤ m := by
  rw [sq] at hz
  exact le_of_mul_le_mul_right (hz.trans (mul_le_mul_of_nonneg_left hw hm)) hz'

end DyadicChecks

#print axioms DyadicChecks.hh_polarize
#print axioms DyadicChecks.hh_entropy
#print axioms DyadicChecks.hh_ratio
#print axioms DyadicChecks.hh_mask
#print axioms DyadicChecks.hh_word
#print axioms DyadicChecks.hh_schur
#print axioms DyadicChecks.hh_positive_mass
#print axioms DyadicChecks.hh_slice
#print axioms DyadicChecks.hh_telescope
#print axioms DyadicChecks.hh_total
#print axioms DyadicChecks.hh_contribution
#print axioms DyadicChecks.hh_gap
#print axioms DyadicChecks.ps_gram
#print axioms DyadicChecks.ps_number
#print axioms DyadicChecks.ps_low
#print axioms DyadicChecks.ps_pattern
#print axioms DyadicChecks.ps_bad
#print axioms DyadicChecks.ps_dilate
#print axioms DyadicChecks.ps_survive
#print axioms DyadicChecks.ps_fejer
#print axioms DyadicChecks.ps_many
#print axioms DyadicChecks.ps_common
#print axioms DyadicChecks.cb_clip
#print axioms DyadicChecks.cb_clamp
#print axioms DyadicChecks.cb_off
#print axioms DyadicChecks.cb_dual
#print axioms DyadicChecks.cb_nozero
#print axioms DyadicChecks.cb_shell
#print axioms DyadicChecks.cb_combine
#print axioms DyadicChecks.cb_signed
#print axioms DyadicChecks.cb_sample
#print axioms DyadicChecks.cb_flat
#print axioms DyadicChecks.cb_gap
