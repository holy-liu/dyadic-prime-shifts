import Init

/-!
An integer certificate for the directed seven-point bound.
Each hexadecimal constant stores 81 unsigned 16-bit entries in row-major
order, starting with the least significant digit block. The offset is 4096
per entry. All reductions use the Lean kernel.
-/
set_option autoImplicit false
set_option relaxedAutoImplicit false

namespace SevenPointChecks

def entry (p x y : Nat) : Nat :=
  (p >>> (16 * (9*x+y))) % 65536

def t01 (x y : Nat) : Nat :=
  entry 0x10001000143a100010003368143a33685de3100013da10001d7a1000360e21b440e266440bc60bc609201d7a1000355e19a043fa695c10001d7a21b413da100040e21000360e6644100014171a2c141710003c7b1a2c3c7b100010001000143a21b4108d33681dda3d0810000bc61d7a19a00bc6100043fa0920355e695c100021b41dda1000108d3d08143a3368100010001000192e100010001000192e10001000 x y

def t12 (x y : Nat) : Nat :=
  entry 0x100015e91fd015e9100020e71fd020e72f63100010151645239a10001fcb346f1ed92af710001000100030be1d2c24b2497e490c42841000239a346f101510001ed916451fcb2af710001a521f661a52100010001f66100010001000100016303bea25191dd23bea30be24f4100030be497e10001d2c490c100024b2428410003bea3bea1000251930be16301dd224f4100010001000100010001000100010001000 x y

def t23 (x y : Nat) : Nat :=
  entry 0x10001000490c10001000448b490c448b100010002cfa350e3941565a10005ac843263f700b0c11221122255442d92ef44aa032fe277a100039415ac82cfa565a4326350e10003f70100034c93cdd34c9598535d13cdd35d11000118c10001000395646d12dd23a8a27e41cb80b0c25544aa0112242d932fe11222ef4277a118c39563a8a100046d127e410002dd21cb810000ecc10000ecc10001000100010001000 x y

def t34 (x y : Nat) : Nat :=
  entry 0x10001cb8277a1cb810003f70277a3f70100010002dd22ef427e435d1100032fe4326448b1000100011223a8a3cdd350e4aa05ac8490c100027e432fe2dd235d143262ef41000448b100046d142d946d15985565a42d9565a10000ecc10001122395634c92cfa25543941100010003a8a4aa010003cdd5ac81122350e490c0ecc39562554100034c9394111222cfa10001000118c0b0c118c100010000b0c10001000 x y

def t45 (x y : Nat) : Nat :=
  entry 0x100024f4428424f410002af742842af72f6310001dd224b230be10001fcb490c1ed920e71000163010003bea1f661645497e346f1fd0100030be490c1dd210001ed924b21fcb20e7100025191d2c2519100010001d2c100010001000100010003bea1a52101530be239a15e910003bea497e16301f66346f100016451fd010003bea30be10001a52239a1000101515e9100010001000100010001000100010001000 x y

def t56 (x y : Nat) : Nat :=
  entry 0x10001000695c100010006644695c66445de310003368355e3d083c7b360e43fa40e23368192e143a09201dda1a2c100019a021b4143a10003d0843fa33683c7b40e2355e360e33681000108d1000108d10001000100010001000100010000bc621b4141713da1d7a1d7a1000192e1dda19a0143a1a2c21b409201000143a100021b41d7a100014171d7a0bc613da1000100010000bc61000100010000bc610001000 x y

def t02 (x y : Nat) : Nat :=
  entry 0x1000100010001000100033d1100033d1100010001000100024cc108f30b02bac42644f1c100004d4100026b018a343f033c04a785730100024cc2bac1000108f4264100030b04f1c1000100010001000100033d1100033d1100010001000100026b01c5f3dc026b040bd5100100026b033c004d418a34a78100043f05730100026b026b010001c5f40bd10003dc05100100010001000100010001000100010001000 x y

def t13 (x y : Nat) : Nat :=
  entry 0x10001e7c29fd1e7c2eba4e1029fd4e108c8c1000405138ff1aaa38835167559d6ae99b0d1000100015be3fde2329523a5ca45ccc8c1010001aaa559d405138836ae938ff51679b0d100032782b26327825db10002b26100081650ce8100010002790184c459c1d263e2265f010003fde5ca4100023295ccc15be523a8c100ce827901d261000184c3e221000459c65f0100010001000100010001000100010001000 x y

def t24 (x y : Nat) : Nat :=
  entry 0x100010e42a2010e4100010002a2010001000100010001630118c1000100043e834f41000100010001000118c1c4d16304bfc43e82a201000118c43e81000100034f4163010001000100016f91c4d16f9100010001c4d10001000100010001000118c16f91000118c118c10e41000118c4bfc10001c4d43e8100016302a201000118c118c100016f9118c1000100010e4100010001000100010001000100010001000 x y

def t35 (x y : Nat) : Nat :=
  entry 0x100065f08c1065f081659b0d8c109b0d8c8c1000459c523a3e22100051675ccc6ae94e101000100015be1d262b2638ff5ca4559d29fd10003e225ccc459c10006ae9523a51674e101000184c2329184c25db3883232938832eba1000100010002790327840513fde1aaa1e7c10001d265ca410002b26559d15be38ff29fd100027903fde100032781aaa100040511e7c10000ce810000ce810001000100010001000 x y

def t46 (x y : Nat) : Nat :=
  entry 0x100051005730510010004f1c57304f1c100010003dc043f040bd33d130b04a78426433d110001000100026b01000100033c02bac1000100040bd4a783dc033d1426443f030b033d110001c5f18a31c5f1000108f18a3108f10001000100004d426b01000100026b024cc1000100026b033c0100010002bac100010001000100026b026b01000100024cc04d410001000100010001000100010001000100010001000 x y

def t04 (x y : Nat) : Nat :=
  entry 0x100010002a8a1000489013a92a8a13a9560e10001b2c13181000100010001d10220c3688100010001000100032ce10002524220c3688100010001d101b2c1000220c13181000368810001f9321771f934890267321772673100011f6100013da11f63ba418d620ea10003f5e100010002524100032ce220c10001000368811f611f620ea10003ba4100013da18d63f5e100010ca100010ca10001000100010001000 x y

def t15 (x y : Nat) : Nat :=
  entry 0x1000429d46e1429d7731100046e1100010001000283c1318100043e410002340265810001000100010001b2c41e813182d38234046e1100010002340283c43e42658131810001000100046e441e846e4100043e441e843e47731100010001000100046e4283c1b2c1000429d10001b2c2d38100041e823401000131846e1100010001b2c100046e410001000283c429d100010001000100010001000100010001000 x y

def t26 (x y : Nat) : Nat :=
  entry 0x10003f5e36883f5e1000368836883688560e100018d61000100026731000220c220c13a9100013da100020ea2177131825241d102a8a10001000220c18d62673220c1000100013a910003ba432ce3ba44890100032ce1000489010ca1000100011f61f931b2c100010001000100020ea252413da21771d10100013182a8a10ca11f6100010001f93100010001b2c1000100011f6100011f610001000100010001000 x y

def score (x y : Nat) : Nat :=
  max (min (x%3) (2-y%3)) (min (x/3) (2-y/3))

def pairTotal (x y : Nat) : Nat :=
    t01 x y +
    t12 x y +
    t23 x y +
    t34 x y +
    t45 x y +
    t56 x y +
    t02 x y +
    t13 x y +
    t24 x y +
    t35 x y +
    t46 x y +
    t04 x y +
    t15 x y +
    t26 x y

def wordTotal (a b c d e f g : Nat) : Nat :=
    t01 a b +
    t12 b c +
    t23 c d +
    t34 d e +
    t45 e f +
    t56 f g +
    t02 a c +
    t13 b d +
    t24 c e +
    t35 d f +
    t46 e g +
    t04 a e +
    t15 b f +
    t26 c g

def allNine (p : Nat → Bool) : Bool :=
  p 0 && p 1 && p 2 && p 3 && p 4 && p 5 && p 6 && p 7 && p 8

def topNine (p : Nat → Nat) : Nat :=
  max (p 0) (max (p 1) (max (p 2) (max (p 3) (max (p 4) (max (p 5) (max (p 6) (max (p 7) (p 8))))))))

theorem allNine_spec {p : Nat → Bool} (h : allNine p = true) (x : Nat) (hx : x < 9) :
    p x = true := by
  simp only [allNine, Bool.and_eq_true] at h
  have cases : x = 0 ∨ x = 1 ∨ x = 2 ∨ x = 3 ∨ x = 4 ∨ x = 5 ∨ x = 6 ∨ x = 7 ∨ x = 8 := by omega
  rcases cases with h0|h0|h0|h0|h0|h0|h0|h0|h0 <;> subst x <;> simp_all

theorem topNine_bound (p : Nat → Nat) (x : Nat) (hx : x < 9) :
    p x ≤ topNine p := by
  suffices h : ∀ z, topNine p ≤ z → p x ≤ z from h (topNine p) (Nat.le_refl _)
  intro z hz
  simp only [topNine, Nat.max_le] at hz
  have cases : x = 0 ∨ x = 1 ∨ x = 2 ∨ x = 3 ∨ x = 4 ∨ x = 5 ∨ x = 6 ∨ x = 7 ∨ x = 8 := by omega
  rcases cases with h0|h0|h0|h0|h0|h0|h0|h0|h0 <;> subst x <;> omega

def leftStar (b c e a : Nat) : Nat := t01 a b + t02 a c + t04 a e
def midStar (b c e f d : Nat) : Nat := t23 c d + t34 d e + t13 b d + t35 d f
def rightStar (c e f g : Nat) : Nat := t56 f g + t46 e g + t26 c g

def cap (b c e f : Nat) : Nat :=
  topNine (leftStar b c e) + topNine (midStar b c e f) + topNine (rightStar c e f) +
    t12 b c + t45 e f + t24 c e + t15 b f

def checkRow (b : Nat) : Bool :=
  allNine (fun c => allNine (fun e => allNine (fun f => decide (cap b c e f ≤ 163824))))

set_option maxHeartbeats 4000000 in
theorem pair_identity (x y : Nat) (hx : x < 9) (hy : y < 9) :
    pairTotal x y = 77792 * score x y + 57344 := by
  have h : allNine (fun a => allNine (fun b =>
      decide (pairTotal a b = 77792 * score a b + 57344))) = true := by decide +kernel
  exact of_decide_eq_true (allNine_spec (allNine_spec h x hx) y hy)

set_option maxHeartbeats 48000000 in
theorem all_rows : allNine checkRow = true := by decide +kernel

theorem cap_bound (b c e f : Nat) (hb : b < 9) (hc : c < 9) (he : e < 9) (hf : f < 9) :
    cap b c e f ≤ 163824 := by
  have h := allNine_spec all_rows b hb
  unfold checkRow at h
  exact of_decide_eq_true (allNine_spec (allNine_spec (allNine_spec h c hc) e he) f hf)

theorem decompose (a b c d e f g : Nat) :
    wordTotal a b c d e f g =
    leftStar b c e a + midStar b c e f d + rightStar c e f g +
      t12 b c + t45 e f + t24 c e + t15 b f := by
  unfold wordTotal leftStar midStar rightStar
  omega

theorem word_bound (a b c d e f g : Nat) (ha : a < 9) (hb : b < 9) (hc : c < 9)
    (hd : d < 9) (he : e < 9) (hf : f < 9) (hg : g < 9) :
    wordTotal a b c d e f g ≤ 163824 := by
  rw [decompose]
  have h := cap_bound b c e f hb hc he hf
  unfold cap at h
  have l := topNine_bound (leftStar b c e) a ha
  have m := topNine_bound (midStar b c e f) d hd
  have r := topNine_bound (rightStar c e f) g hg
  omega

theorem clear_offset (s mass total : Nat)
    (h : total = 77792*s + 57344*mass) (ub : total ≤ 163824*mass) :
    884*s ≤ 2*605*mass := by omega

def total : Nat → (Nat → Nat) → Nat
  | 0, _ => 0
  | n + 1, f => total n f + f n

theorem total_add (n : Nat) (f g : Nat → Nat) :
    total n (fun i => f i + g i) = total n f + total n g := by
  induction n with
  | zero => rfl
  | succ n ih => simp only [total, ih]; omega

theorem total_scale (n a : Nat) (f : Nat → Nat) :
    total n (fun i => a * f i) = a * total n f := by
  induction n with
  | zero => simp [total]
  | succ n ih => simp only [total, ih, Nat.mul_add]

theorem total_const (n a : Nat) :
    total n (fun _ => a) = a * n := by
  induction n with
  | zero => simp [total]
  | succ n ih => simp only [total, ih, Nat.mul_succ]

theorem total_mono {n : Nat} {f g : Nat → Nat} (h : ∀ i, i < n → f i ≤ g i) :
    total n f ≤ total n g := by
  induction n with
  | zero => exact Nat.le_refl 0
  | succ n ih =>
    exact Nat.add_le_add (ih fun i hi => h i (by omega)) (h n (by omega))

theorem total_congr {n : Nat} {f g : Nat → Nat} (h : ∀ i, i < n → f i = g i) :
    total n f = total n g :=
  Nat.le_antisymm (total_mono fun i hi => Nat.le_of_eq (h i hi))
    (total_mono fun i hi => Nat.le_of_eq (h i hi).symm)

theorem total_swap (n m : Nat) (f : Nat → Nat → Nat) :
    total n (fun i => total m (fun j => f i j)) =
    total m (fun j => total n (fun i => f i j)) := by
  induction n with
  | zero => simp [total, total_const]
  | succ n ih => simp only [total, ih, total_add]

def digit (N k v : Nat) : Nat :=
  (if k < v then 1 else 0) + (if N ≤ k + v then 1 else 0)

theorem digit_le (N k v : Nat) : digit N k v ≤ 2 := by
  unfold digit
  split <;> split <;> omega

theorem digit_mono (N k x y : Nat) (h : x ≤ y) : digit N k x ≤ digit N k y := by
  unfold digit
  split <;> split <;> split <;> split <;> omega

theorem digit_complement (N k v : Nat) (hv : v ≤ N) :
    digit N k (N-v) = 2-digit N k v := by
  unfold digit
  split <;> split <;> split <;> split <;> omega

theorem digit_min (N k x y : Nat) :
    digit N k (min x y) = min (digit N k x) (digit N k y) := by
  rcases Nat.le_total x y with h|h
  · rw [Nat.min_eq_left h, Nat.min_eq_left (digit_mono N k x y h)]
  · rw [Nat.min_eq_right h, Nat.min_eq_right (digit_mono N k y x h)]

theorem digit_max (N k x y : Nat) :
    digit N k (max x y) = max (digit N k x) (digit N k y) := by
  rcases Nat.le_total x y with h|h
  · rw [Nat.max_eq_right h, Nat.max_eq_right (digit_mono N k x y h)]
  · rw [Nat.max_eq_left h, Nat.max_eq_left (digit_mono N k y x h)]

theorem digit_total_aux (N v n : Nat) :
    total n (fun k => digit N k v) = min n v + (n+v-N) - (v-N) := by
  induction n with
  | zero => simp [total]
  | succ n ih =>
    rw [total, ih]
    unfold digit
    split <;> split <;> omega

theorem digit_total (N v : Nat) (h : v ≤ N) :
    total N (fun k => digit N k v) = 2*v := by
  rw [digit_total_aux]
  omega

abbrev Profile := Nat × Nat

def valid (N : Nat) (p : Profile) : Prop := p.1 ≤ N ∧ p.2 ≤ N

def code (N k : Nat) (p : Profile) : Nat :=
  digit N k p.1 + 3 * digit N k p.2

def capacity (N : Nat) (p q : Profile) : Nat :=
  max (min p.1 (N-q.1)) (min p.2 (N-q.2))

theorem code_lt (N k : Nat) (p : Profile) : code N k p < 9 := by
  unfold code
  have a := digit_le N k p.1
  have b := digit_le N k p.2
  omega

theorem score_code (N k : Nat) (p q : Profile) (hq : valid N q) :
    score (code N k p) (code N k q) = digit N k (capacity N p q) := by
  have l (r : Profile) : code N k r % 3 = digit N k r.1 := by
    unfold code
    have := digit_le N k r.1
    omega
  have h (r : Profile) : code N k r / 3 = digit N k r.2 := by
    unfold code
    have := digit_le N k r.1
    omega
  unfold score capacity
  rw [l, l, h, h, digit_max, digit_min, digit_min,
      digit_complement N k q.1 hq.1, digit_complement N k q.2 hq.2]

theorem score_total (N : Nat) (p q : Profile) (hp : valid N p) (hq : valid N q) :
    total N (fun k => score (code N k p) (code N k q)) = 2 * capacity N p q := by
  simp only [score_code N _ p q hq]
  apply digit_total
  unfold capacity
  unfold valid at hp
  omega

/-- Each of the fourteen costs is compared to its average on edge (0,1). -/
def nearStationary (m err : Nat) (r : Nat → Nat → Nat) : Prop :=
    (total m (fun i => t01 (r i 0) (r i 1)) ≤
      total m (fun i => t01 (r i 0) (r i 1)) + err) ∧
    (total m (fun i => t12 (r i 0) (r i 1)) ≤
      total m (fun i => t12 (r i 1) (r i 2)) + err) ∧
    (total m (fun i => t23 (r i 0) (r i 1)) ≤
      total m (fun i => t23 (r i 2) (r i 3)) + err) ∧
    (total m (fun i => t34 (r i 0) (r i 1)) ≤
      total m (fun i => t34 (r i 3) (r i 4)) + err) ∧
    (total m (fun i => t45 (r i 0) (r i 1)) ≤
      total m (fun i => t45 (r i 4) (r i 5)) + err) ∧
    (total m (fun i => t56 (r i 0) (r i 1)) ≤
      total m (fun i => t56 (r i 5) (r i 6)) + err) ∧
    (total m (fun i => t02 (r i 0) (r i 1)) ≤
      total m (fun i => t02 (r i 0) (r i 2)) + err) ∧
    (total m (fun i => t13 (r i 0) (r i 1)) ≤
      total m (fun i => t13 (r i 1) (r i 3)) + err) ∧
    (total m (fun i => t24 (r i 0) (r i 1)) ≤
      total m (fun i => t24 (r i 2) (r i 4)) + err) ∧
    (total m (fun i => t35 (r i 0) (r i 1)) ≤
      total m (fun i => t35 (r i 3) (r i 5)) + err) ∧
    (total m (fun i => t46 (r i 0) (r i 1)) ≤
      total m (fun i => t46 (r i 4) (r i 6)) + err) ∧
    (total m (fun i => t04 (r i 0) (r i 1)) ≤
      total m (fun i => t04 (r i 0) (r i 4)) + err) ∧
    (total m (fun i => t15 (r i 0) (r i 1)) ≤
      total m (fun i => t15 (r i 1) (r i 5)) + err) ∧
    (total m (fun i => t26 (r i 0) (r i 1)) ≤
      total m (fun i => t26 (r i 2) (r i 6)) + err)

theorem word_sum (m : Nat) (r : Nat → Nat → Nat)
    (hr : ∀ i, i < m → ∀ j, j < 7 → r i j < 9) :
    total m (fun i => wordTotal (r i 0) (r i 1) (r i 2) (r i 3)
      (r i 4) (r i 5) (r i 6)) ≤ 163824*m := by
  rw [← total_const]
  apply total_mono
  intro i hi
  exact word_bound _ _ _ _ _ _ _ (hr i hi 0 (by decide)) (hr i hi 1 (by decide)) (hr i hi 2 (by decide)) (hr i hi 3 (by decide)) (hr i hi 4 (by decide)) (hr i hi 5 (by decide)) (hr i hi 6 (by decide))

set_option maxHeartbeats 1000000 in
theorem edge_sum (m err : Nat) (r : Nat → Nat → Nat)
    (hr : ∀ i, i < m → ∀ j, j < 7 → r i j < 9)
    (hs : nearStationary m err r) :
    77792 * total m (fun i => score (r i 0) (r i 1)) ≤ 106480*m + 14*err := by
  have hp : total m (fun i => pairTotal (r i 0) (r i 1)) =
      77792 * total m (fun i => score (r i 0) (r i 1)) + 57344*m := by
    rw [← total_scale, ← total_const m 57344, ← total_add]
    apply total_congr
    intro i hi
    exact pair_identity _ _ (hr i hi 0 (by decide)) (hr i hi 1 (by decide))
  have hw := word_sum m r hr
  simp only [wordTotal, pairTotal, total_add] at hw hp
  unfold nearStationary at hs
  omega

theorem seven_point (N m err : Nat) (p : Nat → Nat → Profile)
    (hp : ∀ i, i < m → ∀ j, j < 7 → valid N (p i j))
    (hs : ∀ k, k < N → nearStationary m err (fun i j => code N k (p i j))) :
    155584 * total m (fun i => capacity N (p i 0) (p i 1)) ≤
      (106480*m + 14*err)*N := by
  have h : total N (fun k => 77792 * total m (fun i =>
      score (code N k (p i 0)) (code N k (p i 1)))) ≤
      total N (fun _ => 106480*m + 14*err) := by
    apply total_mono
    intro k hk
    exact edge_sum m err _ (fun i _ j _ => code_lt N k (p i j)) (hs k hk)
  have ht : total m (fun i => total N (fun k =>
      score (code N k (p i 0)) (code N k (p i 1)))) =
      total m (fun i => 2 * capacity N (p i 0) (p i 1)) := by
    apply total_congr
    intro i hi
    exact score_total N _ _ (hp i hi 0 (by decide)) (hp i hi 1 (by decide))
  rw [total_const, total_scale, total_swap, ht, total_scale] at h
  omega

/-- A separate three-point calculation when row and column labels agree. -/
def phi (x : Nat) : Int := Int.ofNat (entry 0x100810061000100310000ffa10000ffd0ff8 0 x) - 4096

def j1 (x y : Nat) : Int :=
  Int.ofNat (entry 0x1000100010001000100010001000100010001000100010001002100210001002100210021000100010001002100210001008100810080ff8100010000ff80ffe10000ff80ffe10001000100210021000100010021000100010021000100010001002100210001002100210021000100810081000100610081000100610080ffe100010000ffe0ffe10000ffe0ffe1000100010001000100010001000100010001000 x y) - 4096

def j2 (x y : Nat) : Int :=
  Int.ofNat (entry 0x10001000100010021000100010001008100010000ffe0ff8100210000ffe10001008100010000ffe0ff8100210000ffe10001008100010001000100010000ffe10000ffe10061000100010000ffa10000ffe10000ffe1006100010000ffe0ff8100210000ffe10001008100010001000100010000ffe10000ff810001000100010000ffa10000ffe10000ff81000100010000ffe0ff810000ffe0ffe0ff810001000 x y) - 4096

def j3 (x y : Nat) : Int :=
  Int.ofNat (entry 0x1000100010000ffe1000100010000ff810000ffe0ffe0ffe0ffe10000ffe10000ff80ffe0ff80ff80ff80ff80ffa0ff810000ff80ff81000100210080ffe1000100210000ff810000ffe100010000ffc0ffe10000ffe0ff60ffe0ffe0ffe0ffe0ffe10000ffe10000ff80ffe0ff80ffa10000ff60ff80ffa0ff80ff00ff81000100210020ffe1000100010000ff810001000100010000ffe1000100010000ff81000 x y) - 4096

def signal (x : Nat) : Int :=
  if x = 5 then 1 else if x = 1 then -1 else 0

def price (x y : Nat) : Int := 16 + phi x - phi y + j1 x y + j2 x y + j3 x y

def bothColors (x y : Nat) : Prop :=
  12 * (min (x%3) (2-y%3) : Nat) + 3 * (signal x + signal y) ≤ price x y ∧
  12 * (min (x/3) (2-y/3) : Nat) - 3 * (signal x + signal y) ≤ price x y

instance colorDec (x y : Nat) : Decidable (bothColors x y) := by
  unfold bothColors
  infer_instance

set_option maxHeartbeats 1000000 in
theorem pair_colors (x y : Nat) (hx : x < 9) (hy : y < 9) : bothColors x y := by
  have h : allNine (fun a => allNine (fun b => decide (bothColors a b))) = true :=
    by decide +kernel
  exact of_decide_eq_true (allNine_spec (allNine_spec h x hx) y hy)

set_option maxHeartbeats 1000000 in
theorem color_triangle (x y z : Nat) (hx : x < 9) (hy : y < 9) (hz : z < 9) :
    j1 x y + j2 y z + j3 x z ≤ 0 := by
  have h : allNine (fun a => allNine (fun b => allNine (fun c =>
      decide (j1 a b + j2 b c + j3 a c ≤ 0)))) = true := by decide +kernel
  exact of_decide_eq_true (allNine_spec (allNine_spec (allNine_spec h x hx) y hy) z hz)

#print axioms allNine_spec
#print axioms topNine_bound
#print axioms pair_identity
#print axioms all_rows
#print axioms cap_bound
#print axioms decompose
#print axioms word_bound
#print axioms clear_offset
#print axioms total_add
#print axioms total_scale
#print axioms total_const
#print axioms total_mono
#print axioms total_congr
#print axioms total_swap
#print axioms digit_le
#print axioms digit_mono
#print axioms digit_complement
#print axioms digit_min
#print axioms digit_max
#print axioms digit_total_aux
#print axioms digit_total
#print axioms code_lt
#print axioms score_code
#print axioms score_total
#print axioms word_sum
#print axioms edge_sum
#print axioms seven_point
#print axioms pair_colors
#print axioms color_triangle
end SevenPointChecks
