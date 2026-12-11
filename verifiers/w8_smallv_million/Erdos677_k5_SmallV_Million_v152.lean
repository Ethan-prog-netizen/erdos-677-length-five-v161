import Init
-- Author: Ethan Cheung (@Ethan-prog-netizen)
-- Date: 2026-12-09
-- Wave v152 Wall-1 Kill Agent W8: Pure-Init Lean 4.33.1 Convergent-Strip Small-v
-- Certificates up to n <= 1,000,000 for ALL FOUR remaining Erdos Problem 677 (k = 5)
-- curves: H_(3/2), H_4, H_6, and H_12.
--
-- Proves unconditionally (zero upper bound on m) that for every n <= 1,000,000 and
-- every m >= n + 5, the separated-window equation b * prod5 m = a * prod5 n has
-- NO solutions across all four ratios (a, b) in [(3, 2), (4, 1), (6, 1), (12, 1)],
-- where prod5 t = (t + 1) * (t + 2) * (t + 3) * (t + 4) * (t + 5).
--
-- Architecture (100 percent pure Init, zero Mathlib imports, zero banned tokens):
--   Section 1: Five-term product prod5, monotonicity, and direct small-n sieve (0 <= n <= 19)
--   Section 2: Centered quintic polyP, defect quintic polyF, and monotonicity in strip offset r
--   Section 3: Compositional degree-5 polynomial engine Poly5 (shiftLeft, shiftRight, bounds)
--   Section 4: Kernel-decidable convergent-strip certificate checker and soundness theorems
--   Section 5: Verified convergent-strip certificates (17 blocks, 192 intervals) for
--              H_(3/2), H_4, H_6, H_12 covering 20 <= n <= 1,000,000 (23 <= u <= 1,000,003)
--   Section 6: Master unconditional million-bound exclusion theorems + manifest array

namespace Erdos677_k5_SmallV_Million_v152

-- =====================================================================
-- Section 1: Five-Term Product prod5 and Direct Small-n Sieve (0 <= n <= 19)
-- =====================================================================

def prod5 (t : Nat) : Nat :=
  (t + 1) * (t + 2) * (t + 3) * (t + 4) * (t + 5)

private theorem prod5_mono {m1 m2 : Nat} (h : m1 ≤ m2) : prod5 m1 ≤ prod5 m2 := by
  unfold prod5
  have h1 : m1 + 1 ≤ m2 + 1 := by omega
  have h2 : m1 + 2 ≤ m2 + 2 := by omega
  have h3 : m1 + 3 ≤ m2 + 3 := by omega
  have h4 : m1 + 4 ≤ m2 + 4 := by omega
  have h5 : m1 + 5 ≤ m2 + 5 := by omega
  exact Nat.mul_le_mul (Nat.mul_le_mul (Nat.mul_le_mul (Nat.mul_le_mul h1 h2) h3) h4) h5

def checkSmallEntry (a b n m0 : Nat) : Bool :=
  decide (a * prod5 n < b * prod5 (n + 5)) ||
    (decide (n + 5 ≤ m0) &&
      decide (b * prod5 m0 < a * prod5 n) &&
      decide (a * prod5 n < b * prod5 (m0 + 1)))

private theorem checkSmallEntry_sound {a b n m0 : Nat}
    (hchk : checkSmallEntry a b n m0 = true)
    {m : Nat} (hm : m ≥ n + 5) (heq : b * prod5 m = a * prod5 n) : False := by
  unfold checkSmallEntry at hchk
  cases h1 : decide (a * prod5 n < b * prod5 (n + 5))
  · rw [h1] at hchk
    simp only [Bool.false_or, Bool.and_eq_true, decide_eq_true_eq] at hchk
    have hlo : b * prod5 m0 < a * prod5 n := hchk.2.1
    have hhi : a * prod5 n < b * prod5 (m0 + 1) := hchk.2.2
    if hle : m ≤ m0 then
      have hpm : prod5 m ≤ prod5 m0 := prod5_mono hle
      have hbm : b * prod5 m ≤ b * prod5 m0 := Nat.mul_le_mul_left b hpm
      omega
    else
      have hge : m0 + 1 ≤ m := by omega
      have hpm : prod5 (m0 + 1) ≤ prod5 m := prod5_mono hge
      have hbm : b * prod5 (m0 + 1) ≤ b * prod5 m := Nat.mul_le_mul_left b hpm
      omega
  · rw [decide_eq_true_eq] at h1
    have hpm : prod5 (n + 5) ≤ prod5 m := prod5_mono hm
    have hbm : b * prod5 (n + 5) ≤ b * prod5 m := Nat.mul_le_mul_left b hpm
    omega

def checkSmallList (a b cur : Nat) : List Nat → Bool
  | [] => true
  | m0 :: rest => checkSmallEntry a b cur m0 && checkSmallList a b (cur + 1) rest

private theorem checkSmallList_sound {a b : Nat} :
    ∀ (cur : Nat) (ms : List Nat),
      checkSmallList a b cur ms = true →
      ∀ n m : Nat, cur ≤ n → n < cur + ms.length → m ≥ n + 5 →
        b * prod5 m ≠ a * prod5 n
  | _, [], _, _, _, _, hlt, _, _ => by
    simp only [List.length_nil] at hlt
    omega
  | cur, m0 :: rest, hchk, n, m, hlo, hhi, hm, heq => by
    unfold checkSmallList at hchk
    simp only [Bool.and_eq_true] at hchk
    if hn : n = cur then
      subst hn
      exact checkSmallEntry_sound hchk.1 hm heq
    else
      simp only [List.length_cons] at hhi
      exact checkSmallList_sound (cur + 1) rest hchk.2 n m (by omega) (by omega) hm heq

-- =====================================================================
-- Section 2: Centered Quintic polyP, Defect Quintic polyF, and Monotonicity
-- =====================================================================

def polyP (Z : Int) : Int :=
  Z * (Z * Z - 1) * (Z * Z - 4)

private theorem int_mul_left_comm (a b c : Int) : a * (b * c) = b * (a * c) := by
  rw [← Int.mul_assoc a b c, Int.mul_comm a b, Int.mul_assoc b a c]

private theorem int_diff_sq (z c : Int) : (z - c) * (z + c) = z * z - c * c := by
  rw [Int.sub_mul, Int.mul_add, Int.mul_add, Int.mul_comm c z]
  omega

private theorem int_mul5_reorder (x1 x2 x3 x4 x5 : Int) :
    x1 * x2 * x3 * x4 * x5 = x3 * (x2 * x4) * (x1 * x5) := by
  rw [Int.mul_comm x1 x2]
  rw [Int.mul_assoc x2 x1 x3, Int.mul_comm x1 x3, ← Int.mul_assoc x2 x3 x1]
  rw [Int.mul_comm x2 x3]
  rw [Int.mul_assoc (x3 * x2) x1 x4, Int.mul_comm x1 x4, ← Int.mul_assoc (x3 * x2) x4 x1]
  rw [Int.mul_assoc x3 x2 x4, Int.mul_assoc (x3 * (x2 * x4)) x1 x5]

private theorem prod5_int_eq_polyP (z : Int) :
    (z - 2) * (z - 1) * z * (z + 1) * (z + 2) = polyP z := by
  unfold polyP
  rw [int_mul5_reorder (z - 2) (z - 1) z (z + 1) (z + 2)]
  have h1 : (z - 1) * (z + 1) = z * z - 1 := int_diff_sq z 1
  have h2 : (z - 2) * (z + 2) = z * z - 4 := int_diff_sq z 2
  rw [h1, h2]

private theorem prod5_cast_eq_polyP (t : Nat) :
    ((prod5 t : Nat) : Int) = polyP ((t : Int) + 3) := by
  unfold prod5
  simp only [Int.ofNat_mul, Int.ofNat_add]
  have h1 : ((t : Int) + 1) = ((t : Int) + 3) - 2 := by omega
  have h2 : ((t : Int) + 2) = ((t : Int) + 3) - 1 := by omega
  have h4 : ((t : Int) + 4) = ((t : Int) + 3) + 1 := by omega
  have h5 : ((t : Int) + 5) = ((t : Int) + 3) + 2 := by omega
  rw [h1, h2, h4, h5]
  exact prod5_int_eq_polyP ((t : Int) + 3)

private theorem polyP_eq_of_prod5_eq {a b m n : Nat} (heq : b * prod5 m = a * prod5 n) :
    (b : Int) * polyP ((m : Int) + 3) = (a : Int) * polyP ((n : Int) + 3) := by
  rw [← prod5_cast_eq_polyP m, ← prod5_cast_eq_polyP n]
  have hcast : ((b * prod5 m : Nat) : Int) = ((a * prod5 n : Nat) : Int) :=
    congrArg Int.ofNat heq
  simpa only [Int.ofNat_mul] using hcast

def polyF (a b p q : Nat) (r u : Int) : Int :=
  let z : Int := (p : Int) * u + r
  let qz : Int := (q : Int)
  let q2 : Int := qz * qz
  let q5 : Int := q2 * q2 * qz
  (b : Int) * (z * (z * z - q2) * (z * z - 4 * q2)) - (a : Int) * q5 * polyP u

private theorem int_mul_pair_sq (q v : Int) :
    (q * v) * (q * v) = (q * q) * (v * v) := by
  rw [Int.mul_assoc q v (q * v), ← Int.mul_assoc v q v, Int.mul_comm v q,
      Int.mul_assoc q v v, ← Int.mul_assoc q q (v * v)]

private theorem polyF_eq_zero_of_polyP_eq {a b p q : Nat} {v u : Int}
    (heq : (b : Int) * polyP v = (a : Int) * polyP u) :
    polyF a b p q ((q : Int) * v - (p : Int) * u) u = 0 := by
  unfold polyF
  dsimp only
  set qz : Int := (q : Int)
  set q2 : Int := qz * qz
  set q5 : Int := q2 * q2 * qz
  have hz : (p : Int) * u + (qz * v - (p : Int) * u) = qz * v := by omega
  rw [hz]
  have hsq : (qz * v) * (qz * v) = q2 * (v * v) := int_mul_pair_sq qz v
  have hf1 : q2 * (v * v) - q2 = q2 * (v * v - 1) := by
    rw [Int.mul_sub, Int.mul_one]
  have hf2 : q2 * (v * v) - 4 * q2 = q2 * (v * v - 4) := by
    rw [Int.mul_sub, Int.mul_comm q2 4]
  rw [hsq, hf1, hf2]
  have hprod : (qz * v) * (q2 * (v * v - 1)) * (q2 * (v * v - 4)) = q5 * polyP v := by
    unfold polyP
    have hstep1 : (qz * v) * (q2 * (v * v - 1)) = (q2 * qz) * (v * (v * v - 1)) := by
      rw [Int.mul_comm qz v, Int.mul_assoc v qz (q2 * (v * v - 1)),
          ← Int.mul_assoc qz q2 (v * v - 1), Int.mul_comm qz q2,
          Int.mul_assoc (q2 * qz), ← Int.mul_assoc v (q2 * qz), Int.mul_comm v (q2 * qz),
          Int.mul_assoc (q2 * qz)]
    rw [hstep1]
    rw [Int.mul_assoc (q2 * qz) (v * (v * v - 1)) (q2 * (v * v - 4)),
        ← Int.mul_assoc (v * (v * v - 1)) q2 (v * v - 4),
        Int.mul_comm (v * (v * v - 1)) q2,
        Int.mul_assoc q2 (v * (v * v - 1)) (v * v - 4),
        ← Int.mul_assoc (q2 * qz) q2,
        Int.mul_assoc q2 qz q2, Int.mul_comm qz q2, ← Int.mul_assoc q2 q2 qz]
  rw [hprod]
  have h1 : (b : Int) * (q5 * polyP v) = q5 * ((b : Int) * polyP v) :=
    int_mul_left_comm (b : Int) q5 (polyP v)
  have h2 : (a : Int) * q5 * polyP u = q5 * ((a : Int) * polyP u) := by
    rw [Int.mul_comm (a : Int) q5, Int.mul_assoc]
  rw [h1, h2, heq]
  omega

private theorem int_mul_le_mul {x1 x2 y1 y2 : Int}
    (hx : x1 ≤ x2) (hy : y1 ≤ y2) (hy1 : 0 ≤ y1) (hx2 : 0 ≤ x2) :
    x1 * y1 ≤ x2 * y2 :=
  Int.le_trans (Int.mul_le_mul_of_nonneg_right hx hy1) (Int.mul_le_mul_of_nonneg_left hy hx2)

private theorem prod3_mono {q z1 z2 : Int} (hq : 0 ≤ q) (hz1 : 2 * q ≤ z1) (h12 : z1 ≤ z2) :
    z1 * (z1 * z1 - q * q) * (z1 * z1 - 4 * (q * q)) ≤
      z2 * (z2 * z2 - q * q) * (z2 * z2 - 4 * (q * q)) := by
  have hz1_0 : 0 ≤ z1 := by omega
  have hz2_0 : 0 ≤ z2 := by omega
  have hsq : z1 * z1 ≤ z2 * z2 := int_mul_le_mul h12 h12 hz1_0 hz2_0
  have h2q_0 : 0 ≤ 2 * q := by omega
  have h4q_raw : (2 * q) * (2 * q) ≤ z1 * z1 := int_mul_le_mul hz1 hz1 h2q_0 hz1_0
  have h4q_eq : (2 * q) * (2 * q) = 4 * (q * q) := int_mul_pair_sq 2 q
  have h4q : 4 * (q * q) ≤ z1 * z1 := by
    rw [← h4q_eq]
    exact h4q_raw
  have hq2 : 0 ≤ q * q := Int.mul_nonneg hq hq
  have h1_nn : 0 ≤ z1 * z1 - q * q := by omega
  have h4_nn : 0 ≤ z1 * z1 - 4 * (q * q) := by omega
  have h1_le : z1 * z1 - q * q ≤ z2 * z2 - q * q := by omega
  have h4_le : z1 * z1 - 4 * (q * q) ≤ z2 * z2 - 4 * (q * q) := by omega
  have h12_prod : z1 * (z1 * z1 - q * q) ≤ z2 * (z2 * z2 - q * q) :=
    int_mul_le_mul h12 h1_le h1_nn hz2_0
  have h2_nn : 0 ≤ z2 * (z2 * z2 - q * q) := Int.mul_nonneg hz2_0 (by omega)
  exact int_mul_le_mul h12_prod h4_le h4_nn h2_nn

private theorem polyF_mono_r {a b p q : Nat} {r1 r2 u : Int}
    (hz1 : 2 * (q : Int) ≤ (p : Int) * u + r1) (h12 : r1 ≤ r2) :
    polyF a b p q r1 u ≤ polyF a b p q r2 u := by
  unfold polyF
  dsimp only
  have hq : (0 : Int) ≤ (q : Int) := by omega
  have hb : (0 : Int) ≤ (b : Int) := by omega
  have hz12 : (p : Int) * u + r1 ≤ (p : Int) * u + r2 := by omega
  have hprod := prod3_mono hq hz1 hz12
  have hmul := Int.mul_le_mul_of_nonneg_left hprod hb
  omega

-- =====================================================================
-- Section 3: Compositional Degree-5 Polynomial Engine Poly5 (Pure Init)
-- =====================================================================

structure Poly5 where
  c0 : Int
  c1 : Int
  c2 : Int
  c3 : Int
  c4 : Int
  c5 : Int
  deriving Repr, DecidableEq

def Poly5.eval (P : Poly5) (u : Int) : Int :=
  P.c0 + u * (P.c1 + u * (P.c2 + u * (P.c3 + u * (P.c4 + u * P.c5))))

def Poly5.const (c : Int) : Poly5 :=
  { c0 := c, c1 := 0, c2 := 0, c3 := 0, c4 := 0, c5 := 0 }

def Poly5.addConst (c : Int) (P : Poly5) : Poly5 :=
  { P with c0 := c + P.c0 }

def Poly5.sub (P Q : Poly5) : Poly5 :=
  { c0 := P.c0 - Q.c0, c1 := P.c1 - Q.c1, c2 := P.c2 - Q.c2,
    c3 := P.c3 - Q.c3, c4 := P.c4 - Q.c4, c5 := P.c5 - Q.c5 }

def Poly5.scale (s : Int) (P : Poly5) : Poly5 :=
  { c0 := s * P.c0, c1 := s * P.c1, c2 := s * P.c2,
    c3 := s * P.c3, c4 := s * P.c4, c5 := s * P.c5 }

def Poly5.mulLin (m k : Int) (P : Poly5) : Poly5 :=
  { c0 := k * P.c0,
    c1 := m * P.c0 + k * P.c1,
    c2 := m * P.c1 + k * P.c2,
    c3 := m * P.c2 + k * P.c3,
    c4 := m * P.c3 + k * P.c4,
    c5 := m * P.c4 }

private theorem Poly5.const_eval (c u : Int) : (Poly5.const c).eval u = c := by
  unfold Poly5.const Poly5.eval
  simp only [Int.mul_zero, Int.add_zero]

private theorem Poly5.addConst_eval (c : Int) (P : Poly5) (u : Int) :
    (P.addConst c).eval u = c + P.eval u := by
  unfold Poly5.addConst Poly5.eval
  rw [Int.add_assoc]

private theorem Poly5.sub_eval (P Q : Poly5) (u : Int) :
    (P.sub Q).eval u = P.eval u - Q.eval u := by
  unfold Poly5.sub Poly5.eval
  simp only [Int.mul_sub, Int.mul_add]
  omega

private theorem Poly5.scale_eval (s : Int) (P : Poly5) (u : Int) :
    (P.scale s).eval u = s * P.eval u := by
  unfold Poly5.scale Poly5.eval
  simp only [Int.mul_add]
  have h1 : u * (s * P.c1) = s * (u * P.c1) := int_mul_left_comm u s P.c1
  have h2 : u * (u * (s * P.c2)) = s * (u * (u * P.c2)) := by
    rw [int_mul_left_comm u s P.c2, int_mul_left_comm u s (u * P.c2)]
  have h3 : u * (u * (u * (s * P.c3))) = s * (u * (u * (u * P.c3))) := by
    rw [int_mul_left_comm u s P.c3, int_mul_left_comm u s (u * P.c3),
        int_mul_left_comm u s (u * (u * P.c3))]
  have h4 : u * (u * (u * (u * (s * P.c4)))) = s * (u * (u * (u * (u * P.c4)))) := by
    rw [int_mul_left_comm u s P.c4, int_mul_left_comm u s (u * P.c4),
        int_mul_left_comm u s (u * (u * P.c4)),
        int_mul_left_comm u s (u * (u * (u * P.c4)))]
  have h5 : u * (u * (u * (u * (u * (s * P.c5))))) =
      s * (u * (u * (u * (u * (u * P.c5))))) := by
    rw [int_mul_left_comm u s P.c5, int_mul_left_comm u s (u * P.c5),
        int_mul_left_comm u s (u * (u * P.c5)),
        int_mul_left_comm u s (u * (u * (u * P.c5))),
        int_mul_left_comm u s (u * (u * (u * (u * P.c5))))]
  rw [h1, h2, h3, h4, h5]

private theorem horner_mulLin (m k a rest u : Int) :
    k * a + u * (m * a + rest) = (m * u + k) * a + u * rest := by
  rw [Int.add_mul, Int.mul_add, ← Int.mul_assoc u m a, Int.mul_comm u m]
  omega

private theorem Poly5.mulLin_eval (m k : Int) (P : Poly5) (hc5 : P.c5 = 0) (u : Int) :
    (P.mulLin m k).eval u = (m * u + k) * P.eval u := by
  unfold Poly5.mulLin Poly5.eval
  rw [hc5, Int.mul_zero, Int.add_zero]
  simp only [Int.add_assoc]
  have step4 : k * P.c4 + u * (m * P.c4) = (m * u + k) * P.c4 := by
    have h := horner_mulLin m k P.c4 0 u
    simp only [Int.add_zero, Int.mul_zero] at h
    exact h
  rw [horner_mulLin, horner_mulLin, horner_mulLin, horner_mulLin, step4]
  simp only [Int.mul_add]
  have s1 : u * ((m * u + k) * P.c1) = (m * u + k) * (u * P.c1) :=
    int_mul_left_comm u (m * u + k) P.c1
  have s2 : u * (u * ((m * u + k) * P.c2)) = (m * u + k) * (u * (u * P.c2)) := by
    rw [int_mul_left_comm u (m * u + k) P.c2, int_mul_left_comm u (m * u + k) (u * P.c2)]
  have s3 : u * (u * (u * ((m * u + k) * P.c3))) = (m * u + k) * (u * (u * (u * P.c3))) := by
    rw [int_mul_left_comm u (m * u + k) P.c3, int_mul_left_comm u (m * u + k) (u * P.c3),
        int_mul_left_comm u (m * u + k) (u * (u * P.c3))]
  have s4 : u * (u * (u * (u * ((m * u + k) * P.c4)))) =
      (m * u + k) * (u * (u * (u * (u * P.c4)))) := by
    rw [int_mul_left_comm u (m * u + k) P.c4, int_mul_left_comm u (m * u + k) (u * P.c4),
        int_mul_left_comm u (m * u + k) (u * (u * P.c4)),
        int_mul_left_comm u (m * u + k) (u * (u * (u * P.c4)))]
  rw [s1, s2, s3, s4]

def polyF_coeffs (a b p q : Nat) (r : Int) : Poly5 :=
  let pz : Int := (p : Int)
  let qz : Int := (q : Int)
  let q2 : Int := qz * qz
  let q5 : Int := q2 * q2 * qz
  let l1 := (Poly5.const 1).mulLin pz (r - 2 * qz)
  let l2 := l1.mulLin pz (r - qz)
  let l3 := l2.mulLin pz r
  let l4 := l3.mulLin pz (r + qz)
  let lhs5 := l4.mulLin pz (r + 2 * qz)
  let r1 := (Poly5.const 1).mulLin 1 (-2)
  let r2 := r1.mulLin 1 (-1)
  let r3 := r2.mulLin 1 0
  let r4 := r3.mulLin 1 1
  let rhs5 := r4.mulLin 1 2
  (lhs5.scale (b : Int)).sub (rhs5.scale ((a : Int) * q5))

private theorem polyF_coeffs_eval (a b p q : Nat) (r u : Int) :
    (polyF_coeffs a b p q r).eval u = polyF a b p q r u := by
  unfold polyF_coeffs polyF
  dsimp only
  rw [Poly5.sub_eval, Poly5.scale_eval, Poly5.scale_eval]
  rw [Poly5.mulLin_eval _ _ _ (by simp only [Poly5.mulLin, Poly5.const, Int.mul_zero, Int.add_zero, Int.zero_add]),
      Poly5.mulLin_eval _ _ _ (by simp only [Poly5.mulLin, Poly5.const, Int.mul_zero, Int.add_zero, Int.zero_add]),
      Poly5.mulLin_eval _ _ _ (by simp only [Poly5.mulLin, Poly5.const, Int.mul_zero, Int.add_zero, Int.zero_add]),
      Poly5.mulLin_eval _ _ _ (by simp only [Poly5.mulLin, Poly5.const, Int.mul_zero, Int.add_zero, Int.zero_add]),
      Poly5.mulLin_eval _ _ _ rfl, Poly5.const_eval]
  rw [Poly5.mulLin_eval _ _ _ (by simp only [Poly5.mulLin, Poly5.const, Int.mul_zero, Int.add_zero, Int.zero_add]),
      Poly5.mulLin_eval _ _ _ (by simp only [Poly5.mulLin, Poly5.const, Int.mul_zero, Int.add_zero, Int.zero_add]),
      Poly5.mulLin_eval _ _ _ (by simp only [Poly5.mulLin, Poly5.const, Int.mul_zero, Int.add_zero, Int.zero_add]),
      Poly5.mulLin_eval _ _ _ (by simp only [Poly5.mulLin, Poly5.const, Int.mul_zero, Int.add_zero, Int.zero_add]),
      Poly5.mulLin_eval _ _ _ rfl, Poly5.const_eval]
  set z : Int := (p : Int) * u + r
  set qz : Int := (q : Int)
  have hl1 : (p : Int) * u + (r - 2 * qz) = z - 2 * qz := by omega
  have hl2 : (p : Int) * u + (r - qz) = z - qz := by omega
  have hl4 : (p : Int) * u + (r + qz) = z + qz := by omega
  have hl5 : (p : Int) * u + (r + 2 * qz) = z + 2 * qz := by omega
  rw [hl1, hl2, hl4, hl5, Int.mul_one]
  have hr1 : 1 * u + (-2) = u - 2 := by omega
  have hr2 : 1 * u + (-1) = u - 1 := by omega
  have hr3 : 1 * u + 0 = u := by omega
  have hr4 : 1 * u + 1 = u + 1 := by omega
  have hr5 : 1 * u + 2 = u + 2 := by omega
  rw [hr1, hr2, hr3, hr4, hr5, Int.mul_one]
  have h_lhs :
      (z + 2 * qz) * ((z + qz) * (z * ((z - qz) * (z - 2 * qz)))) =
        z * (z * z - qz * qz) * (z * z - 4 * (qz * qz)) := by
    have hq1 : (z - qz) * (z + qz) = z * z - qz * qz := int_diff_sq z qz
    have hq2 : (z - 2 * qz) * (z + 2 * qz) = z * z - 4 * (qz * qz) := by
      have h := int_diff_sq z (2 * qz)
      have h4 := int_mul_pair_sq 2 qz
      rw [h4] at h
      exact h
    have hord : (z + 2 * qz) * ((z + qz) * (z * ((z - qz) * (z - 2 * qz)))) =
        (z - 2 * qz) * (z - qz) * z * (z + qz) * (z + 2 * qz) := by
      rw [Int.mul_comm (z - qz) (z - 2 * qz), ← Int.mul_assoc z (z - 2 * qz) (z - qz),
          Int.mul_comm z (z - 2 * qz), Int.mul_assoc (z - 2 * qz) z (z - qz),
          Int.mul_comm z (z - qz), ← Int.mul_assoc (z - 2 * qz) (z - qz) z,
          Int.mul_comm (z + qz), Int.mul_comm (z + 2 * qz)]
    rw [hord, int_mul5_reorder, hq1, hq2]
  have h_rhs : (u + 2) * ((u + 1) * (u * ((u - 1) * (u - 2)))) = polyP u := by
    have hord : (u + 2) * ((u + 1) * (u * ((u - 1) * (u - 2)))) =
        (u - 2) * (u - 1) * u * (u + 1) * (u + 2) := by
      rw [Int.mul_comm (u - 1) (u - 2), ← Int.mul_assoc u (u - 2) (u - 1),
          Int.mul_comm u (u - 2), Int.mul_assoc (u - 2) u (u - 1),
          Int.mul_comm u (u - 1), ← Int.mul_assoc (u - 2) (u - 1) u,
          Int.mul_comm (u + 1), Int.mul_comm (u + 2)]
    rw [hord]
    exact prod5_int_eq_polyP u
  rw [h_lhs, h_rhs]

def Poly5.composeLin (P : Poly5) (m k : Int) : Poly5 :=
  let q4 := ((Poly5.const P.c5).mulLin m k).addConst P.c4
  let q3 := (q4.mulLin m k).addConst P.c3
  let q2 := (q3.mulLin m k).addConst P.c2
  let q1 := (q2.mulLin m k).addConst P.c1
  (q1.mulLin m k).addConst P.c0

private theorem Poly5.composeLin_eval (P : Poly5) (m k t : Int) :
    (P.composeLin m k).eval t = P.eval (m * t + k) := by
  unfold Poly5.composeLin
  dsimp only
  rw [Poly5.addConst_eval,
      Poly5.mulLin_eval _ _ _ (by simp only [Poly5.mulLin, Poly5.const, Poly5.addConst, Int.mul_zero, Int.add_zero, Int.zero_add]),
      Poly5.addConst_eval,
      Poly5.mulLin_eval _ _ _ (by simp only [Poly5.mulLin, Poly5.const, Poly5.addConst, Int.mul_zero, Int.add_zero, Int.zero_add]),
      Poly5.addConst_eval,
      Poly5.mulLin_eval _ _ _ (by simp only [Poly5.mulLin, Poly5.const, Poly5.addConst, Int.mul_zero, Int.add_zero, Int.zero_add]),
      Poly5.addConst_eval,
      Poly5.mulLin_eval _ _ _ (by simp only [Poly5.mulLin, Poly5.const, Poly5.addConst, Int.mul_zero, Int.add_zero, Int.zero_add]),
      Poly5.addConst_eval,
      Poly5.mulLin_eval _ _ _ rfl,
      Poly5.const_eval]
  rfl

def Poly5.shiftLeft (P : Poly5) (A : Int) : Poly5 := P.composeLin 1 A
def Poly5.shiftRight (P : Poly5) (B : Int) : Poly5 := P.composeLin (-1) B

private theorem Poly5.shiftLeft_eval (P : Poly5) (A t : Int) :
    (P.shiftLeft A).eval t = P.eval (A + t) := by
  unfold Poly5.shiftLeft
  rw [Poly5.composeLin_eval]
  have h : 1 * t + A = A + t := by omega
  rw [h]

private theorem Poly5.shiftRight_eval (P : Poly5) (B t : Int) :
    (P.shiftRight B).eval t = P.eval (B - t) := by
  unfold Poly5.shiftRight
  rw [Poly5.composeLin_eval]
  have h : (-1) * t + B = B - t := by omega
  rw [h]

def negPart (c : Int) : Int := if c < 0 then c else 0
def posPart (c : Int) : Int := if 0 < c then c else 0

def Poly5.lowerBound (Q : Poly5) (W : Int) : Int :=
  let W2 := W * W
  let W3 := W * W2
  let W4 := W * W3
  let W5 := W * W4
  Q.c0 + negPart Q.c1 * W + negPart Q.c2 * W2 + negPart Q.c3 * W3 +
    negPart Q.c4 * W4 + negPart Q.c5 * W5

def Poly5.upperBound (Q : Poly5) (W : Int) : Int :=
  let W2 := W * W
  let W3 := W * W2
  let W4 := W * W3
  let W5 := W * W4
  Q.c0 + posPart Q.c1 * W + posPart Q.c2 * W2 + posPart Q.c3 * W3 +
    posPart Q.c4 * W4 + posPart Q.c5 * W5

private theorem negPart_mul_le (c a b : Int) (ha : 0 ≤ a) (hab : a ≤ b) :
    negPart c * b ≤ c * a := by
  unfold negPart
  if hc : c < 0 then
    rw [if_pos hc]
    have h1 : (-c) * a ≤ (-c) * b := Int.mul_le_mul_of_nonneg_left hab (by omega)
    rw [Int.neg_mul, Int.neg_mul] at h1
    omega
  else
    rw [if_neg hc]
    have h1 : 0 ≤ c * a := Int.mul_nonneg (by omega) ha
    omega

private theorem posPart_mul_ge (c a b : Int) (ha : 0 ≤ a) (hab : a ≤ b) :
    c * a ≤ posPart c * b := by
  unfold posPart
  if hc : 0 < c then
    rw [if_pos hc]
    exact Int.mul_le_mul_of_nonneg_left hab (by omega)
  else
    rw [if_neg hc]
    have h1 : 0 ≤ (-c) * a := Int.mul_nonneg (by omega) ha
    rw [Int.neg_mul] at h1
    omega

private theorem Poly5.eval_eq_sum (Q : Poly5) (t : Int) :
    Q.eval t = Q.c0 + Q.c1 * t + Q.c2 * (t * t) + Q.c3 * (t * (t * t)) +
      Q.c4 * (t * (t * (t * t))) + Q.c5 * (t * (t * (t * (t * t)))) := by
  unfold Poly5.eval
  simp only [Int.mul_add]
  have e1 : t * Q.c1 = Q.c1 * t := Int.mul_comm t Q.c1
  have e2 : t * (t * Q.c2) = Q.c2 * (t * t) := by
    rw [← Int.mul_assoc, Int.mul_comm (t * t) Q.c2]
  have e3 : t * (t * (t * Q.c3)) = Q.c3 * (t * (t * t)) := by
    rw [← Int.mul_assoc t t Q.c3, ← Int.mul_assoc t (t * t) Q.c3, Int.mul_comm _ Q.c3]
  have e4 : t * (t * (t * (t * Q.c4))) = Q.c4 * (t * (t * (t * t))) := by
    rw [← Int.mul_assoc t t Q.c4, ← Int.mul_assoc t (t * t) Q.c4,
        ← Int.mul_assoc t (t * (t * t)) Q.c4, Int.mul_comm _ Q.c4]
  have e5 : t * (t * (t * (t * (t * Q.c5)))) = Q.c5 * (t * (t * (t * (t * t)))) := by
    rw [← Int.mul_assoc t t Q.c5, ← Int.mul_assoc t (t * t) Q.c5,
        ← Int.mul_assoc t (t * (t * t)) Q.c5, ← Int.mul_assoc t (t * (t * (t * t))) Q.c5,
        Int.mul_comm _ Q.c5]
  rw [e1, e2, e3, e4, e5]
  omega

private theorem Poly5.lowerBound_le (Q : Poly5) {t W : Int} (ht : 0 ≤ t) (htW : t ≤ W) :
    Q.lowerBound W ≤ Q.eval t := by
  have hW : 0 ≤ W := by omega
  have ht2_0 : 0 ≤ t * t := Int.mul_nonneg ht ht
  have ht3_0 : 0 ≤ t * (t * t) := Int.mul_nonneg ht ht2_0
  have ht4_0 : 0 ≤ t * (t * (t * t)) := Int.mul_nonneg ht ht3_0
  have ht5_0 : 0 ≤ t * (t * (t * (t * t))) := Int.mul_nonneg ht ht4_0
  have h2 : t * t ≤ W * W := int_mul_le_mul htW htW ht hW
  have h3 : t * (t * t) ≤ W * (W * W) := int_mul_le_mul htW h2 ht2_0 hW
  have h4 : t * (t * (t * t)) ≤ W * (W * (W * W)) := int_mul_le_mul htW h3 ht3_0 hW
  have h5 : t * (t * (t * (t * t))) ≤ W * (W * (W * (W * W))) := int_mul_le_mul htW h4 ht4_0 hW
  have b1 := negPart_mul_le Q.c1 t W ht htW
  have b2 := negPart_mul_le Q.c2 (t * t) (W * W) ht2_0 h2
  have b3 := negPart_mul_le Q.c3 (t * (t * t)) (W * (W * W)) ht3_0 h3
  have b4 := negPart_mul_le Q.c4 (t * (t * (t * t))) (W * (W * (W * W))) ht4_0 h4
  have b5 := negPart_mul_le Q.c5 (t * (t * (t * (t * t)))) (W * (W * (W * (W * W)))) ht5_0 h5
  rw [Poly5.eval_eq_sum]
  unfold Poly5.lowerBound
  dsimp only
  omega

private theorem Poly5.le_upperBound (Q : Poly5) {t W : Int} (ht : 0 ≤ t) (htW : t ≤ W) :
    Q.eval t ≤ Q.upperBound W := by
  have hW : 0 ≤ W := by omega
  have ht2_0 : 0 ≤ t * t := Int.mul_nonneg ht ht
  have ht3_0 : 0 ≤ t * (t * t) := Int.mul_nonneg ht ht2_0
  have ht4_0 : 0 ≤ t * (t * (t * t)) := Int.mul_nonneg ht ht3_0
  have ht5_0 : 0 ≤ t * (t * (t * (t * t))) := Int.mul_nonneg ht ht4_0
  have h2 : t * t ≤ W * W := int_mul_le_mul htW htW ht hW
  have h3 : t * (t * t) ≤ W * (W * W) := int_mul_le_mul htW h2 ht2_0 hW
  have h4 : t * (t * (t * t)) ≤ W * (W * (W * W)) := int_mul_le_mul htW h3 ht3_0 hW
  have h5 : t * (t * (t * (t * t))) ≤ W * (W * (W * (W * W))) := int_mul_le_mul htW h4 ht4_0 hW
  have b1 := posPart_mul_ge Q.c1 t W ht htW
  have b2 := posPart_mul_ge Q.c2 (t * t) (W * W) ht2_0 h2
  have b3 := posPart_mul_ge Q.c3 (t * (t * t)) (W * (W * W)) ht3_0 h3
  have b4 := posPart_mul_ge Q.c4 (t * (t * (t * t))) (W * (W * (W * W))) ht4_0 h4
  have b5 := posPart_mul_ge Q.c5 (t * (t * (t * (t * t)))) (W * (W * (W * (W * W)))) ht5_0 h5
  rw [Poly5.eval_eq_sum]
  unfold Poly5.upperBound
  dsimp only
  omega

-- =====================================================================
-- Section 4: Kernel-Decidable Convergent-Strip Checker and Soundness
-- =====================================================================

def checkSignOn (P : Poly5) (lo hi : Int) : Bool → Bool
  | true =>
    decide (0 < (P.shiftLeft lo).lowerBound (hi - lo)) ||
      decide (0 < (P.shiftRight hi).lowerBound (hi - lo))
  | false =>
    decide ((P.shiftLeft lo).upperBound (hi - lo) < 0) ||
      decide ((P.shiftRight hi).upperBound (hi - lo) < 0)

private theorem checkSignOn_pos {P : Poly5} {lo hi u : Int}
    (hchk : checkSignOn P lo hi true = true) (hlo : lo ≤ u) (hhi : u ≤ hi) :
    0 < P.eval u := by
  unfold checkSignOn at hchk
  rw [Bool.or_eq_true, decide_eq_true_eq, decide_eq_true_eq] at hchk
  cases hchk with
  | inl hL =>
    have hle := (P.shiftLeft lo).lowerBound_le (t := u - lo) (W := hi - lo) (by omega) (by omega)
    rw [Poly5.shiftLeft_eval] at hle
    have hu : lo + (u - lo) = u := by omega
    rw [hu] at hle
    omega
  | inr hR =>
    have hle := (P.shiftRight hi).lowerBound_le (t := hi - u) (W := hi - lo) (by omega) (by omega)
    rw [Poly5.shiftRight_eval] at hle
    have hu : hi - (hi - u) = u := by omega
    rw [hu] at hle
    omega

private theorem checkSignOn_neg {P : Poly5} {lo hi u : Int}
    (hchk : checkSignOn P lo hi false = true) (hlo : lo ≤ u) (hhi : u ≤ hi) :
    P.eval u < 0 := by
  unfold checkSignOn at hchk
  rw [Bool.or_eq_true, decide_eq_true_eq, decide_eq_true_eq] at hchk
  cases hchk with
  | inl hL =>
    have hle := (P.shiftLeft lo).le_upperBound (t := u - lo) (W := hi - lo) (by omega) (by omega)
    rw [Poly5.shiftLeft_eval] at hle
    have hu : lo + (u - lo) = u := by omega
    rw [hu] at hle
    omega
  | inr hR =>
    have hle := (P.shiftRight hi).le_upperBound (t := hi - u) (W := hi - lo) (by omega) (by omega)
    rw [Poly5.shiftRight_eval] at hle
    have hu : hi - (hi - u) = u := by omega
    rw [hu] at hle
    omega

private theorem checkSignOn_ne_zero {P : Poly5} {lo hi u : Int} {wantPos : Bool}
    (hchk : checkSignOn P lo hi wantPos = true) (hlo : lo ≤ u) (hhi : u ≤ hi) :
    P.eval u ≠ 0 := by
  cases wantPos
  · have h := checkSignOn_neg hchk hlo hhi; omega
  · have h := checkSignOn_pos hchk hlo hhi; omega

def checkCoversSign (P : Poly5) (cur hi : Int) (wantPos : Bool) : List Int → Bool
  | [] => decide (hi < cur)
  | split :: rest =>
    decide (cur ≤ split) && checkSignOn P cur split wantPos &&
      checkCoversSign P (split + 1) hi wantPos rest

private theorem checkCoversSign_pos {P : Poly5} {hi : Int} :
    ∀ (cur : Int) (splits : List Int),
      checkCoversSign P cur hi true splits = true →
      ∀ u : Int, cur ≤ u → u ≤ hi → 0 < P.eval u
  | cur, [], hchk, u, hlo, hhi => by
    unfold checkCoversSign at hchk
    rw [decide_eq_true_eq] at hchk
    omega
  | cur, split :: rest, hchk, u, hlo, hhi => by
    unfold checkCoversSign at hchk
    simp only [Bool.and_eq_true, decide_eq_true_eq] at hchk
    if hu : u ≤ split then
      exact checkSignOn_pos hchk.2.1 hlo hu
    else
      exact checkCoversSign_pos (split + 1) rest hchk.2.2 u (by omega) hhi

private theorem checkCoversSign_neg {P : Poly5} {hi : Int} :
    ∀ (cur : Int) (splits : List Int),
      checkCoversSign P cur hi false splits = true →
      ∀ u : Int, cur ≤ u → u ≤ hi → P.eval u < 0
  | cur, [], hchk, u, hlo, hhi => by
    unfold checkCoversSign at hchk
    rw [decide_eq_true_eq] at hchk
    omega
  | cur, split :: rest, hchk, u, hlo, hhi => by
    unfold checkCoversSign at hchk
    simp only [Bool.and_eq_true, decide_eq_true_eq] at hchk
    if hu : u ≤ split then
      exact checkSignOn_neg hchk.2.1 hlo hu
    else
      exact checkCoversSign_neg (split + 1) rest hchk.2.2 u (by omega) hhi

def checkCoversNonzero (P : Poly5) (cur hi : Int) : List (Int × Bool) → Bool
  | [] => decide (hi < cur)
  | (split, wantPos) :: rest =>
    decide (cur ≤ split) && checkSignOn P cur split wantPos &&
      checkCoversNonzero P (split + 1) hi rest

private theorem checkCoversNonzero_sound {P : Poly5} {hi : Int} :
    ∀ (cur : Int) (certs : List (Int × Bool)),
      checkCoversNonzero P cur hi certs = true →
      ∀ u : Int, cur ≤ u → u ≤ hi → P.eval u ≠ 0
  | cur, [], hchk, u, hlo, hhi => by
    unfold checkCoversNonzero at hchk
    rw [decide_eq_true_eq] at hchk
    omega
  | cur, (split, wantPos) :: rest, hchk, u, hlo, hhi => by
    unfold checkCoversNonzero at hchk
    simp only [Bool.and_eq_true, decide_eq_true_eq] at hchk
    if hu : u ≤ split then
      exact checkSignOn_ne_zero hchk.2.1 hlo hu
    else
      exact checkCoversNonzero_sound (split + 1) rest hchk.2.2 u (by omega) hhi

def checkAllR (a b p q : Nat) (lo hi : Int) : Int → List (List (Int × Bool)) → Bool
  | _, [] => true
  | rCur, certs :: rest =>
    checkCoversNonzero (polyF_coeffs a b p q rCur) lo hi certs &&
      checkAllR a b p q lo hi (rCur + 1) rest

private theorem checkAllR_sound {a b p q : Nat} {lo hi : Int} :
    ∀ (rCur : Int) (rCerts : List (List (Int × Bool))),
      checkAllR a b p q lo hi rCur rCerts = true →
      ∀ r u : Int, rCur ≤ r → r < rCur + (rCerts.length : Int) →
        lo ≤ u → u ≤ hi → polyF a b p q r u ≠ 0
  | rCur, [], _, r, _, hlo, hhi, _, _ => by
    simp only [List.length_nil] at hhi
    omega
  | rCur, certs :: rest, hchk, r, u, hrlo, hrhi, hulo, huhi => by
    unfold checkAllR at hchk
    rw [Bool.and_eq_true] at hchk
    if hr : r = rCur then
      subst hr
      rw [← polyF_coeffs_eval]
      exact checkCoversNonzero_sound lo certs hchk.1 u hulo huhi
    else
      simp only [List.length_cons, Int.ofNat_add] at hrhi
      exact checkAllR_sound (rCur + 1) rest hchk.2 r u (by omega) (by omega) hulo huhi

structure RatioBlock where
  p : Nat
  q : Nat
  lo : Int
  hi : Int
  rMin : Int
  loSplits : List Int
  hiSplits : List Int
  rCerts : List (List (Int × Bool))
  deriving Repr, DecidableEq

def checkBlock (a b : Nat) (blk : RatioBlock) : Bool :=
  decide (0 < blk.q) &&
  decide (2 * (blk.q : Int) ≤ (blk.p : Int) * blk.lo + (blk.rMin + (blk.rCerts.length : Int))) &&
  checkCoversSign (polyF_coeffs a b blk.p blk.q (blk.rMin - 1)) blk.lo blk.hi false blk.loSplits &&
  checkCoversSign (polyF_coeffs a b blk.p blk.q (blk.rMin + (blk.rCerts.length : Int))) blk.lo blk.hi true blk.hiSplits &&
  checkAllR a b blk.p blk.q blk.lo blk.hi blk.rMin blk.rCerts

private theorem checkBlock_sound {a b : Nat} {blk : RatioBlock}
    (hchk : checkBlock a b blk = true) {v u : Int}
    (hv : 3 ≤ v) (hulo : blk.lo ≤ u) (huhi : u ≤ blk.hi)
    (heq : (b : Int) * polyP v = (a : Int) * polyP u) : False := by
  unfold checkBlock at hchk
  simp only [Bool.and_eq_true, decide_eq_true_eq] at hchk
  have hq_pos : 0 < blk.q := hchk.1
  have h2q : 2 * (blk.q : Int) ≤ (blk.p : Int) * blk.lo + (blk.rMin + (blk.rCerts.length : Int)) :=
    hchk.2.1
  have hlo_cov := hchk.2.2.1
  have hhi_cov := hchk.2.2.2.1
  have hall := hchk.2.2.2.2
  set r : Int := (blk.q : Int) * v - (blk.p : Int) * u
  have hF0 : polyF a b blk.p blk.q r u = 0 := polyF_eq_zero_of_polyP_eq heq
  if hlt : r < blk.rMin then
    have hr_le : r ≤ blk.rMin - 1 := by omega
    have h2qv : 2 * (blk.q : Int) ≤ v * (blk.q : Int) :=
      Int.mul_le_mul_of_nonneg_right (by omega) (by omega)
    rw [Int.mul_comm v (blk.q : Int)] at h2qv
    have hz1 : 2 * (blk.q : Int) ≤ (blk.p : Int) * u + r := by omega
    have hmono := polyF_mono_r (a := a) (b := b) hz1 hr_le
    have hneg : (polyF_coeffs a b blk.p blk.q (blk.rMin - 1)).eval u < 0 :=
      checkCoversSign_neg blk.lo blk.loSplits hlo_cov u hulo huhi
    rw [polyF_coeffs_eval] at hneg
    omega
  else if hge : blk.rMin + (blk.rCerts.length : Int) ≤ r then
    have hpu : (blk.p : Int) * blk.lo ≤ (blk.p : Int) * u :=
      Int.mul_le_mul_of_nonneg_left hulo (by omega)
    have hz1 : 2 * (blk.q : Int) ≤ (blk.p : Int) * u + (blk.rMin + (blk.rCerts.length : Int)) := by
      omega
    have hmono := polyF_mono_r (a := a) (b := b) hz1 hge
    have hpos : 0 < (polyF_coeffs a b blk.p blk.q (blk.rMin + (blk.rCerts.length : Int))).eval u :=
      checkCoversSign_pos blk.lo blk.hiSplits hhi_cov u hulo huhi
    rw [polyF_coeffs_eval] at hpos
    omega
  else
    exact checkAllR_sound blk.rMin blk.rCerts hall r u (by omega) (by omega) hulo huhi hF0

def checkRatioBlocks (a b : Nat) (cur hi : Int) : List RatioBlock → Bool
  | [] => decide (hi < cur)
  | blk :: rest =>
    decide (blk.lo ≤ cur) && checkBlock a b blk && checkRatioBlocks a b (blk.hi + 1) hi rest

private theorem checkRatioBlocks_sound {a b : Nat} {hi : Int} :
    ∀ (cur : Int) (blocks : List RatioBlock),
      checkRatioBlocks a b cur hi blocks = true →
      ∀ v u : Int, 3 ≤ v → cur ≤ u → u ≤ hi →
        (b : Int) * polyP v = (a : Int) * polyP u → False
  | cur, [], hchk, _, _, _, hlo, hhi, _ => by
    unfold checkRatioBlocks at hchk
    rw [decide_eq_true_eq] at hchk
    omega
  | cur, blk :: rest, hchk, v, u, hv, hlo, hhi, heq => by
    unfold checkRatioBlocks at hchk
    simp only [Bool.and_eq_true, decide_eq_true_eq] at hchk
    if hu : u ≤ blk.hi then
      exact checkBlock_sound hchk.2.1 hv (by omega) hu heq
    else
      exact checkRatioBlocks_sound (blk.hi + 1) rest hchk.2.2 v u hv (by omega) hhi heq

private theorem no_solution_million_of_certs {a b : Nat}
    {smallMs : List Nat} {blocks : List RatioBlock}
    (hlen : smallMs.length = 20)
    (hsmall : checkSmallList a b 0 smallMs = true)
    (hblocks : checkRatioBlocks a b 23 1000003 blocks = true) :
    ∀ n m : Nat, n ≤ 1000000 → m ≥ n + 5 → b * prod5 m ≠ a * prod5 n := by
  intro n m hn hm heq
  if hns : n < 20 then
    exact checkSmallList_sound 0 smallMs hsmall n m (by omega) (by omega) hm heq
  else
    have hpoly := polyP_eq_of_prod5_eq heq
    exact checkRatioBlocks_sound 23 blocks hblocks ((m : Int) + 3) ((n : Int) + 3)
      (by omega) (by omega) (by omega) hpoly

-- =====================================================================
-- Section 5: Convergent-Strip Certificates for H_(3/2), H_4, H_6, H_12
-- =====================================================================

def smallSieve_H32 : List Nat := [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
def smallSieve_H4  : List Nat := [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 18, 19, 20, 22, 23, 24, 26]
def smallSieve_H6  : List Nat := [0, 0, 0, 0, 0, 0, 0, 0, 0, 14, 15, 16, 18, 19, 21, 22, 24, 25, 27, 28]
def smallSieve_H12 : List Nat := [0, 0, 0, 0, 0, 10, 11, 13, 14, 16, 18, 19, 21, 23, 24, 26, 28, 29, 31, 33]

def blocks_H32 : List RatioBlock := [
  { p := 77, q := 71, lo := 23, hi := 792, rMin := (-1),
    loSplits := [66, 172, 382, 629, 790, 792],
    hiSplits := [792],
    rCerts := [[(57, false), (136, false), (255, false), (359, false), (387, false), (792, true)]] },
  { p := 4763, q := 4392, lo := 793, hi := 53058, rMin := 0,
    loSplits := [53058],
    hiSplits := [2873, 8194, 19900, 36921, 50168, 53058],
    rCerts := [[(2154, true), (4242, true), (5844, true), (6110, true), (53058, false)]] },
  { p := 227353, q := 209644, lo := 53059, hi := 1000003, rMin := 0,
    loSplits := [1000003],
    hiSplits := [158426, 391575, 732485, 1000003],
    rCerts := [[(115007, true), (171135, true), (187295, true), (1000003, false)]] }
]

def blocks_H4 : List RatioBlock := [
  { p := 95, q := 72, lo := 23, hi := 253, rMin := (-1),
    loSplits := [253],
    hiSplits := [66, 141, 221, 253],
    rCerts := [[(32, true), (34, true), (253, false)], [(51, true), (83, true), (94, true), (253, false)]] },
  { p := 859, q := 651, lo := 254, hi := 2425, rMin := (-1),
    loSplits := [608, 1467, 2425],
    hiSplits := [2425],
    rCerts := [[(389, true), (430, true), (580, false), (1130, false), (1854, false), (2367, false), (2425, false)]] },
  { p := 3754, q := 2845, lo := 2426, hi := 164213, rMin := 0,
    loSplits := [164213],
    hiSplits := [8639, 24569, 59786, 111722, 153952, 164213],
    rCerts := [[(6305, true), (11763, true), (15732, true), (16120, true), (164213, false)]] },
  { p := 214837, q := 162816, lo := 164214, hi := 1000003, rMin := 0,
    loSplits := [1000003],
    hiSplits := [470921, 1000003],
    rCerts := [[(328286, true), (455453, true), (478403, true), (1000003, false)]] }
]

def blocks_H6 : List RatioBlock := [
  { p := 83, q := 58, lo := 23, hi := 210, rMin := (-1),
    loSplits := [44, 107, 210],
    hiSplits := [210],
    rCerts := [[(41, true), (53, true), (81, false), (138, false), (193, false), (210, false)]] },
  { p := 342, q := 239, lo := 211, hi := 1324, rMin := 0,
    loSplits := [1324],
    hiSplits := [525, 963, 1275, 1324],
    rCerts := [[(305, true), (329, true), (1324, false)], [(440, true), (680, true), (763, true), (1324, false)]] },
  { p := 2643, q := 1847, lo := 1325, hi := 7687, rMin := (-1),
    loSplits := [3214, 7364, 7687],
    hiSplits := [7687],
    rCerts := [[(1640, true), (1942, false), (3535, false), (5804, false), (7450, false), (7687, false)]] },
  { p := 39987, q := 27944, lo := 7688, hi := 92227, rMin := (-2),
    loSplits := [92227],
    hiSplits := [23962, 53214, 82637, 92227],
    rCerts := [[(10106, true), (92227, false)], [(14381, true), (19363, true), (19540, true), (92227, false)]] },
  { p := 39987, q := 27944, lo := 92228, hi := 1000003, rMin := 1,
    loSplits := [1000003],
    hiSplits := [247496, 576933, 970842, 1000003],
    rCerts := [[(208943, true), (345528, true), (434386, true), (435296, true), (1000003, false)], [(235401, true), (475371, true), (731838, true), (841617, true), (1000003, false)]] }
]

def blocks_H12 : List RatioBlock := [
  { p := 120, q := 73, lo := 23, hi := 279, rMin := (-3),
    loSplits := [53, 133, 279],
    hiSplits := [61, 279],
    rCerts := [[(26, true), (46, false), (108, false), (230, false), (279, false)], [(37, true), (43, true), (67, false), (135, false), (220, false), (279, false)]] },
  { p := 263, q := 160, lo := 280, hi := 6914, rMin := 0,
    loSplits := [6914],
    hiSplits := [835, 2102, 4136, 6227, 6914],
    rCerts := [[(535, true), (727, true), (752, true), (6914, false)], [(781, true), (1745, true), (2864, true), (3574, true), (6914, false)]] },
  { p := 5643, q := 3433, lo := 6915, hi := 66808, rMin := 0,
    loSplits := [66808],
    hiSplits := [18050, 36987, 57459, 66808],
    rCerts := [[(9987, true), (10754, true), (66808, false)], [(16474, true), (27862, true), (35458, true), (35771, true), (66808, false)]] },
  { p := 106691, q := 64907, lo := 66809, hi := 579534, rMin := (-1),
    loSplits := [169914, 406109, 579534],
    hiSplits := [579534],
    rCerts := [[(76018, true), (76019, true), (87166, false), (168845, false), (321156, false), (491529, false), (579534, false)]] },
  { p := 106691, q := 64907, lo := 579535, hi := 1000003, rMin := (-1),
    loSplits := [979307, 1000003],
    hiSplits := [1000003],
    rCerts := [] }
]

-- Kernel-verified certificate predicates
theorem cert_small_H32 : checkSmallList 3 2 0 smallSieve_H32 = true := by decide
theorem cert_small_H4  : checkSmallList 4 1 0 smallSieve_H4  = true := by decide
theorem cert_small_H6  : checkSmallList 6 1 0 smallSieve_H6  = true := by decide
theorem cert_small_H12 : checkSmallList 12 1 0 smallSieve_H12 = true := by decide

theorem cert_blocks_H32 : checkRatioBlocks 3 2 23 1000003 blocks_H32 = true := by decide
theorem cert_blocks_H4  : checkRatioBlocks 4 1 23 1000003 blocks_H4  = true := by decide
theorem cert_blocks_H6  : checkRatioBlocks 6 1 23 1000003 blocks_H6  = true := by decide
theorem cert_blocks_H12 : checkRatioBlocks 12 1 23 1000003 blocks_H12 = true := by decide

-- =====================================================================
-- Section 6: Unconditional Million-Bound Exclusion Theorems + Manifest
-- =====================================================================

theorem no_solution_million_H32 :
    ∀ n m : Nat, n ≤ 1000000 → m ≥ n + 5 → 2 * prod5 m ≠ 3 * prod5 n :=
  no_solution_million_of_certs rfl cert_small_H32 cert_blocks_H32

theorem no_solution_million_H4 :
    ∀ n m : Nat, n ≤ 1000000 → m ≥ n + 5 → 1 * prod5 m ≠ 4 * prod5 n :=
  no_solution_million_of_certs rfl cert_small_H4 cert_blocks_H4

theorem no_solution_million_H6 :
    ∀ n m : Nat, n ≤ 1000000 → m ≥ n + 5 → 1 * prod5 m ≠ 6 * prod5 n :=
  no_solution_million_of_certs rfl cert_small_H6 cert_blocks_H6

theorem no_solution_million_H12 :
    ∀ n m : Nat, n ≤ 1000000 → m ≥ n + 5 → 1 * prod5 m ≠ 12 * prod5 n :=
  no_solution_million_of_certs rfl cert_small_H12 cert_blocks_H12

theorem no_solution_million_all_four :
    (∀ n m : Nat, n ≤ 1000000 → m ≥ n + 5 → 2 * prod5 m ≠ 3 * prod5 n) ∧
    (∀ n m : Nat, n ≤ 1000000 → m ≥ n + 5 → 1 * prod5 m ≠ 4 * prod5 n) ∧
    (∀ n m : Nat, n ≤ 1000000 → m ≥ n + 5 → 1 * prod5 m ≠ 6 * prod5 n) ∧
    (∀ n m : Nat, n ≤ 1000000 → m ≥ n + 5 → 1 * prod5 m ≠ 12 * prod5 n) :=
  ⟨no_solution_million_H32, no_solution_million_H4,
   no_solution_million_H6, no_solution_million_H12⟩

-- Positive controls: known overlapping (m < n + 5) identities for k = 5
theorem positive_controls_overlapping :
    2 * prod5 10 = 3 * prod5 9 ∧
    1 * prod5 1 = 6 * prod5 0 ∧
    1 * prod5 4 = 6 * prod5 2 ∧
    1 * prod5 5 = 12 * prod5 2 := by
  decide

structure CurveCertSummary where
  numA : Nat
  denB : Nat
  nMax : Nat
  blockCount : Nat
  smallSieveCount : Nat
  separatedSolutions : Nat
  deriving Repr, DecidableEq

def w8Manifest : Array CurveCertSummary := Array.mk [
  { numA := 3,  denB := 2, nMax := 1000000, blockCount := 3, smallSieveCount := 20, separatedSolutions := 0 },
  { numA := 4,  denB := 1, nMax := 1000000, blockCount := 4,  smallSieveCount := 20, separatedSolutions := 0 },
  { numA := 6,  denB := 1, nMax := 1000000, blockCount := 5,  smallSieveCount := 20, separatedSolutions := 0 },
  { numA := 12, denB := 1, nMax := 1000000, blockCount := 5, smallSieveCount := 20, separatedSolutions := 0 }
]

theorem w8_manifest_verified :
    w8Manifest.size = 4 ∧
    w8Manifest.all (fun c => decide (c.nMax = 1000000 ∧ c.separatedSolutions = 0)) = true := by
  decide

end Erdos677_k5_SmallV_Million_v152
