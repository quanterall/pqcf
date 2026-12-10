/-!
# E8: no independent quartic or sextic Casimir (PQCF pq_liealg, plan BR3; certification L8)

The 240 roots of E8 in the orthogonal basis x_1 .. x_8, scaled by 2 to keep integers: 2(±x_i ± x_j) (112) and
Σ ±x_i with an even number of minus signs (128). P_k = Σ_roots (α·x)^k (the 8 zero weights add nothing); the
identities are unchanged by the scaling (both sides homogeneous of the same degree):

  100 P_4 = P_2²,   7200 P_6 = P_2³.

Expanding each of the 128 dense roots' powers ((s·x)⁶ has 1716 monomials) exceeds the kernel's memory, so the 128 are
split into their first and last four coordinates: a sign vector with an even number of minus signs is (even, even) or
(odd, odd) in its halves a = s'·x', b = s''·x'', and by the binomial theorem

  Σ_(even s) (a + b)^k = Σ_m C(k, m) (E_m E'_(k−m) + O_m O'_(k−m)),   E_m = Σ_(even s') (s'·x')^m, ...

(`key`, proved once for any lists). The reflective certificate then normalises only sums over 8 vectors in four
variables. `roots_ok` checks by computation that the roots used are the 240 of E8.
-/

set_option maxHeartbeats 0

namespace PqcfE8

open PqcfCert

/-- the sum of a list of expressions -/
def sumE : List E → E
  | [] => .c 0
  | e :: l => .add e (sumE l)

/-- the same sum as a balanced tree (depth about log2 of the length, for the kernel's recursion) -/
def sumT : ℕ → List E → E
  | 0, l => sumE l
  | d + 1, l => if l.length ≤ 1 then sumE l else .add (sumT d (l.take (l.length / 2))) (sumT d (l.drop (l.length / 2)))

/-- the linear form Σ s_i v_(off + i) -/
def lin : List ℤ → ℕ → E
  | [], _ => .c 0
  | a :: l, i => .add (.mul (.c a) (.v i)) (lin l (i + 1))

/-- the sign vectors of length 4 with an even and with an odd number of −1 -/
def EvenS : List (List ℤ) :=
  [[1, 1, 1, 1], [1, 1, -1, -1], [1, -1, 1, -1], [1, -1, -1, 1], [-1, 1, 1, -1], [-1, 1, -1, 1], [-1, -1, 1, 1],
   [-1, -1, -1, -1]]
def OddS : List (List ℤ) :=
  [[-1, 1, 1, 1], [1, -1, 1, 1], [1, 1, -1, 1], [1, 1, 1, -1], [1, -1, -1, -1], [-1, 1, -1, -1], [-1, -1, 1, -1],
   [-1, -1, -1, 1]]

/-- the 128 roots Σ ±x_i with an even number of minus signs, as (first four signs, last four signs) -/
def halves : List (List ℤ × List ℤ) :=
  EvenS.flatMap (fun s => EvenS.map (fun t => (s, t))) ++ OddS.flatMap (fun s => OddS.map (fun t => (s, t)))

/-- the 112 roots 2(±x_i ± x_j), i < j, as (i, j, coefficient of x_i, coefficient of x_j) -/
def pairs : List (ℕ × ℕ × ℤ × ℤ) :=
  (List.range 8).flatMap fun i => ((List.range 8).filter (fun j => i < j)).flatMap fun j =>
    [(i, j, 2, 2), (i, j, 2, -2), (i, j, -2, 2), (i, j, -2, -2)]

/-- the roots as integer vectors of length 8 -/
def vecA (p : ℕ × ℕ × ℤ × ℤ) : List ℤ :=
  (List.range 8).map fun l => if l = p.1 then p.2.2.1 else if l = p.2.1 then p.2.2.2 else 0
def roots : List (List ℤ) := pairs.map vecA ++ halves.map (fun p => p.1 ++ p.2)

/-- the 240 roots are distinct; the 112 are 2(±e_i ± e_j); the 128 are all of length 8, entries ±1, an even number of
−1 (and there are exactly 2⁷ = 128 such sign vectors, so they are all of them) -/
theorem roots_ok :
    roots.length = 240 ∧ roots.Nodup ∧ pairs.length = 112 ∧ halves.length = 128 ∧
    (∀ p ∈ halves, (p.1 ++ p.2).length = 8 ∧ (∀ a ∈ p.1 ++ p.2, a = 1 ∨ a = -1) ∧ (p.1 ++ p.2).count (-1) % 2 = 0) := by
  decide +kernel

/-- P_k: the 112 roots, and the 128 -/
def PA (k : ℕ) : E := sumT 8 (pairs.map fun p => .pow (.add (.mul (.c p.2.2.1) (.v p.1)) (.mul (.c p.2.2.2) (.v p.2.1))) k)
def PB (k : ℕ) : E := sumE (halves.map fun p => .pow (.add (lin p.1 0) (lin p.2 4)) k)
def P (k : ℕ) : E := .add (PA k) (PB k)

/-- the 128 in factored form -/
def side (L : List (List ℤ)) (off m : ℕ) : E := sumE (L.map fun s => .pow (lin s off) m)
def PBf (k : ℕ) : E := sumE ((List.range (k + 1)).map fun m =>
  .mul (.c (k.choose m)) (.add (.mul (side EvenS 0 m) (side EvenS 4 (k - m))) (.mul (side OddS 0 m) (side OddS 4 (k - m)))))

/-- a normalised term list back as an expression (so that a product sees the normal form, cancelled terms dropped,
not the expansion with its zeros) -/
def monoE : ℕ → List ℕ → E
  | _, [] => .c 1
  | k, e :: es => .mul (.pow (.v k) e) (monoE (k + 1) es)
def toE : List Term → E
  | [] => .c 0
  | t :: l => .add (.mul (.c t.1) (monoE 0 t.2)) (toE l)

def sideN (L : List (List ℤ)) (off m : ℕ) : E := toE (norm2 (side L off m))
def PBn (k : ℕ) : E := sumE ((List.range (k + 1)).map fun m =>
  .mul (.c (k.choose m)) (.add (.mul (sideN EvenS 0 m) (sideN EvenS 4 (k - m))) (.mul (sideN OddS 0 m) (sideN OddS 4 (k - m)))))
/-- P_2 normalised -/
def P2n : E := toE (norm2 (.add (PA 2) (PBn 2)))

section
variable {R : Type*} [CommRing R]

theorem eval_sumE (ρ : ℕ → R) (l : List E) : eval ρ (sumE l) = (l.map (eval ρ)).sum := by
  induction l with
  | nil => simp [sumE, eval]
  | cons e l ih => simp [sumE, eval, ih]

theorem eval_sumT (ρ : ℕ → R) (d : ℕ) (l : List E) : eval ρ (sumT d l) = (l.map (eval ρ)).sum := by
  induction d generalizing l with
  | zero => simp [sumT, eval_sumE]
  | succ d ih =>
    simp only [sumT]
    split
    · exact eval_sumE ρ l
    · rw [eval, ih, ih, ← List.sum_append, ← List.map_append, List.take_append_drop]

theorem sum_range_list (n : ℕ) (f : ℕ → R) : ((List.range n).map f).sum = ∑ m ∈ Finset.range n, f m := by
  induction n with
  | zero => simp
  | succ n ih => simp [List.range_succ, Finset.sum_range_succ, ih]

/-- the binomial theorem summed over a list: Σ_t (a + g t)^k = Σ_m C(k, m) a^m Σ_t (g t)^(k − m) -/
theorem sum_pow_add {β : Type*} (a : R) (L : List β) (g : β → R) (k : ℕ) :
    (L.map fun t => (a + g t) ^ k).sum = ∑ m ∈ Finset.range (k + 1), a ^ m * (L.map fun t => g t ^ (k - m)).sum * k.choose m := by
  induction L with
  | nil => simp
  | cons b L ih =>
    simp only [List.map_cons, List.sum_cons]
    rw [ih, add_pow, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun m _ => by ring

/-- over all pairs of two lists: Σ_(s, t) (f s + g t)^k = Σ_m C(k, m) (Σ_s (f s)^m) (Σ_t (g t)^(k − m)) -/
theorem key {α β : Type*} (L1 : List α) (L2 : List β) (f : α → R) (g : β → R) (k : ℕ) :
    ((L1.flatMap fun s => L2.map fun t => (s, t)).map fun p => (f p.1 + g p.2) ^ k).sum
      = ∑ m ∈ Finset.range (k + 1), (L1.map fun s => f s ^ m).sum * (L2.map fun t => g t ^ (k - m)).sum * k.choose m := by
  induction L1 with
  | nil => simp
  | cons a L1 ih =>
    simp only [List.flatMap_cons, List.map_append, List.sum_append, List.map_map, Function.comp_def, List.map_cons,
      List.sum_cons]
    rw [ih, sum_pow_add, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun m _ => by ring

theorem eval_monoE (ρ : ℕ → R) : ∀ (k : ℕ) (es : List ℕ), eval ρ (monoE k es) = evalMono ρ k es
  | _, [] => by simp [monoE, evalMono, eval]
  | k, e :: es => by simp [monoE, evalMono, eval, eval_monoE ρ (k + 1) es]

theorem eval_toE (ρ : ℕ → R) : ∀ l : List Term, eval ρ (toE l) = evalL ρ l
  | [] => by simp [toE, evalL, eval]
  | t :: l => by simp [toE, evalL, evalT, eval, eval_monoE, eval_toE ρ l]

theorem eval_sideN (ρ : ℕ → R) (L : List (List ℤ)) (off m : ℕ) : eval ρ (sideN L off m) = eval ρ (side L off m) := by
  rw [sideN, eval_toE, evalL_norm2]

theorem PBf_PBn (ρ : ℕ → R) (k : ℕ) : eval ρ (PBf k) = eval ρ (PBn k) := by
  simp only [PBf, PBn, eval_sumE, List.map_map, Function.comp_def, eval, eval_sideN]

theorem P2n_eq (ρ : ℕ → R) : eval ρ P2n = eval ρ (.add (PA 2) (PBn 2)) := by
  rw [P2n, eval_toE, evalL_norm2]

theorem PB_eq (ρ : ℕ → R) (k : ℕ) : eval ρ (PB k) = eval ρ (PBf k) := by
  simp only [PB, PBf, halves, side, eval_sumE, List.map_append, List.sum_append, List.map_map, Function.comp_def,
    eval]
  have ke := key EvenS EvenS (fun s => eval ρ (lin s 0)) (fun t => eval ρ (lin t 4)) k
  have ko := key OddS OddS (fun s => eval ρ (lin s 0)) (fun t => eval ρ (lin t 4)) k
  rw [ke, ko, sum_range_list, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun m _ => ?_
  try simp only [eval, eval_sumE, List.map_map, Function.comp_def]
  push_cast
  ring

end

/-- Tr F⁴ = (Tr F²)² / 100 -/
theorem trace4 (ρ : ℕ → ℚ) : 100 * eval ρ (P 4) = eval ρ (P 2) ^ 2 := by
  have h := PqcfCert.cert2 (.mul (.c 100) (.add (PA 4) (PBn 4))) (.pow P2n 2) (by decide +kernel) ρ
  simp only [eval, P2n_eq] at h
  simp only [P, eval, PB_eq, PBf_PBn]
  simpa using h

/-- Tr F⁶ = (Tr F²)³ / 7200 -/
theorem trace6 (ρ : ℕ → ℚ) : 7200 * eval ρ (P 6) = eval ρ (P 2) ^ 3 := by
  have h := PqcfCert.cert2 (.mul (.c 7200) (.add (PA 6) (PBn 6))) (.pow P2n 3) (by decide +kernel) ρ
  simp only [eval, P2n_eq] at h
  simp only [P, eval, PB_eq, PBf_PBn]
  simpa using h

end PqcfE8
