/-!
# Mirror symmetry for the quintic (PQCF pq_mirror, plan BR6; certification L3)

1. For every n, the coefficients a_n = (5n)!/(n!)⁵ of the fundamental period satisfy the Picard-Fuchs recurrence
   n⁴ a_n = 5 (5n−4)(5n−3)(5n−2)(5n−1) a_(n−1), stated without division.
2. The instanton numbers n_1 .. n_5, recomputed in Lean's kernel from the periods by the same exact steps as
   pq_mirror (mirror map, Lagrange inversion, Yukawa coupling over ℚ): 2875, 609250, 317206375, 242467530000,
   229305888887625.
-/

namespace PqcfMirror

open Nat in
/-- the Picard-Fuchs recurrence of the quintic's fundamental period, for every k (n = k + 1) -/
theorem period_recurrence (k : ℕ) :
    (k + 1) ^ 4 * (5 * k + 5)! * (k !) ^ 5 =
      5 * ((5 * k + 1) * (5 * k + 2) * (5 * k + 3) * (5 * k + 4)) * (5 * k)! * ((k + 1)!) ^ 5 := by
  have h : (5 * k + 5)! = (5 * k + 5) * (5 * k + 4) * (5 * k + 3) * (5 * k + 2) * (5 * k + 1) * (5 * k)! := by
    rw [show 5 * k + 5 = (5 * k + 4) + 1 by ring, Nat.factorial_succ,
        show 5 * k + 4 = (5 * k + 3) + 1 by ring, Nat.factorial_succ,
        show 5 * k + 3 = (5 * k + 2) + 1 by ring, Nat.factorial_succ,
        show 5 * k + 2 = (5 * k + 1) + 1 by ring, Nat.factorial_succ,
        Nat.factorial_succ]
    ring
  rw [h, Nat.factorial_succ]
  ring

/-! Truncated power series over ℚ as lists of coefficients -/

def get (s : List ℚ) (k : ℕ) : ℚ := s.getD k 0

def mul (s t : List ℚ) (n : ℕ) : List ℚ :=
  (List.range n).map (fun m => ((List.range (m + 1)).map (fun k => get s k * get t (m - k))).sum)

/-- 1 / s, s₀ = 1 -/
def inv (s : List ℚ) (n : ℕ) : List ℚ :=
  (List.range (n - 1)).foldl (fun acc m =>
    acc ++ [-(((List.range (m + 1)).map (fun k => get s (k + 1) * get acc (m - k))).sum)]) [1]

def pow (s : List ℚ) (n : ℕ) : ℕ → List ℚ
  | 0 => 1 :: List.replicate (n - 1) 0
  | e + 1 => mul s (pow s n e) n

/-- exp f, f₀ = 0: m e_m = Σ_{k=1..m} k f_k e_(m−k) -/
def exp (f : List ℚ) (n : ℕ) : List ℚ :=
  (List.range (n - 1)).foldl (fun e m =>
    e ++ [(((List.range (m + 1)).map (fun k => ((k + 1 : ℕ) : ℚ) * get f (k + 1) * get e (m - k))).sum) / ((m + 1 : ℕ) : ℚ)]) [1]

def harmonic (k : ℕ) : ℚ := ((List.range k).map (fun j => (1 : ℚ) / ((j + 1 : ℕ) : ℚ))).sum

def a (k : ℕ) : ℚ := ((5 * k).factorial : ℚ) / ((k.factorial : ℚ) ^ 5)
def b (k : ℕ) : ℚ := a k * 5 * (harmonic (5 * k) - harmonic k)

/-- q / z = exp(B / w0) -/
def mirrorMap (n : ℕ) : List ℚ :=
  let w0 := (List.range n).map a
  let bs := (List.range n).map b
  exp (mul bs (inv w0 n) n) n

/-- Lagrange inversion: z = x H(x), [x^k] z = (1/k) [w^(k−1)] G(w)^(−k) -/
def inverse (g : List ℚ) (n : ℕ) : List ℚ :=
  let gi := inv g n
  (List.range n).map (fun k => get (pow gi n (k + 1)) k / ((k + 1 : ℕ) : ℚ))

/-- S(Z(q)) for Z with Z₀ = 0 (Horner) -/
def compose (s z : List ℚ) (n : ℕ) : List ℚ :=
  s.reverse.foldl (fun acc c => (mul acc z n).zipWith (· + ·) (c :: List.replicate (n - 1) 0)) (List.replicate n 0)

def yukawa (n : ℕ) : List ℚ :=
  let w0 := (List.range n).map a
  let zq := inverse (mirrorMap n) n                    -- z / q
  let z := 0 :: zq.take (n - 1)                         -- z as a series in q
  let comp := fun s => compose s z n
  let w0q := comp w0
  let dlog := (1 :: List.replicate (n - 1) 0).zipWith (· + ·)
                (mul (0 :: (List.range (n - 1)).map (fun k => ((k + 1 : ℕ) : ℚ) * get zq (k + 1))) (inv zq n) n)
  let oneMinus := comp (1 :: (-3125) :: List.replicate (n - 2) 0)
  let den := mul (mul w0q w0q n) oneMinus n
  (mul (pow dlog n 3) (inv den n) n).map (· * 5)

/-- Y = 5 + Σ n_d d³ q^d / (1 − q^d) solved for n_1 .. n_(n−1) -/
def instantons (n : ℕ) : List ℚ :=
  let y := yukawa n
  (List.range (n - 1)).foldl (fun ns i =>
    let d := i + 1
    let known := ((List.range i).filter (fun j => d % (j + 1) = 0)).map (fun j => get ns j * ((j + 1 : ℕ) : ℚ) ^ 3)
    ns ++ [(get y d - known.sum) / ((d : ℕ) : ℚ) ^ 3]) []

theorem instanton_numbers : instantons 6 = [2875, 609250, 317206375, 242467530000, 229305888887625] := by
  decide +kernel

end PqcfMirror
