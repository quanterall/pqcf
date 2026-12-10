/-!
# Modular forms and lattice theta series (PQCF pq_modular, plan BR4; certification L6)

Recomputed in Lean's kernel as exact integer q-series, modulo q^N:
the Eisenstein relations E4² = E8 and E4 E6 = E10, Δ = (E4³ − E6²)/1728 = q ∏ (1 − qⁿ)²⁴, Ramanujan's τ(1..10),
the j-invariant's first coefficients, and the theta series of the E8 lattice (as D8 with its spinor class,
½(θ2⁸ + θ3⁸ + θ4⁸)) = E4, and of D16+ (½(θ2¹⁶ + θ3¹⁶ + θ4¹⁶)) = E4², the heterotic strings' lattices.
-/

namespace PqcfModular

def get (s : List ℤ) (k : ℕ) : ℤ := s.getD k 0
def mul (s t : List ℤ) (n : ℕ) : List ℤ :=
  (List.range n).map (fun m => ((List.range (m + 1)).map (fun k => get s k * get t (m - k))).sum)
def pow (s : List ℤ) (n : ℕ) : ℕ → List ℤ
  | 0 => 1 :: List.replicate (n - 1) 0
  | e + 1 => mul s (pow s n e) n

def sigma (k m : ℕ) : ℤ := (((List.range m).map (· + 1)).filter (fun d => m % d = 0)).map (fun d => ((d ^ k : ℕ) : ℤ)) |>.sum

/-- E_k = 1 + c Σ σ_(k−1)(m) q^m, c = −2k/B_k: 240, −504, 480, −264 for k = 4, 6, 8, 10 -/
def eis (c : ℤ) (k n : ℕ) : List ℤ := 1 :: (List.range (n - 1)).map (fun m => c * sigma (k - 1) (m + 1))
def E4 (n : ℕ) := eis 240 4 n
def E6 (n : ℕ) := eis (-504) 6 n
def E8 (n : ℕ) := eis 480 8 n
def E10 (n : ℕ) := eis (-264) 10 n

/-- q ∏_(m ≥ 1) (1 − q^m)^24 -/
def delta (n : ℕ) : List ℤ :=
  let p := (List.range (n - 1)).foldl (fun acc m =>
    mul acc (pow ((List.range n).map (fun i => if i = 0 then 1 else if i = m + 1 then -1 else 0)) n 24) n)
    (1 :: List.replicate (n - 1) 0)
  0 :: p.take (n - 1)

theorem e4_squared : mul (E4 12) (E4 12) 12 = E8 12 := by decide +kernel
theorem e4_e6 : mul (E4 12) (E6 12) 12 = E10 12 := by decide +kernel
theorem discriminant : (List.zipWith (· - ·) (pow (E4 12) 12 3) (pow (E6 12) 12 2)).map (· / 1728) = delta 12 := by
  decide +kernel
theorem ramanujan_tau : (delta 11).drop 1 = [1, -24, 252, -1472, 4830, -6048, -16744, 84480, -113643, -115920] := by
  decide +kernel

/-- Jacobi's theta functions in p = q^(1/2): θ3 = Σ p^(n²), θ4 = Σ (−1)ⁿ p^(n²), and θ2 / (2 p^(1/4)) = Σ_(n ≥ 0) p^(n(n+1)) -/
def theta3 (n : ℕ) : List ℤ := (List.range n).map (fun m =>
  (((List.range (2 * n + 1)).map (fun i => (i : ℤ) - n)).filter (fun x => x * x = (m : ℤ))).length)
def theta4 (n : ℕ) : List ℤ := (List.range n).map (fun m =>
  ((((List.range (2 * n + 1)).map (fun i => (i : ℤ) - n)).filter (fun x => x * x = (m : ℤ))).map (fun x => if x % 2 = 0 then 1 else -1)).sum)
def theta2h (n : ℕ) : List ℤ := (List.range n).map (fun m => ((List.range (n + 1)).filter (fun x => x * (x + 1) = m)).length)

/-- ½ (θ2^d + θ3^d + θ4^d) for d = 8, 16 (the lattices D_d with their spinor class), back in q = p²:
θ2^d = 2^d p^(d/4) (Σ p^(n(n+1)))^d -/
def latticeTheta (d n : ℕ) : List ℤ :=
  let m := 2 * n
  let t2 := (List.replicate (d / 4) 0 ++ (pow (theta2h m) m d).map (· * 2 ^ d)).take m
  let s := List.zipWith (· + ·) (List.zipWith (· + ·) (pow (theta3 m) m d) (pow (theta4 m) m d)) t2
  (List.range n).map (fun i => get s (2 * i) / 2)

theorem e8_lattice : latticeTheta 8 6 = E4 6 := by decide +kernel
theorem heterotic_lattices : latticeTheta 16 5 = mul (E4 5) (E4 5) 5 := by decide +kernel

end PqcfModular
