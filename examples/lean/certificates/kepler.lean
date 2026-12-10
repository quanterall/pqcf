/-!
# Stumpff functions (PQCF pq_kepler, phase M1 of satellite-swarm-eagents' math inventory)

S(z) = Σ_k (−z)^k / (2k+3)!, C(z) = Σ_k (−z)^k / (2k+2)!. The float path's series near zero (|z| < 1e−6) keeps the terms
to z²: 1/6 − z/120 + z²/5040 and 1/2 − z/24 + z²/720; these are the first three terms of each, exactly. And the
identity behind the universal-variable propagation's Lagrange coefficients, (1 − zS)² = C(2 − zC), holds for the
series' coefficients (it is checked to order z⁶ here; for the functions it is sin²/x² = (1 − cos)(1 + cos)/x²).
-/

namespace PqcfKepler

def sCoef (k : ℕ) : ℚ := (-1) ^ k / ((2 * k + 3).factorial : ℚ)
def cCoef (k : ℕ) : ℚ := (-1) ^ k / ((2 * k + 2).factorial : ℚ)

theorem float_series_terms : [sCoef 0, sCoef 1, sCoef 2] = [1/6, -1/120, 1/5040] ∧
    [cCoef 0, cCoef 1, cCoef 2] = [1/2, -1/24, 1/720] := by decide +kernel

/-- power series as coefficient lists, truncated at order n -/
def get (l : List ℚ) (i : ℕ) : ℚ := l.getD i 0
def mul (p q : List ℚ) (n : ℕ) : List ℚ := (List.range n).map (fun k => ((List.range (k + 1)).map (fun i => get p i * get q (k - i))).sum)
def shift (p : List ℚ) : List ℚ := 0 :: p                      -- times z

/-- (1 − zS)² = C (2 − zC), coefficients of z⁰ .. z⁶ -/
theorem stumpff_identity :
    let n := 7
    let S := (List.range n).map sCoef
    let C := (List.range n).map cCoef
    let oneMinusZS := (List.range n).map (fun k => (if k = 0 then 1 else 0) - get (shift S) k)
    let twoMinusZC := (List.range n).map (fun k => (if k = 0 then 2 else 0) - get (shift C) k)
    mul oneMinusZS oneMinusZS n = mul C twoMinusZC n := by decide +kernel

end PqcfKepler
