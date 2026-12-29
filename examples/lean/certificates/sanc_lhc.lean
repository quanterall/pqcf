/-!
# W and Z production at the LHC with cuts (PQCF pq_dy_z, pq_dy_w), for the comparison with arXiv:1310.3644
-/

namespace PqcfSancLhc

/-- the greatest cosine that a cut on the transverse momentum p allows for a pair of mass M: p = M / 2 sin -/
theorem cosine (p M c s : ℝ) (hM : M ≠ 0) (h : c ^ 2 + s ^ 2 = 1) (hp : p = M / 2 * s) : c ^ 2 = 1 - 4 * p ^ 2 / M ^ 2 := by
  rw [hp]
  field_simp
  linarith [mul_comm (M ^ 2) (s ^ 2)]

/-- 20 GeV and the least mass of 50 GeV: the cosine is at most 3 / 5 -/
theorem least_mass (c : ℝ) (hc : 0 ≤ c) (h : c ^ 2 = 1 - 4 * 20 ^ 2 / 50 ^ 2) : c = 3 / 5 := by
  have h2 : (c - 3 / 5) * (c + 3 / 5) = 0 := by ring_nf; rw [h]; norm_num
  rcases mul_eq_zero.mp h2 with h3 | h3 <;> linarith

/-- another coupling A = a (1 + x) in the lowest order moves 2 x into the correction d, up to products of two small numbers -/
theorem scheme (a x d : ℝ) : (a * (1 + x)) ^ 2 * (1 + d) = a ^ 2 * (1 + (d + 2 * x)) + a ^ 2 * (x ^ 2 + 2 * x * d + x ^ 2 * d) := by ring

/-- corrections d1, d2 of two bins with the lowest orders b1, b2 give the correction of both, which lies between them -/
theorem bins (b1 b2 d1 d2 : ℝ) (h1 : 0 < b1) (h2 : 0 < b2) (h : d1 ≤ d2) :
    d1 ≤ (b1 * d1 + b2 * d2) / (b1 + b2) ∧ (b1 * d1 + b2 * d2) / (b1 + b2) ≤ d2 := by
  constructor
  · rw [le_div_iff₀ (by linarith)]; nlinarith
  · rw [div_le_iff₀ (by linarith)]; nlinarith

end PqcfSancLhc
