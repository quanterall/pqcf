/-!
# q qbar -> gamma g g (PQCF pq_qq_prompt): colour sums, the three-gluon vertex under a gauge transformation, the phase space
-/

namespace PqcfQqPrompt

/-- the colour sums N CF^2 and N CF (CF - CA / 2) for N = 3, CF = (N^2 - 1) / (2 N), CA = N -/
theorem colour : ((3 : ℚ) * ((3 ^ 2 - 1) / (2 * 3)) ^ 2 = 16 / 3) ∧
    ((3 : ℚ) * ((3 ^ 2 - 1) / (2 * 3)) * ((3 ^ 2 - 1) / (2 * 3) - 3 / 2) = -2 / 3) := by
  constructor <;> norm_num

/-- the squared sum of the two colour orders x = a + i b and y = c + i d: the interference counts twice -/
theorem two_orders (a b c d p q : ℝ) :
    p * (a ^ 2 + b ^ 2) + p * (c ^ 2 + d ^ 2) + q * (a * c + b * d) + q * (c * a + d * b)
      = p * (a ^ 2 + b ^ 2 + c ^ 2 + d ^ 2) + 2 * q * (a * c + b * d) := by
  ring

/-- the pair's current for e1 = k1, each component: with t = k1.k2 and w = k1.e2 it is e2 minus a multiple of the pair's momentum, which
a conserved quark line removes; e2 is what the gauge transformation of the quark line leaves -/
theorem pair_current (k1 k2 e2 t w : ℝ) (h : t ≠ 0) :
    (2 * t * e2 - 2 * w * k1 + w * (k1 - k2)) / (2 * t) = e2 - w / (2 * t) * (k1 + k2) := by
  field_simp
  ring

/-- the first gluon is light-like: its energy, its part along the pair and its part across, with b = x / (2 - x) -/
theorem light_like (E x c s : ℝ) (h : 2 - x ≠ 0) (hc : c ^ 2 + s ^ 2 = 1) :
    (E * (1 - x / 2) * (1 + x / (2 - x) * c)) ^ 2
      = (E * (1 - x / 2) * (x / (2 - x) + c)) ^ 2 + E ^ 2 * (1 - x) * s ^ 2 := by
  have hs : s ^ 2 = 1 - c ^ 2 := by linarith
  rw [hs]
  field_simp
  ring

/-- the mass of the pair that recoils against a photon of energy x E, and the norm of the sampling density -/
theorem recoil (E x : ℝ) : (2 * E - x * E) ^ 2 - (x * E) ^ 2 = 4 * E ^ 2 * (1 - x) := by
  ring

theorem density (x : ℝ) (h0 : x ≠ 0) (h1 : 1 - x ≠ 0) : 1 / x + 1 / (1 - x) = 1 / (x * (1 - x)) := by
  field_simp
  ring

end PqcfQqPrompt
