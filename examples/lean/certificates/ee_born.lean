/-!
# Lowest-order e+ e- and e- e- cross sections (PQCF pq_ee_born): polarisation, angular dependence, integrals

Exact statements about the formulas in src/pq_ee_born.erl. The numbers in comparison/ee are double precision.
-/

namespace PqcfEeBorn

/-- a process without equal helicities: the unpolarised cross section (a + b)/4 times 1 - P1 P2, and the asymmetry's part -/
theorem polarisation (a b p q : ℝ) :
    ((1 - p) * (1 + q) * a + (1 + p) * (1 - q) * b) / 4 = (1 - p * q) * ((a + b) / 4) + (q - p) * ((a - b) / 4) := by
  ring

/-- the same as the unpolarised value for (1 - P1 P2)(1 - Peff A), Peff = (P1 - P2)/(1 - P1 P2), A = (a - b)/(a + b) -/
theorem effective_polarisation (a b p q : ℝ) (h : 1 - p * q ≠ 0) (hab : a + b ≠ 0) :
    ((1 - p) * (1 + q) * a + (1 + p) * (1 - q) * b) / 4
      = (a + b) / 4 * (1 - p * q) * (1 - (p - q) / (1 - p * q) * ((a - b) / (a + b))) := by
  field_simp
  try ring

/-- the electron's Z couplings: gL - gR = -1/(2 n), and gL^2 + gR^2 with n^2 = sw2 cw2 -/
theorem couplings (s n : ℝ) (hn : n ≠ 0) :
    (-1 / 2 + s) / n - s / n = -1 / (2 * n) ∧
    ((-1 / 2 + s) / n) ^ 2 + (s / n) ^ 2 = (1 + (1 - 4 * s) ^ 2) / (8 * n ^ 2) := by
  constructor
  · field_simp
    try ring
  · field_simp
    try ring

/-- pair production by a photon with B^2 = 1 - 4 m^2 / s: 1 + 4 m^2 / s + (1 - 4 m^2 / s) c^2, twice -/
theorem photon_pair (B c r : ℝ) (hB : B ^ 2 = 1 - r) :
    (1 + B * c) ^ 2 + (1 - B * c) ^ 2 + 2 * (1 - B ^ 2) = 2 * (1 + r + (1 - r) * c ^ 2) := by
  have h : (1 + B * c) ^ 2 + (1 - B * c) ^ 2 + 2 * (1 - B ^ 2) = 2 + 2 * B ^ 2 * c ^ 2 + 2 * (1 - B ^ 2) := by ring
  rw [h, hB]
  ring

/-- Moeller and Bhabha scattering by a photon: the sum over helicities is a square -/
theorem photon_exchange (c : ℝ) : 16 + (1 + c) ^ 4 + (1 - c) ^ 4 = 2 * (3 + c ^ 2) ^ 2 := by
  ring

/-- Bhabha, opposite helicities: the s and t channels of the photon add up to -u/t (s = 1, t + u = -1) -/
theorem bhabha_channels (t u : ℝ) (ht : t ≠ 0) (h : 1 + t + u = 0) : 1 / 1 + 1 / t = -u / t := by
  have hu : u = -1 - t := by linarith
  rw [hu]
  field_simp
  try ring

/-- two bosons of squared mass m: the angular dependence in partial fractions, with t + u = 2 m - s -/
theorem bosons_partial_fractions (m t u : ℝ) (ht : t ≠ 0) (hu : u ≠ 0) (hk : t + u ≠ 0) :
    t / u + u / t + 4 * m * (2 * m - t - u) / (t * u) - m ^ 2 * (1 / t ^ 2 + 1 / u ^ 2)
      = -2 + ((2 * m - t - u) ^ 2 + 4 * m ^ 2) / (t + u) * (1 / t + 1 / u) - m ^ 2 * (1 / t ^ 2 + 1 / u ^ 2) := by
  field_simp
  try ring

/-- its integral over t at fixed s, k = 2 m - s: the logarithm and the rational part of the Z Z cross section -/
theorem bosons_antiderivative (m k a t : ℝ) (ht : t ≠ 0) (hu : k - t ≠ 0) :
    HasDerivAt (fun x => -2 * x + a * (Real.log x - Real.log (k - x)) + m ^ 2 * (x⁻¹ - (k - x)⁻¹))
      (-2 + a * (1 / t + 1 / (k - t)) - m ^ 2 * (1 / t ^ 2 + 1 / (k - t) ^ 2)) t := by
  have h1 : HasDerivAt (fun x : ℝ => x) 1 t := hasDerivAt_id t
  have h2 : HasDerivAt (fun x : ℝ => k - x) (-1) t := by simpa using (hasDerivAt_id t).const_sub k
  have h3 := (((h1.const_mul (-2)).add (((h1.log ht).sub (h2.log hu)).const_mul a)).add
    (((h1.inv ht).sub (h2.inv hu)).const_mul (m ^ 2)))
  have e : -2 + a * (1 / t + 1 / (k - t)) - m ^ 2 * (1 / t ^ 2 + 1 / (k - t) ^ 2)
      = -2 * 1 + a * (1 / t - -1 / (k - t)) + m ^ 2 * (-1 / t ^ 2 - -(-1) / (k - t) ^ 2) := by
    ring
  rw [e]
  exact h3

/-- H Z: the integral of L (1 - c^2) + 8 r from -1 to 1 by its antiderivative -/
theorem higgs_z_integral (L r : ℝ) :
    (L * (1 - 1 ^ 3 / 3) + 8 * r * 1) - (L * (-1 - (-1) ^ 3 / 3) + 8 * r * (-1)) = 4 / 3 * (L + 12 * r) := by
  ring

/-- the photon pair's angular dependence is that of `bosons_partial_fractions` at m = 0: t = -(1 - c)/2, u = -(1 + c)/2 -/
theorem photon_pairs (c : ℝ) (h1 : 1 - c ≠ 0) (h2 : 1 + c ≠ 0) :
    (-(1 - c) / 2) / (-(1 + c) / 2) + (-(1 + c) / 2) / (-(1 - c) / 2) = 2 * (1 + c ^ 2) / ((1 - c) * (1 + c)) := by
  field_simp
  try ring

end PqcfEeBorn
