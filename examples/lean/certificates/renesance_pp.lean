/-!
# W and Z production with electroweak and QCD corrections (PQCF pq_dy_z, pq_dy_qcd), for the comparison with arXiv:2207.04332
-/

namespace PqcfRenesancePp

/-- the two loops' couplings for gluons: 3 alpha Q^2 -> alpha_s / 2 is alpha = alpha_s / 6 for a unit charge -/
theorem gluon_coupling (a : ℝ) : 3 * (a / 6) = a / 2 := by
  ring

/-- the photon and quark part of the averaged square: t^2 + u^2 + 2 s s1 with t + u = s - s1 -/
theorem averaged (s s1 t u : ℝ) (h : t + u = s - s1) (ht : t ≠ 0) (hu : u ≠ 0) :
    (t ^ 2 + u ^ 2 + 2 * s * s1) / (t * u) = (s ^ 2 + s1 ^ 2) / (t * u) - 2 := by
  have e : t ^ 2 + u ^ 2 + 2 * s * s1 = s ^ 2 + s1 ^ 2 - 2 * (t * u) := by
    have : s = t + u + s1 := by linarith
    subst this
    ring
  rw [e]
  field_simp

/-- collinear parts of the closed form: the logarithm, the mass term and the constant give (1 + z^2) / (1 - z) (L - 1) -/
theorem collinear (z L : ℝ) (h : 1 - z ≠ 0) :
    (1 + z ^ 2) / (1 - z) * L - 2 * z / (1 - z) - (1 - z) = (1 + z ^ 2) / (1 - z) * (L - 1) := by
  field_simp
  ring

/-- at the pair's mass as scale the logarithm of s over the scale is - log z: ls, lm are the logarithms of s and of the pair's mass^2 -/
theorem scale (ls lm lz k : ℝ) (h : lm = ls + lz) : k * (ls - lm + 2 * k) = k * (2 * k - lz) := by
  subst h
  ring

/-- an event and its counterpart without the gluon: what is subtracted is added back, whatever the weight -/
theorem subtraction (event counter integral : ℝ) : (event - counter) + (counter + integral) = event + integral := by
  ring

/-- the scheme: a correction relative to a lowest order that is larger by 1 + 2 x, to first order in x and d -/
theorem scheme (b d x : ℝ) : b * (1 + 2 * x) * (1 + (d - 2 * x)) = b * (1 + d) + b * (2 * x * (d - 2 * x)) := by
  ring

/-- the angle of Collins and Soper: both light-cone products differ by the energies' and momenta's cross terms -/
theorem angle (e1 z1 e2 z2 : ℝ) : (e1 + z1) * (e2 - z2) - (e1 - z1) * (e2 + z2) = 2 * (z1 * e2 - e1 * z2) := by
  ring

/-- densities between two scales: the weights add up to one and give the values at the ends -/
theorem interpolation (a b f : ℝ) : (1 - f) * a + f * b = a + f * (b - a) := by
  ring

end PqcfRenesancePp
