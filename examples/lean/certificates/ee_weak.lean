/-!
# Weak corrections to e- e+ -> gamma gamma (PQCF pq_ee_weak): the pieces that are exact

The one-loop coefficients are derived by pq_dirac and pq_ibp and tested through the cancellation of the poles and the decoupling
at low energy; here are the coupling that is left after the renormalisation, the substitutions in the box with three W, and the
relation that the published polarised values must satisfy.
-/

namespace PqcfEeWeak

/-- alpha(0) scheme, left-handed electron, charge -1: the photon-Z mixing z left by the charge's renormalisation, and by the Z's
coupling, add up to the isospin alone -/
theorem mixing_left (s c z : ℝ) (hs : s ≠ 0) (hc : c ≠ 0) (h : s ^ 2 + c ^ 2 = 1) :
    -1 * (s / c) * z + (-1 / 2 + s ^ 2) / (s * c) * z = -1 / 2 / (s * c) * z := by
  field_simp
  ring

/-- and cancel for a right-handed one -/
theorem mixing_right (s c z : ℝ) : -1 * (s / c) * z + s / c * z = 0 := by
  ring

/-- the box's denominator in Feynman parameters is linear in the neutrino's: x0 (1 - x2 t) + 1 - x1 x3 s on x1 + x2 + x3 = 1 -/
theorem box_linear (x0 x1 x2 x3 s t : ℝ) (h : x1 + x2 + x3 = 1) :
    (x1 + x2 + x3) * (x0 + x1 + x2 + x3) - x0 * x2 * t - x1 * x3 * s = x0 * (1 - x2 * t) + (1 - x1 * x3 * s) := by
  have h2 : x0 + x1 + x2 + x3 = x0 + 1 := by linarith
  rw [h, h2]
  ring

/-- y = 2 C / r, C^2 - S^2 = 1: the threshold factor of the inner integral, 1 - 4 / (y^2 s) = (S / C)^2 -/
theorem threshold_factor (C S : ℝ) (hC : C ≠ 0) (h : C ^ 2 - S ^ 2 = 1) : 1 - 4 / (4 * C ^ 2) = (S / C) ^ 2 := by
  have h2 : S ^ 2 = C ^ 2 - 1 := by linarith
  rw [div_pow, h2]
  field_simp

/-- with z = exp x, z (a + r cosh x) = (r / 2) (z - p)(z - q) for the roots p + q = -2 a / r, p q = 1 -/
theorem cosh_roots (a r z p q : ℝ) (hz : z ≠ 0) (h1 : r * (p + q) = -2 * a) (h2 : p * q = 1) :
    z * (a + r * ((z + 1 / z) / 2)) = r / 2 * ((z - p) * (z - q)) := by
  have e : z * (a + r * ((z + 1 / z) / 2)) = a * z + r * (z ^ 2 + 1) / 2 := by field_simp
  rw [e]
  linear_combination (z / 2) * h1 - (r / 2) * h2

/-- partial fractions for the two dilogarithms -/
theorem cosh_partial_fractions (z p q : ℝ) (h1 : z - p ≠ 0) (h2 : z - q ≠ 0) (h3 : p - q ≠ 0) :
    1 / ((z - p) * (z - q)) = (1 / (z - p) - 1 / (z - q)) / (p - q) := by
  field_simp
  ring

/-- the unpolarised correction is the mean of the helicities' ones, so with the Z's part x gL^2, x gR^2 it fixes the W's part -/
theorem unpolarised (x w a b : ℝ) : ((x * a + w) + x * b) / 2 = x * (a + b) / 2 + w / 2 := by
  ring

/-- the correction for a right-handed electron from two polarised ones with the weights p, q of the left-handed cross section -/
theorem right_from_two (l r p q : ℝ) :
    p * (q * l + (1 - q) * r) - q * (p * l + (1 - p) * r) = (p - q) * r := by
  ring

end PqcfEeWeak
