/-!
# Small-angle Bhabha scattering in first order (PQCF pq_ee_sabs): the algebra of the phase space and of the soft limit
-/

namespace PqcfEeSabs

/-- the recoiling system p1 + q = p3 + k has W^2 = m^2 + k3 when the other lepton's energy is (s - k3) / (2 sqrt s) -/
theorem recoil (r k3 m2 : ℝ) (h : r ≠ 0) : r ^ 2 - 2 * r * ((r ^ 2 - k3) / (2 * r)) + m2 = m2 + k3 := by
  field_simp
  ring

/-- the limits of k1 / k3: with D^2 = A^2 - 4 m^2 W^2 the lower one, (A - D) / (2 W^2), is 2 m^2 / (A + D), free of cancellation -/
theorem lower_limit (A D m2 W2 : ℝ) (hD : D ^ 2 = A ^ 2 - 4 * m2 * W2) (hW : W2 ≠ 0) (h : A + D ≠ 0) :
    (A - D) / (2 * W2) = 2 * m2 / (A + D) := by
  rw [div_eq_div_iff (mul_ne_zero two_ne_zero hW) h]
  linear_combination -hD

/-- a soft photon: the squared amplitude is the lowest order 2 (s^2 + u^2) / t^2 times the squared current of the line -/
theorem soft_limit (s u t k1 k3 m2 : ℝ) (ht : t ≠ 0) (h1 : k1 ≠ 0) (h3 : k3 ≠ 0) :
    -4 * ((s ^ 2 + u ^ 2 + s ^ 2 + u ^ 2) / (t * k1 * k3)
        + 2 * m2 / t ^ 2 * ((s ^ 2 + u ^ 2) / k1 ^ 2 + (s ^ 2 + u ^ 2) / k3 ^ 2))
      = 2 * (s ^ 2 + u ^ 2) / t ^ 2 * (4 * (-t / (k1 * k3) - m2 / k1 ^ 2 - m2 / k3 ^ 2)) := by
  field_simp
  ring

/-- the lowest order: 2 e^4 (s^2 + u^2) / t^2 over 16 pi s^2, with dt = s / 2 dcos and e^2 = 4 pi alpha -/
theorem lowest_order (s u t a p : ℝ) (hs : s ≠ 0) (ht : t ≠ 0) (hp : p ≠ 0) :
    2 * (4 * p * a) ^ 2 * (s ^ 2 + u ^ 2) / t ^ 2 / (16 * p * s ^ 2) * (s / 2) = p * a ^ 2 * (s ^ 2 + u ^ 2) / (s * t ^ 2) := by
  field_simp
  ring

/-- the flux of nearly real photons at the smallest -t = m^2 x^2 / (1 - x): the mass term leaves x^2 / (1 + (1 - x)^2), which is positive -/
theorem flux_at_minimum (x m2 : ℝ) (h : x ≠ 0) (hm : m2 ≠ 0) (h1 : 1 - x ≠ 0) :
    1 - 2 * m2 * x ^ 2 / (m2 * x ^ 2 / (1 - x) * (1 + (1 - x) ^ 2)) = x ^ 2 / (1 + (1 - x) ^ 2) := by
  have h2 : 1 + (1 - x) ^ 2 ≠ 0 := by positivity
  field_simp
  ring

/-- the correction of a line is independent of the photon cut: the soft part's coefficient of log Delta, 2 (L - 1), is minus the
integral of the current over k1 / k3 = y at fixed k3, whose terms are 1 and the two mass terms at the limits y0 and y1 -/
theorem mass_terms (t m2 y0 y1 : ℝ) (ht : t ≠ 0) (h0 : y0 = m2 / -t) (h1 : y1 = -t / m2) (hm : m2 ≠ 0) :
    m2 / -t * (1 / y0 - 1 / y1) + m2 / -t * (y1 - y0) = 2 * (1 - (m2 / t) ^ 2) := by
  subst h0 h1
  have h : -t ≠ 0 := neg_ne_zero.mpr ht
  field_simp
  ring

end PqcfEeSabs
