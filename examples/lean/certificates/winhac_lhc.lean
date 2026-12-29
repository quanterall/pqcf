/-!
# p p -> W -> mu nu with photons beyond the first order (PQCF pq_dy_ll, pq_dy_w), for the comparison with arXiv:1310.5994
-/

namespace PqcfWinhacLhc

/-- the weak correction w as a factor of the photons' part q: the total is the first order q + w and the product -/
theorem product (q w : ℝ) : (1 + q) * (1 + w) - 1 = q + w + q * w := by
  ring

/-- what is left when the photons alone are taken away from the total is the weak correction times (1 + q) -/
theorem weak_part (q w : ℝ) : ((1 + q) * (1 + w) - 1) - q = w * (1 + q) := by
  ring

/-- the lepton's energy with one photon: at a cross section that falls like 1 / p the splitting function's integral has no pole -/
theorem kernel_pole (z : ℝ) (h : 1 - z ≠ 0) : (1 + z ^ 2) / (1 - z) * (z - 1) = -(1 + z ^ 2) := by
  field_simp
  ring

/-- its value is - 4 / 3, the first case of the test of pq_dy_ll:operator -/
theorem kernel_first : (∫ z in (0 : ℝ)..1, -(1 + z ^ 2)) = -4 / 3 := by
  rw [intervalIntegral.integral_neg, intervalIntegral.integral_add (Continuous.intervalIntegrable (by fun_prop) _ _) (Continuous.intervalIntegrable (by fun_prop) _ _)]
  simp [integral_pow]
  norm_num

/-- a power is an eigenfunction, so that two photons in a row give the square: with K p^-n = e p^-n -/
theorem two_photons (e f : ℝ) (K : ℝ →ₗ[ℝ] ℝ) (h : K f = e * f) : K (K f) / 2 = e ^ 2 / 2 * f := by
  have : K (e * f) = e * K f := by simpa using K.map_smul e f
  rw [h, this, h]
  ring

/-- the lepton's transverse momentum after the photon passes the cut p exactly if it was above p / z before -/
theorem cut (k p z : ℝ) (hz : 0 < z) : p ≤ z * k ↔ p / z ≤ k := by
  rw [div_le_iff₀ hz, mul_comm]

end PqcfWinhacLhc
