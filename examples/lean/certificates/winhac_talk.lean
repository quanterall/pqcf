/-!
# Shift of the W boson's mass by photons from the lepton (PQCF pq_w_shift), for the comparison with arXiv:0911.0572
-/

namespace PqcfWinhacTalk

/-- the transverse mass of a lepton and a neutrino with opposite transverse momenta p: a photon that leaves the lepton the share x multiplies its
square by x -/
theorem transverse_mass (p x : ℝ) : 2 * (x * p) * p * (1 - (-1)) = x * (2 * p * p * (1 - (-1))) := by ring

/-- the share of events above a transverse mass, (3 c + c^3) / 4, has the lowest order's distribution 3 (1 + c^2) / 4 in the cosine as its derivative -/
theorem share_derivative (c : ℝ) : HasDerivAt (fun c : ℝ => (3 * c + c ^ 3) / 4) (3 / 4 * (1 + c ^ 2)) c := by
  have h : HasDerivAt (fun c : ℝ => (3 * c + c ^ 3) / 4) ((3 * 1 + ((3 : ℕ) : ℝ) * c ^ (3 - 1)) / 4) c :=
    (((hasDerivAt_id' c).const_mul 3).add (hasDerivAt_pow 3 c)).div_const 4
  refine h.congr_deriv ?_
  first
    | (norm_num; ring)
    | (push_cast; ring)
    | norm_num

/-- it runs from 0 to 1 -/
theorem share_ends : ((3 * 0 + 0 ^ 3) / 4 : ℝ) = 0 ∧ ((3 * 1 + 1 ^ 3) / 4 : ℝ) = 1 := by norm_num

/-- away from x = 1 the lost energy times the splitting function is the polynomial 1 + x^2 ... -/
theorem lost_energy (x : ℝ) (h : x ≠ 1) : (1 + x ^ 2) / (1 - x) * (1 - x) = 1 + x ^ 2 := by
  have : (1 - x) ≠ 0 := sub_ne_zero.mpr (Ne.symm h)
  field_simp

/-- ... whose integral is 4 / 3: one photon takes on average 4 / 3 L of the lepton's energy -/
theorem mean_energy : ∫ x in (0:ℝ)..1, (1 + x ^ 2) = 4 / 3 := by
  rw [intervalIntegral.integral_add (by simp) (by apply Continuous.intervalIntegrable; continuity)]
  simp [integral_pow]
  norm_num

/-- the best shift: a parabola with the sums b = sum D S / V and a = sum S^2 / V has its least value at b / a -/
theorem least_squares (a b c t : ℝ) (ha : 0 < a) : a * (b / a) ^ 2 - 2 * b * (b / a) + c ≤ a * t ^ 2 - 2 * b * t + c := by
  have h : a * t ^ 2 - 2 * b * t + c - (a * (b / a) ^ 2 - 2 * b * (b / a) + c) = a * (t - b / a) ^ 2 := by
    field_simp
    ring
  have h2 : 0 ≤ a * (t - b / a) ^ 2 := mul_nonneg ha.le (sq_nonneg _)
  linarith

end PqcfWinhacTalk
