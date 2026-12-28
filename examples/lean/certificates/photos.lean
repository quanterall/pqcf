/-!
# Photons from the leptons of Z and W bosons, and parton density grids (PQCF pq_dy_fsr, pq_pdf), for the comparison with arXiv:1212.6783
-/

namespace PqcfPhotos

/-- mass of the pair after a photon of energy x sqrt(s) / 2: the part 1 - x of the square remains -/
theorem pair_mass (r x : ℝ) : r ^ 2 - 2 * r * (x * r / 2) = (1 - x) * r ^ 2 := by
  ring

/-- W decay: with the photon's momentum for its polarisation, the photon from the W cancels its own propagator; q1 is the lepton pair, k q1 the product, k^2 = 0 -/
theorem w_emission (s s1 kq : ℝ) (h : s = s1 + 2 * kq) (hk : kq ≠ 0) : 1 / (s1 - s) * (2 * kq + 0) = -1 := by
  subst h
  have : s1 - (s1 + 2 * kq) ≠ 0 := by
    intro h; apply hk; linarith
  field_simp
  ring

/-- the photon's spectrum split into its pole and a polynomial -/
theorem spectrum (z : ℝ) (h : 1 - z ≠ 0) : (1 + z ^ 2) / (1 - z) = 2 / (1 - z) - (1 + z) := by
  field_simp
  ring

/-- the lepton's angle at the lowest order: 3/4 (1 + c^2) has the mean 1 for c from -1 to 1 -/
theorem angle_mean : (3 / 4 * (1 + 1 ^ 3 / 3) - 3 / 4 * (-1 + (-1) ^ 3 / 3) : ℝ) / 2 = 1 := by
  norm_num

/-- the map u^2 (3 - 2 u) of the photon's direction: its rate 6 u (1 - u) follows from the difference quotient -/
theorem map_rate (u h : ℝ) :
    (u + h) ^ 2 * (3 - 2 * (u + h)) - u ^ 2 * (3 - 2 * u) = h * (6 * u * (1 - u)) + h ^ 2 * (3 - 6 * u - 2 * h) := by
  ring

/-- interpolation in pq_pdf: with slopes from the differences between neighbours, every quadratic a + b x + c x^2 is exact on equal steps; nodes -1, 0, 1, 2 -/
theorem interpolation (a b c t : ℝ) :
    (2 * t ^ 3 - 3 * t ^ 2 + 1) * a + (t ^ 3 - 2 * t ^ 2 + t) * (((a + b + c) - (a - b + c)) / 2)
        + (3 * t ^ 2 - 2 * t ^ 3) * (a + b + c) + (t ^ 3 - t ^ 2) * (((a + 2 * b + 4 * c) - a) / 2)
      = a + b * t + c * t ^ 2 := by
  ring

/-- a photon and its counterpart at the lowest order, weights w and - w over n directions: the rate does not change -/
theorem rate_unchanged (w n : ℝ) (h : n ≠ 0) : w + n * (-w / n) = 0 := by
  field_simp
  ring

/-- the paper's QED correction to the W's width with the scale MW exp(-11/12), so that the logarithm is 11/6; p is pi^2 / 3:
the part of the fermions' charges vanishes, the part of the W's charge does not -/
theorem separation (Qw Qu Qd p : ℝ) :
    Qw ^ 2 * (11 / 6 - p) + (Qu ^ 2 + Qd ^ 2) * (11 / 8 - 3 / 4 * (11 / 6)) = Qw ^ 2 * (11 / 6 - p) := by
  ring

end PqcfPhotos
