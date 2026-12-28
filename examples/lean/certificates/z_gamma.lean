/-!
# A fermion pair, a Z and a photon (PQCF pq_z_gamma): algebra of the lowest order and of the phase space, and arithmetic of the tables of arXiv:0710.3083.
-/

namespace PqcfZGamma

/-- the lowest order of the annihilation: S + T + U = Z makes the numerator the sum of two squares -/
theorem born_numerator (s t u z : ℝ) (h : s + t + u = z) : t ^ 2 + u ^ 2 + 2 * s * z = (z - t) ^ 2 + (z - u) ^ 2 := by
  subst h
  ring

/-- the production by crossing S and T: the same function, positive for S > 0 > U -/
theorem crossed_positive (s t u z : ℝ) (h : s + t + u = z) (hs : 0 < s) (hu : u < 0) (hz : 0 < z) (ht : z < s) (hn : u ≠ z) :
    0 < -((s ^ 2 + u ^ 2 + 2 * t * z) / (s * u)) := by
  have e : s ^ 2 + u ^ 2 + 2 * t * z = (z - s) ^ 2 + (z - u) ^ 2 := by
    subst h
    ring
  have p : 0 < (z - s) ^ 2 + (z - u) ^ 2 := by
    have : 0 < (s - z) ^ 2 := pow_pos (by linarith) 2
    nlinarith [sq_nonneg (z - u)]
  rw [e, ← div_neg]
  exact div_pos p (by nlinarith [mul_pos hs (neg_pos.mpr hu)])

/-- the variable tanh(y) of the polar angle takes both poles away -/
theorem poles_mapped (d c : ℝ) (hd : d ≠ 0) (h1 : 1 - c ≠ 0) (h2 : 1 + c ≠ 0) : (1 - c ^ 2) / ((-d / 2 * (1 - c)) * (-d / 2 * (1 + c))) = 4 / d ^ 2 := by
  field_simp
  ring

/-- the mass of a lepton pair at rest, of mass^2 s, and two photons of the energies x w, y w with s = w^2, c the cosine between the photons -/
theorem decay_mass (w x y c : ℝ) :
    (w + x * w + y * w) ^ 2 - ((x * w) ^ 2 + (y * w) ^ 2 + 2 * (x * w) * (y * w) * c) = w ^ 2 * (1 + 2 * x + 2 * y + 2 * x * y * (1 - c)) := by
  ring

/-- the energy of the first photon in the rest frame of the Z, times the mass of the Z -/
theorem decay_energy (w x y c : ℝ) : (w + x * w + y * w) * (x * w) - ((x * w) ^ 2 + (x * w) * (y * w) * c) = w ^ 2 * (x + x * y * (1 - c)) := by
  ring

/-- the energy of the first photon at a given mass of the pair, r = MZ^2 / s -/
theorem decay_solved (r y a : ℝ) (h : 1 + y * a ≠ 0) : 1 + 2 * ((r - 1 - 2 * y) / (2 * (1 + y * a))) + 2 * y + 2 * ((r - 1 - 2 * y) / (2 * (1 + y * a))) * y * a = r := by
  field_simp
  ring

/-- the two sides' shares of the photons add up to one -/
theorem shares (a b : ℝ) (h : a + b ≠ 0) : a / (a + b) + b / (a + b) = 1 := by
  field_simp

/-- the table of u quarks at 1 TeV: 0.13927 pb and 10.28 per cent give 0.15359 pb, not the printed 0.17159 -/
theorem misprint_up : |(13927 : ℚ) / 100000 * (1 + 1028 / 10000) - 15359 / 100000| < 1 / 100000 := by
  rw [abs_lt]
  constructor <;> norm_num

/-- the decay at 50 GeV: the printed widths 39.98 and 35.92 give the printed deviation - 0.1014 within the digits -/
theorem decay_deviation : |(3592 : ℚ) / 3998 - 1 + 1014 / 10000| < 3 / 10000 := by
  rw [abs_lt]
  constructor <;> norm_num

end PqcfZGamma
