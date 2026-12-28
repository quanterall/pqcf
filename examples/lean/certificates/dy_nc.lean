/-!
# The neutral-current Drell-Yan process (PQCF pq_dy_nc): algebra of the photon spectra and arithmetic of the tables of arXiv:0711.0625.
-/

namespace PqcfDyNc

/-- the spectrum of photons of one pair: its soft part and the rest -/
theorem splitting (z : ℝ) (h : 1 - z ≠ 0) : (1 + z ^ 2) / (1 - z) = 2 / (1 - z) - (1 + z) := by
  field_simp
  ring

/-- the spectrum of the interference: its soft part and the rest -/
theorem interference_spectrum (z : ℝ) (h : 1 - z ≠ 0) : z * (1 + z) / (1 - z) = 2 / (1 - z) - (2 + z) := by
  field_simp
  ring

/-- the cut on the photon's energy cancels in the interference: 8 * 2 log(cut) times the average - 3 / 2 of log(t / u) with the weight 3 (1 - y)^2, from the integrals
- 11 / 18 and - 1 / 9 of (1 - y)^2 log y and (1 - y)^2 log(1 - y), against 12 * 2 log(1 / cut) -/
theorem cut_cancels (l : ℝ) : 8 * (2 * l) * (3 * (-11 / 18 - -1 / 9)) - 12 * 2 * (-l) = 0 := by
  ring

/-- the couplings of the Z: left minus right is the isospin alone -/
theorem axial_coupling (s c i q : ℝ) (hs : s ≠ 0) (hc : c ≠ 0) : (i - s ^ 2 * q) / (s * c) - -(s / c * q) = i / (s * c) := by
  field_simp
  ring

/-- the constant of quarks' photons after the subtraction in the MS-bar scheme: - 2 from vertex and soft photons, - 2 subtracted -/
theorem msbar_constant (l lf lm p : ℝ) :
    ((l - lm - 1) * 0 + 3 / 2 * (l - lm) + p - 2) - (3 / 2 * (lf - lm) + 2) = 3 / 2 * (l - lf) + p - 4 := by
  ring

/-- the third scheme's lowest order for u quarks at 70 GeV is the first one's times (137.036 / 132.544)^2 within the printed digits -/
theorem photon_scheme : |(4312 : ℚ) / 1000 * (137036 / 132544) ^ 2 - 4608 / 1000| < 2 / 1000 := by
  rw [abs_lt]
  constructor <;> norm_num

/-- table 3, d quarks at 14 TeV: the printed deviation - 0.045 per cent of the alpha(0) scheme is - 0.45 from the printed cross sections -/
theorem misprint_deviation : |(100 : ℚ) * (4863 / 4885 - 1) + 45 / 100| < 1 / 100 := by
  rw [abs_lt]
  constructor <;> norm_num

/-- table 3, u quarks at 5 TeV: 7.685 10^-4 pb and 11.60 per cent give 8.576 10^-4, not the printed 8.576 10^-3 -/
theorem misprint_power : |(7685 : ℚ) / 10 ^ 7 * (1 + 1160 / 10000) - 8576 / 10 ^ 7| < 2 / 10 ^ 7 := by
  rw [abs_lt]
  constructor <;> norm_num

end PqcfDyNc
