/-!
# The charged-current Drell-Yan process with a one-loop correction (PQCF pq_dy_cc): algebra behind the comparison with arXiv:hep-ph/0506110.
Qu, Qd: the quarks' charges, Ql = Qd - Qu that of the lepton l-.
-/

namespace PqcfDyCc

/-- two propagators of the W with one complex pole m split into a difference, whatever m is -/
theorem splitting (s s' m : ℂ) (h : s - m ≠ 0) (h' : s' - m ≠ 0) (hs : s - s' ≠ 0) :
    1 / ((s - m) * (s' - m)) = 1 / (s - s') * (1 / (s' - m) - 1 / (s - m)) := by
  rw [div_sub_div _ _ h' h, div_mul_div_comm, div_eq_div_iff (mul_ne_zero h h') (mul_ne_zero hs (mul_ne_zero h' h))]
  ring

/-- the printed pole (M - i G)^2 is not the lowest order's M^2 - i M G: the imaginary parts are - 2 M G and - M G -/
theorem printed_pole (M G : ℝ) (hM : M ≠ 0) (hG : G ≠ 0) : -(2 * M * G) ≠ -(M * G) := by
  intro h
  have h1 : M * G = 0 := by linarith
  exact (mul_ne_zero hM hG) h1

/-- the W's radiation couples to the charge that the quarks lose, so the classical current is conserved: Qu - Qd + Ql = 0 -/
theorem charges : (2 : ℚ) / 3 - (-1 / 3) + (-1) = 0 := by
  norm_num

/-- the averages over the angle with the weight 3 (1 - y)^2: of - ln y term by term, 3 (1 - 2 / 4 + 1 / 9), and of - ln (1 - y), 3 / 9 -/
theorem averages : (3 : ℚ) * (1 - 2 / 4 + 1 / 9) = 11 / 6 ∧ (3 : ℚ) * (1 / 9) = 1 / 3 := by
  norm_num

/-- the factor of log|s - M^2| -/
theorem resonant_logarithm : -8 * (1 + (-1 / 3) * (11 / 6) - 2 / 3 * (1 / 3) : ℚ) = -4 / 3 := by
  norm_num

/-- the formula for hard photons at s' = s, without its logarithms: over 2 s^2 it is - 5 / 3 beside - sum Q^2 -/
theorem soft_limit (s : ℚ) (hs : s ≠ 0) :
    (-(2 / 3) * (s ^ 2 + s * s + s ^ 2) * ((-1) ^ 2 + 1) - 1 / 3 * (s * (s + s)) * (-1) * (4 * (2 / 3) + 5 * (-1 / 3))) / (2 * s ^ 2) = -5 / 3 := by
  rw [div_eq_iff (mul_ne_zero two_ne_zero (pow_ne_zero 2 hs))]
  ring

/-- the same from the classical current: 2 (Qu <ln(1 - y)> + Qdbar <ln y>) for the lepton l+ of charge 1 -/
theorem classical_current : 2 * (2 / 3 * (-1 / 3) + 1 / 3 * (-11 / 6) : ℚ) = -5 / 3 := by
  norm_num

/-- with + 1 for the charge Q_l in the formula the soft limit would be another -/
theorem other_sign :
    (-(2 / 3) * 3 * 2 - 1 / 3 * 2 * 1 * (4 * (2 / 3) + 5 * (-1 / 3)) : ℚ) / 2 ≠ -5 / 3 := by
  norm_num

/-- the lowest order: 1 / 12 G^2 M^4 u^2 / (2 pi^2 s D) over the angles, with int u^2 = 4 pi s^2 / 3 -/
theorem lowest_order (G M s D p : ℝ) (hs : s ≠ 0) (hD : D ≠ 0) (hp : p ≠ 0) :
    1 / 12 * (G ^ 2 * M ^ 4) / (2 * p ^ 2 * s * D) * (4 * p * s ^ 2 / 3) = G ^ 2 * M ^ 4 * s / (18 * p * D) := by
  rw [div_mul_div_comm, div_eq_div_iff 
    (mul_ne_zero (mul_ne_zero (mul_ne_zero (mul_ne_zero two_ne_zero (pow_ne_zero 2 hp)) hs) hD) three_ne_zero)
    (mul_ne_zero (mul_ne_zero (by norm_num) hp) hD)]
  ring

/-- table 2: corrected over lowest order with alpha(0), minus the same with the Fermi constant, lies between 5.8 and 6.1 per cent at 40 and 120 GeV, not at 7.3 -/
theorem table_two :
    (58 : ℚ) / 1000 < 2617 / 2454 - 2665 / 2646 ∧ (2617 : ℚ) / 2454 - 2665 / 2646 < 61 / 1000 ∧
      (58 : ℚ) / 1000 < 7721 / 8258 - 7796 / 8906 ∧ (7721 : ℚ) / 8258 - 7796 / 8906 < 61 / 1000 := by
  norm_num

end PqcfDyCc
