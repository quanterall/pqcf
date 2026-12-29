/-!
# W and Z production with one gluon (PQCF pq_dy_qcd), for the comparison with arXiv:0901.2785
-/

namespace PqcfDyQcd

/-- gluon and quark: the paper's bracket P (- 7 / 4) + 9 / 8 - z / 4 with P = (z^2 + (1 - z)^2) / 2 is half the known MS-bar coefficient -/
theorem gluon_quark (z : ℝ) :
    (z ^ 2 + (1 - z) ^ 2) / 2 * (-7 / 4) + 9 / 8 - z / 4 = 1 / 2 * (1 / 2 + 3 * z - 7 / 2 * z ^ 2) := by
  ring

/-- virtual and soft gluons less the subtraction: the quark's mass drops out. l = log(s / m^2), k = log(mu^2 / m^2), L = log(4 w^2 / s), c the constant -/
theorem mass_drops_out (l k L c : ℝ) :
    ((3 / 2 + L) * (l - 1) + c) - ((3 / 2 + L) * (k - 1) + 7 / 2 - L ^ 2 / 2) = (3 / 2 + L) * (l - k) + L ^ 2 / 2 + (c - 7 / 2) := by
  ring

/-- for the charged current the two masses give twice the same with l the mean of both logarithms -/
theorem charged (a b L : ℝ) :
    1 / 2 * ((3 / 2 + L) * (a + b - 2) + 2 * (-1 / 2)) = (3 / 2 + L) * ((a + b) / 2 - 1) + -1 / 2 := by
  ring

/-- the printed constant - 1 / 2 - pi^2 / 6 and the known one - 1 / 2 + pi^2 / 3 differ by pi^2 / 2 -/
theorem missing : (-1 / 2 + Real.pi ^ 2 / 3) - (-1 / 2 - Real.pi ^ 2 / 6) = Real.pi ^ 2 / 2 := by
  ring

/-- times alpha_s C_F / pi this is 2 pi alpha_s / 3, for alpha_s = 0.1326 more than 27.7 and less than 27.8 per cent -/
theorem effect : (0.277 : ℝ) < 0.1326 * (4 / 3) / Real.pi * (Real.pi ^ 2 / 2) ∧ 0.1326 * (4 / 3) / Real.pi * (Real.pi ^ 2 / 2) < 0.278 := by
  have h : 0.1326 * (4 / 3) / Real.pi * (Real.pi ^ 2 / 2) = 0.0884 * Real.pi := by
    field_simp
    ring
  rw [h]
  constructor
  · nlinarith [Real.pi_gt_d4]
  · nlinarith [Real.pi_lt_d4]

/-- the lowest order of the charged current with the lepton's mass, x = m^2 / s -/
theorem lepton_mass (x : ℝ) : 1 - 3 / 2 * x + x ^ 3 / 2 = (1 - x) ^ 2 * (1 + x / 2) := by
  ring

end PqcfDyQcd
