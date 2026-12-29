/-!
# Inclusive cross sections at the LHC (PQCF pq_hadron, pq_top_hadron), for the comparison with arXiv:1207.4400 and arXiv:1301.3687
-/

namespace PqcfMcsanc

/-- a scale mu instead of the pair's mass M: the logarithm of the pair's mass that the tables carry, with lz = log z -/
theorem scale (lm lmu lz k : ℝ) : 2 * k - lz + (lm - lmu) = (2 * k - lz + lm) - lmu := by
  ring

/-- s channel: the integral of u (u - m^2) over the scattering angle, x = -u from 0 to s - m^2 = l -/
theorem s_channel (l m : ℝ) : ∫ x in (0:ℝ)..l, x * (x + m ^ 2) = l ^ 3 / 3 + m ^ 2 * l ^ 2 / 2 := by
  have h : ∀ x : ℝ, x * (x + m ^ 2) = x ^ 2 + m ^ 2 * x := fun x => by ring
  simp_rw [h]
  rw [intervalIntegral.integral_add (Continuous.intervalIntegrable (by fun_prop) _ _) (Continuous.intervalIntegrable (by fun_prop) _ _)]
  rw [intervalIntegral.integral_const_mul, integral_pow, integral_id]
  norm_num
  ring

/-- the weight of a gluon's quarks and antiquarks: int_0^1 (z^2 + (1 - z)^2) / 2 dz = 1 / 3 -/
theorem splitting : ∫ z in (0:ℝ)..1, (z ^ 2 + (1 - z) ^ 2) / 2 = 1 / 3 := by
  have h : ∀ z : ℝ, (z ^ 2 + (1 - z) ^ 2) / 2 = z ^ 2 - z + 1 / 2 := fun z => by ring
  simp_rw [h]
  rw [intervalIntegral.integral_add (Continuous.intervalIntegrable (by fun_prop) _ _) (Continuous.intervalIntegrable (by fun_prop) _ _),
    intervalIntegral.integral_sub (Continuous.intervalIntegrable (by fun_prop) _ _) (Continuous.intervalIntegrable (by fun_prop) _ _)]
  rw [integral_pow, integral_id, intervalIntegral.integral_const]
  norm_num

/-- the mass of the quarks from a gluon: the logarithm in the process and in the subtraction cancel (a: its factor, r: the finite part) -/
theorem collinear (a r lmu lm ls : ℝ) : (a * (ls - lm) + r) - a * (lmu - lm) = a * (ls - lmu) + r := by
  ring

/-- the pieces of table 4 of arXiv:1207.4400 for H W+, in units of 0.0001 pb: their sum is the correction of table 2 -/
theorem pieces : (9277 : ℤ) + 6916 - 109233 + 104547 - 9717 + 9107 = 10897 := by
  norm_num

/-- the correction that the cross sections of table 3 give for antitop quarks in the t channel, 90.44(7) and 95.18(2) pb: between -5.1 and -4.8 per cent for
all values within the errors, so that -4.08 cannot be right -/
theorem antitop (n l : ℝ) (hn : 90.37 ≤ n ∧ n ≤ 90.51) (hl : 95.16 ≤ l ∧ l ≤ 95.20) : -5.1 < 100 * (n / l - 1) ∧ 100 * (n / l - 1) < -4.8 := by
  obtain ⟨h1, h2⟩ := hn
  obtain ⟨h3, h4⟩ := hl
  have hp : 0 < l := by linarith
  constructor
  · have : (0.949 : ℝ) < n / l := by rw [lt_div_iff₀ hp]; linarith
    linarith
  · have : n / l < (0.952 : ℝ) := by rw [div_lt_iff₀ hp]; linarith
    linarith

/-- top quarks in the t channel, 152.13(9) and 158.73(2) pb: the printed -4.17 fits -/
theorem top (n l : ℝ) (hn : 152.04 ≤ n ∧ n ≤ 152.22) (hl : 158.71 ≤ l ∧ l ≤ 158.75) : -4.3 < 100 * (n / l - 1) ∧ 100 * (n / l - 1) < -4.0 := by
  obtain ⟨h1, h2⟩ := hn
  obtain ⟨h3, h4⟩ := hl
  have hp : 0 < l := by linarith
  constructor
  · have : (0.957 : ℝ) < n / l := by rw [lt_div_iff₀ hp]; linarith
    linarith
  · have : n / l < (0.96 : ℝ) := by rw [div_lt_iff₀ hp]; linarith
    linarith

end PqcfMcsanc
