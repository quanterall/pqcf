/-!
# t -> b f f' with electroweak corrections (PQCF pq_top_weak): the lowest order over the pair's angle, charges, the W's propagator with a
width, the average of the resonant logarithm, and the constants in the comparison with arXiv:0903.1533
-/

namespace PqcfTopWeak

/-- the lowest order's weight (t - s - u) (s + u) has the antiderivative G(u) with G(0) = 0 and G(t - s) = (t - s)^2 (t + 2 s) / 6 -/
theorem weight (t s u h : ℝ) :
    (((t - s) * s * (u + h) + (t - 2 * s) * (u + h) ^ 2 / 2 - (u + h) ^ 3 / 3)
        - ((t - s) * s * u + (t - 2 * s) * u ^ 2 / 2 - u ^ 3 / 3)
      = h * ((t - s - u) * (s + u)) + h ^ 2 * ((t - 2 * s) / 2 - u) - h ^ 3 / 3) ∧
    (t - s) * s * (t - s) + (t - 2 * s) * (t - s) ^ 2 / 2 - (t - s) ^ 3 / 3 = (t - s) ^ 2 * (t + 2 * s) / 6 := by
  constructor <;> ring

/-- the second form factor's interference over the lowest order on the W's shell, x = pt.pb = pb.q = (t - 1) / 2, pt.q = (t + 1) / 2 -/
theorem second_form (t : ℝ) :
    (t + 2) * (-((t - 1) / 2) + (t + 1) / 2 * ((t - 1) / 2))
      = (t - 1) / 2 * ((t - 1) / 2 + 2 * ((t + 1) / 2) * ((t - 1) / 2)) := by
  ring

/-- each stage conserves the charge, so that its classical photon current is transverse -/
theorem charges : (2 : ℚ) / 3 = -1 / 3 + 1 ∧ (1 : ℚ) = 0 - -1 ∧ (1 : ℚ) = 2 / 3 - -1 / 3 := by
  norm_num

/-- unitary gauge with M^2 - i M G =: m in propagator and longitudinal part: q (g - q q / m) = - (s - m) q / m cancels the propagator -/
theorem longitudinal (s m : ℂ) (h : m ≠ 0) (h1 : s - m ≠ 0) : (1 - s / m) / (s - m) = -1 / m := by
  field_simp
  ring

/-- the average of log|x + i g| over 1 / (pi (1 + x^2)) has the derivative 1 / (1 + g): the partial fractions of its integrand -/
theorem partial_fractions (x g : ℝ) (h : x ^ 2 + g ^ 2 ≠ 0) :
    (1 - g ^ 2) * (1 / ((1 + x ^ 2) * (x ^ 2 + g ^ 2))) = 1 / (x ^ 2 + g ^ 2) - 1 / (1 + x ^ 2) := by
  have h1 : (1 : ℝ) + x ^ 2 ≠ 0 := by positivity
  field_simp
  ring

/-- with int dx / (x^2 + g^2) = pi / g -/
theorem derivative (g : ℝ) (h : 0 < g) (h1 : g ≠ 1) : g * ((1 / g - 1) / (1 - g ^ 2)) = 1 / (1 + g) := by
  have h2 : (1 : ℝ) - g ≠ 0 := fun h3 => h1 (by linarith)
  have h3 : (1 : ℝ) + g ≠ 0 := by positivity
  have h4 : (1 : ℝ) - g ^ 2 = (1 - g) * (1 + g) := by ring
  have h5 : g ≠ 0 := ne_of_gt h
  rw [h4]
  field_simp

/-- pi^2 / 3 times the photon between u and anti-d in units of alpha / (4 pi) -/
theorem missing (p : ℝ) : 4 * (-(2 / 3) * (-1 / 3)) * (p ^ 2 / 3) = 8 * p ^ 2 / 27 := by
  ring

/-- the product of the two decays' corrections as printed, percent: 7.147, not 7.155 -/
theorem product : |((1 : ℚ) + 4495 / 100000) * (1 + 2538 / 100000) - 1 - 7147 / 100000| < 1 / 100000 := by
  norm_num [abs_lt]

end PqcfTopWeak
