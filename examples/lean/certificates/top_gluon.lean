/-!
# t -> b f f' and single top quarks with a gluon (PQCF pq_top_gluon): the lowest order's trace, the path of the vertex integral above the
threshold, the width in the propagator and in the field's constant, the sampling, colour
-/

namespace PqcfTopGluon

/-- the vector current's trace, 2 C + 3 P with P = pt.pb and C = - P + (pb.q) (pt.q) / q^2, is half the factor of the lowest order -/
theorem born (t b s : ℝ) (h : s ≠ 0) :
    2 * (-((t + b - s) / 2) + ((t + b - s) / 2 - b) * (t - (t + b - s) / 2) / s) + 3 * ((t + b - s) / 2)
      = (t + b - 2 * s + (t - b) ^ 2 / s) / 2 := by
  field_simp
  ring

/-- above the threshold M(u) = u^2 t + (1 - u)^2 b - 2 u (1 - u) P with S = t + b + 2 P, as a square around v = (b + P) / S -/
theorem square (u t b P : ℝ) :
    u ^ 2 * t + (1 - u) ^ 2 * b - 2 * u * (1 - u) * P = (t + b + 2 * P) * u ^ 2 - 2 * (b + P) * u + b := by
  ring

/-- its imaginary part at u = x + i y is 2 y (S x - (b + P)); on the path y = x (1 - x) (v - x) / v it is not positive -/
theorem path (x v S : ℝ) (hv : 0 < v) (hS : 0 < S) (h0 : 0 ≤ x) (h1 : x ≤ 1) :
    2 * (x * (1 - x) * (v - x) / v) * (S * x - S * v) = -(2 * S * x * (1 - x) * (x - v) ^ 2 / v) ∧
    0 ≤ 2 * S * x * (1 - x) * (x - v) ^ 2 / v := by
  constructor
  · field_simp
    ring
  · have h2 : 0 ≤ 1 - x := by linarith
    positivity

/-- the propagator with a width relative to the one without: z / (z - i g) = (z^2 + i g z) / (z^2 + g^2), with the square z^2 / (z^2 + g^2) -/
theorem width_factor (z g : ℝ) (h : z ^ 2 + g ^ 2 ≠ 0) :
    (z ^ 2 / (z ^ 2 + g ^ 2)) ^ 2 + (g * z / (z ^ 2 + g ^ 2)) ^ 2 = z ^ 2 / (z ^ 2 + g ^ 2) := by
  rw [div_pow, div_pow, ← add_div, div_eq_div_iff (pow_ne_zero 2 h) h]
  ring

/-- the integrand of the field's constant with a width: x / (x^2 + g^2), which gives - log g, minus 1, plus a term that vanishes with g -/
theorem field_constant (x g : ℝ) (h : x ^ 2 + g ^ 2 ≠ 0) :
    (1 - x) * x / (x ^ 2 + g ^ 2) = x / (x ^ 2 + g ^ 2) - 1 + g ^ 2 / (x ^ 2 + g ^ 2) := by
  field_simp
  ring

/-- the sampling of the exchanged W: cos = (a - 1 / y) / b makes a - b cos = 1 / y -/
theorem pole (a b y : ℝ) (hb : b ≠ 0) : a - b * ((a - 1 / y) / b) = 1 / y := by
  field_simp
  ring

/-- colour: CF for one line, and 3 / 4 CF as / pi = as / pi for a pair of massless quarks -/
theorem colour : ((3 : ℚ) ^ 2 - 1) / (2 * 3) = 4 / 3 ∧ (3 : ℚ) / 4 * (4 / 3) = 1 := by
  constructor <;> norm_num

end PqcfTopGluon
