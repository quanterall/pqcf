/-!
# Gluon corrections to a boson's decay into two quarks, to t -> b W and to Drell-Yan (PQCF pq_qcd_pair): sums over spins, the scalar vertex, and four formulas of arXiv:hep-ph/0610268
-/

namespace PqcfQcdPair

/-- the vector and the axial current, m for the first quark's mass and - m, with P = p1.p2: the sum has no term odd in m -/
theorem v_minus_a_even (S P m n : ℝ) (hS : S ≠ 0) (hP : S = m ^ 2 + n ^ 2 + 2 * P) :
    (2 * P + 4 * m * n + 2 * (P + m ^ 2) * (P + n ^ 2) / S - P - m * n) + (2 * P - 4 * m * n + 2 * (P + m ^ 2) * (P + n ^ 2) / S - P + m * n)
      = (2 * S ^ 2 - S * (m ^ 2 + n ^ 2) - (m ^ 2 - n ^ 2) ^ 2) / S := by
  have h : P = (S - m ^ 2 - n ^ 2) / 2 := by linarith
  subst h
  field_simp
  ring

/-- the scalar vertex between the spinors: gamma^al (A + mb)(B + mt) gamma_al with A = pb - K, B = pt - K, K = r (u pt + v pb), k = K^2 / r^2 -/
theorem scalar_vertex (r u v t b P k : ℝ) (hk : k = u ^ 2 * t ^ 2 + v ^ 2 * b ^ 2 + 2 * u * v * P) :
    4 * (P - r * (u * t ^ 2 + v * P) - r * (u * P + v * b ^ 2) + r ^ 2 * k) + 4 * t * b
        - 2 * b * ((1 - r * u) * t - r * v * b) - 2 * t * ((1 - r * v) * b - r * u * t)
      = 4 * P + r * (2 * u * (t * b - t ^ 2 * 1 - 2 * P) + 2 * v * (t * b - b ^ 2 - 2 * P)) + 4 * r ^ 2 * k := by
  ring

/-- the printed lowest order of the charged current is the usual factor for one massive lepton, y = m^2 / s -/
theorem charged_born (s m : ℝ) (hs : s ≠ 0) :
    s - 3 / 2 * m ^ 2 + m ^ 6 / (2 * s ^ 2) = s * (1 - m ^ 2 / s) ^ 2 * (1 + m ^ 2 / (2 * s)) := by
  field_simp
  ring

/-- the printed lowest order of the neutral current: V0 (1 + 2 y) - 6 y A with A the part of the lepton's axial coupling -/
theorem neutral_born (s m V A : ℝ) (hs : s ≠ 0) :
    4 / (9 * s) * (1 - m ^ 2 / s) * V + 4 * m ^ 2 / (3 * s ^ 2) * (V - 2 * A) = 4 / (9 * s) * (V * (1 + 2 * m ^ 2 / s) - 6 * m ^ 2 / s * A) := by
  field_simp
  ring

/-- the double logarithm of the vertex above the threshold, - log^2(- s - i 0) / 2, has the additional real part pi^2 / 2 -/
theorem continuation (L p : ℝ) : (-(((L : ℂ) - p * Complex.I) ^ 2) / 2).re = -(L ^ 2) / 2 + p ^ 2 / 2 := by
  simp [pow_two, Complex.mul_re, Complex.mul_im, Complex.sub_re, Complex.sub_im]
  ring

/-- so the printed constant - 2 - pi^2 / 6 becomes - 2 + pi^2 / 3 -/
theorem drell_yan_constant (p : ℝ) : (-2 - p ^ 2 / 6) + p ^ 2 / 2 = -2 + p ^ 2 / 3 := by
  ring

/-- t -> b W with a massless b quark, x = MW^2 / mt^2, l = log(1 - x): the printed logarithm and the missing term together -/
theorem top_logarithm (x l : ℝ) (hx : x ≠ 0) (h : 1 + 2 * x ≠ 0) :
    -((1 - x) * l / (2 * x)) + (1 - x) * l / (2 * x * (1 + 2 * x)) = -((1 - x) * l / (1 + 2 * x)) := by
  have h2 : 2 * x ≠ 0 := mul_ne_zero two_ne_zero hx
  have e : (1 - x) * l / (2 * x) = (1 - x) * l * (1 + 2 * x) / (2 * x * (1 + 2 * x)) := by
    rw [mul_div_mul_right _ _ h]
  have g : (1 - x) * l / (1 + 2 * x) = (1 - x) * l * (2 * x) / (2 * x * (1 + 2 * x)) := by
    rw [mul_comm (2 * x) (1 + 2 * x), mul_div_mul_right _ _ h2]
  rw [e, g]
  ring

end PqcfQcdPair
