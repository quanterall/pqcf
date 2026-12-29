/-!
# p p -> W -> l nu with electroweak corrections (PQCF pq_dy_w, pq_pdf), for the comparison with arXiv:0806.3822
-/

namespace PqcfWinhac

/-- the photon of the W is divided between the parts before and after the W: a = D0, b = D1 are the denominators, c the vertex -/
theorem separation (a b i f c : ℂ) (ha : a ≠ 0) (hb : b ≠ 0) (h : a - b ≠ 0) :
    i / b + f / a + c / (a * b) = (i + c / (a - b)) / b + (f - c / (a - b)) / a := by
  field_simp
  ring

/-- the soft photons' logarithm: the sum over the charges - Qu, Qd, 1 of the incoming quarks and the lepton and over their pairs, with
L = log(s / m^2), t = log(s / - t), u = log(s / - u), is the sum of eqs. 7, 9 and 10 of the paper if the second logarithm has Qu -/
theorem soft_logarithm (Qu Qd L t u : ℝ) (h : Qu = Qd + 1) :
    -(Qu ^ 2 + Qd ^ 2 + 1) - 2 * ((-Qu) * Qd * L + (-Qu) * 1 * (L - u) + Qd * 1 * (L - t))
      = (Qd ^ 2 * (L - 1) + Qu ^ 2 * (L - 1) - 1) + 2 * (Qd * t - Qu * u + 1) + (L - 2) := by
  subst h
  ring

/-- with the printed charge Qd in that place, 2 u (logarithm of the cut) would remain -/
theorem printed_bracket (Qu Qd t u : ℝ) (h : Qu = Qd + 1) :
    2 * (Qd * t - Qd * u + 1) - 2 * (Qd * t - Qu * u + 1) = 2 * u := by
  subst h
  ring

/-- the lowest order between two cosines: 3/8 (1 - c)^2 has the antiderivative - (1 - c)^3 / 8; from - 1 to 1 it is 1 -/
theorem share (a b : ℝ) :
    -(1 - b) ^ 3 / 8 - -(1 - a) ^ 3 / 8 = 3 / 8 * ((b - a) - (b ^ 2 - a ^ 2) + (b ^ 3 - a ^ 3) / 3) := by
  ring

/-- the cut on the transverse momentum, s (1 - c^2) / 4 > p^2, is c^2 < 1 - 4 p^2 / s -/
theorem transverse_cut (s p c : ℝ) (hs : 0 < s) : p ^ 2 < s * (1 - c ^ 2) / 4 ↔ c ^ 2 < 1 - 4 * p ^ 2 / s := by
  rw [lt_sub_iff_add_lt, ← sub_pos, ← sub_pos (b := c ^ 2 + 4 * p ^ 2 / s)]
  have e : s * (1 - c ^ 2) / 4 - p ^ 2 = s / 4 * (1 - (c ^ 2 + 4 * p ^ 2 / s)) := by
    field_simp
    ring
  rw [e]
  constructor
  · intro h
    exact (mul_pos_iff_of_pos_left (by positivity)).mp h
  · intro h
    exact mul_pos (by positivity) h

/-- slopes of the parabola through three nodes at distances h and k are exact for a + b x + c x^2 -/
theorem parabola_slope (a b c h k : ℝ) (hh : h ≠ 0) (hk : k ≠ 0) (s : h + k ≠ 0) :
    ((a - (a - b * h + c * h ^ 2)) / h * k + ((a + b * k + c * k ^ 2) - a) / k * h) / (h + k) = b := by
  field_simp
  ring

/-- the lowest order of densities f + d g is bilinear: the difference of both signs has no term of higher order -/
theorem two_signs (f1 f2 g1 g2 : ℝ) : ((f1 + g1) * (f2 + g2) - (f1 - g1) * (f2 - g2)) / 2 = f1 * g2 + g1 * f2 := by
  ring

end PqcfWinhac
