/-!
# Single top quark production with electroweak corrections (PQCF pq_single_top): crossing of the lowest order, the second form factor's
interference, the constants of the subtracted splitting function, charges and couplings, for the comparison with arXiv:1008.1859.
Units of the W's mass; t = mt^2, s = energy^2, x = the virtuality of the W in the t channels.
-/

namespace PqcfSingleTop

/-- the decay's weight (S + U) (t - S - U) at the crossed points: b u -> t d with S = x, U = t - s - x is isotropic; b antid -> t antiu with S = x, U = s -/
theorem crossing (s t x : ℝ) :
    (x + (t - s - x)) * (t - x - (t - s - x)) = -(s * (s - t)) ∧ (x + s) * (t - x - s) = -((s + x) * (s + x - t)) := by
  constructor <;> ring

/-- lowest order of b antid -> t antiu: with y = 1 - x the integrand (a - y) (b - y) / y^2 = a b / y^2 - (a + b) / y + 1 -/
theorem integrand (a b y : ℝ) (h : y ≠ 0) : (a - y) * (b - y) / y ^ 2 = a * b / y ^ 2 - (a + b) / y + 1 := by
  field_simp
  ring

/-- the second form factor at one angle: the trace is 2 u (t - s - u), so over the lowest order 4 (s + u) (t - s - u) it is u / (2 (s + u)) -/
theorem second_form (s t u : ℝ) :
    (t - u) * u + (s + u) * (t - s - u) - (t - s) * s = 2 * u * (t - s - u) := by
  ring

/-- averaged over the angle, int_0^l u (l - u) / 2 = l^3 / 12 over int_0^l (s + u) (l - u) = s l^2 / 2 + l^3 / 6 with l = t - s -/
theorem second_form_average (s t : ℝ) (h : t + 2 * s ≠ 0) :
    (t - s) ^ 3 / 12 = (t - s) / (2 * (t + 2 * s)) * (s * (t - s) ^ 2 / 2 + (t - s) ^ 3 / 6) := by
  rw [div_mul_eq_mul_div, eq_div_iff (mul_ne_zero two_ne_zero h)]
  ring

/-- (1 + z^2) / (1 - z) - 2 / (1 - z) = - (1 + z); its integral over z is - 3/2, and with log(1 - z) it is 7/4 from int x^n log x = - 1 / (n + 1)^2 -/
theorem splitting (z : ℝ) (h : 1 - z ≠ 0) :
    (1 + z ^ 2) / (1 - z) - 2 / (1 - z) = -(1 + z) ∧ (1 : ℚ) + 1 / 2 = 3 / 2 ∧ (2 : ℚ) * (-1) - 1 * (-1 / 4) = -7 / 4 := by
  refine ⟨?_, by norm_num, by norm_num⟩
  rw [← sub_div, div_eq_iff h]
  ring

/-- the charges, outgoing minus incoming, of u antid -> t antib, b u -> t d and b antid -> t antiu -/
theorem charges :
    -(2 : ℚ) / 3 - 1 / 3 + 2 / 3 + 1 / 3 = 0 ∧ (1 : ℚ) / 3 - 2 / 3 + 2 / 3 - 1 / 3 = 0 ∧ (1 : ℚ) / 3 - 1 / 3 + 2 / 3 - 2 / 3 = 0 := by
  norm_num

/-- a Z and a W between two doublets: the difference of the two couplings of a doublet is cw / sw, for any charge; the photon's is 1. Together
the squares are 1 / sw^2, the coupling of a triplet of bosons -/
theorem doublet (s c q : ℝ) (hs : s ≠ 0) (hc : c ≠ 0) (h : s ^ 2 + c ^ 2 = 1) :
    (1 / 2 - s ^ 2 * q) / (s * c) - (-1 / 2 - s ^ 2 * (q - 1)) / (s * c) = c / s ∧ (c / s) ^ 2 + 1 = 1 / s ^ 2 := by
  constructor
  · rw [← sub_div, div_eq_div_iff (mul_ne_zero hs hc) hs]
    linear_combination (-s) * h
  · rw [div_pow, div_add_one (pow_ne_zero 2 hs)]
    rw [show c ^ 2 + s ^ 2 = 1 by linarith]

/-- a small width of the top quark: - 4 Q^2 units of alpha / (4 pi) with Q = 2/3 is - (4/9) alpha / pi -/
theorem width_limit (a p : ℝ) : -4 * ((2 : ℝ) / 3) ^ 2 * (a / (4 * p)) = -(4 / 9) * (a / p) := by
  ring

end PqcfSingleTop
