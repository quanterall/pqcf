/-!
# The decay t -> b l nu with one-loop corrections (PQCF pq_top_weak): arithmetic and algebra behind the comparison with arXiv:hep-ph/0703043.
-/

namespace PqcfTopLnu

/-- the product of two propagators 1 / (x + i g) and 1 / (y - i g): its real part is (x y + g^2) / ((x^2 + g^2) (y^2 + g^2)), the numerator of -/
theorem propagator_product (x y g : ℂ) :
    (x - Complex.I * g) * (y + Complex.I * g) = (x * y + g ^ 2) + Complex.I * (g * (x - y)) := by
  linear_combination (-g ^ 2) * Complex.I_sq

/-- the real representation x / (x^2 + g^2) of each keeps x y and loses g^2: nothing is left of it on the resonance, where the exact product is 1 / g^2 -/
theorem on_resonance (g : ℝ) (hg : g ≠ 0) :
    (0 * 0 + g ^ 2) / ((0 ^ 2 + g ^ 2) * (0 ^ 2 + g ^ 2)) = 1 / g ^ 2 ∧ (0 * 0 : ℝ) / ((0 ^ 2 + g ^ 2) * (0 ^ 2 + g ^ 2)) = 0 := by
  constructor
  · rw [div_eq_div_iff (by positivity) (by positivity)]
    ring
  · simp

/-- for equal virtualities the lost part and the kept part add up to the whole -/
theorem lost_part (x g : ℝ) (h : x ^ 2 + g ^ 2 ≠ 0) : x ^ 2 / (x ^ 2 + g ^ 2) ^ 2 + g ^ 2 / (x ^ 2 + g ^ 2) ^ 2 = 1 / (x ^ 2 + g ^ 2) := by
  rw [← add_div, div_eq_div_iff (pow_ne_zero 2 h) h]
  ring

/-- the two decays with the paper's rounded widths: product over the W's width, lowest order and with the corrections, within half a unit of the last digit -/
theorem two_decays :
    |(14800 : ℚ) / 10000 * (21970 / 100000) / (2141 / 1000) - 15187 / 100000| < 1 / 100000 ∧
      |(15466 : ℚ) / 10000 * (22528 / 100000) / (2141 / 1000) - 16274 / 100000| < 1 / 100000 := by
  constructor <;> rw [abs_lt] <;> constructor <;> norm_num

/-- the complete correction from the paper's widths is above 7.45 and below 7.48 per cent, that of arXiv:0903.1533 is 6.993; the difference lies within 0.02 of
2 alpha / pi = 0.4646 per cent -/
theorem constant_shift :
    |(100 : ℚ) * (16064 / 14948 - 1) - 6993 / 1000 - 4646 / 10000| < 2 / 100 := by
  rw [abs_lt]
  constructor <;> norm_num

/-- the schemes: both decays lose Delta r, the complete one 2 Delta r; the paper's numbers give 2.85, 2.86 and 5.72 = 2 * 2.86 per cent -/
theorem schemes : ((449 : ℚ) - 164) / 100 = 285 / 100 ∧ ((254 : ℚ) + 32) / 100 = 286 / 100 ∧ ((747 : ℚ) - 175) / 100 = 2 * (286 / 100) := by
  norm_num

end PqcfTopLnu
