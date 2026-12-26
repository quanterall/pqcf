/-!
# QED corrections to two neutral bosons (PQCF pq_ee_qed): the pieces that are exact

The one-loop coefficients are derived by pq_dirac and pq_ibp and tested through the cancellation of the poles; here are the
statements the evaluation relies on: how omega drops out, the poles of the subtracted neutral current, the bubbles'
coefficients, and the roots in the three-mass triangle.
-/

namespace PqcfEeQed

/-- soft photons below w and hard ones between w and w' add up to soft ones below w' -/
theorem omega_drops_out (b lw lw' lr K : ℝ) :
    (b * (lw - lr + 3 / 4) + K) + b * (lw' - lw) = b * (lw' - lr + 3 / 4) + K := by
  ring

/-- the pole terms of 2 (1 - e L + e^2 (L^2 - p) / 2) (-2 / e^2 - 3 / e - 8), multiplied by e^2 -/
theorem neutral_current_poles (e L p : ℝ) :
    2 * (1 - e * L + e ^ 2 * ((L ^ 2 - p) / 2)) * (-2 - 3 * e - 8 * e ^ 2)
      = -4 + e * (4 * L - 6) + e ^ 2 * (-16 + 6 * L - 2 * (L ^ 2 - p))
        + e ^ 3 * (16 * L - 3 * (L ^ 2 - p)) - 8 * e ^ 4 * (L ^ 2 - p) := by
  ring

/-- the bubble's 1 / (1 - 2 e) as a finite sum and its remainder -/
theorem bubble_series (e : ℝ) (h : 1 - 2 * e ≠ 0) :
    1 / (1 - 2 * e) = 1 + 2 * e + 4 * e ^ 2 + 8 * e ^ 3 + 16 * e ^ 4 / (1 - 2 * e) := by
  field_simp
  ring

/-- one step of the inverse of a series: if a0 b0 = 1, then b1 = -a1 b0 / a0 cancels the next order -/
theorem inverse_step (a0 a1 b0 : ℝ) (h : a0 ≠ 0) (hb : b0 = 1 / a0) : a0 * (-(a1 * b0) / a0) + a1 * b0 = 0 := by
  subst hb
  field_simp
  ring

/-- the third invariant and the threshold factor: (t - m1)(u - m1) type product for two bosons of squared mass m -/
theorem mandelstam_product (s b c m : ℝ) (hb : b ^ 2 = 1 - 4 * m / s) (hs : s ≠ 0) :
    (m - s / 2 * (1 - b * c)) * (m - s / 2 * (1 + b * c)) = m ^ 2 + s * (s - 4 * m) / 4 * (1 - c ^ 2) := by
  have h : s * b ^ 2 = s - 4 * m := by rw [hb]; field_simp
  linear_combination (-(s * c ^ 2) / 4) * h

/-- r = 2 x / (1 - 2 x + l), l^2 = 1 - 4 x, in the triangle solves x (1 + r)^2 = r -/
theorem triangle_root (x l r : ℝ) (hl : l ^ 2 = 1 - 4 * x) (hd : 1 - 2 * x + l ≠ 0) (hr : r * (1 - 2 * x + l) = 2 * x) :
    (x * (1 + r) ^ 2 - r) * (1 - 2 * x + l) ^ 2 = 0 := by
  have h1 : (x * (1 + r) ^ 2 - r) * (1 - 2 * x + l) ^ 2
      = x * ((1 - 2 * x + l) + r * (1 - 2 * x + l)) ^ 2 - (r * (1 - 2 * x + l)) * (1 - 2 * x + l) := by ring
  rw [h1, hr]
  linear_combination x * hl

/-- the polarised correction is the average of the helicities' ones, weighted by their Born cross sections -/
theorem polarised_average (w1 w2 b1 b2 d1 d2 : ℝ) (h : w1 * b1 + w2 * b2 ≠ 0) :
    (w1 * (b1 * d1) + w2 * (b2 * d2)) / (w1 * b1 + w2 * b2) * (w1 * b1 + w2 * b2) = w1 * b1 * d1 + w2 * b2 * d2 := by
  rw [div_mul_cancel₀ _ h]
  ring

end PqcfEeQed
