/-!
The review "Null p-branes" (hep-th/0011032), Section 3: the statements behind the corrected formulas, for general D, p and N.
Checked by lean-check together with comparison/bozhilov/review_branes.erl.
-/
namespace ReviewBranes

/-- Conformal boost with delta x = s c x^2 - 2 (c x) x, s = 1: the scalar product of two tangent vectors u, v is multiplied by -4 (c x).
Here cu = c.u, xu = x.u and so on, g = u.v. -/
theorem boost_scales_metric (cu cv xu xv cx g : ℝ) :
    (2 * xu * cv - 2 * cu * xv - 2 * cx * g) + (2 * xv * cu - 2 * cv * xu - 2 * cx * g) = -4 * cx * g := by ring

/-- With the printed sign, s = -1, there is an additional term. -/
theorem boost_printed_sign (cu cv xu xv cx g : ℝ) :
    (-2 * xu * cv - 2 * cu * xv - 2 * cx * g) + (-2 * xv * cu - 2 * cv * xu - 2 * cx * g)
      = -4 * cx * g - 4 * (xu * cv + xv * cu) := by ring

/-- The determinant of a block matrix: the off-diagonal blocks in the order B, D^-1, C for rows (A B), (C D). -/
theorem block_determinant {m n : Type*} [Fintype m] [Fintype n] [DecidableEq m] [DecidableEq n]
    (A : Matrix m m ℝ) (B : Matrix m n ℝ) (C : Matrix n m ℝ) (D : Matrix n n ℝ) [Invertible D] :
    (Matrix.fromBlocks A B C D).det = D.det * (A - B * ⅟D * C).det := Matrix.det_fromBlocks₂₂ A B C D

/-- Tensile action: at E^2 = a t the Lagrangian (t / E + E / a) / 2 is E / a. -/
theorem elimination_of_E (E a t : ℝ) (hE : E ≠ 0) (ha : a ≠ 0) (h : E ^ 2 = a * t) : (t / E + E / a) / 2 = E / a := by
  have ht : t = E ^ 2 / a := by field_simp; linarith
  subst ht; field_simp; ring

/-- The auxiliary metric G_ab = gamma_ab with the corrected signs gives the potential of the configuration space action, for every p. -/
theorem auxiliary_metric (l T G p K : ℝ) :
    1 / 2 * (K / (2 * l) + 2 * l * T ^ 2 * G * (p - 1) - 2 * l * T ^ 2 * G * p) = K / (4 * l) - l * T ^ 2 * G := by ring

/-- The scale factor R = (q s)^(2/D): the Friedmann equation asks for q^2 = K D^2 / 4. -/
theorem scale_factor (D q s K : ℝ) (hD : D ≠ 0) (hq : q ≠ 0) (hs : s ≠ 0) :
    (2 / (D * s)) ^ 2 = K / (q * s) ^ 2 ↔ q ^ 2 = K * D ^ 2 / 4 := by
  constructor
  · intro h; field_simp at h; linarith
  · intro h; field_simp; linarith

/-- The printed q^2 = K / 4 solves the equation for D = 1 or D = -1 only. -/
theorem printed_scale_factor (D q s K : ℝ) (hD : D ≠ 0) (hq : q ≠ 0) (hs : s ≠ 0) (hK : K ≠ 0) (h4 : q ^ 2 = K / 4)
    (h : (2 / (D * s)) ^ 2 = K / (q * s) ^ 2) : D ^ 2 = 1 := by
  have h1 := (scale_factor D q s K hD hq hs).mp h
  have h2 : K * (D ^ 2 - 1) = 0 := by linarith
  rcases mul_eq_zero.mp h2 with h3 | h3
  · exact absurd h3 hK
  · linarith

/-- Membrane in the field T: the coefficients of R^2, R and 1 in the light-like volume element. ab = alpha.beta, aa = alpha.d_1 alpha,
gb, db the same with the conjugate spinors gamma and d_2 alpha. -/
theorem volume_coefficients (ab aa gb db R : ℂ) :
    (ab + R * aa) * (gb + R * db) = aa * db * R ^ 2 + (aa * gb + ab * db) * R + ab * gb := by ring

/-- The integral of the equation for R in the special case. -/
theorem special_integral (A B D C R : ℝ) :
    HasDerivAt (fun x : ℝ => A * x ^ 3 + 3 / 2 * B * x ^ 2 + 3 * D * x + C) (3 * (A * R ^ 2 + B * R + D)) R := by
  have h := ((((hasDerivAt_id R).pow 3).const_mul A).add (((hasDerivAt_id R).pow 2).const_mul (3 / 2 * B))).add ((hasDerivAt_id R).const_mul (3 * D))
  have h' := h.add_const C
  convert h' using 1
  · funext x; simp
  · simp only [id]; push_cast; ring

/-- Critical dimension of the null spinning brane from the sum of the central charges. -/
theorem spinning_dimension (D p N : ℝ) (hN : 0 ≤ N) :
    2 * D + N * D / 2 - 2 * (25 + p) + 11 * N = 0 ↔ D = (100 + 4 * p - 22 * N) / (4 + N) := by
  have h : 4 + N ≠ 0 := by linarith
  rw [eq_div_iff h]; constructor <;> intro h1 <;> linarith

/-- The vacuum of the potential l f^(2p+2) - f^(2p) / a: the derivative vanishes at f^2 = p / ((p+1) l a). -/
theorem vacuum (f l a : ℝ) (p : ℕ) (hl : l ≠ 0) (ha : a ≠ 0) (h : f ^ 2 = p / ((p + 1) * l * a)) :
    (2 * p + 2) * l * f ^ (2 * p + 1) * f - 2 * p / a * f ^ (2 * p) = 0 := by
  have hp : (p : ℝ) + 1 ≠ 0 := by positivity
  have e : (2 * (p : ℝ) + 2) * l * f ^ (2 * p + 1) * f = (2 * p + 2) * l * f ^ (2 * p) * f ^ 2 := by ring
  rw [e, h]; field_simp; ring

end ReviewBranes
