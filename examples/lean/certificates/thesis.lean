/-!
The thesis arXiv:1507.06762: the constant `Lambda` of the finite-size magnon in the TsT-transformed background, and two
places where the thesis writes a formula of the papers in another way.  `v`, `n` are the leading values of the velocity and
of `nu`, `D` is the square root of `1 - v^2 - n^2`, `F` is the angle `Phi`.
-/

namespace Thesis

/-- the printed coefficient `A_21`, inserted into the leading term of the equation for `delta`, gives `Lambda Phi` -/
theorem lambda_phi (L F v n D : ℝ) (hv : v ≠ 0) (hn : 1 - n ^ 2 ≠ 0) (hD : D ≠ 0) (hF : Real.sin F ≠ 0) :
    -(-(L * (D ^ 3 / (v * (1 - n ^ 2))) * Real.sin F)) * v * (1 - n ^ 2) / D ^ 3 * (F / Real.sin F) = L * F := by
  field_simp

/-- the exact `delta` is twice the printed one, so the constant term is `2 Lambda Phi`; it is `Phi` only for `Lambda = 1/2` -/
theorem lambda_half (L F : ℝ) (hF : F ≠ 0) : 2 * (L * F) = F ↔ L = 1 / 2 := by
  constructor
  · intro h
    have h1 : (2 * L - 1) * F = 0 := by linear_combination h
    rcases mul_eq_zero.mp h1 with h2 | h2
    · linarith
    · exact absurd h2 hF
  · rintro rfl
    ring

/-- the printed `chi_n1` turns the arctangent in `delta` into `Phi/2`: the argument is `tan(Phi/2)^2` -/
theorem chi_n1_tangent (F v n : ℝ) (hn : 1 - n ^ 2 ≠ 0) (hD : 1 - v ^ 2 - n ^ 2 ≠ 0) (hc : Real.cos (F / 2) ≠ 0)
    (x : ℝ) (hx : x = -((1 - v ^ 2 - n ^ 2) / (1 - n ^ 2) * Real.sin (F / 2) ^ 2)) :
    -x / (1 - v ^ 2 / (1 - n ^ 2) + x) = Real.tan (F / 2) ^ 2 := by
  have h1 : 1 - v ^ 2 / (1 - n ^ 2) + x = (1 - v ^ 2 - n ^ 2) / (1 - n ^ 2) * Real.cos (F / 2) ^ 2 := by
    rw [hx, Real.cos_sq']
    field_simp
    ring
  rw [h1, Real.tan_eq_sin_div_cos, hx]
  field_simp

/-- without deformation `chi_n = 0`, and the argument `1 - chi_m/chi_p` of the papers is the `1 - epsilon` of the thesis -/
theorem undeformed_modulus (xp xm : ℝ) : 1 - (xm - 0) / (xp - 0) = 1 - xm / xp := by
  simp

/-- the property of the Appell function `F_1(a, b1, b2; c; z, z)` used in the thesis, for the integrand -/
theorem appell_equal_arguments (z x b c : ℝ) (h : 0 < 1 - z * x) :
    (1 - z * x) ^ (-b) * (1 - z * x) ^ (-c) = (1 - z * x) ^ (-(b + c)) := by
  rw [← Real.rpow_add h]
  congr 1
  ring

/-- a D-string in AdS5 that moves along `theta` at fixed `r`: `h = 1 + r^2/R^2`, `B`, `C`, `D` the constants `B_0`, `A C_0`, `A C_2 sin psi_0`,
`s` the value of `sin^2 theta`.  The force along `r` is not zero for two different values of `s`, so `r` cannot stay fixed -/
theorem ads5_radius (r R B C D s t : ℝ) (hr : 0 < r) (hR : 0 < R) (hB : B ≠ 0) (hst : s ≠ t)
    (h1 : 2 * B ^ 2 / (r * (1 + r ^ 2 / R ^ 2) ^ 2) + C ^ 2 * (2 / r + 4 * r / R ^ 2) - 4 * D ^ 2 * r * s = 0)
    (h2 : 2 * B ^ 2 / (r * (1 + r ^ 2 / R ^ 2) ^ 2) + C ^ 2 * (2 / r + 4 * r / R ^ 2) - 4 * D ^ 2 * r * t = 0) : False := by
  have h3 : (4 * r * D ^ 2) * (s - t) = 0 := by linear_combination h2 - h1
  have h4 : 4 * r * D ^ 2 = 0 := by
    rcases mul_eq_zero.mp h3 with h | h
    · exact h
    · exact absurd (sub_eq_zero.mp h) hst
  have h5 : 0 < 2 * B ^ 2 / (r * (1 + r ^ 2 / R ^ 2) ^ 2) := by positivity
  have h6 : 0 ≤ C ^ 2 * (2 / r + 4 * r / R ^ 2) := by positivity
  have h7 : 4 * D ^ 2 * r * s = 0 := by linear_combination s * h4
  linarith

/-- the radial force, from the derivative of the Lagrangian and the constraint; `h' = 2 r/R^2`, `K = r^2 sin^2 psi_0 theta'^2`, `P` the part of `X^2` -/
theorem ads5_force (r R B C D s K P : ℝ) (hr : r ≠ 0) (hR : R ≠ 0) (hh : 1 + r ^ 2 / R ^ 2 ≠ 0)
    (hc : K + P = B ^ 2 / (1 + r ^ 2 / R ^ 2) + C ^ 2 * (1 + r ^ 2 / R ^ 2) - D ^ 2 * r ^ 2 * s) :
    2 / r * (K + P) - 2 * r / R ^ 2 * (B / (1 + r ^ 2 / R ^ 2)) ^ 2 + C ^ 2 * (2 * r / R ^ 2) - 2 * D ^ 2 * r * s =
      2 * B ^ 2 / (r * (1 + r ^ 2 / R ^ 2) ^ 2) + C ^ 2 * (2 / r + 4 * r / R ^ 2) - 4 * D ^ 2 * r * s := by
  rw [hc]
  field_simp
  ring

/-- a fixed angle `y` on a sphere, with the force `(P - Q) sin y cos y`: for `P` different from `Q` only `cos y = 0` is possible -/
theorem fixed_angle (y P Q : ℝ) (hy : Real.sin y ≠ 0) (hPQ : P ≠ Q) :
    2 * (P - Q) * (Real.sin y * Real.cos y) = 0 ↔ Real.cos y = 0 := by
  constructor
  · intro h
    have h1 : P - Q ≠ 0 := sub_ne_zero.mpr hPQ
    simpa [h1, hy] using h
  · intro h
    rw [h]
    ring

/-- the coefficients of the G2 metric: `A^2 - B^2 = l r/3` -/
theorem g2_coefficients (r l : ℝ) : (r - l) * (r + 3 * l) / 12 - (r + l) * (r - 3 * l) / 12 = l * r / 3 := by
  ring

/-- the angle `psi_1` between two rotations `a`, `b` enters the Lagrangian as `2 a b (B^2 - A^2) cos psi_1`; its derivative vanishes only for `sin psi_1 = 0` -/
theorem g2_fixed_angle (a b r l y : ℝ) (ha : a ≠ 0) (hb : b ≠ 0) (hr : 0 < r) (hl : 0 < l) :
    HasDerivAt (fun x => 2 * a * b * (-(l * r / 3)) * Real.cos x) (2 * a * b * (l * r / 3) * Real.sin y) y ∧
      (2 * a * b * (l * r / 3) * Real.sin y = 0 ↔ Real.sin y = 0) := by
  constructor
  · have h := (Real.hasDerivAt_cos y).const_mul (2 * a * b * (-(l * r / 3)))
    convert h using 1
    ring
  · have h1 : 2 * a * b * (l * r / 3) ≠ 0 := by positivity
    constructor
    · intro h
      exact (mul_eq_zero.mp h).resolve_left h1
    · intro h
      rw [h, mul_zero]

end Thesis
