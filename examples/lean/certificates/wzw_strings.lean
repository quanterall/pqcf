/-!
# The semiclassical three-point function in Euclidean AdS3, and strings in backgrounds with Killing vectors

The algebra behind arXiv:1204.1322 (P. Bozhilov, P. Furlan, V. B. Petkova, M. Stanishkov) and hep-th/0008006 (P. Bozhilov).
-/
namespace WzwStrings

/-- The classical KZ equation in matrix form is traceless, so `G0+ G2- - G0- G2+` has the derivative zero. -/
theorem wronskian_constant (a b c p0 p2 m0 m2 : ℝ) :
    (a * p0 + b * p2) * m2 + p0 * (c * m0 - a * m2) - ((a * m0 + b * m2) * p2 + m0 * (c * p0 - a * p2)) = 0 := by
  ring

/-- The first component of the KZ solution satisfies the Liouville equation: `a' + a^2 + (1 - s) c = -T` for `a = e1/w + e3/(w - 1)`,
`c = (e1 + e3 - e2)/(w (w - 1))`, `s = e1 + e2 + e3` and `h_i = e_i (1 - e_i)`. -/
theorem liouville_reduction (e1 e2 e3 w : ℝ) (h0 : w ≠ 0) (h1 : w - 1 ≠ 0) :
    -(e1 / w ^ 2) - e3 / (w - 1) ^ 2 + (e1 / w + e3 / (w - 1)) ^ 2 + (1 - (e1 + e2 + e3)) * ((e1 + e3 - e2) / (w * (w - 1))) =
      -(e1 * (1 - e1) / w ^ 2 + e3 * (1 - e3) / (w - 1) ^ 2 - (e1 * (1 - e1) + e3 * (1 - e3) - e2 * (1 - e2)) / (w * (w - 1))) := by
  field_simp
  ring

/-- The residue of the current at a source squares to `e^2`: the solutions behave as `(z - z_i)^(±e)`. -/
theorem residue_square (e x p : ℝ) :
    (e + x * p) * (e + x * p) + (-(2 * x * e) - x ^ 2 * p) * p = e ^ 2 ∧ (e + x * p) * (-(2 * x * e) - x ^ 2 * p) + (-(2 * x * e) - x ^ 2 * p) * (-(e + x * p)) = 0 := by
  constructor <;> ring

/-- The group element: with `u1 v2 - v1 u2 = 1` for both chiralities, the components of (3.18) satisfy `g11 g22 - g12 g21 = 1`. -/
theorem group_determinant (u1 v1 u2 v2 a1 b1 a2 b2 : ℝ) (h : u1 * v2 - v1 * u2 = 1) (k : a1 * b2 - b1 * a2 = 1) :
    (u1 * a1 + v1 * b1) * (u2 * a2 + v2 * b2) - (-(u1 * a2 + v1 * b2)) * (-(u2 * a1 + v2 * b1)) = 1 := by
  have h1 : (u1 * a1 + v1 * b1) * (u2 * a2 + v2 * b2) - (-(u1 * a2 + v1 * b2)) * (-(u2 * a1 + v2 * b1)) = (u1 * v2 - v1 * u2) * (a1 * b2 - b1 * a2) := by ring
  rw [h1, h, k]; ring

/-- The off-diagonal component of `g = h h^+` in (3.19) has the sign of (3.18) only for `h` with the second row negated, unless it is zero. -/
theorem factorisation_sign (u1 v1 a2 b2 x : ℝ) (h : x = -(u1 * a2 + v1 * b2)) :
    x = u1 * -a2 + v1 * -b2 ∧ (x = u1 * a2 + v1 * b2 → x = 0) := by
  constructor
  · rw [h]; ring
  · intro k; linarith

/-- The terms `-(eta - 1/2)^2 log b` that the limit (2.12) of `Upsilon` leaves out cancel in the 3-point constant. -/
theorem log_b_cancels (e1 e2 e3 : ℝ) :
    (e1 + e2 + e3 - 1 / 2) ^ 2 + (e2 + e3 - e1 - 1 / 2) ^ 2 + (e1 + e3 - e2 - 1 / 2) ^ 2 + (e1 + e2 - e3 - 1 / 2) ^ 2
      - (0 - 1 / 2) ^ 2 - (2 * e1 - 1 / 2) ^ 2 - (2 * e2 - 1 / 2) ^ 2 - (2 * e3 - 1 / 2) ^ 2 = 0 := by
  ring

/-- The first constraint for `X^mu = C^mu w + y^mu`, with `c = 2 l0 T`, `yy = g(y', y')`, `cy = g(C, y')`, `cc = g(C, C)`: the factor of the bracket is `2 c`. -/
theorem first_constraint (yy cy cc c : ℝ) : (yy + 2 * c * cy + c ^ 2 * cc) + c ^ 2 * cc = yy + 2 * c * (cy + c * cc) := by
  ring

/-- The two constraints for the ansatz with `z(sigma)` are equivalent to `g(z', z') = 0` and (9). -/
theorem sigma_constraints (p q cc c l : ℝ) (h1 : c + l ≠ 0) (h2 : c - l ≠ 0)
    (k1 : (c ^ 2 + l ^ 2) * p + 2 * c * ((c - l) * q + c * cc) = 0) (k2 : l * p + ((l - c) * q - c * cc) = 0) : p = 0 ∧ q + c / (c - l) * cc = 0 := by
  have h3 : (c + l) ^ 2 * p = 0 := by linear_combination k1 + 2 * c * k2
  have h4 : p = 0 := by
    rcases mul_eq_zero.mp h3 with h | h
    · exact absurd h (pow_ne_zero 2 h1)
    · exact h
  refine ⟨h4, ?_⟩
  rw [h4] at k2
  field_simp
  linear_combination -k2

/-- `g y'` and `g (y' + c)` cannot both be constant while the metric component `g` changes, unless `c = 0`. -/
theorem reduced_momentum (g1 g2 y1 y2 c : ℝ) (hg : g1 ≠ g2) (h1 : g1 * y1 = g2 * y2) (h2 : g1 * (y1 + c) = g2 * (y2 + c)) : c = 0 := by
  have h3 : (g1 - g2) * c = 0 := by linear_combination h2 - h1
  exact (mul_eq_zero.mp h3).resolve_left (sub_ne_zero.mpr hg)

/-- `h_ab` for two isometries `q`, `s`: with the inverse of the 2 x 2 block, the mixed term is symmetric in `a` and `b`. -/
theorem two_isometries (qq ss qs aq as_ bq bs : ℝ) (h : qq * ss - qs ^ 2 ≠ 0) :
    aq * (ss / (qq * ss - qs ^ 2) * bq + -qs / (qq * ss - qs ^ 2) * bs) + as_ * (-qs / (qq * ss - qs ^ 2) * bq + qq / (qq * ss - qs ^ 2) * bs) =
      (aq * ss * bq - aq * qs * bs - as_ * qs * bq + as_ * qq * bs) / (qq * ss - qs ^ 2) := by
  field_simp
  ring

/-- The first integrals of hep-th/0008006 for two coordinates `y^alpha`: with `P_alpha = h_alpha y_alpha'`, the constraint gives the first integral of `y^r`, `a = A_r - d_r f`. -/
theorem radial_first_integral (h1 h2 hr y1 y2 yr V D1 D2 a : ℝ) (n1 : h1 ≠ 0) (n2 : h2 ≠ 0) (nr : hr ≠ 0) (c : h1 * y1 ^ 2 + h2 * y2 ^ 2 + hr * yr ^ 2 + V = 0)
    (e1 : (h1 * y1) ^ 2 = D1 + h1 * (2 * a * yr - V)) (e2 : (h2 * y2) ^ 2 = D2 + h2 * (2 * a * yr - V)) :
    (hr * (yr + 2 * a / hr)) ^ 2 = hr * ((2 - 1) * V - (D1 / h1 + D2 / h2)) + (2 * a) ^ 2 := by
  have f1 : D1 / h1 = h1 * y1 ^ 2 - (2 * a * yr - V) := by
    rw [div_eq_iff n1]; linear_combination -e1
  have f2 : D2 / h2 = h2 * y2 ^ 2 - (2 * a * yr - V) := by
    rw [div_eq_iff n2]; linear_combination -e2
  have f3 : hr * (yr + 2 * a / hr) = hr * yr + 2 * a := by field_simp
  rw [f1, f2, f3]
  linear_combination hr * c

end WzwStrings
