/-!
# Classical strings and the string/field theory duality

The central steps of hep-th/0307113 (`circular_time` to `oscillating_string`) and hep-th/0308087 (`ads3_potential` to `rotating_charge`) by D. Aleksandrova and P. Bozhilov.
In the names, `c` and `s` are the hyperbolic cosine and sine of the radial coordinate, `a` and `b` the components 00 and 11 of the inverse worldsheet metric.
-/

namespace StringDuality

/-- The conserved energy of the circular string with `t = tau` is `k * c^2`: the string cannot move in the radial direction. -/
theorem circular_time (k c₁ c₂ : ℝ) (hk : k ≠ 0) (h : k * c₁ ^ 2 = k * c₂ ^ 2) : c₁ ^ 2 = c₂ ^ 2 :=
  mul_left_cancel₀ hk h

/-- The two separated first integrals for the string on `S^5` solve the constraint only if `d^2 + e = 2 c^2`. -/
theorem separation_constraint (a b m c σ d e x y : ℝ) (ha : a ≠ 0) (hx : x = d ^ 2 - c ^ 2) (hy : y = e + b / a * m ^ 2 * σ ^ 2)
    (h : a * (x + y - c ^ 2) = b * m ^ 2 * σ ^ 2) : d ^ 2 + e = 2 * c ^ 2 := by
  subst hx hy
  field_simp at h
  have h2 : a * (d ^ 2 + e - 2 * c ^ 2) = 0 := by linear_combination h
  have := (mul_eq_zero.mp h2).resolve_left ha
  linarith

/-- The tensionless circular string: with the energy `E = pi R^2 c^2 / l`, the term with `E` changes the sign of `c^2`. -/
theorem circular_tensionless (p R l c E x : ℝ) (hp : p ≠ 0) (hR : R ≠ 0) (hl : l ≠ 0) (hE : E = p * R ^ 2 * c ^ 2 / l) :
    2 * l * E / (p * R ^ 2) - c ^ 2 + x = c ^ 2 + x := by
  subst hE
  field_simp
  ring

/-- The oscillating string: the constraint at fixed energy `E = - k a t' c^2`. -/
theorem oscillating_string (a b k m c s v w E : ℝ) (hc : c ≠ 0) (hE : E = -(k * a * w * c ^ 2)) (h : a * (v ^ 2 - w ^ 2 * c ^ 2) = b * m ^ 2 * s ^ 2) :
    (k * a * v) ^ 2 = E ^ 2 / c ^ 2 + k ^ 2 * a * b * m ^ 2 * s ^ 2 := by
  subst hE
  field_simp
  linear_combination (k ^ 2 * a) * h

/-- The string in `AdS_3` with a 2-form field: the constraint as a product of two factors, for `c_2 = c_1 k_1 / k_2`. -/
theorem ads3_potential (r c₁ k₁ k₂ : ℝ) (hr : r ≠ 0) (hk : k₂ ≠ 0) :
    (1 + r ^ 2) * ((c₁ * k₁ / k₂ * r ^ 2 - k₁) ^ 2 / (1 + r ^ 2) - (c₁ * r ^ 2 - k₂) ^ 2 / r ^ 2 + (1 + r ^ 2) * c₁ ^ 2 - r ^ 2 * (c₁ * k₁ / k₂) ^ 2)
      = (k₂ ^ 2 - (k₁ ^ 2 - k₂ ^ 2) * r ^ 2) * (c₁ * (c₁ + 2 * k₂) * r ^ 2 - k₂ ^ 2) / (k₂ ^ 2 * r ^ 2) := by
  have h : (1 + r ^ 2) ≠ 0 := by positivity
  field_simp
  ring

/-- The tensionless string in `AdS_3`: the two printed forms of the solution are inverse to each other; `q` is the root in `sigma(r)`. -/
theorem ads3_tensionless (l n D P q x σ : ℝ) (hl : l ≠ 0) (hn : n ≠ 0) (hD : D ≠ 0) (hq : q ^ 2 = D * x - P ^ 2) (hσ : σ = n ^ 2 / (2 * l * D) * q) :
    x = (2 * l) ^ 2 * D / n ^ 4 * σ ^ 2 + P ^ 2 / D := by
  subst hσ
  field_simp
  linear_combination -hq

/-- The black hole: with `L_3 = - P_0 L_0 / (P_3 + P_4)`, the compatibility condition gives `L_4 = L_3`, and the factor in `L_4` is `1 - P_3 / (P_3 + P_4)`. -/
theorem hole_parameters (P₀ P₃ P₄ L₀ L₃ L₄ : ℝ) (h4 : P₄ ≠ 0) (hs : P₃ + P₄ ≠ 0) (h3 : L₃ = -(P₀ / (P₃ + P₄)) * L₀) (h : L₀ * P₀ + L₃ * P₃ + L₄ * P₄ = 0) :
    L₄ = L₃ ∧ L₄ = -(P₀ / P₄) * (1 - P₃ / (P₃ + P₄)) * L₀ := by
  have e : L₄ = -(L₀ * P₀ + L₃ * P₃) / P₄ := by field_simp; linear_combination h
  subst h3
  constructor
  · rw [e]; field_simp; ring
  · rw [e]; field_simp; ring

/-- The black hole: the momentum `P` by the constant of the motion `Q`; the second term is divided by `b`. Here `D = a b - n^2 = - 1 / s^2`. -/
theorem hole_energy (T s a b n g L Z P Q : ℝ) (hb : b ≠ 0) (hs : s ≠ 0) (hD : (n ^ 2 - a * b) * s ^ 2 = 1) (hP : P = -(T * s * g * (a * L + n * Z))) (hQ : Q = -(T * s * g * (b * Z + n * L))) :
    P = n / b * Q + T * L * g / (s * b) := by
  subst hP hQ
  field_simp
  linear_combination (T * g * L) * hD

/-- A constant of the motion `L g(sigma)` with a varying `g` is zero: for the string in `AdS_5 x S^5`, all but one of the combinations `L` vanish. -/
theorem varying_component (L x y : ℝ) (hxy : x ≠ y) (h : L * x = L * y) : L = 0 := by
  have : L * (x - y) = 0 := by linear_combination h
  exact (mul_eq_zero.mp this).resolve_right (sub_ne_zero.mpr hxy)

/-- The integrand of the charge `J_13` depends only on the difference of the two winding parameters, and vanishes if they are equal. -/
theorem rotating_charge (w τ σ m n : ℝ) :
    Real.sin (w * τ + m * σ) * Real.cos (w * τ + n * σ) - Real.sin (w * τ + n * σ) * Real.cos (w * τ + m * σ) = Real.sin ((m - n) * σ) := by
  have h : (m - n) * σ = (w * τ + m * σ) - (w * τ + n * σ) := by ring
  rw [h, Real.sin_sub]
  ring

end StringDuality
