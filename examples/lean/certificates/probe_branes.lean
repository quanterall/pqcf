/-!
# Probe branes in general backgrounds

The central steps of hep-th/0211181 and hep-th/0206253 by P. Bozhilov, for a membrane and a D2-brane.
In the names, `a`, `b`, `d` are the components 11, 12, 22 of the induced metric, `f` the component 12 of the total field (b-field plus 2πα′F), `l`, `k` the multipliers λ and κ, `n` the multiplier λ⁰.
-/

namespace ProbeBrane

/-- The multiplier λ⁰ eliminated: on its constraint `A + (2 n T)² G = 0`, the Lagrangian is `-T √(-A G)`. -/
theorem lapse_eliminated (A G n T : ℝ) (hn : 0 < n) (hT : 0 < T) (hG : 0 < G) (h : A + (2 * n * T) ^ 2 * G = 0) :
    (A - (2 * n * T) ^ 2 * G) / (4 * n) = -T * Real.sqrt (-A * G) := by
  have e : -A * G = (2 * n * T * G) ^ 2 := by linear_combination -G * h
  rw [e, Real.sqrt_sq (by positivity)]
  field_simp
  linear_combination h

/-- The multipliers λⁱ, κⁱ eliminated: the determinant of the matrix `G + F` has the factor `a d - b² + f²`, the spatial determinant of `G + F`. -/
theorem born_infeld_determinant (A a b d f l₁ l₂ k₁ k₂ g₁ g₂ e₁ e₂ : ℝ)
    (h1 : g₁ = l₁ * a + l₂ * b - k₂ * f) (h2 : g₂ = l₁ * b + l₂ * d + k₁ * f) (h3 : e₁ = k₁ * a + k₂ * b - l₂ * f) (h4 : e₂ = k₁ * b + k₂ * d + l₁ * f) :
    A * (a * d - (b + f) * (b - f)) - (g₁ + e₁) * ((g₁ - e₁) * d - (b + f) * (g₂ - e₂)) + (g₂ + e₂) * ((g₁ - e₁) * (b - f) - a * (g₂ - e₂))
      = (a * d - b ^ 2 + f ^ 2) * (A - 2 * (l₁ * g₁ + l₂ * g₂) + (l₁ ^ 2 * a + 2 * l₁ * l₂ * b + l₂ ^ 2 * d) + (k₁ ^ 2 * a + 2 * k₁ * k₂ * b + k₂ ^ 2 * d)) := by
  subst h1 h2 h3 h4
  ring

/-- The printed action has the determinant without `f²`; the two terms are equal only for `f = 0`. -/
theorem printed_determinant (a b d f n T : ℝ) (hn : n ≠ 0) (hT : T ≠ 0) :
    (2 * n * T) ^ 2 * (a * d - b ^ 2) = (2 * n * T) ^ 2 * (a * d - b ^ 2 + f ^ 2) ↔ f = 0 := by
  have h : (2 * n * T) ^ 2 ≠ 0 := pow_ne_zero 2 (mul_ne_zero (mul_ne_zero two_ne_zero hn) hT)
  constructor
  · intro e
    have e2 := mul_left_cancel₀ h e
    exact pow_eq_zero_iff two_ne_zero |>.mp (by linarith)
  · intro e
    rw [e]
    ring

/-- The constraint of κ inserted into that of λ⁰ changes the sign of the term with κκ. -/
theorem kappa_inserted (Q a b d W k₁ k₂ E₁ E₂ : ℝ) (h1 : E₁ = k₁ * a + k₂ * b) (h2 : E₂ = k₁ * b + k₂ * d) :
    Q - (k₁ ^ 2 * a + 2 * k₁ * k₂ * b + k₂ ^ 2 * d) + W + 2 * (k₁ * E₁ + k₂ * E₂) = Q + (k₁ ^ 2 * a + 2 * k₁ * k₂ * b + k₂ ^ 2 * d) + W := by
  subst h1 h2
  ring

/-- Static gauge, one direction: the constraints and the energy give the momentum of τ, formula (3.10) of hep-th/0211181 (`t` is the term `2 λ⁰ T b₀₁`). -/
theorem energy_by_momentum (v g gt gl g00 g01 g11 l W t c en : ℝ) (hc : g * v ^ 2 + 2 * (gt - l * gl) * v + g00 - 2 * l * g01 + l ^ 2 * g11 + W = 0)
    (he : g * v ^ 2 - g00 + 2 * l * g01 - l ^ 2 * g11 + W - 2 * t = en) (h1 : gl * v + g01 - g11 * l = c) (h0 : c = 0) :
    gt * v + g00 - l * g01 + t = -en / 2 := by
  subst h0
  linear_combination hc / 2 - he / 2 + l * h1

/-- The energy of `v² g + 2 A v + q` contains `-q`. A term `x` of `q` printed with the other sign is correct only for `x = 0`: the term with κ and the b-field in the linear gauge. -/
theorem linear_gauge_sign (g A q x v : ℝ) : (2 * g * v + 2 * A) * v - (g * v ^ 2 + 2 * A * v + (q + x)) = g * v ^ 2 - (q - x) ↔ x = 0 := by
  constructor
  · intro h
    linarith
  · intro h
    rw [h]
    ring

/-- One cyclic coordinate with the velocity `w` and the momentum `P = g w + c v`: the effective metric is `h = m - c² / g`. -/
theorem effective_metric (g c m w v P : ℝ) (hg : g ≠ 0) (hP : P = g * w + c * v) : g * w ^ 2 + 2 * c * w * v + m * v ^ 2 = (m - c ^ 2 / g) * v ^ 2 + P ^ 2 / g := by
  subst hP
  field_simp
  ring

/-- Diagonal metric, formula (3.56): `p` is the derivative of `G₁ v₁` from the equation of motion, primes are derivatives along the first coordinate, `F` is the field strength of the effective gauge field. -/
theorem diagonal_equation (G₁ G₂ D₁ D₂ U U' F v₁ v₂ p : ℝ) (h2 : G₂ ≠ 0) (eom : p = D₁ * v₁ ^ 2 / 2 + D₂ * v₂ ^ 2 / 2 + U' / 2 + F * v₂) (ec : G₁ * v₁ ^ 2 + G₂ * v₂ ^ 2 = U) :
    2 * (G₁ * v₁) * p - v₁ * (D₁ * U + G₁ * U') + v₁ * ((D₁ * G₂ - G₁ * D₂) / G₂ ^ 2 * (G₂ * v₂) ^ 2 - 2 * F * G₁ * v₂) = 0 := by
  subst eom
  have e : (D₁ * G₂ - G₁ * D₂) / G₂ ^ 2 * (G₂ * v₂) ^ 2 = (D₁ * G₂ - G₁ * D₂) * v₂ ^ 2 := by
    field_simp
  rw [e]
  linear_combination v₁ * D₁ * ec

/-- One coordinate varies, with `G v² = U`. The equation of motion of a fixed coordinate (primes: derivatives along it, `F` the field strength) is the condition `(G U)' = 2 G F v`. -/
theorem fixed_coordinate (G G' U U' F v : ℝ) (hG : G ≠ 0) (ec : G * v ^ 2 = U) : G' * v ^ 2 / 2 + U' / 2 - F * v = 0 ↔ G' * U + G * U' = 2 * G * F * v := by
  have e : 2 * G * (G' * v ^ 2 / 2 + U' / 2 - F * v) = G' * U + G * U' - 2 * G * F * v := by linear_combination G' * ec
  constructor
  · intro h
    rw [h, mul_zero] at e
    linarith
  · intro h
    rw [h, sub_self] at e
    exact (mul_eq_zero.mp e).resolve_left (mul_ne_zero two_ne_zero hG)

/-- The first integrals (3.62) for two coordinates and the effective constraint give (3.64) with n = 2. -/
theorem first_integral_r (G₁ G₂ Gr D₁ D₂ U A v₁ v₂ vr : ℝ) (h1 : G₁ ≠ 0) (h2 : G₂ ≠ 0) (i1 : (G₁ * v₁) ^ 2 = D₁ + G₁ * (U + 2 * A * vr)) (i2 : (G₂ * v₂) ^ 2 = D₂ + G₂ * (U + 2 * A * vr))
    (ec : Gr * vr ^ 2 + G₁ * v₁ ^ 2 + G₂ * v₂ ^ 2 = U) : (Gr * vr) ^ 2 = Gr * ((1 - 2) * U - 2 * 2 * A * vr - (D₁ / G₁ + D₂ / G₂)) := by
  have e1 : D₁ / G₁ = G₁ * v₁ ^ 2 - (U + 2 * A * vr) := by
    field_simp
    linear_combination -i1
  have e2 : D₂ / G₂ = G₂ * v₂ ^ 2 - (U + 2 * A * vr) := by
    field_simp
    linear_combination -i2
  rw [e1, e2]
  linear_combination Gr * ec

/-- The same first integral as a complete square, in the form of hep-th/0206253 with `V = -U`, `S` the sum of `D / G` and `n` coordinates. -/
theorem complete_square (Gr V A S n vr : ℝ) (hr : Gr ≠ 0) (h : (Gr * vr) ^ 2 = Gr * ((n - 1) * V - 2 * n * A * vr - S)) :
    (Gr * (vr + n / Gr * A)) ^ 2 = Gr * ((n - 1) * V - S) + (n * A) ^ 2 := by
  have e : Gr * (vr + n / Gr * A) = Gr * vr + n * A := by
    field_simp
  rw [e]
  linear_combination h

end ProbeBrane
