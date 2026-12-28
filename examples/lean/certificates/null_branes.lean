/-!
# Null branes in curved backgrounds

The central steps of hep-th/9904208, hep-th/9909092, hep-th/9911210 and hep-th/0108162 by P. Bozhilov.
In the names, `a`, `b`, `c` are the metric components 00, 03, 33 (or qq, qs, ss), `C₀`, `C₃` the constants of the ansatz (or `C^q`, `C^s`), `s` and `k` the sine and cosine of the angle.
-/

namespace NullBrane

/-- The first integrals: the velocities `t`, `p` of the papers have the conserved momenta `-C₁ C₃` and `C₁ C₀`. -/
theorem first_integrals (a b c C₀ C₃ C₁ h t p : ℝ) (hh : h = a * c - b ^ 2) (h0 : h ≠ 0) (ht : t = -C₁ * (C₀ * b + C₃ * c) / h) (hp : p = C₁ * (C₀ * a + C₃ * b) / h) :
    a * t + b * p = -(C₁ * C₃) ∧ b * t + c * p = C₁ * C₀ := by
  subst ht hp
  constructor
  · field_simp
    linear_combination C₁ * C₃ * hh
  · field_simp
    linear_combination -C₁ * C₀ * hh

/-- Their part of the null condition is `C₁² G / h`. -/
theorem kinetic_term (a b c C₀ C₃ C₁ h t p : ℝ) (hh : h = a * c - b ^ 2) (h0 : h ≠ 0) (ht : t = -C₁ * (C₀ * b + C₃ * c) / h) (hp : p = C₁ * (C₀ * a + C₃ * b) / h) :
    a * t ^ 2 + 2 * b * t * p + c * p ^ 2 = C₁ ^ 2 * (C₀ ^ 2 * a + 2 * C₀ * C₃ * b + C₃ ^ 2 * c) / h := by
  subst ht hp
  field_simp
  linear_combination -C₁ ^ 2 * (C₀ ^ 2 * a + 2 * C₀ * C₃ * b + C₃ ^ 2 * c) * hh

/-- In flat space `dt/dτ = C₁ C₃` and `dr/dτ = C₁ w`; then `dt/dr` is `C₃/w`, and not `-C₃/w`. -/
theorem time_sign (C₁ C₃ w t r : ℝ) (h1 : C₁ ≠ 0) (h3 : C₃ ≠ 0) (hw : 0 < w) (ht : t = C₁ * C₃) (hr : r = C₁ * w) :
    t / r = C₃ / w ∧ t / r ≠ -(C₃ / w) := by
  have e : t / r = C₃ / w := by
    subst ht hr
    field_simp
  refine ⟨e, ?_⟩
  rw [e]
  intro h
  have h2 : C₃ / w = 0 := by linarith
  exact (div_ne_zero h3 hw.ne') h2

/-- One coordinate `r` varies, with `g r'^2 + V = 0`. The equation of a fixed coordinate, `V' = g' r'^2`, means that the derivative of `g V` vanishes. -/
theorem fixed_coordinate (g g' V V' v : ℝ) (hg : g ≠ 0) (null : g * v ^ 2 + V = 0) :
    V' - g' * v ^ 2 = 0 ↔ g' * V + g * V' = 0 := by
  have e : g * (V' - g' * v ^ 2) = g' * V + g * V' := by linear_combination -g' * null
  constructor
  · intro h
    rw [← e, h, mul_zero]
  · intro h
    rw [h] at e
    exact (mul_eq_zero.mp e).resolve_left hg

/-- Flat, de Sitter and Schwarzschild metric: with angular momentum, the angle is constant only in the equatorial plane. -/
theorem equatorial (L s k : ℝ) (hL : L ≠ 0) (hs : s ≠ 0) : L ^ 2 * k / s ^ 3 = 0 ↔ k = 0 := by
  constructor
  · intro h
    rw [div_eq_zero_iff] at h
    rcases h with h | h
    · exact (mul_eq_zero.mp h).resolve_left (pow_ne_zero 2 hL)
    · exact absurd h (pow_ne_zero 3 hs)
  · intro h
    rw [h]
    simp

/-- Kerr metric: outside the equatorial plane, the angle is constant only for `(a C₃ s²)² = C₀²`. -/
theorem kerr_cone (a C₀ C₃ s k : ℝ) (hs : s ≠ 0) (hk : k ≠ 0) :
    C₀ ^ 2 * k / s ^ 3 - C₃ ^ 2 * a ^ 2 * s * k = 0 ↔ (a * C₃ * s ^ 2) ^ 2 = C₀ ^ 2 := by
  have e : C₀ ^ 2 * k / s ^ 3 - C₃ ^ 2 * a ^ 2 * s * k = k / s ^ 3 * (C₀ ^ 2 - (a * C₃ * s ^ 2) ^ 2) := by
    field_simp
  have n : k / s ^ 3 ≠ 0 := div_ne_zero hk (pow_ne_zero 3 hs)
  rw [e]
  constructor
  · intro h
    have := (mul_eq_zero.mp h).resolve_left n
    linarith
  · intro h
    rw [h]
    ring

/-- Taub-NUT metric: the condition for a constant angle, a polynomial in the cosine, has two factors. -/
theorem taub_nut_cone (l C₀ C₃ s k : ℝ) (h : s ^ 2 + k ^ 2 = 1) :
    4 * C₀ * C₃ * l * s ^ 2 + 2 * k * (C₀ ^ 2 + (2 * C₃ * l) ^ 2 + 4 * C₀ * C₃ * l * k) = 2 * (C₀ + 2 * l * C₃ * k) * (2 * l * C₃ + C₀ * k) := by
  linear_combination 4 * C₀ * C₃ * l * h

/-- Kerr metric: the function `V(r)` at a fixed angle, as a difference of two squares with the factor `Δ`. -/
theorem kerr_potential (r a M C₀ C₃ s D : ℝ) (hs : s ≠ 0) (hD : D = r ^ 2 - 2 * M * r + a ^ 2) :
    C₀ ^ 2 * (a ^ 2 - D / s ^ 2) - 4 * C₀ * C₃ * M * a * r + C₃ ^ 2 * ((r ^ 2 + a ^ 2) ^ 2 - a ^ 2 * D * s ^ 2)
      = ((r ^ 2 + a ^ 2) * C₃ - a * C₀) ^ 2 - D * (C₀ - a * s ^ 2 * C₃) ^ 2 / s ^ 2 := by
  subst hD
  field_simp
  ring

/-- `Ω` squares to zero, one space dimension: the Jacobi identity of the bracket `f g' - g f'` for vector fields and of its component 0, with the values and two derivatives at a point. -/
theorem ghost_jacobi (f f' f'' g g' g'' h h' h'' F F' F'' G G' G'' H H' H'' : ℝ) :
    (f * (g * h'' - h * g'') - (g * h' - h * g') * f') + (g * (h * f'' - f * h'') - (h * f' - f * h') * g') + (h * (f * g'' - g * f'') - (f * g' - g * f') * h') = 0 ∧
    (f * (g * H'' + G' * h' + G * h'' + g' * H' - h' * G' - h * G'' - H' * g' - H * g'') + F * (g * h'' - h * g'') - (g * h' - h * g') * F' - (g * H' + G * h' - h * G' - H * g') * f') +
    (g * (h * F'' + H' * f' + H * f'' + h' * F' - f' * H' - f * H'' - F' * h' - F * h'') + G * (h * f'' - f * h'') - (h * f' - f * h') * G' - (h * F' + H * f' - f * H' - F * h') * g') +
    (h * (f * G'' + F' * g' + F * g'' + f' * G' - g' * F' - g * F'' - G' * f' - G * f'') + H * (f * g'' - g * f'') - (f * g' - g * f') * H' - (f * G' + F * g' - g * F' - G * f') * h') = 0 := by
  constructor <;> ring

/-- Kasner exponents: from the string frame to the Einstein frame, with `K = Σq - 1`, `B² = 1 - Σq²`. -/
theorem einstein_frame (q₁ q₂ q₃ K B2 w : ℝ) (h1 : q₁ + q₂ + q₃ = 1 + K) (h2 : q₁ ^ 2 + q₂ ^ 2 + q₃ ^ 2 = 1 - B2) (hw : w = 1 - K / 2) (h0 : w ≠ 0) :
    (q₁ - K / 2) / w + (q₂ - K / 2) / w + (q₃ - K / 2) / w = 1 ∧
    ((q₁ - K / 2) / w) ^ 2 + ((q₂ - K / 2) / w) ^ 2 + ((q₃ - K / 2) / w) ^ 2 = 1 - B2 / w ^ 2 - (K / w) ^ 2 / 2 := by
  constructor
  · field_simp
    linear_combination 2 * h1 - 2 * hw
  · field_simp
    linear_combination 4 * h2 - 4 * K * h1 - 4 * (w + 1 - K / 2) * hw

end NullBrane
