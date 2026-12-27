/-! Giant magnons and single spikes on R x S³: exact algebra behind arXiv:0806.1085, 0807.3134, 0810.2171, 0807.0566.
χ = cos²θ, v = β/α, u = ω₂/ω₁ (in the expansions u = (ω₂/ω₁)²), w = (κ/ω₁)², Zp, Zm = z₊², z₋². -/
open Real
namespace MagnonSpikes

/-- The first integral with C₂ = 0 is (1-u²)(z₊²-χ)(χ-z₋²), if z₊², z₋² are the roots with the sum and product of the papers;
y₁ = 1 - w, y₂ = 1 - v² w -/
theorem first_integral (v u w c Zp Zm : ℝ) (h1 : 1 - c ≠ 0) (hs : (1 - u ^ 2) * (Zp + Zm) = (1 - w) + (1 - v ^ 2 * w) - u ^ 2)
    (hp : (1 - u ^ 2) * (Zp * Zm) = (1 - w) * (1 - v ^ 2 * w)) :
    (1 - c) * ((1 + v ^ 2) * w - v ^ 2 * w ^ 2 / (1 - c) - (1 - c) - u ^ 2 * c) = (1 - u ^ 2) * ((Zp - c) * (c - Zm)) := by
  have e : (1 - c) * ((1 + v ^ 2) * w - v ^ 2 * w ^ 2 / (1 - c) - (1 - c) - u ^ 2 * c) = (1 - c) * ((1 + v ^ 2) * w - (1 - c) - u ^ 2 * c) - v ^ 2 * w ^ 2 := by
    field_simp; ring
  rw [e]; linear_combination (-c) * hs + hp

/-- The square root in z±²: (y₁ - y₂)² - [2(y₁ + y₂ - 2y₁y₂) - U]U with U = u² is the discriminant -/
theorem discriminant (y1 y2 U : ℝ) :
    (y1 - y2) ^ 2 - (2 * (y1 + y2 - 2 * y1 * y2) - U) * U = (y1 + y2 - U) ^ 2 - 4 * (1 - U) * (y1 * y2) := by ring

/-- The phase φ₁: with χ = Zp - (Zp - Zm) s, s = sn²(Cξ|m), 1 - w/(1-χ) is 1 - (w/(1-Zp))/(1 + (Zp-Zm)/(1-Zp) s): Π(am(Cξ), -(Zp-Zm)/(1-Zp)|m)
with the convention 1/(1 - n sin²). The factor in front of the bracket is v/(z₊√(1-u²)), without the 2 of the papers -/
theorem phase (w Zp Zm s : ℝ) (h : 1 - Zp ≠ 0) (h2 : 1 - (Zp - (Zp - Zm) * s) ≠ 0) :
    1 - w / (1 - (Zp - (Zp - Zm) * s)) = 1 - w / (1 - Zp) * (1 / (1 - -((Zp - Zm) / (1 - Zp)) * s)) := by
  have h3 : 1 - -((Zp - Zm) / (1 - Zp)) * s = (1 - (Zp - (Zp - Zm) * s)) / (1 - Zp) := by field_simp; ring
  rw [h3]; field_simp

/-- The one-spin magnon, u = 0: with χ = (1-w)/(1 - m s) the derivative of φ₁ has Π with n = +m/w in the same convention, and the factor 1 - w -/
theorem phase_one_spin (w m s : ℝ) (hw : w ≠ 0) (h1 : 1 - m * s ≠ 0) (h2 : w - m * s ≠ 0) :
    1 - w / (1 - (1 - w) / (1 - m * s)) = (1 - w) * (1 - 1 / (1 - m / w * s)) := by
  have a : 1 - (1 - w) / (1 - m * s) = (w - m * s) / (1 - m * s) := by field_simp; ring
  have b : 1 - m / w * s = (w - m * s) / w := by field_simp
  rw [a, b]; field_simp; ring

/-- The map to the complex sine-Gordon system, (A.1) of 0806.1085 and (4.10) of 0807.0566, for C₂ = 0. α = 1, r = β², k = κ², a = ω₁², b = ω₂², N = M²;
X = sin²(φ/2) = ((k - a) + (a - b)χ)/((1-r)N). With the printed C_φ, A²/β², C_χ², X'² = X(1-X)φ'² is the equation (3.7) for all χ -/
theorem sine_gordon_map (r k a b N c : ℝ) (hr : 1 - r ≠ 0) (ha : a ≠ 0) (hN : N ≠ 0) :
    let Y := (k - a) / (1 - r)
    let O := b / (1 - r)
    let Cf := 2 / (1 - r) * (3 * N - 2 * (k + Y - O))
    let A := 4 / (N ^ 2 * (1 - r)) * (N ^ 2 * (N - k + O) - Y * (N ^ 2 + (N - Y) * Y - (2 * N - Y) * (k - O))
      + (a - b) / (a * (1 - r) ^ 3) * ((N * (1 - r) - (k - a)) * ((k - a) * (r * k - a))))
    let Cx := 4 / (N ^ 2 * (1 - r)) * (Y ^ 2 * (Y + O - k) - (a - b) / (a * (1 - r) ^ 3) * ((k - a) * ((k - a) * (r * k - a))))
    let X := ((k - a) + (a - b) * c) / ((1 - r) * N)
    ((a - b) / ((1 - r) * N)) ^ 2 * (4 * (c * (1 - c) * ((1 + r) * k - a * (1 - c) - b * c) - r * k ^ 2 / a * c) / (1 - r) ^ 2) =
      (Cf - 2 * N / (1 - r)) * (X * (1 - X)) + 4 * N / (1 - r) * X * (X * (1 - X)) - A * X - Cx * (1 - X) := by
  intro Y O Cf A Cx X
  simp only [Y, O, Cf, A, Cx, X]; field_simp; ring

/-- The single spike at infinite size, 𝒥₁² - 𝒥₂² = 4 sin²(p/2): ½(4 - D) √(4/(4-D) - 1) is sin p, so that (4.17) becomes (4.20) of 0806.1085 -/
theorem spike_angle (p : ℝ) (h0 : 0 ≤ sin (p / 2)) (h1 : 0 < cos (p / 2)) :
    1 / 2 * (4 - 4 * sin (p / 2) ^ 2) * √(4 / (4 - 4 * sin (p / 2) ^ 2) - 1) = sin p := by
  have e : 4 - 4 * sin (p / 2) ^ 2 = 4 * cos (p / 2) ^ 2 := by linarith [sin_sq_add_cos_sq (p / 2)]
  have f : 4 / (4 - 4 * sin (p / 2) ^ 2) - 1 = (sin (p / 2) / cos (p / 2)) ^ 2 := by
    rw [e]; field_simp; linarith [sin_sq_add_cos_sq (p / 2)]
  have g : sin p = 2 * sin (p / 2) * cos (p / 2) := by rw [← sin_two_mul]; ring_nf
  rw [f, sqrt_sq (div_nonneg h0 h1.le), e, g]; field_simp; ring

/-- The exponent of the spike: with s = sin(p/2), c = cos(p/2), D = 4s², 2D sin p/(D² + 4J²) = tan(p/2)/(tan²(p/2) + J² csc² p) -/
theorem spike_exponent (s c J : ℝ) (hs : s ≠ 0) (hc : c ≠ 0) (h : 4 * s ^ 4 + J ^ 2 ≠ 0) :
    2 * (4 * s ^ 2) * (2 * s * c) / ((4 * s ^ 2) ^ 2 + 4 * J ^ 2) = s / c / ((s / c) ^ 2 + J ^ 2 / (2 * s * c) ^ 2) := by
  have a : (4 * s ^ 2) ^ 2 + 4 * J ^ 2 = 4 * (4 * s ^ 4 + J ^ 2) := by ring
  have b : (s / c) ^ 2 + J ^ 2 / (2 * s * c) ^ 2 = (4 * s ^ 4 + J ^ 2) / (2 * s * c) ^ 2 := by field_simp; ring
  rw [a, b]; field_simp

/-- 0807.0566: the printed u₂ is not the corrected one, u₀(1+v₀²)(1-u₀-v₀²)/(2(1-v₀²)): they differ at u₀ = 1/5, v₀² = 1/2 -/
theorem u2_differs : ((1 : ℝ) / 5 / (2 * (1 - 1 / 2)) * ((1 - 1 / 2) ^ 2 - 1 / 5 * (1 - 3 * (1 / 2)))) ≠ 1 / 5 * (1 + 1 / 2) * (1 - 1 / 5 - 1 / 2) / (2 * (1 - 1 / 2)) := by norm_num

/-- 0807.0566: to the order ε log ε the corrected u₂, v₂ keep 𝒥₂ = 2 K₂ E(1-ε) fixed. K₂² = U(1-U-Q)/(1-U)², Q = v². The factor E gives -1/4·ε log ε;
the condition is d(log K₂²) = 1/2 along (u₂, v₂), dQ = 2 v₀ v₂ -/
theorem j2_fixed (U Q : ℝ) (hU : U ≠ 0) (h1 : 1 - U ≠ 0) (h2 : 1 - Q ≠ 0) (h3 : 1 - U - Q ≠ 0) :
    let u2 := U * (1 + Q) * (1 - U - Q) / (2 * (1 - Q))
    let dQ := 2 * Q / (4 * (1 - U) * (1 - Q)) * ((1 - Q) ^ 2 - U * (1 - Q) * (4 + Q) + U ^ 2 * (3 + Q))
    u2 / U - (u2 + dQ) / (1 - U - Q) + 2 * u2 / (1 - U) = 1 / 2 := by
  intro u2 dQ
  simp only [u2, dQ]; field_simp; ring

end MagnonSpikes
