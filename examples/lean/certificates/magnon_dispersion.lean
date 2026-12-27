/-! Dispersion relations of finite-size giant magnons: exact algebra behind arXiv:1005.2508, 1106.3686, 0810.2079, 1711.09252.
χ = cos² of the non-isometric angle, W = w² = κ², u the ratio of the frequencies, v the velocity, g = γ̃ or the coupling. -/
open Real
namespace MagnonDispersion

/-- 1005.2508, p. 6: with K = v u j the coefficient of χ in the cubic follows from the constraint with (w²-u²j)² - u²j²; the printed
form has j² in place of u²j² and differs by -v²j²(1-u²) -/
theorem cubic_1005 (v u w j c : ℝ) (hc : c ≠ 0) (h1 : 1 - c ≠ 0) :
    c * (1 - c) * ((1 + v ^ 2) * w ^ 2 - (v * w ^ 2 - u * (v * u * j)) ^ 2 / (1 - c) - (v * u * j) ^ 2 / c - (1 - c) - u ^ 2 * c) =
        -(1 - u ^ 2) * c ^ 3 + ((1 - w ^ 2) + (1 - v ^ 2 * w ^ 2) - u ^ 2) * c ^ 2
          - (1 - (1 + v ^ 2) * w ^ 2 + v ^ 2 * ((w ^ 2 - u ^ 2 * j) ^ 2 - u ^ 2 * j ^ 2)) * c - v ^ 2 * u ^ 2 * j ^ 2 ∧
    1 - (1 + v ^ 2) * w ^ 2 + v ^ 2 * ((w ^ 2 - u ^ 2 * j) ^ 2 - j ^ 2) =
      1 - (1 + v ^ 2) * w ^ 2 + v ^ 2 * ((w ^ 2 - u ^ 2 * j) ^ 2 - u ^ 2 * j ^ 2) - v ^ 2 * j ^ 2 * (1 - u ^ 2) := by
  refine ⟨?_, by ring⟩
  field_simp; ring

/-- 1005.2508, App. A, the coefficient ṽ₁ at J₂ = 0: with sin³p the bracket is -8 cos(p/2) sin⁵(p/2), as v√W requires; the paper prints sin²p -/
theorem vt1_bracket (p : ℝ) : -2 * sin p + sin p ^ 3 + sin (2 * p) = -8 * cos (p / 2) * sin (p / 2) ^ 5 := by
  have a : sin p = 2 * sin (p / 2) * cos (p / 2) := by rw [← sin_two_mul]; ring_nf
  have b : cos p = 1 - 2 * sin (p / 2) ^ 2 := by
    have := cos_two_mul' (p / 2); have q := sin_sq_add_cos_sq (p / 2)
    rw [show 2 * (p / 2) = p by ring] at this; rw [this]; linarith
  have q : cos (p / 2) ^ 2 = 1 - sin (p / 2) ^ 2 := by linarith [sin_sq_add_cos_sq (p / 2)]
  rw [sin_two_mul, b, a]
  linear_combination (8 * sin (p / 2) ^ 3 * cos (p / 2)) * q

/-- 1106.3686, (fjs) and (00r) solve the Virasoro constraint G₀₁ = 0 in the deformed background, when C₁ω₁ + C₂ω₂ = vW.
q = 1/(1+g²c(1-c)) is the metric factor G; o₁ = ω₁ - gC₂, o₂ = ω₂ + gC₁ -/
theorem virasoro01 (v W g c C1 C2 w1 w2 : ℝ) (hv : 1 - v ^ 2 ≠ 0) (hc : c ≠ 0) (h1 : 1 - c ≠ 0) (hq : 1 + g ^ 2 * c * (1 - c) ≠ 0)
    (h : w1 * C1 + w2 * C2 = v * W) (F1 F2 : ℝ) (hF1 : F1 = (C1 / c - v * w1 + g * (w2 + g * C1) * (1 - c)) / (1 - v ^ 2))
    (hF2 : F2 = (C2 / (1 - c) - v * w2 - g * (w1 - g * C2) * c) / (1 - v ^ 2)) :
    -v * (((1 + v ^ 2) * W - C1 ^ 2 / c - C2 ^ 2 / (1 - c) - (w1 - g * C2) ^ 2 * c - (w2 + g * C1) ^ 2 * (1 - c)) / (4 * (1 - v ^ 2) ^ 2))
      + 1 / (1 + g ^ 2 * c * (1 - c)) / 4 * (c * (w1 - v * F1) * F1 + (1 - c) * (w2 - v * F2) * F2) = 0 := by
  have A : c * (w1 - v * F1) * F1 + (1 - c) * (w2 - v * F2) * F2 = (1 + g ^ 2 * c * (1 - c)) *
      ((1 + v ^ 2) * (v * W) - v * (C1 ^ 2 / c + C2 ^ 2 / (1 - c) + (w1 - g * C2) ^ 2 * c + (w2 + g * C1) ^ 2 * (1 - c))) / (1 - v ^ 2) ^ 2 := by
    rw [← h, hF1, hF2]
    generalize hS : 1 - c = S at *
    have hc' : c = 1 - S := by linarith
    field_simp
    rw [hc']; ring
  rw [A]
  generalize C1 ^ 2 / c = a1
  generalize C2 ^ 2 / (1 - c) = a2
  generalize 1 + g ^ 2 * c * (1 - c) = q at *
  field_simp; ring

/-- 1106.3686, (chi): the terms of the printed χ_p1 with v₁, u₁ are (1-u₀²) times the expansion of 1-v²/(1-u²), which (χ_p2) gives
correctly; so the prefactor of χ_p1 needs (1-u₀²)² -/
theorem chi_p1_factor (v u v1 u1 : ℝ) (h1 : 1 - v ^ 2 ≠ 0) (h2 : 1 - u ^ 2 ≠ 0) (h3 : 1 - v ^ 2 - u ^ 2 ≠ 0) :
    v / ((1 - v ^ 2) * (1 - u ^ 2) * (1 - v ^ 2 - u ^ 2)) *
        (-2 * v * u * (1 - v ^ 2) * (1 - v ^ 2 - u ^ 2) * u1 + 2 * (1 - u ^ 2) * (1 - v ^ 2 - u ^ 2) * (-(1 - v ^ 2) * v1)) =
      (1 - u ^ 2) * (-2 * v * (v1 + (v * u1 - u * v1) * u) / (1 - u ^ 2) ^ 2) := by
  field_simp; ring

/-- the derivative of 1-v²/(1-u²) along (v+t v₁, u+t u₁) at t = 0 is the expression of the printed χ_p2 -/
theorem chi_p_derivative (v u v1 u1 : ℝ) (h2 : 1 - u ^ 2 ≠ 0) :
    HasDerivAt (fun t : ℝ => 1 - (v + t * v1) ^ 2 / (1 - (u + t * u1) ^ 2)) (-2 * v * (v1 + (v * u1 - u * v1) * u) / (1 - u ^ 2) ^ 2) 0 := by
  have a : HasDerivAt (fun t : ℝ => v + t * v1) v1 0 := by simpa using ((hasDerivAt_id' (0:ℝ)).mul_const v1).const_add v
  have b : HasDerivAt (fun t : ℝ => u + t * u1) u1 0 := by simpa using ((hasDerivAt_id' (0:ℝ)).mul_const u1).const_add u
  have h := ((a.pow 2).div ((b.pow 2).const_sub 1) (by simpa using h2)).const_sub 1
  refine h.congr_deriv ?_
  simp only [zero_mul, add_zero, Pi.pow_apply]
  field_simp; ring

/-- 0810.2079, p. 11: 1/sin((p-iθ)/2) has the real part s C/(s²+S²), s = sin(p/2), S = sinh(θ/2), C = cosh(θ/2) -/
theorem pole_real_part (x y : ℝ) (h : sin x ^ 2 + sinh y ^ 2 ≠ 0) :
    ((Complex.sin (x - y * Complex.I))⁻¹).re = sin x * cosh y / (sin x ^ 2 + sinh y ^ 2) := by
  have e : Complex.sin (x - y * Complex.I) = ((sin x * cosh y : ℝ) : ℂ) - ((cos x * sinh y : ℝ) : ℂ) * Complex.I := by
    rw [Complex.sin_sub, Complex.cos_mul_I, Complex.sin_mul_I]; push_cast; ring
  have n : Complex.normSq (Complex.sin (x - y * Complex.I)) = sin x ^ 2 + sinh y ^ 2 := by
    rw [e, Complex.normSq_apply]
    simp only [Complex.sub_re, Complex.sub_im, Complex.ofReal_re, Complex.ofReal_im, Complex.mul_re, Complex.mul_im, Complex.I_re, Complex.I_im]
    have c1 := cosh_sq y
    have c2 := sin_sq_add_cos_sq x
    linear_combination (sin x ^ 2) * c1 + (sinh y ^ 2) * c2
  have re : (Complex.sin (x - y * Complex.I)).re = sin x * cosh y := by
    rw [e]
    simp only [Complex.sub_re, Complex.ofReal_re, Complex.ofReal_im, Complex.mul_re, Complex.I_re, Complex.I_im]; ring
  rw [Complex.inv_re, n, re]

/-- 0810.2079, p. 11: the exponents of the three forms. With Q = 4 g s S the first equals the second with 4g in place of 2g, and the
third with L - Q in place of L -/
theorem luescher_exponents (g s S C L : ℝ) (hg : g ≠ 0) (hs : 0 < s) (hC : 0 < C) (hCS : C ^ 2 = 1 + S ^ 2) :
    2 * (C - S) * s * (s * C / (s ^ 2 + S ^ 2)) + L / (2 * g) * (s * C / (s ^ 2 + S ^ 2)) =
        2 * s ^ 2 * C ^ 2 / (s ^ 2 + S ^ 2) * ((L - 4 * g * s * S) / (4 * g * s * C) + 1) ∧
    2 * s ^ 2 * ((L - 4 * g * s * S) + 4 * g * s * C) * (4 * g * s * C) / ((4 * g * s * S) ^ 2 + 16 * g ^ 2 * s ^ 4) =
        2 * s ^ 2 * C ^ 2 / (s ^ 2 + S ^ 2) * ((L - 4 * g * s * S) / (4 * g * s * C) + 1) := by
  have d : s ^ 2 + S ^ 2 ≠ 0 := by positivity
  have hs' := hs.ne'
  have hC' := hC.ne'
  have d2 : (4 * g * s * S) ^ 2 + 16 * g ^ 2 * s ^ 4 = 16 * g ^ 2 * s ^ 2 * (s ^ 2 + S ^ 2) := by ring
  constructor
  · field_simp; ring
  · rw [d2]; field_simp; ring

/-- 0810.2079, p. 11: the prefactors of the first and the third form are equal; the second has 32 where it needs 8 -/
theorem luescher_prefactor (g s C : ℝ) (hg : g ≠ 0) (hs : s ≠ 0) (hC : C ≠ 0) :
    32 * g ^ 2 * s ^ 4 / (4 * g * s * C) = 8 * g * s ^ 3 / C := by field_simp; ring

/-- 1711.09252: with ℓ = ωL (the energy over κT), J = ℓ-2s, b = β²: the charges satisfy b ℓ² + J² = (√(1+b) ℓ - 2s/√(1+b))² + 4 s² b/(1+b) -/
theorem square_identity (b s l : ℝ) (hb : 0 ≤ b) :
    b * l ^ 2 + (l - 2 * s) ^ 2 = (√(1 + b) * l - 2 * s / √(1 + b)) ^ 2 + 4 * s ^ 2 * b / (1 + b) := by
  have p : 0 < 1 + b := by linarith
  have q := Real.sq_sqrt p.le
  have r : √(1 + b) ≠ 0 := (Real.sqrt_pos.mpr p).ne'
  have e : (√(1 + b) * l - 2 * s / √(1 + b)) ^ 2 = √(1 + b) ^ 2 * l ^ 2 - 4 * l * s + 4 * s ^ 2 / √(1 + b) ^ 2 := by field_simp; ring
  rw [e, q]; field_simp; ring

/-- 1711.09252: for β ≠ 0 the energy combination is below its value at infinite size by a power of 1/ℓ, not exponentially: exactly
(4s²b/(1+b))/(Y + √(1+b)ℓ - 2s/√(1+b)), Y = √(bℓ²+J²) -/
theorem power_correction (b s l : ℝ) (hb : 0 < b) (hs : 0 < s) (hl : 2 * s < l) :
    2 * s / √(1 + b) - (√(1 + b) * l - √(b * l ^ 2 + (l - 2 * s) ^ 2)) =
        4 * s ^ 2 * b / (1 + b) / (√(b * l ^ 2 + (l - 2 * s) ^ 2) + (√(1 + b) * l - 2 * s / √(1 + b))) ∧
    √(1 + b) * l - √(b * l ^ 2 + (l - 2 * s) ^ 2) < 2 * s / √(1 + b) := by
  have p : 0 < 1 + b := by linarith
  have rp : 0 < √(1 + b) := Real.sqrt_pos.mpr p
  have r1 : 1 ≤ √(1 + b) := by rw [Real.one_le_sqrt]; linarith
  have z : 0 < √(1 + b) * l - 2 * s / √(1 + b) := by
    have a : 2 * s / √(1 + b) ≤ 2 * s := div_le_self (by linarith) r1
    nlinarith
  have k := square_identity b s l hb.le
  have y0 : 0 ≤ b * l ^ 2 + (l - 2 * s) ^ 2 := by positivity
  have y2 := Real.sq_sqrt y0
  have yp := Real.sqrt_nonneg (b * l ^ 2 + (l - 2 * s) ^ 2)
  have t : 0 < 4 * s ^ 2 * b / (1 + b) := by positivity
  set Y := √(b * l ^ 2 + (l - 2 * s) ^ 2)
  set Z := √(1 + b) * l - 2 * s / √(1 + b) with hZ
  have m : (Y - Z) * (Y + Z) = 4 * s ^ 2 * b / (1 + b) := by nlinarith
  have q : 0 < Y + Z := by linarith
  have n : 2 * s / √(1 + b) - (√(1 + b) * l - Y) = Y - Z := by rw [hZ]; ring
  have o : Y - Z = 4 * s ^ 2 * b / (1 + b) / (Y + Z) := by rw [eq_div_iff q.ne']; exact m
  refine ⟨by rw [n, o], ?_⟩
  have w : 0 < Y - Z := by rw [o]; exact div_pos t q
  linarith

end MagnonDispersion
