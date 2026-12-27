/-! arXiv:1712.04816, sections 2, 3.1 and 5: the algebra of the backgrounds and the vertices, for all parameters.
s = sin² of the polar angle, X = (polar angle)'², f = the angle's derivative, ω₂ = 1 (CP¹: ω₁ = 1). -/
namespace AB

/-- (2.12), (2.13) with C₁ = vκ² solve both Virasoro constraints (2.4), (2.5) on R_t × CP¹. -/
theorem cp1_virasoro (v κ s : ℝ) (hs : s ≠ 0) (hv : 1 - v ^ 2 ≠ 0) :
    let f := (v * κ ^ 2 / s - v) / (1 - v ^ 2)
    let X := ((1 + v ^ 2) * κ ^ 2 - (v * κ ^ 2) ^ 2 / s - s) / (1 - v ^ 2) ^ 2
    (-κ ^ 2 + v ^ 2 * X + s * (1 - v * f) ^ 2) + (X + s * f ^ 2) = 0 ∧ -v * X + s * (1 - v * f) * f = 0 := by
  constructor <;> (field_simp; ring)

/-- (2.14): χ'² = 4χ(1-χ)X is the cubic with roots χ_p = 1 - v²κ², χ_m = 1 - κ². -/
theorem cp1_cubic (v κ χ : ℝ) (h : 1 - χ ≠ 0) :
    4 * χ * (1 - χ) * ((1 + v ^ 2) * κ ^ 2 - (v * κ ^ 2) ^ 2 / (1 - χ) - (1 - χ)) =
      4 * (χ * ((1 - v ^ 2 * κ ^ 2) - χ) * (χ - (1 - κ ^ 2))) := by
  field_simp; ring

/-- (2.17)-(2.19) with C₁ = 0, C₂ = vκ² solve both Virasoro constraints on R_t × RP³. -/
theorem rp3_virasoro (v κ u s : ℝ) (hs : s ≠ 0) (hv : 1 - v ^ 2 ≠ 0) :
    let f1 := -(v * u) / (1 - v ^ 2)
    let f2 := (v * κ ^ 2 / s - v) / (1 - v ^ 2)
    let X := ((1 + v ^ 2) * κ ^ 2 - u ^ 2 - (v * κ ^ 2) ^ 2 / s + (u ^ 2 - 1) * s) / (1 - v ^ 2) ^ 2
    (-κ ^ 2 + v ^ 2 * X + (1 - s) * (u - v * f1) ^ 2 + s * (1 - v * f2) ^ 2)
        + (X + (1 - s) * f1 ^ 2 + s * f2 ^ 2) = 0 ∧
      -v * X + (1 - s) * (u - v * f1) * f1 + s * (1 - v * f2) * f2 = 0 := by
  constructor <;> (field_simp; ring)

/-- (2.21), (2.22): with the stated sum and product of the roots, χ'² = χ(1-χ)X is the stated cubic. -/
theorem rp3_cubic (v κ u χ p m : ℝ) (h : 1 - χ ≠ 0) (hu : 1 - u ^ 2 ≠ 0)
    (hsum : p + m = (2 - (1 + v ^ 2) * κ ^ 2 - u ^ 2) / (1 - u ^ 2))
    (hprod : p * m = (1 - κ ^ 2) * (1 - v ^ 2 * κ ^ 2) / (1 - u ^ 2)) :
    χ * (1 - χ) * ((1 + v ^ 2) * κ ^ 2 - u ^ 2 - (v * κ ^ 2) ^ 2 / (1 - χ) + (u ^ 2 - 1) * (1 - χ)) =
      (1 - u ^ 2) * (χ * (p - χ) * (χ - m)) := by
  have e : (p - χ) * (χ - m) = (p + m) * χ - p * m - χ ^ 2 := by ring
  rw [mul_assoc χ (p - χ), e, hsum, hprod]; field_simp; ring

/-- (3.4) in (3.3) gives the bracket of (3.5). -/
theorem dilaton_vertex (v κ χ : ℝ) (hv : 1 - v ^ 2 ≠ 0) :
    κ ^ 2 + 2 / (1 - v ^ 2) * (χ - 1 + (1 + v ^ 2) * κ ^ 2 / 2) = 2 / (1 - v ^ 2) * (κ ^ 2 + χ - 1) := by
  field_simp; ring

/-- The second line of (4.3) has 1/(2(1-v²)) where (3.4) gives 2/(1-v²): as printed it is false off the turning point. -/
theorem eq_4_3_false (v κ χ : ℝ) (hv : 1 - v ^ 2 ≠ 0) (h : κ ^ 2 + χ - 1 ≠ 0) :
    κ ^ 2 + 2 / (1 - v ^ 2) * (χ - 1 + (1 + v ^ 2) * κ ^ 2 / 2) ≠ 1 / (2 * (1 - v ^ 2)) * (κ ^ 2 + χ - 1) := by
  rw [dilaton_vertex v κ χ hv]; intro e
  have := mul_right_cancel₀ h e
  field_simp at this; norm_num at this

/-- the same on RP³: the bracket of (3.22), (3.23). -/
theorem rp3_vertex (v κ u χ : ℝ) (hv : 1 - v ^ 2 ≠ 0) (hu : 1 - u ^ 2 ≠ 0) :
    κ ^ 2 + 2 * (1 - u ^ 2) / (1 - v ^ 2) * (χ - (1 - (1 + v ^ 2) * κ ^ 2 / 2) / (1 - u ^ 2)) =
      2 / (1 - v ^ 2) * ((1 - u ^ 2) * χ - (1 - κ ^ 2)) := by
  field_simp; ring

/-- (3.11) solved for κ² and χ_p in terms of v and ε = χ_m/χ_p: the prefactors of (3.9), (3.10). -/
theorem eps_param (v ε : ℝ) (h : 1 - v ^ 2 * ε ≠ 0) :
    let k2 := (1 - ε) / (1 - v ^ 2 * ε)
    let p := (1 - v ^ 2) / (1 - v ^ 2 * ε)
    p = 1 - v ^ 2 * k2 ∧ ε * p = 1 - k2 := by
  constructor
  · show (1 - v ^ 2) / (1 - v ^ 2 * ε) = 1 - v ^ 2 * ((1 - ε) / (1 - v ^ 2 * ε))
    rw [eq_sub_iff_add_eq, ← mul_div_assoc, ← add_div, div_eq_one_iff_eq h]; ring
  · show ε * ((1 - v ^ 2) / (1 - v ^ 2 * ε)) = 1 - (1 - ε) / (1 - v ^ 2 * ε)
    rw [eq_sub_iff_add_eq, ← mul_div_assoc, ← add_div, div_eq_one_iff_eq h]; ring

/-- (5.3), q = n+1: the vertex's (2/(1-v²))^q times the Jacobian (1-v²)/2 is 2^(q-1)/(1-v²)^(q-1) .. -/
theorem singlet_prefactor (w : ℝ) (hw : w ≠ 0) (n : ℕ) : (2 / w) ^ (n + 1) * (w / 2) = 2 ^ n / w ^ n := by
  rw [pow_succ, div_pow]; field_simp

/-- .. and the printed 1/(2^(q-1)(1-v²)^(q-1)) is right only for q = 1. -/
theorem eq_5_3_prefactor_false (w : ℝ) (hw : w ≠ 0) (n : ℕ) (hn : n ≠ 0) :
    1 / (2 ^ n * w ^ n) ≠ (2 / w) ^ (n + 1) * (w / 2) := by
  rw [singlet_prefactor w hw n]; intro e
  have hw' : w ^ n ≠ 0 := pow_ne_zero n hw
  have h2 : (2 : ℝ) ^ n ≠ 0 := by positivity
  field_simp at e
  have h1 : (1 : ℝ) < 2 ^ n := one_lt_pow₀ (by norm_num) hn
  nlinarith

/-- (3.16): the constant of (3.7) at j = 0 (Δ = 4) with F₁ → (2/π)E, (2/π)K is 8/3 .. -/
theorem j0_constant : Real.Gamma 2 / Real.Gamma (5 / 2) * (Real.pi * Real.sqrt Real.pi) * (2 / Real.pi) = 8 / 3 := by
  have h5 : Real.Gamma (5 / 2) = 3 / 4 * Real.sqrt Real.pi := by
    rw [show (5 / 2 : ℝ) = 3 / 2 + 1 by norm_num, Real.Gamma_add_one (by norm_num),
      show (3 / 2 : ℝ) = 1 / 2 + 1 by norm_num, Real.Gamma_add_one (by norm_num), Real.Gamma_one_half_eq]; ring
  have hp : Real.sqrt Real.pi ≠ 0 := (Real.sqrt_pos.mpr Real.pi_pos).ne'
  rw [h5, Real.Gamma_two]; field_simp; norm_num

/-- .. not the printed 8√π/3. -/
theorem eq_3_16_constant_false : 8 * Real.sqrt Real.pi / 3 ≠ (8 / 3 : ℝ) := by
  intro e
  have h : Real.sqrt Real.pi = 1 := by linarith
  have := Real.sq_sqrt Real.pi_pos.le
  rw [h] at this; have := Real.pi_gt_three; linarith

/-- (4.4), (4.6), (4.7) at Δ = 2: Γ(Δ/2)/Γ((Δ+2)/4) as printed differs from Γ(Δ/2)/Γ((Δ+1)/2). -/
theorem gamma_misprint : Real.Gamma (2 / 2) / Real.Gamma ((2 + 2) / 4) ≠ Real.Gamma (2 / 2) / Real.Gamma ((2 + 1) / 2) := by
  have h3 : Real.Gamma ((2 + 1) / 2) = 1 / 2 * Real.sqrt Real.pi := by
    rw [show ((2 : ℝ) + 1) / 2 = 1 / 2 + 1 by norm_num, Real.Gamma_add_one (by norm_num), Real.Gamma_one_half_eq]
  have hp : 0 < Real.sqrt Real.pi := Real.sqrt_pos.mpr Real.pi_pos
  rw [h3, show (2 / 2 : ℝ) = 1 by norm_num, show ((2 : ℝ) + 2) / 4 = 1 by norm_num, Real.Gamma_one]
  intro e; field_simp at e
  have := Real.sq_sqrt Real.pi_pos.le
  have h2 : Real.sqrt Real.pi = 2 := by linarith
  rw [h2] at this; have := Real.pi_lt_d2; linarith

end AB
