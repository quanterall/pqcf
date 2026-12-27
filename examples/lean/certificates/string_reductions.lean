/-! Strings on R x S³ and on AdS₃ x S³ backgrounds with a B-field: exact algebra behind arXiv:1010.5465, 1404.7644, 1611.00041.
χ = cos²θ, q the NS-NS parameter, V = -β/α, S = 1/radius of the sphere, γ = cos²(θ/2). -/
open Real
namespace StringReductions

/-- 1010.5465: at p̃ = 0 the corrected subleading term is the one of Arutyunov, Frolov and Zamaklar, (6.1). c = cos p, s = sin(p/2), J = 𝒥₁ -/
theorem subleading_ordinary (p J : ℝ) :
    -(sin (p / 2) ^ 3 * (20 + 4 * cos p + (36 + 44 * cos p) * cos (2 * 0)) + J * sin (p / 2) ^ 2 * (8 + 8 * cos p + (24 + 40 * cos p) * cos (2 * 0))
        + 8 * J ^ 2 * sin (p / 2) * (1 + cos p) * cos (2 * 0)) =
      -8 * sin (p / 2) * ((7 + 6 * cos p) * sin (p / 2) ^ 2 + 2 * J * (2 + 3 * cos p) * sin (p / 2) + 2 * J ^ 2 * cos (p / 2) ^ 2) := by
  have h : cos p = 2 * cos (p / 2) ^ 2 - 1 := by rw [← cos_two_mul]; ring_nf
  simp only [mul_zero, cos_zero]
  linear_combination (-(8 : ℝ) * J ^ 2 * sin (p / 2)) * h

/-- 1010.5465, printed (5.3) at p̃ = 0 is its (6.2), and it is not (6.1): shown at p = π, 𝒥₁ = 0 -/
theorem printed_differs : (-8 * sin (π / 2) * (3 * (5 + 2 * cos π) * sin (π / 2) ^ 2) : ℝ) ≠ -8 * sin (π / 2) * ((7 + 6 * cos π) * sin (π / 2) ^ 2) := by
  simp only [sin_pi_div_two, cos_pi]; norm_num

/-- 1404.7644, (4.3) with (4.4): the cubic for χ, coefficients as in (4.6). W = (κ/ω₁)², K = C_φ₂/(αω₁), C_φ₁/(αω₁) = vW - uK -/
theorem cubic_1404 (v u W K q c : ℝ) (hc : c ≠ 0) (h1 : 1 - c ≠ 0) :
    c * (1 - c) * ((1 + v ^ 2) * W - (v * W - u * K + q * u * c) ^ 2 / (1 - c) - (K - q * c) ^ 2 / c - (u ^ 2 - 1) * c - 1) =
      -((1 - q ^ 2) * (1 - u ^ 2)) * c ^ 3 - (v ^ 2 * W + (W + u ^ 2 - 2 + q ^ 2) + 2 * q * (u * v * W + K * (1 - u ^ 2))) * c ^ 2
        + ((1 + v ^ 2) * W + K ^ 2 - (v * W - u * K) ^ 2 - 1 + 2 * q * K) * c - K ^ 2 := by
  field_simp; ring

/-- 1404.7644, (4.28) and (4.29) solve the conditions at infinite size: with X = J₂ - qΔφ, r² = X² + 4(1-q²)s², 1 - q² = Q, the
combination 1 - u² - v² - 2q(uv + q/2) equals Q(1-u²) sin²(Δφ/2). d = Δφ/2 -/
theorem infinite_size (X q d r : ℝ) (hr : r ≠ 0) (h : r ^ 2 = X ^ 2 + 4 * (1 - q ^ 2) * sin d ^ 2) :
    1 - (X / r) ^ 2 - (((1 - q ^ 2) * (2 * sin d * cos d) - q * X) / r) ^ 2 - 2 * q * (X / r * (((1 - q ^ 2) * (2 * sin d * cos d) - q * X) / r) + q / 2) =
      (1 - q ^ 2) * (1 - (X / r) ^ 2) * sin d ^ 2 := by
  have e : cos d ^ 2 = 1 - sin d ^ 2 := by linarith [sin_sq_add_cos_sq d]
  have k : r ^ 2 ≠ 0 := pow_ne_zero 2 hr
  have g : (1 - q ^ 2) * r ^ 2 - X ^ 2 - ((1 - q ^ 2) * (2 * sin d * cos d) - q * X) ^ 2 - 2 * q * X * ((1 - q ^ 2) * (2 * sin d * cos d) - q * X) =
      (1 - q ^ 2) * (r ^ 2 - X ^ 2) * sin d ^ 2 := by
    rw [h]; linear_combination (-(4 : ℝ) * (1 - q ^ 2) ^ 2 * sin d ^ 2) * e
  field_simp
  linear_combination g

/-- 1404.7644, (A.23): with motion on T⁴, h X'² of the four directions taken into account, C_r + C_θ = -Σ(C_i² + α²Λ_i²)/(α²-β²), not 0. N_r, N_θ
stand for 2U_r, 2U_θ; P for ΣC_i² + α²ΣΛ_i² -/
theorem virasoro_torus (Cr Ct Ur Ut P D : ℝ) (h : (Cr - Ur) + (Ct - Ut) + (Ur + Ut + P / D) = 0) : Cr + Ct = -P / D := by
  have : -P / D = -(P / D) := neg_div D P
  linarith

/-- AdS₃ with b(t,φ) = q y: the cubic for y = r². The coefficient of y² has -2q(C_φΛ^t + C_tΛ^φ) - q²(Λ^t)², in 1404.7644 (A.4) printed with + ;
a = Λ^t, b = Λ^φ, α = 1, C = C_r(1 - β²) -/
theorem cubic_ads (C a b ct cp q y : ℝ) (hy : y ≠ 0) (h1 : 1 + y ≠ 0) :
    y * (1 + y) * (C + (ct - q * b * y) ^ 2 / (1 + y) - (cp + q * a * y) ^ 2 / y + a ^ 2 * (1 + y) - b ^ 2 * y) =
      -((1 - q ^ 2) * (b ^ 2 - a ^ 2)) * y ^ 3 + (C - b ^ 2 + 2 * a ^ 2 - 2 * q * (cp * a + ct * b) - q ^ 2 * a ^ 2) * y ^ 2
        + (C + ct ^ 2 - cp ^ 2 + a ^ 2 - 2 * q * cp * a) * y - cp ^ 2 := by
  field_simp; ring

/-- 1611.00041: with the B-field b = q sin²θ/S², which has the denominators sin²ϕ, cos²ϕ in (2.7), H = db is 2qS times the volume form -/
theorem flux_constant (q S t : ℝ) (hS : S ≠ 0) :
    HasDerivAt (fun x => q * sin x ^ 2 / S ^ 2) (2 * q * S * ((1 / S) * (sin t / S) * (cos t / S))) t := by
  have h := (((hasDerivAt_sin t).pow 2).const_mul q).div_const (S ^ 2)
  refine h.congr_deriv ?_
  simp only [Nat.cast_ofNat, pow_one, Nat.add_one_sub_one]
  field_simp

/-- 1611.00041: the printed b = q sin²θ/(S²(γ + (1-γ)/S)²) is 4qγ(1-γ)/(1-(1-S)γ)². Its derivative contains 1 - (1+S)γ over a cube, where the
volume form needs a multiple of 1 - 2γ -/
theorem flux_printed (S g : ℝ) (h : 1 - (1 - S) * g ≠ 0) :
    HasDerivAt (fun x => x * (1 - x) / (1 - (1 - S) * x) ^ 2) ((1 - (1 + S) * g) / (1 - (1 - S) * g) ^ 3) g := by
  have a := (hasDerivAt_id' g).mul ((hasDerivAt_id' g).const_sub 1)
  have b := (((hasDerivAt_id' g).const_mul (1 - S)).const_sub 1).pow 2
  refine (a.div b (pow_ne_zero 2 h)).congr_deriv ?_
  simp only [Nat.cast_ofNat, pow_one, Nat.add_one_sub_one, Pi.pow_apply, Pi.mul_apply]
  field_simp; ring

/-- 1611.00041 with the B-field of flux_constant: χ(1-χ) times the energy integral is a cubic in χ, so that the solution on the spheres is elliptic -/
theorem sphere_cubic (C a b c1 c2 q S c : ℝ) (hS : S ≠ 0) (hc : c ≠ 0) (h1 : 1 - c ≠ 0) :
    ∃ A0 A1 A2 A3 : ℝ, c * (1 - c) * (C - S ^ 2 * (c1 - b * (q * (1 - c) / S ^ 2)) ^ 2 / (1 - c) - S ^ 2 * (c2 + a * (q * (1 - c) / S ^ 2)) ^ 2 / c
        - (a ^ 2 * (1 - c) + b ^ 2 * c) / S ^ 2) = A0 + A1 * c + A2 * c ^ 2 + A3 * c ^ 3 ∧ A3 = -((1 - q ^ 2) * (a ^ 2 - b ^ 2) / S ^ 2) := by
  refine ⟨-(S ^ 2 * (c2 + a * q / S ^ 2) ^ 2), C - S ^ 2 * c1 ^ 2 + 2 * b * q * c1 - b ^ 2 * q ^ 2 / S ^ 2 + S ^ 2 * (c2 + a * q / S ^ 2) ^ 2 + 2 * a * q * (c2 + a * q / S ^ 2) - a ^ 2 / S ^ 2,
    -C - 2 * b * q * c1 + 2 * b ^ 2 * q ^ 2 / S ^ 2 - 2 * a * q * (c2 + a * q / S ^ 2) - a ^ 2 * q ^ 2 / S ^ 2 + 2 * a ^ 2 / S ^ 2 - b ^ 2 / S ^ 2, _, ?_, rfl⟩
  field_simp; ring

set_option maxHeartbeats 4000000 in
/-- 1611.00041, appendix: the polynomial of degree 10 under the root of (4.16), with s = sin ϕ, x = C_θ(α²-β²), a = Λ^φ₁, b = Λ^φ₂, α = 1. The
coefficient of gⁱ is s² aᵢ; a₄, a₆ and a₇ are the corrected ones -/
theorem polynomial_1611 (x a b c1 c2 q s g : ℝ) :
    s ^ 2 * (g * (1 - g) * (1 - (1 - s) * g) ^ 4 * (2 * g - 1) ^ 2 * x
        - s ^ 2 * (2 * g - 1) ^ 2 * (c1 * (1 - (1 - s) * g) ^ 2 - b * q * (4 * g * (1 - g))) ^ 2 / 4
        - s ^ 2 * g * (1 - g) * (c2 * (1 - (1 - s) * g) ^ 2 + a * q * (4 * g * (1 - g))) ^ 2)
        - g * (1 - g) * (1 - (1 - s) * g) ^ 4 * (2 * g - 1) ^ 2 * (a ^ 2 * (4 * g * (1 - g)) + b ^ 2 * (2 * g - 1) ^ 2) =
      ((-s^4/4) * (c1^2)) * g ^ 0
        + ((s^2) * (x) + (-1) * (b^2) + (-s^4*(s - 2)) * (c1^2) + (-s^4) * (c2^2) + (2*s^4) * (b*c1*q)) * g ^ 1
        + ((s^2*(4*s - 9)) * (x) + (-4) * (a^2) + (13 - 4*s) * (b^2) + (-s^4*(3*s^2 - 14*s + 13)/2) * (c1^2) + (-s^4*(4*s - 5)) * (c2^2) + (2*s^4*(2*s - 7)) * (b*c1*q) + (-8*s^4) * (a*c2*q) + (-4*s^4) * (b^2*q^2)) * g ^ 2
        + ((2*s^2*(3*s^2 - 16*s + 17)) * (x) + (-8*(2*s - 5)) * (a^2) + (-2*(3*s^2 - 24*s + 37)) * (b^2) + (-s^4*(s - 1)*(s^2 - 8*s + 11)) * (c1^2) + (-2*s^4*(s - 1)*(3*s - 5)) * (c2^2) + (2*s^4*(s^2 - 12*s + 19)) * (b*c1*q) + (-16*s^4*(s - 2)) * (a*c2*q) + (-16*s^4) * (a^2*q^2) + (24*s^4) * (b^2*q^2)) * g ^ 3
        + ((2*s^2*(2*s^3 - 21*s^2 + 52*s - 35)) * (x) + (-4*(6*s^2 - 36*s + 43)) * (a^2) + (-2*(2*s^3 - 33*s^2 + 124*s - 121)) * (b^2) + (-s^4*(s - 1)^2*(s^2 - 18*s + 41)/4) * (c1^2) + (-2*s^4*(s - 1)^2*(2*s - 5)) * (c2^2) + (-2*s^4*(5*s^2 - 26*s + 25)) * (b*c1*q) + (-8*s^4*(s^2 - 6*s + 6)) * (a*c2*q) + (48*s^4) * (a^2*q^2) + (-52*s^4) * (b^2*q^2)) * g ^ 4
        + ((s^2*(s - 1)*(s^3 - 23*s^2 + 91*s - 85)) * (x) + (-16*(s^3 - 12*s^2 + 34*s - 26)) * (a^2) + (-s^4 + 40*s^3 - 306*s^2 + 720*s - 501) * (b^2) + (s^4*(s - 5)*(s - 1)^3) * (c1^2) + (-s^4*(s - 5)*(s - 1)^3) * (c2^2) + (16*s^4*(s - 2)*(s - 1)) * (b*c1*q) + (16*s^4*(s - 2)*(s - 1)) * (a*c2*q) + (-48*s^4) * (a^2*q^2) + (48*s^4) * (b^2*q^2)) * g ^ 5
        + ((-s^2*(s - 1)^2*(5*s^2 - 42*s + 61)) * (x) + (-4*(s^4 - 28*s^3 + 156*s^2 - 280*s + 155)) * (a^2) + (9*s^4 - 164*s^3 + 774*s^2 - 1284*s + 681) * (b^2) + (-s^4*(s - 1)^4) * (c1^2) + (s^4*(s - 1)^4) * (c2^2) + (-8*s^4*(s - 1)^2) * (b*c1*q) + (-8*s^4*(s - 1)^2) * (a*c2*q) + (16*s^4) * (a^2*q^2) + (-16*s^4) * (b^2*q^2)) * g ^ 6
        + ((8*s^2*(s - 3)*(s - 1)^3) * (x) + (8*(s - 1)*(3*s^3 - 35*s^2 + 97*s - 73)) * (a^2) + (-32*(s - 1)*(s^3 - 10*s^2 + 26*s - 19)) * (b^2)) * g ^ 7
        + ((-4*s^2*(s - 1)^4) * (x) + (-4*(s - 1)^2*(13*s^2 - 74*s + 85)) * (a^2) + (8*(s - 1)^2*(7*s^2 - 38*s + 43)) * (b^2)) * g ^ 8
        + ((16*(s - 1)^3*(3*s - 7)) * (a^2) + (-16*(s - 1)^3*(3*s - 7)) * (b^2)) * g ^ 9
        + ((-16*(s - 1)^4) * (a^2) + (16*(s - 1)^4) * (b^2)) * g ^ 10 := by
  ring

end StringReductions
