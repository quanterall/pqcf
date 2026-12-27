/-! Finite-size giant magnons on R×S³ and TsT-deformed S³: exact algebra behind arXiv:1105.3084, 1106.5656, 1107.2645,
1108.3812, 1212.3485, 1304.2139. W = κ², c = χ = cos²θ, g = γ̃; p, m, n = χ_p, χ_m, χ_n. The complete elliptic integrals and the
hypergeometric functions enter as real numbers: that they equal the moments of the worldsheet integral is checked numerically. -/
namespace MagnonAlgebra

/-- the undeformed first integral times 1-χ is -(1-u²)(χ²-Sχ+P), with S the printed sum and P the product (1-(1+v²)W+v²W²)/(1-u²) -/
theorem first_integral (v u W c : ℝ) (hu : 1 - u ^ 2 ≠ 0) :
    (1 + v ^ 2) * W * (1 - c) - v ^ 2 * W ^ 2 - (1 - c) ^ 2 - u ^ 2 * c * (1 - c) =
      -(1 - u ^ 2) * (c ^ 2 - (2 - (1 + v ^ 2) * W - u ^ 2) / (1 - u ^ 2) * c + (1 - (1 + v ^ 2) * W + v ^ 2 * W ^ 2) / (1 - u ^ 2)) := by
  field_simp; ring

/-- 1105.3084 (chirel): the sum as printed; the product with +v²W² where the paper prints -v²W² -/
theorem chirel (v u W p m : ℝ) (hu : 1 - u ^ 2 ≠ 0) (hpm : p ≠ m)
    (hp : (1 + v ^ 2) * W * (1 - p) - v ^ 2 * W ^ 2 - (1 - p) ^ 2 - u ^ 2 * p * (1 - p) = 0)
    (hm : (1 + v ^ 2) * W * (1 - m) - v ^ 2 * W ^ 2 - (1 - m) ^ 2 - u ^ 2 * m * (1 - m) = 0) :
    p + m = (2 - (1 + v ^ 2) * W - u ^ 2) / (1 - u ^ 2) ∧ p * m = (1 - (1 + v ^ 2) * W + v ^ 2 * W ^ 2) / (1 - u ^ 2) := by
  have hs : (1 - u ^ 2) * (p + m) = 2 - (1 + v ^ 2) * W - u ^ 2 :=
    mul_left_cancel₀ (sub_ne_zero.mpr hpm) (by linear_combination hm - hp)
  constructor
  · rw [eq_div_iff hu]; linear_combination hs
  · rw [eq_div_iff hu]; linear_combination p * hs + hp

/-- the printed product is wrong whenever v W ≠ 0 -/
theorem chirel_printed_false (v u W : ℝ) (hu : 1 - u ^ 2 ≠ 0) (h : v * W ≠ 0) :
    (1 - (1 + v ^ 2) * W - v ^ 2 * W ^ 2) / (1 - u ^ 2) ≠ (1 - (1 + v ^ 2) * W + v ^ 2 * W ^ 2) / (1 - u ^ 2) := by
  rw [Ne, div_left_inj' hu]; intro e
  exact h (pow_eq_zero_iff (n := 2) (by norm_num) |>.mp (by linear_combination -(1 / 2) * e))

/-- 1108.3812: the product as printed there, and χ_p, χ_m = 1-v²W, 1-W for one spin -/
theorem product_factorised (v W : ℝ) : (1 - W) * (1 - v ^ 2 * W) = 1 - (1 + v ^ 2) * W + v ^ 2 * W ^ 2 := by ring
theorem one_spin (v W c : ℝ) :
    (1 + v ^ 2) * W * (1 - c) - v ^ 2 * W ^ 2 - (1 - c) ^ 2 = (1 - v ^ 2 * W - c) * (c - (1 - W)) := by ring

/-- 1106.5656 (3eqs), 1108.3812: the first integral with K: c(1-c) θ'²(1-v²)² has the roots of the printed cubic -/
theorem cubic (v u W K c : ℝ) (hu : 1 - u ^ 2 ≠ 0) :
    (1 + v ^ 2) * W * (c * (1 - c)) - (v * W - u * K) ^ 2 * c - K ^ 2 * (1 - c) - c * (1 - c) ^ 2 - u ^ 2 * c ^ 2 * (1 - c) =
      -(1 - u ^ 2) * (c ^ 3 - (2 - (1 + v ^ 2) * W - u ^ 2) / (1 - u ^ 2) * c ^ 2
        + (1 - (1 + v ^ 2) * W + (v * W - u * K) ^ 2 - K ^ 2) / (1 - u ^ 2) * c - -(K ^ 2 / (1 - u ^ 2))) := by
  field_simp; ring

/-- the dilaton's integrand: (1-v²)(W + L) is linear in χ, with the printed Lagrangian L -/
theorem dilaton_integrand (v u W K g c : ℝ) (hv : 1 - v ^ 2 ≠ 0) :
    (1 - v ^ 2) * (W + -(1 / (1 - v ^ 2)) * (2 - (1 + v ^ 2) * W - 2 * g * K - 2 * (1 - g * K - u * (u - g * u * K + g * v * W)) * c)) =
      2 * (W - (1 - g * K)) + 2 * ((1 - u ^ 2) * (1 - g * K) - g * u * v * W) * c := by
  field_simp; ring

/-- 1105.3084 (exact1): with the moments 2K/√χ_p and 2√χ_p E (r = √χ_p, w = κ) the integral is the printed form,
√((1-v²)/(1-ε)) = √χ_p/κ -/
theorem dilaton_one_spin (r w W K E : ℝ) (hr : r ≠ 0) (hw : w ≠ 0) (_hW : w ^ 2 = W) :
    4 / (3 * w) * (2 * (W - 1) * (2 * K / r) + 2 * (2 * r * E)) = 16 / 3 * (r / w) * (E - (1 - W) / r ^ 2 * K) := by
  field_simp; ring
theorem dilaton_prefactor (v W : ℝ) (h1 : 1 - v ^ 2 * W ≠ 0) (h2 : 1 - v ^ 2 ≠ 0) (hW : W ≠ 0) :
    (1 - v ^ 2) / (1 - (1 - W) / (1 - v ^ 2 * W)) = (1 - v ^ 2 * W) / W := by
  have : 1 - (1 - W) / (1 - v ^ 2 * W) = W * (1 - v ^ 2) / (1 - v ^ 2 * W) := by
    rw [eq_div_iff h1, sub_mul, div_mul_cancel₀ _ h1]; ring
  rw [this, div_div_eq_mul_div, div_eq_div_iff (mul_ne_zero hW h2) hW]; ring

/-- 1106.5656 (exact1): the integral with the moments 2K/R and 2(χ_n K + R² E)/R, R = √(χ_p-χ_n), q = √((1-u²)W):
the coefficient of E is R², the paper prints R -/
theorem dilaton_deformed (v u W K g n R q EK EE : ℝ) (hR : R ≠ 0) (hq : q ≠ 0) :
    4 / (3 * q) * (2 * (W - (1 - g * K)) * (2 * EK / R)
        + 2 * ((1 - u ^ 2) * (1 - g * K) - g * u * v * W) * (2 * (n * EK + R ^ 2 * EE) / R)) =
      16 / 3 * (1 / (q * R)) * (((1 - u ^ 2) * (1 - g * K) - g * u * v * W) * R ^ 2 * EE
        + (W * (1 - g * u * v * n) - (1 - g * K) * (1 - (1 - u ^ 2) * n)) * EK) := by
  field_simp; ring
theorem dilaton_deformed_printed_false (B X R EE : ℝ) (hB : B ≠ 0) (hE : EE ≠ 0) (h0 : 0 < R) (h1 : R ≠ 1) :
    B * R * EE + X ≠ B * R ^ 2 * EE + X := by
  intro h
  have : B * EE * R * (R - 1) = 0 := by linear_combination -h
  simp [hB, hE, h0.ne', sub_ne_zero.mpr h1] at this

/-- 1107.2645, infinite size: v = sin p/Q, u = J/Q with Q² = J²+4s², s = sin(p/2), k = cos(p/2) gives χ_p = s² and
(Cinf) = (Cinff): u²/√(1-u²-v²) = J²/(2 s² Q) -/
theorem infinite_size (s k J Q : ℝ) (hQ : Q ≠ 0) (hs : s ≠ 0) (h : Q ^ 2 = J ^ 2 + 4 * s ^ 2) (hk : s ^ 2 + k ^ 2 = 1) :
    1 - (J / Q) ^ 2 - (2 * s * k / Q) ^ 2 = (2 * s ^ 2 / Q) ^ 2 ∧
      (1 - (2 * s * k / Q) ^ 2 - (J / Q) ^ 2) / (1 - (J / Q) ^ 2) = s ^ 2 ∧
      (J / Q) ^ 2 / (2 * s ^ 2 / Q) = J ^ 2 / (2 * s ^ 2 * Q) := by
  have e : 1 - (J / Q) ^ 2 - (2 * s * k / Q) ^ 2 = (2 * s ^ 2 / Q) ^ 2 := by
    field_simp; linear_combination h - 4 * s ^ 2 * hk
  refine ⟨e, ?_, by field_simp⟩
  have e2 : 1 - (J / Q) ^ 2 = 4 * s ^ 2 / Q ^ 2 := by field_simp; linear_combination h
  rw [show 1 - (2 * s * k / Q) ^ 2 - (J / Q) ^ 2 = (2 * s ^ 2 / Q) ^ 2 by linear_combination e, e2]
  field_simp; ring

/-- 1108.3812: ∫(A-2Bχ)^q for q = 1, 2, 3 by the moments I₀..I₃ is the printed bracket, up to the sign (-1)^q -/
theorem levels (A B I0 I1 I2 I3 c : ℝ) (hA : A ≠ 0) :
    A - 2 * B * c = -(2 * B * c - A) ∧ (A - 2 * B * c) ^ 2 = A ^ 2 - 4 * A * B * c + 4 * B ^ 2 * c ^ 2 ∧
      A ^ 3 * I0 - 6 * A ^ 2 * B * I1 + 12 * A * B ^ 2 * I2 - 8 * B ^ 3 * I3 =
        A ^ 3 * (I0 - 6 * B / A * I1 + 12 * B ^ 2 / A ^ 2 * I2 - 8 * B ^ 3 / A ^ 3 * I3) := by
  refine ⟨by ring, by ring, by field_simp⟩

end MagnonAlgebra
