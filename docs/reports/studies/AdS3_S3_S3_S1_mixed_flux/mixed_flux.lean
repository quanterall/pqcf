/-! Strings in AdS₃ x S³ x S³ x S¹ with mixed flux: exact algebra behind the comparison of arXiv:1611.00041 with 1506.00218, 2209.07379,
1901.00530, 1311.1794, 1405.6087, 1502.05203 and 1404.7644. q the NS-NS parameter, k = 1/R² (cos²ϕ or sin²ϕ), χ = cos²θ. -/
open Real
namespace MixedFlux

/-- 1506.00218, (2.5), with k = cos²ϕ in the denominator: with x = ρ², B = q√k x/(1+kx/4)² gives H = 2q√k times the volume form,
whose density is (1-kx/4)/(1+kx/4)³ -/
theorem field_plane (q c x : ℝ) (h : 1 + c ^ 2 * x / 4 ≠ 0) :
    HasDerivAt (fun y => q * c * y / (1 + c ^ 2 * y / 4) ^ 2) (q * c * ((1 - c ^ 2 * x / 4) / (1 + c ^ 2 * x / 4) ^ 3)) x := by
  have a := (hasDerivAt_id' x).const_mul (q * c)
  have b := ((((hasDerivAt_id' x).const_mul (c ^ 2)).div_const 4).const_add 1).pow 2
  refine (a.div b (pow_ne_zero 2 h)).congr_deriv ?_
  simp only [Nat.cast_ofNat, pow_one, Nat.add_one_sub_one, Pi.pow_apply]
  field_simp; ring

/-- 1506.00218, (2.5) as printed, with cos ϕ in the denominator: the flux is not a constant times the volume form. At cos ϕ = 4/5, q = 1
its density over the volume density is 4/5 at x = 0 and not at x = 1 -/
theorem field_plane_printed :
    ((4 / 5 : ℝ) * ((1 - (4 / 5) * 1 / 4) / (1 + (4 / 5) * 1 / 4) ^ 3)) / ((1 - (4 / 5) ^ 2 * 1 / 4) / (1 + (4 / 5) ^ 2 * 1 / 4) ^ 3) ≠ 4 / 5 := by
  norm_num

/-- the radii: the fluxes 2q, 2q cos ϕ, 2q sin ϕ satisfy the dilaton equation -h₀² + h₊² + h₋² = 0 -/
theorem dilaton (q p : ℝ) : -(2 * q) ^ 2 + (2 * q * cos p) ^ 2 + (2 * q * sin p) ^ 2 = 0 := by
  linear_combination (4 * q ^ 2) * sin_sq_add_cos_sq p

/-- 2209.07379, (2.11): B = b R² sinh²ρ gives the flux 2bR² sinh ρ cosh ρ, the volume form needs b R³ sinh ρ cosh ρ: equal only for R = 2 -/
theorem field_radius (b R s : ℝ) (hb : b ≠ 0) (hR : R ≠ 0) (hs : s ≠ 0) : 2 * b * R ^ 2 * s = b * R ^ 3 * s ↔ R = 2 := by
  constructor
  · intro h
    have : b * R ^ 2 * s * (R - 2) = 0 := by linear_combination -h
    rcases mul_eq_zero.mp this with h0 | h0
    · exact absurd h0 (mul_ne_zero (mul_ne_zero hb (pow_ne_zero 2 hR)) hs)
    · linarith
  · rintro rfl; ring

/-- small oscillations around the point-like string on a sphere with 1/R² = k, φ₁ = k t: e^{i(wt - px)} solves the equation of θ when
w² = p² - 2kqp + k², the dispersion relation (3.3) of 1506.00218 with the mass k -/
theorem plane_wave (k q p w : ℝ) : (k ^ 2 - 0 ^ 2 - w ^ 2 + (-p) ^ 2 + 2 * q * (k * (-p) - w * 0) = 0) ↔ w ^ 2 = p ^ 2 - 2 * k * q * p + k ^ 2 := by
  constructor <;> intro h <;> linarith

/-- 1901.00530: A = cos²ϕ, B = sin²ϕ satisfies the Virasoro constraint (2.32) -/
theorem susy_vacuum (p : ℝ) (hc : cos p ≠ 0) (hs : sin p ≠ 0) : (cos p ^ 2) ^ 2 / cos p ^ 2 + (sin p ^ 2) ^ 2 / sin p ^ 2 = 1 := by
  field_simp; linarith [sin_sq_add_cos_sq p]

/-- A magnon Z(A t, A x) on S³₊ with energy E₊ = A E and charge J₊, and φ₁ = B t on the other sphere: E - J₁ with J₁ = A J₊/c + B (B E/s)
is A/c times the magnon's E₊ - J₊. It holds at finite size -/
theorem two_spheres (A B c s E J : ℝ) (h : A ^ 2 / c + B ^ 2 / s = 1) : E - (A * (J / c) + B * (B * E / s)) = A / c * (A * E - J) := by
  have : E = (A ^ 2 / c + B ^ 2 / s) * E := by rw [h, one_mul]
  calc E - (A * (J / c) + B * (B * E / s)) = (A ^ 2 / c + B ^ 2 / s) * E - (A * (J / c) + B * (B * E / s)) := by rw [← this]
    _ = A / c * (A * E - J) := by ring

/-- 1311.1794 (3.36), (3.38) with (3.39): the dispersion relation. b = cot(p/2), so sin²(p/2) = 1/(1+b²); C, S = cos ρ, sin ρ -/
theorem dispersion (q b C S : ℝ) (hC : C ≠ 0) (h : S ^ 2 + C ^ 2 = 1) :
    (2 * (S / C - q * b) / (1 + b ^ 2)) ^ 2 + 4 * (1 - q ^ 2) * (1 / (1 + b ^ 2)) = 4 * (1 - q ^ 2 + (b * C - q * S) ^ 2) / ((1 + b ^ 2) * C) ^ 2 := by
  have hb : (1 + b ^ 2) ≠ 0 := by positivity
  field_simp
  linear_combination (4 * (1 - q ^ 2)) * h

/-- 1405.6087, (8.12)-(8.14): the denominators (M - 2χh sin p)² + 16h² sin⁴(p/2) and the one from the condition on the cut agree.
S, C = sin(p/2), cos(p/2) -/
theorem cut_denominator (M x h S C : ℝ) (e : S ^ 2 + C ^ 2 = 1) :
    (M * C - 4 * x * h * S) ^ 2 + S ^ 2 * (M ^ 2 + 16 * (1 - x ^ 2) * h ^ 2 * S ^ 2) = 16 * h ^ 2 * S ^ 4 + (M - 2 * x * h * (2 * S * C)) ^ 2 := by
  have e2 : C ^ 2 = 1 - S ^ 2 := by linarith
  linear_combination (M ^ 2 - 16 * x ^ 2 * h ^ 2 * S ^ 2) * e2

/-- 1405.6087: the energy (8.14) follows from δ² = 64 sin²(p/2) e^{-X} and the shift κ²h² sin²(p/2) δ²/E. With the printed (8.12), where
δ = 8 sin(p/2) e^{-X}, the exponential in (8.14) would be e^{-2X} -/
theorem delta_exponent (k h S E X : ℝ) :
    k ^ 2 * h ^ 2 * S ^ 2 / E * (8 * S * exp (-X / 2)) ^ 2 = 64 * k ^ 2 * h ^ 2 * S ^ 4 / E * exp (-X) ∧
      k ^ 2 * h ^ 2 * S ^ 2 / E * (8 * S * exp (-X)) ^ 2 = 64 * k ^ 2 * h ^ 2 * S ^ 4 / E * exp (-(2 * X)) := by
  have a : exp (-X / 2) ^ 2 = exp (-X) := by rw [← exp_nat_mul]; congr 1; push_cast; ring
  have b : exp (-X) ^ 2 = exp (-(2 * X)) := by rw [← exp_nat_mul]; congr 1; push_cast; ring
  constructor
  · rw [mul_pow, a]; ring
  · rw [mul_pow, b]; ring

/-- 1502.05203 (3.3), (3.4) and 1404.7644 (4.3) are one cubic: ζ = a² + r(b² - a²), r = r₁², χ = 1 - r, with a, b = ω₁, ω₂ and the
Uhlenbeck constant I written by the energy w² of the first Virasoro constraint -/
theorem one_cubic (a b v z q r w : ℝ) (hr : r ≠ 0) (h1 : 1 - r ≠ 0) (I : ℝ)
    (hI : (a ^ 2 * I + b ^ 2 * (1 - I) + v ^ 2 + z ^ 2) / 2 + q ^ 2 * (a ^ 2 - b ^ 2) / 2 - q * a * z = w ^ 2 / 2) :
    -4 * ((1 - q ^ 2) * (r * (b ^ 2 - a ^ 2)) ^ 2 * ((r - 1) * (b ^ 2 - a ^ 2)) + r * (b ^ 2 - a ^ 2) * ((r - 1) * (b ^ 2 - a ^ 2)) * (a ^ 2 - b ^ 2) * I
        + (r * (b ^ 2 - a ^ 2)) ^ 2 * z ^ 2 + ((r - 1) * (b ^ 2 - a ^ 2)) ^ 2 * (v + q * b) ^ 2) =
      (b ^ 2 - a ^ 2) ^ 2 * (4 * r * (1 - r) * (w ^ 2 - (v + q * b * (1 - r)) ^ 2 / r - (z - q * a * (1 - r)) ^ 2 / (1 - r) - a ^ 2 * r - b ^ 2 * (1 - r))) := by
  have hI2 : (a ^ 2 - b ^ 2) * I = w ^ 2 - b ^ 2 - v ^ 2 - z ^ 2 - q ^ 2 * (a ^ 2 - b ^ 2) + 2 * q * a * z := by linear_combination 2 * hI
  have e : 4 * r * (1 - r) * (w ^ 2 - (v + q * b * (1 - r)) ^ 2 / r - (z - q * a * (1 - r)) ^ 2 / (1 - r) - a ^ 2 * r - b ^ 2 * (1 - r)) =
      4 * r * (1 - r) * (w ^ 2 - a ^ 2 * r - b ^ 2 * (1 - r)) - 4 * (1 - r) * (v + q * b * (1 - r)) ^ 2 - 4 * r * (z - q * a * (1 - r)) ^ 2 := by
    field_simp; ring
  rw [e]
  linear_combination (-4 * r * (r - 1) * (b ^ 2 - a ^ 2) ^ 2) * hI2

/-- 2209.07379, (3.6): the flux term in the equation of z₁. For AdS₃ with B = b z₁² the force on ρ has the sign opposite to the sphere's:
the Lagrangian -(K/2)(ρ'² + z₁²g²) + b z₁² F gives K z₁'' = K g² z₁ - 2 b F z₁ + .., where (3.6) has + -/
theorem flux_force (K g b F z : ℝ) : HasDerivAt (fun y => -(K / 2) * (y ^ 2 * g ^ 2) + b * y ^ 2 * F) (-(K * g ^ 2 * z - 2 * b * F * z)) z := by
  have h := ((hasDerivAt_pow 2 z).mul_const (g ^ 2)).const_mul (-(K / 2))
  have k := ((hasDerivAt_pow 2 z).const_mul b).mul_const F
  refine (h.add k).congr_deriv ?_
  simp only [Nat.cast_ofNat, pow_one, Nat.add_one_sub_one]; ring

/-- 2209.07379, (4.24): y = 1/(1 - 2r₂²) with 0 ≤ r₂² ≤ 1 has y² ≥ 1, so no point of the sphere lies between the roots
0 ≤ y₂ ≤ y₃ ≤ 1 of the paper, except y = 1 -/
theorem range_of_y (r : ℝ) (h0 : 0 ≤ r) (h1 : r ≤ 1) (h : 1 - 2 * r ≠ 0) : 1 ≤ (1 / (1 - 2 * r)) ^ 2 := by
  rw [div_pow, one_pow, le_div_iff₀ (by positivity)]
  nlinarith

/-- 2209.07379, (4.22): the first integral of the spiky string. With f' = (v/r² + aω)/(1-a²), the constraints (4.16), (4.17) give the
terms v₁², v₂² (and v²) with a minus sign, D = 1 - a², e = αω₀², x = r₂², T = r₁'² + r₂'², g = α/(1-α) -/
theorem spiky_integral (a o2 o3 v1 v2 n v g e x T : ℝ) (hx : x ≠ 0) (h1 : 1 - x ≠ 0) (hD : 1 - a ^ 2 ≠ 0)
    (c1 : (1 - a ^ 2) * (T + (1 - x) * ((v1 / (1 - x) + a * o2) / (1 - a ^ 2)) ^ 2 + x * ((v2 / x + a * o3) / (1 - a ^ 2)) ^ 2 + g * ((v + a * n) / (1 - a ^ 2)) ^ 2)
        + o2 ^ 2 * (1 - x) + o3 ^ 2 * x + n ^ 2 * g = e)
    (c2 : o2 * v1 + o3 * v2 + n * v * g = -a * e) :
    (1 - a ^ 2) ^ 2 * T = (1 + a ^ 2) * e - o2 ^ 2 * (1 - x) - o3 ^ 2 * x - g * (n ^ 2 + v ^ 2) - v1 ^ 2 / (1 - x) - v2 ^ 2 / x := by
  have k : (1 - a ^ 2) * e = (1 - a ^ 2) ^ 2 * T + (v1 ^ 2 / (1 - x) + v2 ^ 2 / x + g * v ^ 2) + 2 * a * (o2 * v1 + o3 * v2 + n * v * g)
      + (o2 ^ 2 * (1 - x) + o3 ^ 2 * x + n ^ 2 * g) := by
    rw [← c1]; field_simp; ring
  rw [c2] at k; linear_combination -k

/-- circular strings: 1311.1794 (2.47), (2.49) and 1405.6087 (7.6)-(7.8) agree. O² = w² + q²m², frequencies O ± qm, r₁² = (O - qm)/2O -/
theorem circular (q m O : ℝ) (hO : O ≠ 0) :
    (O - q * m) / (2 * O) * ((O + q * m) ^ 2 + m ^ 2) + (O + q * m) / (2 * O) * ((O - q * m) ^ 2 + m ^ 2) = m ^ 2 * (1 - q ^ 2) + O ^ 2 ∧
      (O + q * m) ^ 2 - m ^ 2 - (O - q * m) ^ 2 + m ^ 2 + 2 * q * ((O + q * m) * (-m) - (O - q * m) * m) = 0 := by
  constructor
  · field_simp; ring
  · ring

end MixedFlux
