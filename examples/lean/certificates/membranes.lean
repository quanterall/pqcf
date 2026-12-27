/-! Membranes with magnon-like charges and their reduction to the Neumann-Rosochatius system: exact algebra behind arXiv:hep-th/0607116,
hep-th/0612175, 0704.3082, 0708.0325. -/
open Real
namespace Membranes

/-- The energy-charge relation at M = 1: E - J₂/c₃ = A l₃, J₁/c₂ = A l₂ with l₂ = Λ₀²c₂, l₃ = Λ₀³c₃ and A = B/√(l₃² - l₂²); B is 4πT₂c³c₁c₄Λ₁ for
f = 1, 2πT₂c³c₁c₄Λ₁ for f = sin², 4Tc²c₁ for the string -/
theorem dispersion (B l2 l3 : ℝ) (hB : 0 ≤ B) (h3 : 0 ≤ l3) (h : l2 ^ 2 < l3 ^ 2) :
    B / √(l3 ^ 2 - l2 ^ 2) * l3 = √((B / √(l3 ^ 2 - l2 ^ 2) * l2) ^ 2 + B ^ 2) := by
  have hd : 0 < l3 ^ 2 - l2 ^ 2 := by linarith
  have hs : √(l3 ^ 2 - l2 ^ 2) ^ 2 = l3 ^ 2 - l2 ^ 2 := sq_sqrt hd.le
  have hp : 0 < √(l3 ^ 2 - l2 ^ 2) := sqrt_pos.mpr hd
  have e : (B / √(l3 ^ 2 - l2 ^ 2) * l2) ^ 2 + B ^ 2 = (B / √(l3 ^ 2 - l2 ^ 2) * l3) ^ 2 := by
    rw [mul_pow, mul_pow, div_pow, hs]; field_simp; ring
  rw [e, sqrt_sq (by positivity)]

/-- hep-th/0607116, appendix A.2: with a constant multiplier Λ, (A.24) and (A.25) satisfy r₁r₁' = r₂r₂', as r₁² - r₂² = 1 demands, only if a² = b²;
y = r₂², L = 4λ⁰Λ, A = a², B = b² -/
theorem constant_multiplier (A B L C1 C2 : ℝ)
    (h : ∀ y : ℝ, 0 < y → (1 + y) * (-(A + L) * ((1 + y) * ((1 + y) - 2) + C1)) = y * (-(2 * B - A + L) * y ^ 2 + 2 * A * y + C2)) :
    A = B ∧ L = -3 * A := by
  have h1 := h 1 (by norm_num); have h2 := h 2 (by norm_num); have h3 := h 3 (by norm_num); have h4 := h 4 (by norm_num)
  constructor <;> ring_nf at h1 h2 h3 h4 <;> linarith

/-- The relation of the constants after (A.25): with the constraint (A.23) for all y, 8c²C_α² + (a² + 4λ⁰Λ)C_r1 + C_r2 = a² + 4λ⁰Λ -/
theorem constants (A B L C1 C2 c Ca y : ℝ) (hc : c ≠ 0) (hy : y ≠ 0)
    (h : (-(A + L) * (y ^ 2 - 1 + C1)) / (8 * c ^ 2 * y ^ 2) - (-(2 * B - A + L) * y ^ 2 + 2 * A * y + C2) / (8 * c ^ 2 * y ^ 2) =
      Ca ^ 2 / y ^ 2 - (A * (1 + y) / y - B) / (4 * c ^ 2)) :
    8 * c ^ 2 * Ca ^ 2 + (A + L) * C1 + C2 = A + L := by
  field_simp at h; linarith

/-- (A.11), large charges: with m the mean of cosh²ρ, S₁² + S₂² and E² are (m - 1)²b²/2 and m²a² in the same units, and b² - a² = a²/(2m - 1). The
difference is not that of the leading terms, m²(b² - a²), but -3 times it for large m -/
theorem next_order (A m : ℝ) (h : 2 * m - 1 ≠ 0) :
    (m - 1) ^ 2 * (A + A / (2 * m - 1)) - m ^ 2 * A = -(A * m * (3 * m - 2) / (2 * m - 1)) := by
  obtain ⟨d, rfl⟩ : ∃ d, m = (d + 1) / 2 := ⟨2 * m - 1, by ring⟩
  have e : 2 * ((d + 1) / 2) - 1 = d := by ring
  rw [e] at h ⊢; field_simp; ring

/-- The corrected (A.11): E² - 2(S₁² + S₂²) = 3E²c²/a² with E² = 4π⁴l²a⁶/(λ²c⁴), c² = 8(λT₂)²l⁴ s Λ₁², s = 1 + S₁²/S₂², l = l_pR -/
theorem energy_charge (E2 D A C l lam T w s : ℝ) (hA : A ≠ 0) (hC : C ≠ 0) (hl : lam ≠ 0) (hE : E2 = 4 * π ^ 4 * l ^ 2 * A ^ 3 / (lam ^ 2 * C ^ 2))
    (hD : D = 3 * E2 * C / A) (hc : C = 8 * (lam * T) ^ 2 * l ^ 4 * s * w ^ 2) : D ^ 3 = 864 * l ^ 6 * (π ^ 2 * T * w) ^ 2 * s * E2 ^ 2 := by
  have k : D ^ 3 = 27 * E2 ^ 2 * (E2 * C ^ 3 / A ^ 3) := by rw [hD]; field_simp; ring
  have k2 : E2 * C ^ 3 / A ^ 3 = 4 * π ^ 4 * l ^ 2 * C / lam ^ 2 := by rw [hE]; field_simp
  rw [k, k2, hc]; field_simp; ring

/-- The sum of the constraints G₀₀ + (2λ⁰T₂)²det G_ij = 0 and G₀₁ = 0 of the membrane (5) of 0704.3082 is H = (A² + β²)/(A² - β²)·k. T = Σr'², P = Σr²μ'²,
Q = Σωr²μ', W = Σω²r², k = (κ/2)² - (aω)²; D = A² - β², and Σ C²/r² = D²P - 2DβQ + β²W -/
theorem hamiltonian (A b T P Q W k : ℝ) (hD : A - b ^ 2 ≠ 0) (h0 : (A + b ^ 2) * (T + P) + 2 * b * Q + W - k = 0) (h1 : b * (T + P) + Q = 0) :
    (A - b ^ 2) * T + ((A - b ^ 2) ^ 2 * P - 2 * (A - b ^ 2) * b * Q + b ^ 2 * W) / (A - b ^ 2) + A * W / (A - b ^ 2) = (A + b ^ 2) / (A - b ^ 2) * k := by
  field_simp; linear_combination (A + b ^ 2) * h0 - 4 * A * b * h1

/-- The second constraint: Σω_aC_a + βk = 0 -/
theorem second_constraint (A b T P Q W k : ℝ) (h0 : (A + b ^ 2) * (T + P) + 2 * b * Q + W - k = 0) (h1 : b * (T + P) + Q = 0) :
    ((A - b ^ 2) * Q - b * W) + b * k = 0 := by linear_combination (A + b ^ 2) * h1 - b * h0

/-- 0708.0325, single spike with the turning point ū = C₁²/Δω²: u'² from the constraints with κ = C₁, β = -ω₁/C₁ is 4Δω²(1-u)²(u-ū)/(1-β²)²; z = C₁², p = ω₁², q = ω₂² -/
theorem spike_turning_point (u z p q : ℝ) (hu : u ≠ 0) (hz : z ≠ 0) (hq : p - q ≠ 0) (hb : 1 - p / z ≠ 0) :
    4 * u * (1 - u) * (((1 + p / z) * z / (1 - p / z) - z / ((1 - p / z) * u) - (p * u + q * (1 - u)) / (1 - p / z)) / (1 - p / z)) =
      4 * (p - q) * (1 - u) ^ 2 * (u - z / (p - q)) / (1 - p / z) ^ 2 := by
  have h : z - p ≠ 0 := by intro h; apply hb; field_simp; linarith
  field_simp; ring

/-- 0708.0325: J₁ = 2T sin θ̄/cos γ and J₂ = -2T tan γ sin θ̄ satisfy (2.25) -/
theorem spike_charges (T g t : ℝ) (h : cos g ≠ 0) :
    (2 * T * (1 / cos g) * sin t) ^ 2 = (-2 * T * (sin g / cos g) * sin t) ^ 2 + 4 * T ^ 2 * sin t ^ 2 := by
  field_simp; linear_combination (-4 * T ^ 2 * sin t ^ 2) * sin_sq_add_cos_sq g

end Membranes
