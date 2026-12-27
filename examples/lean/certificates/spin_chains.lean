/-! Spin chains from membranes on AdS₄ × S⁷ and strings on AdS₅ × S⁵: exact algebra behind arXiv:0706.1443 and 0711.1524. r₁ .. r₄ are the radii of the
sphere, a₁, v₁, p₁, t₁ the derivatives by σ₁ of α, φ, ϕ, ϕ̃; the phases are α + φ, α - φ, α + ϕ, α - ϕ̃ plus the part linear in τ. -/
open Real
namespace SpinChains

/-- The limit of G₀₀, 0706.1443 Section 3: the terms κ² cancel on the sphere, and those linear in κ are κ(α̇ + (r₁² - r₂²)φ̇ + r₃²ϕ̇ - r₄²ϕ̃̇) -/
theorem metric_tt (r1 r2 r3 r4 k a v p t : ℝ) (h : r1 ^ 2 + r2 ^ 2 + r3 ^ 2 + r4 ^ 2 = 1) :
    r1 ^ 2 * (k / 2 + a + v) ^ 2 + r2 ^ 2 * (k / 2 + a - v) ^ 2 + r3 ^ 2 * (k / 2 + a + p) ^ 2 + r4 ^ 2 * (k / 2 + a - t) ^ 2 - (k / 2) ^ 2 =
      k * (a + (r1 ^ 2 - r2 ^ 2) * v + r3 ^ 2 * p - r4 ^ 2 * t) +
        (a ^ 2 + (r1 ^ 2 + r2 ^ 2) * v ^ 2 + r3 ^ 2 * p ^ 2 + r4 ^ 2 * t ^ 2 + 2 * a * ((r1 ^ 2 - r2 ^ 2) * v + r3 ^ 2 * p - r4 ^ 2 * t)) := by
  linear_combination (k / 2 + a) ^ 2 * h

/-- String, SU(3): with α' from G₀₁ = 0, the phases contribute 4r₁²r₂²/(r₁² + r₂²) φ'² + (r₁² + r₂²)r₃²((r₁² - r₂²)/(r₁² + r₂²) φ' - ϕ')² to G₁₁, (2.8) -/
theorem string_potential (r1 r2 r3 v p : ℝ) (h : r1 ^ 2 + r2 ^ 2 + r3 ^ 2 = 1) (h0 : r1 ^ 2 + r2 ^ 2 ≠ 0) (a : ℝ)
    (ha : a = -((r1 ^ 2 - r2 ^ 2) * v + r3 ^ 2 * p)) :
    r1 ^ 2 * (a + v) ^ 2 + r2 ^ 2 * (a - v) ^ 2 + r3 ^ 2 * (a + p) ^ 2 =
      4 * r1 ^ 2 * r2 ^ 2 / (r1 ^ 2 + r2 ^ 2) * v ^ 2 + (r1 ^ 2 + r2 ^ 2) * r3 ^ 2 * ((r1 ^ 2 - r2 ^ 2) / (r1 ^ 2 + r2 ^ 2) * v - p) ^ 2 := by
  have h3 : r3 ^ 2 = 1 - (r1 ^ 2 + r2 ^ 2) := by linarith
  subst ha
  have e : r1 ^ 2 * (-((r1 ^ 2 - r2 ^ 2) * v + r3 ^ 2 * p) + v) ^ 2 + r2 ^ 2 * (-((r1 ^ 2 - r2 ^ 2) * v + r3 ^ 2 * p) - v) ^ 2 +
      r3 ^ 2 * (-((r1 ^ 2 - r2 ^ 2) * v + r3 ^ 2 * p) + p) ^ 2 =
      (r1 ^ 2 + r2 ^ 2) * v ^ 2 + r3 ^ 2 * p ^ 2 - ((r1 ^ 2 - r2 ^ 2) * v + r3 ^ 2 * p) ^ 2 := by
    linear_combination ((r1 ^ 2 - r2 ^ 2) * v + r3 ^ 2 * p) ^ 2 * h
  rw [e, h3]; field_simp; ring

/-- Membrane, (3.14): with r₃, r₄ = a sin, a cos of bσ₂ + c, constant ϕ and ϕ̃, and α' = -(r₁² - r₂²)φ', G₁₂ = 0 and G₁₁G₂₂ is a²b² times
r₁'² + r₂'² + ((r₁² + r₂²) - (r₁² - r₂²)²)φ'² -/
theorem membrane_determinant (r1 r2 d1 d2 v a b u : ℝ) (h : r1 ^ 2 + r2 ^ 2 = 1 - a ^ 2) (w : ℝ) (hw : w = -((r1 ^ 2 - r2 ^ 2) * v)) :
    (d1 ^ 2 + d2 ^ 2 + r1 ^ 2 * (w + v) ^ 2 + r2 ^ 2 * (w - v) ^ 2 + (a * sin u) ^ 2 * w ^ 2 + (a * cos u) ^ 2 * w ^ 2) *
        ((a * b * cos u) ^ 2 + (-(a * b * sin u)) ^ 2) =
      a ^ 2 * b ^ 2 * (d1 ^ 2 + d2 ^ 2 + ((r1 ^ 2 + r2 ^ 2) - (r1 ^ 2 - r2 ^ 2) ^ 2) * v ^ 2) := by
  have s := sin_sq_add_cos_sq u
  have e1 : (a * b * cos u) ^ 2 + (-(a * b * sin u)) ^ 2 = a ^ 2 * b ^ 2 := by linear_combination a ^ 2 * b ^ 2 * s
  have e2 : (a * sin u) ^ 2 * w ^ 2 + (a * cos u) ^ 2 * w ^ 2 = a ^ 2 * w ^ 2 := by linear_combination a ^ 2 * w ^ 2 * s
  rw [e1, add_assoc (d1 ^ 2 + d2 ^ 2 + r1 ^ 2 * (w + v) ^ 2 + r2 ^ 2 * (w - v) ^ 2), e2]; subst hw
  linear_combination a ^ 2 * b ^ 2 * ((r1 ^ 2 - r2 ^ 2) * v) ^ 2 * h

/-- The circle r₁ = √(1 - a²) cos ψ, r₂ = √(1 - a²) sin ψ, q² = 1 - a²: the exact coefficient of φ'² in (3.14) and in the Neumann-Rosochatius limit
(4.5). The first is q²(sin² 2ψ + a² cos² 2ψ), so that sin² 2ψ appears only for a → 0; the second is q² sin² 2ψ for every a -/
theorem circle_coefficients (a q p : ℝ) (h : q ^ 2 = 1 - a ^ 2) (h0 : 1 - a ^ 2 ≠ 0) :
    ((q * cos p) ^ 2 + (q * sin p) ^ 2) - ((q * cos p) ^ 2 - (q * sin p) ^ 2) ^ 2 = q ^ 2 * (sin (2 * p) ^ 2 + a ^ 2 * cos (2 * p) ^ 2) ∧
    (1 - a ^ 2) * (1 - (((q * cos p) ^ 2 - (q * sin p) ^ 2) / (1 - a ^ 2)) ^ 2) = q ^ 2 * sin (2 * p) ^ 2 := by
  have c : (q * cos p) ^ 2 - (q * sin p) ^ 2 = q ^ 2 * cos (2 * p) := by rw [cos_two_mul']; ring
  have s := sin_sq_add_cos_sq p
  have s2 := sin_sq_add_cos_sq (2 * p)
  have o : (q * cos p) ^ 2 + (q * sin p) ^ 2 = q ^ 2 := by linear_combination q ^ 2 * s
  constructor
  · rw [c, o]; linear_combination -(q ^ 2) * s2 - q ^ 2 * cos (2 * p) ^ 2 * h
  · rw [c, h]; field_simp; linear_combination -s2

/-- λ̃ = 4πJ·2πV/κ with J = 16π²(l R)²κ(1 - a²)/λ⁰ and V = λ⁰(abT₂)²(4 l R)⁴(1 - a²); L = l_pR -/
theorem lambda_tilde (L lam k a b T : ℝ) (hl : lam ≠ 0) (hk : k ≠ 0) :
    4 * π * (16 * π ^ 2 * L ^ 2 * k * (1 - a ^ 2) / lam) * (2 * π * (lam * (a * b * T) ^ 2 * (4 * L) ^ 4 * (1 - a ^ 2)) / k) =
      2 ^ 15 * (π ^ 2 * (1 - a ^ 2) * a * b * T) ^ 2 * L ^ 6 := by field_simp; ring

/-- 0711.1524, the energy-charge relation: J_a = ∫(βC_a + A²ω_ar_a²)·4e/(A² - β²) with E/κ = e over the same range -/
theorem energy_charge (A b e C1 C2 w1 w2 x y q : ℝ) (h1 : w1 ≠ 0) (h2 : w2 ≠ 0) (h : x + y = 1 - q ^ 2) :
    4 * e / (A ^ 2 - b ^ 2) * (b * C1 + A ^ 2 * w1 * x) / w1 + 4 * e / (A ^ 2 - b ^ 2) * (b * C2 + A ^ 2 * w2 * y) / w2 =
      4 / (A ^ 2 - b ^ 2) * (A ^ 2 * (1 - q ^ 2) + b * (C1 / w1 + C2 / w2)) * e := by
  rw [← h]; by_cases hd : A ^ 2 - b ^ 2 = 0
  · simp [hd]
  · field_simp; ring

end SpinChains
