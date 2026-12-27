/-!
# The open string on a D-brane in external fields

The central steps of hep-th/0111103 and hep-th/0312093 by P. Bozhilov; `lambda_speeds` and `effective_field` are only in the second paper.
In the names, `a`, `b`, `c` are the components 00, 01, 11 of the inverse worldsheet metric, `p₀`, `p₁` the momenta and `x₀`, `x₁` the derivatives by sigma.
-/

namespace OpenString

/-- The variables `u` and `v` are null directions of the worldsheet metric, for both signs of the root `e`. -/
theorem null_direction (a b c e : ℝ) (ha : a ≠ 0) (hc : c ≠ 0) (he : e ^ 2 = b ^ 2 - a * c) :
    a * (-(b + e) / a) ^ 2 + 2 * b * (-(b + e) / a) + c = 0 ∧ a + 2 * b * ((-b + e) / c) + c * ((-b + e) / c) ^ 2 = 0 := by
  constructor
  · field_simp
    linear_combination he
  · field_simp
    linear_combination he

/-- The second example: `f^2` and `h^2` solve the constraint and the equation of motion of `r`. -/
theorem second_example (g₀ g₁ g d₀ d₁ d D : ℝ) (hD : D = g₁ * d₀ - g₀ * d₁) (h : D ≠ 0) :
    g₀ * ((g * d₁ - g₁ * d) / D) + g₁ * ((g₀ * d - g * d₀) / D) + g = 0 ∧ d₀ * ((g * d₁ - g₁ * d) / D) + d₁ * ((g₀ * d - g * d₀) / D) + d = 0 := by
  constructor
  · field_simp
    linear_combination g * hD
  · field_simp
    linear_combination d * hD

/-- The first solution of the second example gives opposite signs for the two chiral derivatives. -/
theorem chiral_signs (f r₀ r₁ x₀ x₁ : ℝ) (h₀ : x₀ = f * r₁) (h₁ : x₁ = f * r₀) :
    x₀ + x₁ = f * (r₀ + r₁) ∧ x₀ - x₁ = -(f * (r₀ - r₁)) := by
  subst h₀ h₁
  constructor <;> ring

/-- `d₀X = f(r) d₁r`, `d₁X = f(r) d₀r` can be integrated for a non-chiral solution `r` of the wave equation only if `f' = 0`. -/
theorem constant_slope (f f' r₀ r₁ r₀₀ r₁₁ : ℝ) (wave : r₀₀ = r₁₁) (nonchiral : (r₀ + r₁) * (r₀ - r₁) ≠ 0)
    (h : f' * r₁ * r₁ + f * r₁₁ = f' * r₀ * r₀ + f * r₀₀) : f' = 0 := by
  subst wave
  have h2 : f' * ((r₀ + r₁) * (r₀ - r₁)) = 0 := by linear_combination -h
  exact (mul_eq_zero.mp h2).resolve_right nonchiral

/-- A chiral open string on a D1-brane is constant at its ends, if the determinant of `g + B'` is not zero. -/
theorem chiral_open_string (g₀ g₀₁ g₁ β x y : ℝ) (hd : g₀ * g₁ - g₀₁ ^ 2 + β ^ 2 ≠ 0)
    (h₀ : g₀ * x + (g₀₁ + β) * y = 0) (h₁ : (g₀₁ - β) * x + g₁ * y = 0) : x = 0 ∧ y = 0 := by
  have hx : x * (g₀ * g₁ - g₀₁ ^ 2 + β ^ 2) = 0 := by linear_combination g₁ * h₀ - (g₀₁ + β) * h₁
  have hy : y * (g₀ * g₁ - g₀₁ ^ 2 + β ^ 2) = 0 := by linear_combination g₀ * h₁ - (g₀₁ - β) * h₀
  exact ⟨(mul_eq_zero.mp hx).resolve_right hd, (mul_eq_zero.mp hy).resolve_right hd⟩

/-- The new constraint is the condition for non-chiral solutions: `I_L = (2 Gamma + H)(p + T x, p - T x) / 2`, for two coordinates. -/
theorem extra_constraint (G₀ G₀₁ G₁ H T p₀ p₁ x₀ x₁ : ℝ) :
    (G₀ * p₀ ^ 2 + 2 * G₀₁ * p₀ * p₁ + G₁ * p₁ ^ 2) - T * H * (p₀ * x₁ - p₁ * x₀) - T ^ 2 * (G₀ * x₀ ^ 2 + 2 * G₀₁ * x₀ * x₁ + G₁ * x₁ ^ 2)
      = (2 * (G₀ * (p₀ + T * x₀) * (p₀ - T * x₀) + G₀₁ * ((p₀ + T * x₀) * (p₁ - T * x₁) + (p₁ + T * x₁) * (p₀ - T * x₀)) + G₁ * (p₁ + T * x₁) * (p₁ - T * x₁))
        + H * ((p₀ + T * x₀) * (p₁ - T * x₁) - (p₁ + T * x₁) * (p₀ - T * x₀))) / 2 := by
  ring

/-- The bracket of `I_0` with itself: `M . N = (2T)^2 I_1`. The 2-form `β` cancels. -/
theorem bracket_zero (T β p₀ p₁ x₀ x₁ : ℝ) :
    2 * (p₀ - T * β * x₁) * (2 * T * β * (p₁ + T * β * x₀) + 2 * T ^ 2 * x₀) + 2 * (p₁ + T * β * x₀) * (-(2 * T * β * (p₀ - T * β * x₁)) + 2 * T ^ 2 * x₁)
      = (2 * T) ^ 2 * (p₀ * x₀ + p₁ * x₁) := by
  ring

/-- The two slopes in the parametrisation by `lambda^0` and `lambda^1`, with `s = 2 lambda^0 T`. -/
theorem lambda_speeds (l s : ℝ) (h₁ : l + s ≠ 0) (h₂ : l - s ≠ 0) :
    (-l + s) / (s ^ 2 - l ^ 2) = 1 / (l + s) ∧ (-l - s) / (s ^ 2 - l ^ 2) = 1 / (l - s) := by
  have h : s ^ 2 - l ^ 2 ≠ 0 := by
    have e : s ^ 2 - l ^ 2 = -((l + s) * (l - s)) := by ring
    rw [e]
    exact neg_ne_zero.mpr (mul_ne_zero h₁ h₂)
  constructor
  · rw [div_eq_div_iff h h₁]
    ring
  · rw [div_eq_div_iff h h₂]
    ring

/-- The effective field `C = A - B'` solves `(1 + G) C = H` for `g = 1`. It is antisymmetric, with the component `k`, only if `H = 0` or the symmetric matrix `G` is a multiple of the identity. -/
theorem effective_field (a b c h k : ℝ) (h₀₀ : -(b * k) = 0) (h₀₁ : (1 + a) * k = h) (h₁₀ : -((1 + c) * k) = -h) : h = 0 ∨ (b = 0 ∧ a = c) := by
  by_cases hk : k = 0
  · left
    rw [← h₀₁, hk, mul_zero]
  · right
    constructor
    · have := neg_eq_zero.mp h₀₀
      exact (mul_eq_zero.mp this).resolve_right hk
    · have h2 : (a - c) * k = 0 := by linear_combination h₀₁ + h₁₀
      have := (mul_eq_zero.mp h2).resolve_right hk
      linarith

end OpenString
