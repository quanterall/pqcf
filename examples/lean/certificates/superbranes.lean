/-!
# Tensionless superbranes and the null string critical dimension

The central steps of hep-th/9711136, hep-th/9806134, hep-th/9901153 and hep-th/9901160 by P. Bozhilov.
`D` is the dimension of the target space, `β` the constant in `D₀`, `n` the number of a Fourier mode.
-/

namespace TensionlessBranes

/-- The matter part of the central term, a finite sum of products of two-point functions: `D (n³ - n) / 6`. -/
theorem matter_sum (D : ℚ) (n : ℕ) : D * ∑ k ∈ Finset.range (n + 1), (k : ℚ) * (n - k) = D * ((n : ℚ) ^ 3 - n) / 6 := by
  have h1 : ∀ m : ℕ, ∑ k ∈ Finset.range (m + 1), (k : ℚ) = m * (m + 1) / 2 := by
    intro m
    induction m with
    | zero => simp
    | succ m ih => rw [Finset.sum_range_succ, ih]; push_cast; ring
  have h2 : ∀ m : ℕ, ∑ k ∈ Finset.range (m + 1), (k : ℚ) ^ 2 = m * (m + 1) * (2 * m + 1) / 6 := by
    intro m
    induction m with
    | zero => simp
    | succ m ih => rw [Finset.sum_range_succ, ih]; push_cast; ring
  have e : ∑ k ∈ Finset.range (n + 1), (k : ℚ) * (n - k) = n * ∑ k ∈ Finset.range (n + 1), (k : ℚ) - ∑ k ∈ Finset.range (n + 1), (k : ℚ) ^ 2 := by
    rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun k _ => by ring
  rw [e, h1, h2]
  ring

/-- The ghost part, for two pairs of ghosts: `(13 n³ - n) / 3`, against the matter part in sign. -/
theorem ghost_sum (n : ℕ) : 2 * ∑ k ∈ Finset.range n, ((n : ℚ) + k) * (2 * n - k) = (13 * (n : ℚ) ^ 3 - n) / 3 := by
  have h : ∀ (a : ℚ) (m : ℕ), ∑ k ∈ Finset.range m, (a + k) * (2 * a - k) = 2 * a ^ 2 * m + a * (m * (m - 1) / 2) - (m - 1) * m * (2 * m - 1) / 6 := by
    intro a m
    induction m with
    | zero => simp
    | succ m ih => rw [Finset.sum_range_succ, ih]; push_cast; ring
  rw [h]
  ring

/-- The central term `(D - 26) n³ + (12 β - D + 2) n` vanishes for every mode only for `D = 26`, `β = 2`. -/
theorem critical_dimension (D β : ℚ) : (∀ n : ℤ, (D - 26) * (n : ℚ) ^ 3 + (12 * β - D + 2) * n = 0) ↔ D = 26 ∧ β = 2 := by
  constructor
  · intro h
    have h1 := h 1
    have h2 := h 2
    push_cast at h1 h2
    constructor <;> linarith
  · rintro ⟨rfl, rfl⟩ n
    ring

/-- With the vacuum as printed both sums change their sign and the shift does not: then `β = -2`, and still `D = 26`. -/
theorem printed_vacuum (D β : ℚ) : (∀ n : ℤ, -((D - 26) * (n : ℚ) ^ 3 + (2 - D) * n) + 12 * β * n = 0) ↔ D = 26 ∧ β = -2 := by
  constructor
  · intro h
    have h1 := h 1
    have h2 := h 2
    push_cast at h1 h2
    constructor <;> linarith
  · rintro ⟨rfl, rfl⟩ n
    ring

/-- For `p = 1` the central term `s n³ + t n` satisfies the Jacobi identity. -/
theorem cocycle_string (s t n m l : ℝ) (h : n + m + l = 0) :
    (n - m) * (s * l ^ 3 + t * l) + (m - l) * (s * n ^ 3 + t * n) + (l - n) * (s * m ^ 3 + t * m) = 0 := by
  have hl : l = -n - m := by linarith
  subst hl
  ring

/-- For `p = 2` the Jacobi identities of `[B_{a,n}, B_{b,m}]` with the central terms `d_{ab}(n) δ_{n+m,0}` make `d₁₁` linear between two modes. So a term `n³` is impossible. -/
theorem no_cubic_term (d : Fin 2 → Fin 2 → ℤ → ℤ → ℚ)
    (jacobi : ∀ (a b c : Fin 2) (n₁ n₂ m₁ m₂ : ℤ),
      ((![m₁, m₂] c : ℤ) : ℚ) * d a b n₁ n₂ - ((![-n₁ - m₁, -n₂ - m₂] b : ℤ) : ℚ) * d a c n₁ n₂ + ((![-n₁ - m₁, -n₂ - m₂] a : ℤ) : ℚ) * d b c m₁ m₂ - ((![n₁, n₂] c : ℤ) : ℚ) * d b a m₁ m₂
        + ((![n₁, n₂] b : ℤ) : ℚ) * d c a (-n₁ - m₁) (-n₂ - m₂) - ((![m₁, m₂] a : ℤ) : ℚ) * d c b (-n₁ - m₁) (-n₂ - m₂) = 0) :
    d 0 0 2 0 = 2 * d 0 0 1 0 ∧ ∀ s t : ℚ, (∀ n : ℤ, d 0 0 n 0 = s * (n : ℚ) ^ 3 + t * n) → s = 0 := by
  have h1 := jacobi 0 0 1 (-2) (-2) 2 0
  have h2 := jacobi 1 0 0 0 2 1 0
  norm_num at h1 h2
  have e : d 0 0 2 0 = 2 * d 0 0 1 0 := by linarith
  refine ⟨e, ?_⟩
  intro s t h
  have a1 := h 1
  have a2 := h 2
  push_cast at a1 a2
  linarith

/-- The algebra (12): on `T₀` the generators `∫ f T₁` and `∫ g T₂` act by `f ∂₁ + 2 ∂₁f` and `g ∂₂ + 2 ∂₂g`. Their commutator, with the values and derivatives at a point, is not zero in general,
so the bracket of `T₁^A` and `T₂^B` cannot vanish for `A ≠ B`. -/
theorem commuting_sets_fail :
    (∀ f f₁ f₂ f₁₂ g g₁ g₂ g₁₂ T T₁ T₂ T₁₂ : ℝ,
      (f * (g₁ * T₂ + g * T₁₂ + 2 * (g₁₂ * T + g₂ * T₁)) + 2 * f₁ * (g * T₂ + 2 * g₂ * T)) - (g * (f₂ * T₁ + f * T₁₂ + 2 * (f₁₂ * T + f₁ * T₂)) + 2 * g₂ * (f * T₁ + 2 * f₁ * T))
        = f * g₁ * T₂ - g * f₂ * T₁ + 2 * (f * g₁₂ - g * f₁₂) * T) ∧
    ∃ f f₂ f₁₂ g g₁ g₁₂ T T₁ T₂ : ℝ, f * g₁ * T₂ - g * f₂ * T₁ + 2 * (f * g₁₂ - g * f₁₂) * T ≠ 0 := by
  constructor
  · intros
    ring
  · exact ⟨1, 0, 0, 0, 1, 0, 0, 0, 1, by norm_num⟩

/-- `u` and `l` stand for `p̸` with upper and lower indices, with `u l = l u = -t`, `t = p²`, as in the Appendix. For `T = l D`: `u T + t D = 0`, and `l u l = -t l` sets the sign of `{T_α, T_β}`.
For `t = 0`, on the equations of motion, `Γ² = 0`. -/
theorem slash_square {R : Type*} [Ring R] (u l d t : R) (h1 : u * l = -t) (h2 : l * u = -t) :
    u * (l * d) + t * d = 0 ∧ l * u * l = -(t * l) ∧ (t = 0 → u * l = 0) := by
  refine ⟨?_, ?_, ?_⟩
  · rw [← mul_assoc, h1, neg_mul, neg_add_cancel]
  · rw [h2, neg_mul]
  · intro h
    rw [h1, h, neg_zero]

/-- `σ^a σ^b = σ^{ab} - C^{ab}`: the term that the printed bracket of `I^{-a}` and `T_α` misses. -/
theorem sigma_product {R : Type*} [Ring R] [Algebra ℚ R] (x y : R) (c : ℚ) (h : x * y + y * x = -(algebraMap ℚ R (2 * c))) :
    x * y = (1 / 2 : ℚ) • (x * y - y * x) - algebraMap ℚ R c := by
  have e : y * x = -(algebraMap ℚ R (2 * c)) - x * y := by rw [← h]; abel
  rw [e, Algebra.algebraMap_eq_smul_one, Algebra.algebraMap_eq_smul_one]
  module

/-- The Lagrangian in terms of `V^J = (-1/(2√μ⁰), μ^j/(2√μ⁰))`, for `p = 2` and one component. -/
theorem lagrangian_forms (m q₁ q₂ y₀ y₁ y₂ : ℝ) (hm : 0 < m) :
    (-(1 / (2 * √m)) * y₀ + q₁ / (2 * √m) * y₁ + q₂ / (2 * √m) * y₂) ^ 2 = (y₀ - q₁ * y₁ - q₂ * y₂) ^ 2 / (4 * m) := by
  have h : √m ^ 2 = m := Real.sq_sqrt hm.le
  have h0 : √m ≠ 0 := (Real.sqrt_pos.mpr hm).ne'
  have e : -(1 / (2 * √m)) * y₀ + q₁ / (2 * √m) * y₁ + q₂ / (2 * √m) * y₂ = -(y₀ - q₁ * y₁ - q₂ * y₂) / (2 * √m) := by
    field_simp
    ring
  rw [e, div_pow, neg_sq, mul_pow, h]
  norm_num

end TensionlessBranes
