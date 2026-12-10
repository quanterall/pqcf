/-!
# 3-vectors (PQCF pq_vec3, phase M1 of satellite-swarm-eagents' math inventory)

The cross product is perpendicular to both factors, Lagrange's identity |a × b|² = |a|²|b|² − (a·b)² holds, a nonzero
vector divided by its norm has norm 1, and mod2pi lands in [0, 2π).
-/

namespace PqcfVec3

def dot (a b : ℝ × ℝ × ℝ) : ℝ := a.1 * b.1 + a.2.1 * b.2.1 + a.2.2 * b.2.2
def cross (a b : ℝ × ℝ × ℝ) : ℝ × ℝ × ℝ :=
  (a.2.1 * b.2.2 - a.2.2 * b.2.1, a.2.2 * b.1 - a.1 * b.2.2, a.1 * b.2.1 - a.2.1 * b.1)

theorem cross_perp_left (a b : ℝ × ℝ × ℝ) : dot (cross a b) a = 0 := by simp [dot, cross]; ring
theorem cross_perp_right (a b : ℝ × ℝ × ℝ) : dot (cross a b) b = 0 := by simp [dot, cross]; ring
theorem lagrange (a b : ℝ × ℝ × ℝ) : dot (cross a b) (cross a b) = dot a a * dot b b - dot a b ^ 2 := by
  simp [dot, cross]; ring

theorem unit_norm (a : ℝ × ℝ × ℝ) (h : dot a a ≠ 0) :
    let k := 1 / Real.sqrt (dot a a)
    dot (k * a.1, k * a.2.1, k * a.2.2) (k * a.1, k * a.2.1, k * a.2.2) = 1 := by
  intro k
  have hp : 0 < dot a a := lt_of_le_of_ne (by simp only [dot]; nlinarith [mul_self_nonneg a.1, mul_self_nonneg a.2.1, mul_self_nonneg a.2.2]) (Ne.symm h)
  have hs : Real.sqrt (dot a a) ^ 2 = dot a a := Real.sq_sqrt hp.le
  have hk : k ^ 2 * dot a a = 1 := by
    simp only [k]; rw [div_pow, one_pow, hs]; field_simp
  calc dot (k * a.1, k * a.2.1, k * a.2.2) (k * a.1, k * a.2.1, k * a.2.2) = k ^ 2 * dot a a := by simp [dot]; ring
    _ = 1 := hk

/-- mod2pi x = x − 2π ⌊x / 2π⌋ is in [0, 2π) -/
theorem mod2pi_range (x : ℝ) :
    0 ≤ x - 2 * Real.pi * ⌊x / (2 * Real.pi)⌋ ∧ x - 2 * Real.pi * ⌊x / (2 * Real.pi)⌋ < 2 * Real.pi := by
  have hp : 0 < 2 * Real.pi := by positivity
  have h1 := Int.floor_le (x / (2 * Real.pi))
  have h2 := Int.lt_floor_add_one (x / (2 * Real.pi))
  constructor
  · have := mul_le_mul_of_nonneg_left h1 hp.le
    rw [mul_div_cancel₀ x hp.ne'] at this; linarith
  · have := mul_lt_mul_of_pos_left h2 hp
    rw [mul_add, mul_div_cancel₀ x hp.ne'] at this; linarith

end PqcfVec3
