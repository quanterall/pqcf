/-!
# γγ → ZZ (PQCF pq_lbl_zz, pq_loop64, pq_lbl)

The algebra behind pq_loop64's box and triangle integrals with two external legs of squared mass P, and behind the
laboratory cut on two equal masses. m is the loop's squared mass; for the adjacent box, units with m = 1 and
r + 1/r = 2 - t, k + 1/k = s/P - 2. The integrals' values and the cross sections are numerical (test/pq_lbl_zz_tests.erl).
-/

namespace PqcfLblZZ

/-- the box with opposite massive legs, s = 2 P - t - u, Y = t u - P²: q² - b(v)² without a difference of nearly equal
numbers, for v = t (and u) and v = P -/
theorem opposite_differences (m P t u : ℂ) (ht : t ≠ 0) (hP : P ≠ 0) (hY : t * u - P ^ 2 ≠ 0) :
    let q2 := 1 + 4 * m * (2 * P - t - u) / (t * u - P ^ 2)
    q2 - (1 - 4 * m / t) = -(4 * m * (t - P) ^ 2 / (t * (t * u - P ^ 2))) ∧
    q2 - (1 - 4 * m / P) = 4 * m * (t - P) * (u - P) / (P * (t * u - P ^ 2)) := by
  obtain ⟨Y, h⟩ : ∃ Y, Y = t * u - P ^ 2 := ⟨_, rfl⟩
  intro q2
  simp only [q2]
  rw [← h] at hY ⊢
  constructor
  · field_simp
    rw [h]
    ring
  · field_simp
    rw [h]
    ring

/-- the quadratic form of the adjacent box and of the triangle factorises, so it is linear in x1 at fixed x3 - k x1 -/
theorem factorises (P k x1 x3 : ℂ) (hk : k ≠ 0) :
    P * (x1 + x3) ^ 2 - P * (k + 1 / k + 2) * x1 * x3 = P * (x3 - k * x1) * (x3 - x1 / k) := by
  field_simp
  ring

/-- the slope of C is t - P -/
theorem slope (P r : ℂ) (hr : r ≠ 0) : 2 * (1 - r) - P - (1 / r - r) = (2 - r - 1 / r) - P := by ring

/-- the discriminant of the first denominator, s (t - P) x² + s c0 x + (t - P) with c0² = t² - 4 t, is
s² t² + 4 s (t u - P²) -/
theorem discriminant (P s t c0 : ℂ) (h : c0 ^ 2 = t ^ 2 - 4 * t) :
    (s * c0) ^ 2 - 4 * (s * (t - P)) * (t - P) = s ^ 2 * t ^ 2 + 4 * s * (t * (2 * P - s - t) - P ^ 2) := by
  rw [mul_pow, h]
  ring

/-- so its roots are real and distinct in the physical region -/
theorem discriminant_pos (P s t : ℝ) (hs : 0 < s) (hY : 0 < t * (2 * P - s - t) - P ^ 2) :
    0 < s ^ 2 * t ^ 2 + 4 * s * (t * (2 * P - s - t) - P ^ 2) := by
  have := mul_pos hs hY
  have := sq_nonneg (s * t)
  nlinarith

/-- the second denominator's discriminant, over (1 + k)² as in the code, is r² times the first's: d0 = 1 - r²,
d1 = C(1) - d0, s = P (k + 1/k + 2), t = 2 - r - 1/r -/
theorem second_discriminant (P r k : ℂ) (hr : r ≠ 0) (hk : k ≠ 0) :
    (1 + k) ^ 2 * (((1 - 1 / k) * (1 - r ^ 2) * P) ^ 2
        - 4 * (P * (2 * (1 - r) - P - (1 - r ^ 2)) / k) * (2 * (1 - r) - P - (1 - r ^ 2) + (1 - r ^ 2) * P))
      = r ^ 2 * ((P * (k + 1 / k + 2) * (1 / r - r)) ^ 2
        - 4 * (P * (k + 1 / k + 2) * (2 - r - 1 / r - P)) * (2 - r - 1 / r - P)) := by
  field_simp
  ring

/-- two particles of equal mass at the angles ±tanh y both pass the laboratory cut |cos θ| < tanh Y in some frame only if
they do for a pair at rest, |y| < Y: a boost e takes room from one of them -/
theorem equal_masses_range (a L e : ℝ) (h1 : |e + a| < L) (h2 : |e - a| < L) : |a| < L := by
  rw [abs_lt] at *
  constructor <;> linarith [h1.1, h1.2, h2.1, h2.2]

/-- and for a pair at rest the cut p tanh y < (p / cosh y) sinh Y is y < Y -/
theorem rest_cut (p y Y : ℝ) (hp : 0 < p) :
    p * (Real.sinh y / Real.cosh y) < p / Real.cosh y * Real.sinh Y ↔ y < Y := by
  have hc := Real.cosh_pos y
  rw [show p * (Real.sinh y / Real.cosh y) = p / Real.cosh y * Real.sinh y by ring,
    mul_lt_mul_iff_right₀ (div_pos hp hc), Real.sinh_lt_sinh]

end PqcfLblZZ
