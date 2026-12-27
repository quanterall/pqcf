/-!
# Leading logarithms of initial-state radiation (PQCF pq_qed_ll): the pieces that are exact

The splitting functions act on a power y^n by numbers: P by 3/2 - H_n - H_(n+2), the singlet kernel R by the product of the numbers
of e -> photon and photon -> e. The orders of the evolution equations are expanded for commuting P, G (e -> photon), E (photon -> e),
R = E G, with the running coupling 1 + 2 t / 3 + 4 t^2 / 9 and P_gg = -2 / 3, in t = alpha L / (2 pi).
-/

namespace PqcfEeLl

/-- the kernel R of pq_qed_ll, taken with y^n, is the product of the two splittings it stands for -/
theorem singlet_moment (n : ℝ) (h0 : n ≠ 0) (h1 : n + 1 ≠ 0) (h2 : n + 2 ≠ 0) (h3 : n + 3 ≠ 0) :
    (1 / (n + 1) - 2 / (n + 2) + 2 / (n + 3)) * (2 / n - 2 / (n + 1) + 1 / (n + 2))
      = 4 / (3 * n) + 1 / (n + 1) - 1 / (n + 2) - 4 / (3 * (n + 3)) - 2 / (n + 1) ^ 2 - 2 / (n + 2) ^ 2 := by
  field_simp
  ring

/-- the rational part of R -/
theorem singlet_kernel (x : ℝ) (h : x ≠ 0) :
    (1 - x) * (4 + 7 * x + 4 * x ^ 2) / (3 * x) = 4 / (3 * x) + 1 - x - 4 * x ^ 2 / 3 := by
  field_simp
  ring

/-- the electron and its photons keep the momentum: the numbers for n = 1 cancel -/
theorem momentum : ((3 : ℚ) / 2 - 1 - (1 + 1 / 2 + 1 / 3)) + (2 / 1 - 2 / 2 + 1 / 3) = 0 := by
  norm_num

/-- the first two orders solve the evolution equations: coefficients of t^0 and t^1 of e' = a (P e + E g), g' = a (G e - 2/3 g) -/
theorem second_order (P G E : ℝ) :
    2 * ((P ^ 2 + 2 / 3 * P + E * G) / 2) = P * P + E * G + 2 / 3 * P ∧
    2 * (G * P / 2) = G * P - 2 / 3 * G + 2 / 3 * G := by
  constructor <;> ring

/-- the third order of one structure function: the coefficient of R is 2/9 -/
theorem third_order (P G E : ℝ) :
    3 * (P ^ 3 / 6 + P ^ 2 / 3 + 4 / 27 * P + P * (E * G) / 3 + 2 / 9 * (E * G))
      = P * ((P ^ 2 + 2 / 3 * P + E * G) / 2) + E * (G * P / 2) + 2 / 3 * (P * P + E * G) + 4 / 9 * P := by
  ring

/-- two structure functions together, second order: photons 2 P^2, pairs 2/3 P + R -/
theorem two_beams_second (P R : ℝ) :
    2 * ((P ^ 2 + 2 / 3 * P + R) / 2) + P * P = 2 * P ^ 2 + (2 / 3 * P + R) := by
  ring

/-- third order: photons 4/3 P^3, pairs 4/3 P^2 + 8/27 P + 5/3 P R + 2 c R for any coefficient c of R -/
theorem two_beams_third (P R c : ℝ) :
    2 * (P ^ 3 / 6 + P ^ 2 / 3 + 4 / 27 * P + P * R / 3 + c * R) + 2 * (P * ((P ^ 2 + 2 / 3 * P + R) / 2))
      = 4 / 3 * P ^ 3 + (4 / 3 * P ^ 2 + 8 / 27 * P + 5 / 3 * (P * R) + 2 * c * R) := by
  ring

/-- the soft part: - (1 + x^2) / (1 - x) is the derivative of 2 log (1 - x) + x + x^2 / 2, written without the logarithm -/
theorem edge_derivative (x : ℝ) (h : 1 - x ≠ 0) : -(2 / (1 - x)) + 1 + x = -((1 + x ^ 2) / (1 - x)) := by
  field_simp
  ring

end PqcfEeLl
