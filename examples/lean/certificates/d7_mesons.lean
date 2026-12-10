/-!
# The D7-brane's meson spectrum (PQCF pq_branes, plan BR5; certification L4)

pq_branes derives the fluctuation equation of the D7-brane in AdS5 × S5 (m = L = 1):
(ρ³ f')' + M² ρ³/(1 + ρ²)² f = 0, and pq_ode finds M² = 4(n+1)(n+2) to 30 digits. Here, exactly: the
eigenfunctions f_n = P_n(ρ)/(1 + ρ²)^(n+1), P_n = ₂F₁(−n−1, −n; 2; −ρ²) (Kruczenski, Mateos, Myers, Winters,
hep-th/0304032), solve it with M² = 4(n+1)(n+2). With f = P Q^(−k), Q = 1 + X², the equation times Q^(k+2) is the
polynomial identity R' Q − (k+1) R Q' + M² X³ P = 0, R = X³ (P' Q − k P Q'), derivatives by Mathlib.
-/

open Polynomial

namespace PqcfD7

noncomputable def Q : ℚ[X] := 1 + X ^ 2

/-- the fluctuation operator applied to P Q^(−k), times Q^(k+2) -/
noncomputable def op (P : ℚ[X]) (k : ℕ) (m2 : ℚ) : ℚ[X] :=
  let R := X ^ 3 * (derivative P * Q - (k : ℚ[X]) * P * derivative Q)
  derivative R * Q - ((k + 1 : ℕ) : ℚ[X]) * R * derivative Q + C m2 * X ^ 3 * P

theorem n0 : op 1 1 8 = 0 := by
  simp only [op, Q, map_one, derivative_one, derivative_add, derivative_X_pow, derivative_mul, derivative_X,
    derivative_C, derivative_natCast]
  push_cast; ring_nf; simp [C_ofNat]; ring

theorem n1 : op (1 - X ^ 2) 2 24 = 0 := by
  simp only [op, Q, derivative_one, derivative_add, derivative_sub, derivative_X_pow, derivative_mul, derivative_X,
    derivative_C, derivative_natCast]
  push_cast; ring_nf; simp [C_ofNat]; ring

theorem n2 : op (X ^ 4 - 3 * X ^ 2 + 1) 3 48 = 0 := by
  simp only [op, Q, derivative_one, derivative_add, derivative_sub, derivative_X_pow, derivative_mul, derivative_X,
    derivative_C, derivative_natCast, derivative_ofNat]
  push_cast; ring_nf; simp [C_ofNat]; ring

theorem n3 : op (-X ^ 6 + 6 * X ^ 4 - 6 * X ^ 2 + 1) 4 80 = 0 := by
  simp only [op, Q, derivative_one, derivative_add, derivative_sub, derivative_neg, derivative_X_pow, derivative_mul,
    derivative_X, derivative_C, derivative_natCast, derivative_ofNat]
  push_cast; ring_nf; simp [C_ofNat]; ring

/-- another eigenvalue is not one: with M² = 9 the constant P fails -/
theorem not_9 : op 1 1 9 ≠ 0 := by
  simp only [op, Q, map_one, derivative_one, derivative_add, derivative_X_pow, derivative_mul, derivative_X,
    derivative_C, derivative_natCast]
  intro h
  have := congrArg (Polynomial.eval 1) h
  norm_num at this

end PqcfD7
