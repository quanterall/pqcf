/-!
# Two loops in light-by-light scattering (PQCF pq_lbl_two_loop): the algebra around the amplitudes

The interference without the square of two loops, the coupling factors, and exact values at 90 degrees of the amplitudes that
contain only logarithms (arXiv:hep-ph/0109079). The polylogarithms and the cross sections are numerical, checked in
test/pq_lbl_two_loop_tests.erl.
-/

namespace PqcfLblTwoLoop

/-- what pq_lbl computes, B(a + b, c + d) - B(b, d), is one loop and the interference, for every product of amplitudes -/
theorem interference (a b c d : ℂ) :
    ((a + b) * star (c + d)).re - (b * star d).re = (a * star c).re + ((a * star d).re + (b * star c).re) := by
  simp only [star_add, add_mul, mul_add, Complex.add_re]
  ring

/-- the QED correction over the QCD one, for one quark: 2 N Q² α / ((N² - 1) α_s) -/
theorem coupling_ratio (N Q al als : ℝ) (hN : N ^ 2 - 1 ≠ 0) (hQ : Q ≠ 0) (ha : als ≠ 0) :
    (8 * N * Q ^ 6 * al) / (4 * (N ^ 2 - 1) * Q ^ 4 * als) = 2 * N * Q ^ 2 * al / ((N ^ 2 - 1) * als) := by
  field_simp
  ring

/-- the sums over three leptons, three up-type and three down-type quarks: 4 (N² - 1) Q⁴ and 8 N Q⁶ -/
theorem charge_sums :
    (3 * (4 * (3 ^ 2 - 1) * (2 / 3 : ℚ) ^ 4) + 3 * (4 * (3 ^ 2 - 1) * (1 / 3 : ℚ) ^ 4) = 544 / 27) ∧
    (3 * 8 + 3 * (8 * 3 * (2 / 3 : ℚ) ^ 6) + 3 * (8 * 3 * (1 / 3 : ℚ) ^ 6) = 2464 / 81) := by
  constructor <;> norm_num

/-- half of M(-+++), eq. (FmpppSL), with (X + iπ)² + π² written out -/
noncomputable def mppp (x y X Y : ℝ) : ℂ :=
  1 / 8 * ((x ^ 2 + 1) / y ^ 2 * (X ^ 2 + 2 * Real.pi * X * Complex.I)
    + 1 / 2 * (x ^ 2 + y ^ 2) * ((X - Y) ^ 2 + Real.pi ^ 2) - 4 * (1 / y - x) * (X + Real.pi * Complex.I))

/-- at 90 degrees: x = y = -1/2, X = Y = -L with L = ln 2; the paper prints 0.17770 - 0.23287 π i -/
theorem mppp_right_angle (L : ℝ) :
    mppp (-1 / 2) (-1 / 2) (-L) (-L) + mppp (-1 / 2) (-1 / 2) (-L) (-L)
      = (5 * L ^ 2 / 4 - 3 * L / 2 + Real.pi ^ 2 / 16 : ℝ) + (Real.pi * (3 / 2 - 5 * L / 2) : ℝ) * Complex.I := by
  unfold mppp
  push_cast
  ring

/-- the printed imaginary part, from the bounds on ln 2 -/
theorem mppp_right_angle_im : |(3 / 2 - 5 * Real.log 2 / 2) - (-0.23287)| < 0.00001 := by
  have h1 := Real.log_two_gt_d9
  have h2 := Real.log_two_lt_d9
  rw [abs_lt]
  constructor <;> linarith

end PqcfLblTwoLoop
