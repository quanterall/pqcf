/-!
# p p -> W -> l nu with the photons of the quarks in the MS-bar and DIS schemes and with the square of the one-loop amplitude (PQCF pq_dy_w),
for the comparison with arXiv:0812.4207
-/

namespace PqcfSancModules

/-- without photons the transverse momenta are opposite, and the transverse mass is twice the momentum: M^2 = 2 p q (1 - cos) with q = p, cos = - 1 -/
theorem transverse_mass (p M : ℝ) (hp : 0 ≤ p) (hM : 0 ≤ M) (h : M ^ 2 = 2 * p * p * (1 - (-1))) : M = 2 * p := by
  have e : (M - 2 * p) * (M + 2 * p) = 0 := by nlinarith
  rcases mul_eq_zero.mp e with h1 | h1
  · linarith
  · linarith

/-- without linearization a real relative amplitude a adds a^2 to the correction d = 2 a, a quarter of the square of d -/
theorem square (a d : ℝ) (h : d = 2 * a) : (1 + a) ^ 2 - 1 = d + d ^ 2 / 4 := by
  subst h
  ring

/-- an imaginary part b adds its own square -/
theorem square_complex (a b : ℝ) : Complex.normSq (⟨1 + a, b⟩ : ℂ) - 1 = 2 * a + a ^ 2 + b ^ 2 := by
  simp only [Complex.normSq_mk]
  ring

/-- the kernels of PQCF with l = log (1 - z), k = log z: their difference is the function that defines the DIS scheme -/
theorem dis_minus_msbar (z L l k : ℝ) :
    ((1 + z ^ 2) / (1 - z) * (L - l - k - 3 / 4) + (9 + 5 * z) / 4) - (1 + z ^ 2) / (1 - z) * (L - 2 * l)
      = (1 + z ^ 2) / (1 - z) * ((l - k) - 3 / 4) + (9 + 5 * z) / 4 := by
  ring

/-- the quark's mass, in L, changes both kernels by the same splitting function -/
theorem mass_term (z L L' l k : ℝ) :
    ((1 + z ^ 2) / (1 - z) * (L - l - k - 3 / 4) + (9 + 5 * z) / 4) - ((1 + z ^ 2) / (1 - z) * (L' - l - k - 3 / 4) + (9 + 5 * z) / 4)
      = (1 + z ^ 2) / (1 - z) * (L - 2 * l) - (1 + z ^ 2) / (1 - z) * (L' - 2 * l) := by
  ring

end PqcfSancModules
