/-!
# Evolution of parton densities with photons (PQCF pq_dglap), for the comparison with arXiv:1401.1133
-/

namespace PqcfSancEvolution

/-- the momentum that a photon gives to a quark and an antiquark: the integral of x (x^2 + (1 - x)^2) from 0 to 1 -/
theorem splitting_momentum : ∫ x in (0 : ℝ)..1, (2 * x ^ 3 - 2 * x ^ 2 + x) = 1 / 3 := by
  have h : ∀ x ∈ Set.uIcc (0 : ℝ) 1, HasDerivAt (fun y : ℝ => y ^ 4 / 2 - 2 * y ^ 3 / 3 + y ^ 2 / 2) (2 * x ^ 3 - 2 * x ^ 2 + x) x := by
    intro x _
    have h4 := (hasDerivAt_pow 4 x).div_const 2
    have h3 := ((hasDerivAt_pow 3 x).const_mul 2).div_const 3
    have h2 := (hasDerivAt_pow 2 x).div_const 2
    have h := (h4.sub h3).add h2
    convert h using 1
    norm_num
    ring
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt h (by apply Continuous.intervalIntegrable; continuity)]
  norm_num

/-- momentum is conserved only if the photon's loss has the colour factor c of its gain by the quarks: 2 c e / 3 for each flavour of squared charge e -/
theorem loss (c e p : ℝ) (h : 2 * c * e * (1 / 3) + p = 0) : p = -(2 / 3) * (c * e) := by linarith

/-- four flavours: with three colours and three leptons the loss is that of the running coupling, 38 / 9; the printed kernel has 20 / 27 -/
theorem four_flavours : (2 / 3 : ℚ) * (3 * (2 * (4 / 9) + 2 * (1 / 9)) + 3) = 38 / 9 ∧ (2 / 3 : ℚ) * (2 * (4 / 9) + 2 * (1 / 9)) = 20 / 27 := by
  constructor <;> norm_num

/-- the coupling a / (1 - b a L) solves d a / d L = b a^2 -/
theorem running (a b L : ℝ) (h : 1 - b * a * L ≠ 0) : HasDerivAt (fun x : ℝ => a / (1 - b * a * x)) (b * (a / (1 - b * a * L)) ^ 2) L := by
  have h1 : HasDerivAt (fun x : ℝ => 1 - b * a * x) (-(b * a)) L := by
    have := ((hasDerivAt_id L).const_mul (b * a)).const_sub 1
    simpa using this
  have h2 := (hasDerivAt_const L a).div h1 h
  convert h2 using 1
  field_simp
  ring

/-- quarks of the squared charges u and d in the sum S = U + D and the difference T = U - D -/
theorem basis (u d U D : ℝ) :
    u * U + d * D = (u + d) / 2 * (U + D) + (u - d) / 2 * (U - D) ∧ u * U - d * D = (u - d) / 2 * (U + D) + (u + d) / 2 * (U - D) := by
  constructor <;> ring

/-- the paper's cross section of two photons: the flux's Jacobian 2 M^2 / s, the lowest order and dz = d cos / (1 - cos^2), t = tanh z = cos -/
theorem photons (k M s t : ℝ) (hM : M ≠ 0) (ht : 1 - t ^ 2 ≠ 0) :
    2 * M ^ 2 / s * (2 * k / M ^ 2 * ((1 + t ^ 2) / (1 - t ^ 2)) * (1 - t ^ 2)) = 4 * k / s * (1 + t ^ 2) := by
  field_simp
  ring

end PqcfSancEvolution
