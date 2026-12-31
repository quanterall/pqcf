/-!
# Port-Hamiltonian optimisation (arXiv:1909.02702): the energy law, and a trajectory that converges to a saddle

`energy_law`: along q' = w, w' = -∇J(q) - b w (the paper's eq. (9) with M = 1, B = b 1), H = J(q) + |w|²/2 has
derivative -b |w|². `saddle_*`: J = (x² - y²)/2 + y⁴/4 with b = 2 and the start (1, 0), velocity (-1, 0): the solution
(e^{-t}, 0) converges to (0, 0), which is not a local minimum. So the energy law does not give convergence to a minimum.
-/
open Filter Topology

theorem pqcf_ph_energy_law {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [CompleteSpace E]
    (J : E → ℝ) (g : E → E) (hJ : ∀ x, HasGradientAt J (g x) x) (b : ℝ) (q w : ℝ → E)
    (hq : ∀ t, HasDerivAt q (w t) t) (hw : ∀ t, HasDerivAt w (-(g (q t)) - b • w t) t) (t : ℝ) :
    HasDerivAt (fun s => J (q s) + ‖w s‖ ^ 2 / 2) (-b * ‖w t‖ ^ 2) t := by
  have h1 : HasDerivAt (fun s => J (q s)) (inner ℝ (g (q t)) (w t)) t := by
    exact (hJ (q t)).hasFDerivAt.comp_hasDerivAt t (hq t)
  have h2 := ((hw t).norm_sq).div_const 2
  refine (h1.add h2).congr_deriv ?_
  rw [inner_sub_right, inner_neg_right, inner_smul_right, real_inner_self_eq_norm_sq, real_inner_comm (g (q t)) (w t)]
  ring

noncomputable def pqcfPhJ (x y : ℝ) : ℝ := (x ^ 2 - y ^ 2) / 2 + y ^ 4 / 4

theorem pqcf_ph_saddle_gradient (x y : ℝ) :
    HasDerivAt (fun s => pqcfPhJ s y) x x ∧ HasDerivAt (fun s => pqcfPhJ x s) (y ^ 3 - y) y := by
  unfold pqcfPhJ
  constructor
  · refine ((((hasDerivAt_id x).pow 2).sub_const (y ^ 2)).div_const 2 |>.add_const (y ^ 4 / 4)).congr_deriv ?_
    simp
  · refine (((((hasDerivAt_id y).pow 2).const_sub (x ^ 2)).div_const 2).add
      (((hasDerivAt_id y).pow 4).div_const 4)).congr_deriv ?_
    simp; ring

/-- x = e^{-t}, w = -e^{-t} solves x' = w, w' = -x - 2 w; the y pair is constant 0, where y³ - y = 0. -/
theorem pqcf_ph_saddle_solution (t : ℝ) :
    HasDerivAt (fun s => Real.exp (-s)) (-Real.exp (-t)) t ∧
    HasDerivAt (fun s => -Real.exp (-s)) (-Real.exp (-t) - 2 * (-Real.exp (-t))) t := by
  have h : HasDerivAt (fun s : ℝ => Real.exp (-s)) (-Real.exp (-t)) t := by
    simpa using (hasDerivAt_neg t).exp
  exact ⟨h, h.neg.congr_deriv (by ring)⟩

theorem pqcf_ph_saddle_limit : Tendsto (fun t : ℝ => Real.exp (-t)) atTop (𝓝 0) :=
  Real.tendsto_exp_neg_atTop_nhds_zero

theorem pqcf_ph_saddle_not_min (y : ℝ) (h0 : 0 < y) (h1 : y ≤ 1) : pqcfPhJ 0 y < pqcfPhJ 0 0 := by
  unfold pqcfPhJ
  have h2 : 0 < y ^ 2 := by positivity
  have h3 : y ^ 2 ≤ 1 := by nlinarith
  nlinarith [mul_nonneg h2.le (sub_nonneg.mpr h3)]
