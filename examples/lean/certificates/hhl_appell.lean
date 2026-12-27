/-! arXiv:1712.04816, appendix: F₁(1/2; ±1/2, -j; 1; x, y) = e E(x) + k K(x), j = 1, 2, for every 0 < x < 1 and every y.
F₁, E and K are defined by their Euler / Legendre integrals with t = sin². The proof: the difference of the integrands is the
derivative of Q(t)√(t(1-t)(1-xt)), which vanishes at both ends. Q was found with SymPy; Lean checks it. -/
open MeasureTheory Set
namespace ABapp

noncomputable def P (x t : ℝ) : ℝ := t * (1 - t) * (1 - x * t)
noncomputable def K (x : ℝ) : ℝ := ∫ t in (0:ℝ)..1, (1 / 2) / √(P x t)
noncomputable def E (x : ℝ) : ℝ := ∫ t in (0:ℝ)..1, ((1 - x * t) / 2) / √(P x t)
/-- F₁(1/2; 1/2, -j; 1; x, y) -/
noncomputable def F1p (j : ℕ) (x y : ℝ) : ℝ := (1 / Real.pi) * ∫ t in (0:ℝ)..1, (1 - y * t) ^ j / √(P x t)
/-- F₁(1/2; -1/2, -j; 1; x, y): (1-xt)^(1/2) = (1-xt)/(1-xt)^(1/2) -/
noncomputable def F1m (j : ℕ) (x y : ℝ) : ℝ := (1 / Real.pi) * ∫ t in (0:ℝ)..1, ((1 - y * t) ^ j * (1 - x * t)) / √(P x t)

lemma P_pos {x t : ℝ} (hx : x < 1) (_h0 : 0 < x) (ht : t ∈ Ioo (0:ℝ) 1) : 0 < P x t := by
  obtain ⟨a, b⟩ := ht
  have : 0 < 1 - x * t := by nlinarith
  unfold P; exact mul_pos (mul_pos a (by linarith)) this

lemma arcsin_deriv {t : ℝ} (a : 0 < t) (b : t < 1) :
    HasDerivAt (fun t : ℝ => Real.arcsin (2 * t - 1)) (1 / √(t * (1 - t))) t := by
  have d : HasDerivAt (fun t : ℝ => 2 * t - 1) 2 t := by
    simpa using ((hasDerivAt_id' t).const_mul (2:ℝ)).sub_const 1
  have h : HasDerivAt (fun t : ℝ => Real.arcsin (2 * t - 1)) (1 / √(1 - (2 * t - 1) ^ 2) * 2) t :=
    HasDerivAt.comp (h₂ := Real.arcsin) t (Real.hasDerivAt_arcsin (by linarith) (by linarith)) d
  have e : √(1 - (2 * t - 1) ^ 2) = 2 * √(t * (1 - t)) := by
    rw [show 1 - (2 * t - 1) ^ 2 = 2 ^ 2 * (t * (1 - t)) by ring, Real.sqrt_mul (by norm_num), Real.sqrt_sq (by norm_num)]
  have hp : √(t * (1 - t)) ≠ 0 := (Real.sqrt_pos.mpr (mul_pos a (by linarith))).ne'
  refine h.congr_deriv ?_
  rw [e, div_mul_eq_mul_div, one_mul, div_eq_div_iff (mul_ne_zero two_ne_zero hp) hp]; ring

lemma base_int : IntervalIntegrable (fun t : ℝ => 1 / √(t * (1 - t))) volume 0 1 := by
  refine intervalIntegral.intervalIntegrable_deriv_of_nonneg (g := fun t : ℝ => Real.arcsin (2 * t - 1))
    (g' := fun t : ℝ => 1 / √(t * (1 - t))) ?_ ?_ ?_
  · exact (Real.continuous_arcsin.comp (by fun_prop : Continuous fun t : ℝ => 2 * t - 1)).continuousOn
  · intro t ht
    rw [min_eq_left zero_le_one, max_eq_right zero_le_one] at ht
    exact arcsin_deriv ht.1 ht.2
  · intro t _; exact div_nonneg zero_le_one (Real.sqrt_nonneg _)

lemma int_of_cont {x : ℝ} (h0 : 0 < x) (hx : x < 1) {g : ℝ → ℝ} (hg : Continuous g) :
    IntervalIntegrable (fun t => g t / √(P x t)) volume 0 1 := by
  have hc : ContinuousOn (fun t => g t / √(1 - x * t)) (uIcc (0:ℝ) 1) := by
    apply ContinuousOn.div hg.continuousOn (by fun_prop)
    intro t ht; rw [uIcc_of_le zero_le_one] at ht
    have : 0 < 1 - x * t := by nlinarith [ht.1, ht.2]
    exact (Real.sqrt_pos.mpr this).ne'
  refine (base_int.mul_continuousOn hc).congr ?_
  intro t ht; rw [uIoc_of_le zero_le_one] at ht
  have : 0 ≤ t * (1 - t) := mul_nonneg ht.1.le (by linarith [ht.2])
  simp only [P]; rw [Real.sqrt_mul this, div_mul_div_comm, one_mul]

/-- the derivative of (q0 + q1 t)√P integrates to zero -/
lemma exact_part {x : ℝ} (h0 : 0 < x) (hx : x < 1) (q0 q1 : ℝ) :
    ∫ t in (0:ℝ)..1, (q1 * P x t + (q0 + q1 * t) * ((1 - 2 * t) * (1 - x * t) - x * (t * (1 - t))) / 2) / √(P x t) = 0 := by
  have h := intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le (zero_le_one' ℝ)
    (f := fun t => (q0 + q1 * t) * √(P x t))
    (f' := fun t => (q1 * P x t + (q0 + q1 * t) * ((1 - 2 * t) * (1 - x * t) - x * (t * (1 - t))) / 2) / √(P x t))
    (by unfold P; fun_prop) ?_ (int_of_cont h0 hx (by unfold P; fun_prop))
  · rw [h]; simp [P]
  · intro t ht
    have hp := P_pos hx h0 ht
    have hs := Real.sqrt_pos.mpr hp
    have d1 : HasDerivAt (fun t => q0 + q1 * t) q1 t := by
      simpa using ((hasDerivAt_id t).const_mul q1).const_add q0
    have d2 : HasDerivAt (fun t => P x t) ((1 - 2 * t) * (1 - x * t) - x * (t * (1 - t))) t := by
      have a := (hasDerivAt_id' t).mul ((hasDerivAt_id' t).const_sub 1)
      have b := ((hasDerivAt_id' t).const_mul x).const_sub 1
      have c := a.mul b
      refine (c.congr_deriv ?_)
      simp only [Pi.mul_apply]; ring
    convert d1.mul (d2.sqrt hp.ne') using 1
    have e : P x t = √(P x t) * √(P x t) := (Real.mul_self_sqrt hp.le).symm
    field_simp
    rw [Real.sq_sqrt hp.le]; ring

lemma key {x : ℝ} (h0 : 0 < x) (hx : x < 1) (N : ℝ → ℝ) (e k q0 q1 : ℝ)
    (h : ∀ t, N t = e * ((1 - x * t) / 2) + k * (1 / 2)
      + (q1 * P x t + (q0 + q1 * t) * ((1 - 2 * t) * (1 - x * t) - x * (t * (1 - t))) / 2)) :
    ∫ t in (0:ℝ)..1, N t / √(P x t) = e * E x + k * K x := by
  have iE := int_of_cont h0 hx (g := fun t => (1 - x * t) / 2) (by fun_prop)
  have iK := int_of_cont h0 hx (g := fun _ => 1 / 2) (by fun_prop)
  have iQ := int_of_cont h0 hx (g := fun t => q1 * P x t + (q0 + q1 * t) * ((1 - 2 * t) * (1 - x * t) - x * (t * (1 - t))) / 2)
    (by unfold P; fun_prop)
  have s : ∀ t, N t / √(P x t) = (e * (((1 - x * t) / 2) / √(P x t)) + k * ((1 / 2) / √(P x t)))
      + (q1 * P x t + (q0 + q1 * t) * ((1 - 2 * t) * (1 - x * t) - x * (t * (1 - t))) / 2) / √(P x t) := by
    intro t; rw [h t]; ring
  simp_rw [s]
  rw [intervalIntegral.integral_add ((iE.const_mul e).add (iK.const_mul k)) iQ,
    intervalIntegral.integral_add (iE.const_mul e) (iK.const_mul k), exact_part h0 hx,
    intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul, add_zero]
  rfl

variable {x : ℝ} (h0 : 0 < x) (hx : x < 1) (y : ℝ)
include h0 hx

/-- e₁⁺, k₁⁺ as printed -/
theorem F1p_1 : F1p 1 x y = 2 * y / (Real.pi * x) * E x + 2 * (x - y) / (Real.pi * x) * K x := by
  have := Real.pi_ne_zero
  rw [F1p, key h0 hx _ (2 * y / x) (2 * (x - y) / x) 0 0 (by intro t; field_simp; ring)]; field_simp

/-- e₂⁺ as printed; k₂⁺ with 6xy where the paper prints 6x -/
theorem F1p_2 : F1p 2 x y = 4 * y * (3 * x - y - x * y) / (3 * Real.pi * x ^ 2) * E x
    + 2 * (3 * x ^ 2 - 6 * x * y + 2 * y ^ 2 + x * y ^ 2) / (3 * Real.pi * x ^ 2) * K x := by
  have := Real.pi_ne_zero
  rw [F1p, key h0 hx _ (4 * y * (3 * x - y - x * y) / (3 * x ^ 2)) (2 * (3 * x ^ 2 - 6 * x * y + 2 * y ^ 2 + x * y ^ 2) / (3 * x ^ 2))
    (2 * y ^ 2 / (3 * x)) 0 (by intro t; field_simp; ring)]; field_simp

/-- k₁⁻ as printed; e₁⁻ with 2xy where the paper prints 6xy -/
theorem F1m_1 : F1m 1 x y = 2 * (y + 3 * x - 2 * x * y) / (3 * Real.pi * x) * E x
    + 2 * y * (x - 1) / (3 * Real.pi * x) * K x := by
  have := Real.pi_ne_zero
  rw [F1m, key h0 hx _ (2 * (y + 3 * x - 2 * x * y) / (3 * x)) (2 * y * (x - 1) / (3 * x)) (2 * y / 3) 0
    (by intro t; field_simp; ring)]; field_simp

/-- e₂⁻ as printed; k₂⁻ with the factor -4 where the paper prints 2 -/
theorem F1m_2 : F1m 2 x y =
    2 * (10 * x * y - 3 * x * y ^ 2 - 2 * y ^ 2 + 15 * x ^ 2 - 20 * y * x ^ 2 + 8 * x ^ 2 * y ^ 2) / (15 * Real.pi * x ^ 2) * E x
    + -4 * y * (x - 1) * (y - 5 * x + 2 * x * y) / (15 * Real.pi * x ^ 2) * K x := by
  have := Real.pi_ne_zero
  rw [F1m, key h0 hx _ (2 * (10 * x * y - 3 * x * y ^ 2 - 2 * y ^ 2 + 15 * x ^ 2 - 20 * y * x ^ 2 + 8 * x ^ 2 * y ^ 2) / (15 * x ^ 2))
    (-4 * y * (x - 1) * (y - 5 * x + 2 * x * y) / (15 * x ^ 2)) (-2 * y * (4 * x * y - 10 * x - y) / (15 * x)) (-2 * y * (3 * x * y) / (15 * x))
    (by intro t; simp only [P]; field_simp; ring)]; field_simp

theorem K_pos : 0 < K x := intervalIntegral.intervalIntegral_pos_of_pos_on
  (int_of_cont h0 hx (g := fun _ => 1 / 2) (by fun_prop))
  (fun t ht => div_pos (by norm_num) (Real.sqrt_pos.mpr (P_pos hx h0 ht))) one_pos

theorem E_pos : 0 < E x := intervalIntegral.intervalIntegral_pos_of_pos_on
  (int_of_cont h0 hx (g := fun t => (1 - x * t) / 2) (by fun_prop))
  (fun t ht => div_pos (by nlinarith [ht.1, ht.2]) (Real.sqrt_pos.mpr (P_pos hx h0 ht))) one_pos

omit h0 hx in
/-- the printed e₁⁻ (with 6xy) does not give F₁(1/2; -1/2, -1; 1; 1/2, 1) -/
theorem printed_e1m_false : F1m 1 (1/2) 1 ≠ 2 * (1 + 3 * (1/2) - 6 * (1/2) * 1) / (3 * Real.pi * (1/2)) * E (1/2)
    + 2 * 1 * ((1/2) - 1) / (3 * Real.pi * (1/2)) * K (1/2) := by
  have hE := E_pos (x := 1/2) (by norm_num) (by norm_num)
  have := Real.pi_pos
  rw [F1m_1 (by norm_num) (by norm_num)]; intro h
  have h2 : (8 / (3 * Real.pi)) * E (1/2) = 0 := by
    have := sub_eq_zero.mpr h; rw [← this]; field_simp; ring
  exact (mul_pos (by positivity) hE).ne' h2

omit h0 hx in
/-- the printed k₂⁺ (with 6x) does not give F₁(1/2; 1/2, -2; 1; 1/2, 2) -/
theorem printed_k2p_false : F1p 2 (1/2) 2 ≠ 4 * 2 * (3 * (1/2) - 2 - (1/2) * 2) / (3 * Real.pi * (1/2) ^ 2) * E (1/2)
    + 2 * (3 * (1/2) ^ 2 - 6 * (1/2) + 2 * 2 ^ 2 + (1/2) * 2 ^ 2) / (3 * Real.pi * (1/2) ^ 2) * K (1/2) := by
  have hK := K_pos (x := 1/2) (by norm_num) (by norm_num)
  have := Real.pi_pos
  rw [F1p_2 (by norm_num) (by norm_num)]; intro h
  have h2 : (8 / Real.pi) * K (1/2) = 0 := by
    have := sub_eq_zero.mpr h.symm; rw [← this]; field_simp; ring
  exact (mul_pos (by positivity) hK).ne' h2

omit h0 hx in
/-- the printed k₂⁻ (factor 2) does not give F₁(1/2; -1/2, -2; 1; 1/2, 1) -/
theorem printed_k2m_false : F1m 2 (1/2) 1 ≠
    2 * (10 * (1/2) * 1 - 3 * (1/2) * 1 ^ 2 - 2 * 1 ^ 2 + 15 * (1/2) ^ 2 - 20 * 1 * (1/2) ^ 2 + 8 * (1/2) ^ 2 * 1 ^ 2) / (15 * Real.pi * (1/2) ^ 2) * E (1/2)
    + 2 * 1 * ((1/2) - 1) * (1 - 5 * (1/2) + 2 * (1/2) * 1) / (15 * Real.pi * (1/2) ^ 2) * K (1/2) := by
  have hK := K_pos (x := 1/2) (by norm_num) (by norm_num)
  have := Real.pi_pos
  rw [F1m_2 (by norm_num) (by norm_num)]; intro h
  have h2 : (2 / (5 * Real.pi)) * K (1/2) = 0 := by
    have := sub_eq_zero.mpr h.symm; rw [← this]; field_simp; ring
  exact (mul_pos (by positivity) hK).ne' h2

end ABapp
