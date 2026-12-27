/-! The primary scalar with j = 1 for finite-size giant magnons on R×S³ (arXiv:1107.2645, 1212.3485, 1304.2139): its χ-integral is
elementary. With A = 2-(1+v²)W and B = 1-u², ∫ (A-2Bχ)/√((χ_p-χ)(χ-χ_m)) dχ = π u², and the term with the energy density has
the factor 2∫cosh⁻³ - ∫cosh⁻¹ = 0. So 𝒞₁ is proportional to u²: exactly 0 for one spin, at every size. 1304.2139, (pr1u), prints
a term of order ε². -/
open MeasureTheory Set
namespace MagnonPrimary

noncomputable def R (p m x : ℝ) : ℝ := (p - x) * (x - m)

lemma R_pos {p m x : ℝ} (h : x ∈ Ioo m p) : 0 < R p m x := mul_pos (by linarith [h.2]) (by linarith [h.1])

lemma deriv_arcsin {p m x : ℝ} (h : x ∈ Ioo m p) :
    HasDerivAt (fun x : ℝ => Real.arcsin ((2 * x - (p + m)) / (p - m))) (1 / √(R p m x)) x := by
  have hd : 0 < p - m := by linarith [h.1, h.2]
  have d : HasDerivAt (fun x : ℝ => (2 * x - (p + m)) / (p - m)) (2 / (p - m)) x := by
    simpa using (((hasDerivAt_id' x).const_mul (2:ℝ)).sub_const (p + m)).div_const (p - m)
  have lo : -1 < (2 * x - (p + m)) / (p - m) := by rw [lt_div_iff₀ hd]; linarith [h.1]
  have hi : (2 * x - (p + m)) / (p - m) < 1 := by rw [div_lt_iff₀ hd]; linarith [h.2]
  have a := HasDerivAt.comp (h₂ := Real.arcsin) x (Real.hasDerivAt_arcsin lo.ne' hi.ne) d
  have e : √(1 - ((2 * x - (p + m)) / (p - m)) ^ 2) = 2 / (p - m) * √(R p m x) := by
    rw [show 1 - ((2 * x - (p + m)) / (p - m)) ^ 2 = (2 / (p - m)) ^ 2 * R p m x by unfold R; field_simp; ring,
      Real.sqrt_mul (by positivity), Real.sqrt_sq (by positivity)]
  have hs := (Real.sqrt_pos.mpr (R_pos h)).ne'
  refine a.congr_deriv ?_
  rw [e]; field_simp

lemma deriv_sqrt {p m x : ℝ} (h : x ∈ Ioo m p) :
    HasDerivAt (fun x : ℝ => √(R p m x)) ((p + m - 2 * x) / (2 * √(R p m x))) x := by
  have d : HasDerivAt (fun x : ℝ => R p m x) (p + m - 2 * x) x := by
    have a := ((hasDerivAt_id' x).const_sub p).mul ((hasDerivAt_id' x).sub_const m)
    refine a.congr_deriv ?_
    simp; ring
  exact d.sqrt (R_pos h).ne'

lemma int0 {p m : ℝ} (h : m < p) : IntervalIntegrable (fun x => 1 / √(R p m x)) volume m p := by
  refine intervalIntegral.intervalIntegrable_deriv_of_nonneg (g := fun x : ℝ => Real.arcsin ((2 * x - (p + m)) / (p - m))) ?_ ?_ ?_
  · exact (Real.continuous_arcsin.comp (by fun_prop)).continuousOn
  · intro x hx; rw [min_eq_left h.le, max_eq_right h.le] at hx; exact deriv_arcsin hx
  · intro x _; positivity

theorem moment0 {p m : ℝ} (h : m < p) : ∫ x in m..p, 1 / √(R p m x) = Real.pi := by
  have hd : p - m ≠ 0 := by linarith
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le h.le
    (f := fun x : ℝ => Real.arcsin ((2 * x - (p + m)) / (p - m)))
    ((Real.continuous_arcsin.comp (by fun_prop)).continuousOn) (fun x hx => deriv_arcsin hx) (int0 h)]
  rw [show (2 * p - (p + m)) / (p - m) = 1 by field_simp; ring, show (2 * m - (p + m)) / (p - m) = -1 by field_simp; ring,
    Real.arcsin_one, Real.arcsin_neg_one]; ring

lemma intc {p m : ℝ} (h : m < p) {f : ℝ → ℝ} (hf : Continuous f) : IntervalIntegrable (fun x => f x * (1 / √(R p m x))) volume m p :=
  (int0 h).continuousOn_mul hf.continuousOn

theorem moment1 {p m : ℝ} (h : m < p) : ∫ x in m..p, x * (1 / √(R p m x)) = Real.pi * (p + m) / 2 := by
  have z : ∫ x in m..p, (p + m - 2 * x) / 2 * (1 / √(R p m x)) = 0 := by
    rw [intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le h.le (f := fun x => √(R p m x))
      (by unfold R; fun_prop) (fun x hx => (deriv_sqrt hx).congr_deriv (by field_simp)) (intc h (by fun_prop))]
    simp [R]
  have s : ∀ x, x * (1 / √(R p m x)) = (p + m) / 2 * (1 / √(R p m x)) - (p + m - 2 * x) / 2 * (1 / √(R p m x)) := by intro x; ring
  simp_rw [s]
  rw [intervalIntegral.integral_sub ((int0 h).const_mul _) (intc h (by fun_prop)), z, intervalIntegral.integral_const_mul, moment0 h]
  ring

/-- the χ-integral for j = 1: π u² -/
theorem primary1 {v u W p m : ℝ} (h : m < p) (hu : 1 - u ^ 2 ≠ 0) (hs : p + m = (2 - (1 + v ^ 2) * W - u ^ 2) / (1 - u ^ 2)) :
    ∫ x in m..p, ((2 - (1 + v ^ 2) * W) - 2 * (1 - u ^ 2) * x) * (1 / √(R p m x)) = Real.pi * u ^ 2 := by
  have s : ∀ x, ((2 - (1 + v ^ 2) * W) - 2 * (1 - u ^ 2) * x) * (1 / √(R p m x)) =
      (2 - (1 + v ^ 2) * W) * (1 / √(R p m x)) - 2 * (1 - u ^ 2) * (x * (1 / √(R p m x))) := by intro x; ring
  simp_rw [s]
  rw [intervalIntegral.integral_sub ((int0 h).const_mul _) ((intc h (f := fun x => x) continuous_id).const_mul _), intervalIntegral.integral_const_mul,
    intervalIntegral.integral_const_mul, moment0 h]
  have e : (1 - u ^ 2) * (p + m) = 2 - (1 + v ^ 2) * W - u ^ 2 := by rw [hs, mul_div_cancel₀ _ hu]
  rw [moment1 h]; linear_combination -Real.pi * e

/-- one spin: 0 at every size -/
theorem primary1_one_spin {v W p m : ℝ} (h : m < p) (hs : p + m = 2 - (1 + v ^ 2) * W) :
    ∫ x in m..p, ((2 - (1 + v ^ 2) * W) - 2 * x) * (1 / √(R p m x)) = 0 := by
  have := primary1 (v := v) (u := 0) (W := W) h (by norm_num) (by rw [hs]; norm_num)
  simpa using this

/-- the printed bracket of (pr1u), 3 s + sin(3p/2) + J(1+cos p), is not 0: positive for 0 < s = sin(p/2) < 1, J ≥ 0 -/
theorem pr1u_bracket_pos {s J : ℝ} (h0 : 0 < s) (h1 : s < 1) (hJ : 0 ≤ J) :
    0 < 3 * s + (3 * s - 4 * s ^ 3) + J * (1 + (1 - 2 * s ^ 2)) := by
  have a : s ^ 2 < 1 := by nlinarith
  have b : 0 ≤ J * (1 + (1 - 2 * s ^ 2)) := mul_nonneg hJ (by nlinarith)
  nlinarith [mul_pos h0 (sub_pos.mpr a)]

end MagnonPrimary
