/-! Finite-size giant magnons on the η-deformed AdS₅×S⁵: exact algebra behind arXiv:1406.0628, 1412.6668, 1502.00610, 1601.00127.
h is the papers' η̃ = 2η/(1-η²), W = κ², c = χ = cos²θ, s = sin²(p/2); α = ω₁ = 1, β = -v, ω₂ = u, C₂ = K. The hypergeometric
functions enter as real numbers F, G (parameter 1/2 and -1/2); their values are compared with the integrals numerically. -/
open Real
namespace MagnonEta

/-- 1406.0628, (V1) with (V2), and (roots1)-(roots4): the energy constraint times χ(1-χ)(1+h²(1-χ)) is h² times the monic quartic
with the printed symmetric functions of its roots -/
theorem quartic (v u W K h c : ℝ) (hh : h ≠ 0) (hc : c ≠ 0) (h1 : 1 - c ≠ 0) (hg : 1 + h ^ 2 * (1 - c) ≠ 0) :
    c * (1 - c) * (1 + h ^ 2 * (1 - c)) * ((1 + v ^ 2) * W - (v * W - u * K) ^ 2 / (1 - c) - K ^ 2 * (1 + h ^ 2 * (1 - c)) / c
        - (1 - c) - u ^ 2 * c / (1 + h ^ 2 * (1 - c))) =
      h ^ 2 * (c ^ 4 - (-(u ^ 2 - 1 + h ^ 2 * (W - 3) + h ^ 2 * v ^ 2 * W + h ^ 4 * K ^ 2) / h ^ 2) * c ^ 3
        + (v ^ 2 * W * (h ^ 2 * (W - 2) - 1) - 2 * K * v * h ^ 2 * W * u + (2 + 3 * h ^ 2 - u ^ 2 - (1 + 2 * h ^ 2) * W)
            + K ^ 2 * h ^ 2 * (u ^ 2 - (2 + 3 * h ^ 2))) / h ^ 2 * c ^ 2
        - (-(1 + h ^ 2) / h ^ 2 * (K ^ 2 * (1 + 3 * h ^ 2) + 2 * K * v * W * u - K ^ 2 * u ^ 2 - (W - 1) * (v ^ 2 * W - 1))) * c
        + (-(K ^ 2 * (1 + h ^ 2) ^ 2 / h ^ 2))) := by
  have a : (v * W - u * K) ^ 2 / (1 - c) * (1 - c) = (v * W - u * K) ^ 2 := div_mul_cancel₀ _ h1
  have b : K ^ 2 * (1 + h ^ 2 * (1 - c)) / c * c = K ^ 2 * (1 + h ^ 2 * (1 - c)) := div_mul_cancel₀ _ hc
  have d : u ^ 2 * c / (1 + h ^ 2 * (1 - c)) * (1 + h ^ 2 * (1 - c)) = u ^ 2 * c := div_mul_cancel₀ _ hg
  generalize (v * W - u * K) ^ 2 / (1 - c) = A at *
  generalize K ^ 2 * (1 + h ^ 2 * (1 - c)) / c = B at *
  generalize u ^ 2 * c / (1 + h ^ 2 * (1 - c)) = D at *
  have l : c * (1 - c) * (1 + h ^ 2 * (1 - c)) * ((1 + v ^ 2) * W - A - B - (1 - c) - D) =
      c * (1 - c) * (1 + h ^ 2 * (1 - c)) * ((1 + v ^ 2) * W - (1 - c)) - c * (1 + h ^ 2 * (1 - c)) * (v * W - u * K) ^ 2
        - (1 - c) * (1 + h ^ 2 * (1 - c)) * (K ^ 2 * (1 + h ^ 2 * (1 - c))) - c * (1 - c) * (u ^ 2 * c) := by
    linear_combination (-(c * (1 + h ^ 2 * (1 - c)))) * a - (1 - c) * (1 + h ^ 2 * (1 - c)) * b - c * (1 - c) * d
  rw [l]; field_simp; ring

/-- one spin: the roots are χ_η = 1+1/h², χ_p = 1-v²W, χ_m = 1-W and 0 (1412.6668, 1502.00610 (pars)) -/
theorem one_spin_roots (v W h c : ℝ) (hh : h ≠ 0) (h1 : 1 - c ≠ 0) :
    c * (1 - c) * (1 + h ^ 2 * (1 - c)) * ((1 + v ^ 2) * W - (v * W) ^ 2 / (1 - c) - (1 - c)) =
      h ^ 2 * ((1 + 1 / h ^ 2 - c) * (1 - v ^ 2 * W - c) * (c - (1 - W)) * c) := by
  field_simp; ring

/-- 1406.0628, p. 9: the definition of ε solved for χ_m -/
theorem chi_m_of_eps (e p m x : ℝ) (hp : p ≠ 0) (hx : x - m ≠ 0) (hd : x - (1 - e) * p ≠ 0) (he : e = m * (x - p) / (p * (x - m))) :
    m = x * p / (x - (1 - e) * p) * e := by
  have k : e * (p * (x - m)) = m * (x - p) := by rw [he]; field_simp
  rw [div_mul_eq_mul_div, eq_div_iff hd]; linear_combination (-1) * k

/-- 1406.0628, (v0sol), (chisol): with v₀² = cos²(p/2)/(1+h² s), χ_p0 = 1-v₀² = (1+h²)s/(1+h² s) and W₁ = -(1+h²)s -/
theorem leading_solution (h s : ℝ) (hs : 0 ≤ s) :
    1 - (1 - s) / (1 + h ^ 2 * s) = (1 + h ^ 2) * s / (1 + h ^ 2 * s) ∧
    -((1 + h ^ 2) * (1 - (1 - s) / (1 + h ^ 2 * s)) / (1 + h ^ 2 * ((1 - s) / (1 + h ^ 2 * s)))) = -((1 + h ^ 2) * s) := by
  have a : 1 + h ^ 2 * s ≠ 0 := by positivity
  have b : 1 + h ^ 2 ≠ 0 := by positivity
  have k : 1 + h ^ 2 * ((1 - s) / (1 + h ^ 2 * s)) = (1 + h ^ 2) / (1 + h ^ 2 * s) := by field_simp; ring
  have k2 : 1 - (1 - s) / (1 + h ^ 2 * s) = (1 + h ^ 2) * s / (1 + h ^ 2 * s) := by field_simp; ring
  refine ⟨k2, ?_⟩
  rw [k, k2]; field_simp

/-- 1412.6668, (Le3) in (C0): the dilaton's density is 2(χ-χ_m)/(1-v²) -/
theorem dilaton_density (v W c : ℝ) (hv : 1 - v ^ 2 ≠ 0) :
    W + ((1 + v ^ 2) * W - 2 * (1 - c)) / (1 - v ^ 2) = 2 * (c - (1 - W)) / (1 - v ^ 2) := by
  field_simp; ring

/-- 1412.6668, the equation for p: the density of the angle, v(W/(1-χ)-1)/(1-v²), is not negative for 0 ≤ v < 1 on χ_m ≤ χ < 1.
The printed K(1-ε)-Π(n,1-ε) with n > 0 is negative -/
theorem angle_density_nonneg (v W c : ℝ) (h0 : 0 ≤ v) (hv : v < 1) (hm : 1 - W ≤ c) (hc : c < 1) :
    0 ≤ v * (W / (1 - c) - 1) / (1 - v ^ 2) := by
  have a : 0 < 1 - c := by linarith
  have b : 0 < 1 - v ^ 2 := by nlinarith
  have d : 0 ≤ W / (1 - c) - 1 := by rw [sub_nonneg, le_div_iff₀ a]; linarith
  positivity

/-- 1502.00610, (c3prs): the two parts of the primary scalar's density over χ^(j/2), from (c3pri) and (ecs) -/
theorem primary_density (v W c j : ℝ) (hv : 1 - v ^ 2 ≠ 0) (hj : 1 + j ≠ 0) :
    (j - 1) / (j + 1) * W + (2 - (1 + v ^ 2) * W - 2 * c) / (1 - v ^ 2) =
      2 / (1 - v ^ 2) * ((1 - W + j * (1 - v ^ 2 * W)) / (1 + j) - c) := by
  have : j + 1 ≠ 0 := by rwa [add_comm]
  field_simp; ring

/-- 1601.00127, (fcd) at j = 1: the factor of E is -(4+5h²+2h⁴-h²(3+2h²)cos p); (fcd1) prints it with one more factor 4 -/
theorem fcd_at_one (h x : ℝ) :
    4 + h ^ 2 * (6 - 1 + 2 * h ^ 2 - (2 + 1 + 2 * h ^ 2) * x) = 4 + 5 * h ^ 2 + 2 * h ^ 4 - h ^ 2 * (3 + 2 * h ^ 2) * x := by ring

/-- the factor 4 cannot be absorbed: the two expressions differ for every h and |cos p| ≤ 1 -/
theorem fcd1_differs (h x : ℝ) (hx : x ≤ 1) :
    4 * (4 + 5 * h ^ 2 + 2 * h ^ 4 - h ^ 2 * (3 + 2 * h ^ 2) * x) ≠ 4 + 5 * h ^ 2 + 2 * h ^ 4 - h ^ 2 * (3 + 2 * h ^ 2) * x := by
  have a : 0 ≤ h ^ 2 * (3 + 2 * h ^ 2) * (1 - x) := mul_nonneg (by positivity) (by linarith)
  have b := sq_nonneg h
  intro k; nlinarith

/-- 1601.00127, (appj): the terms with f of the first part, g = Γ(j/2-1), r = √(1+h²), equal the last term, Γ(1+j/2) = (j/2)(j/2-1)g.
The common factor ((1+h²)/(h²+csc²(p/2)))^((1+j)/2)/Γ((3+j)/2) is left out; cot²(p/2)/(h²+csc²(p/2)) = (1-s)/(1+h² s) -/
theorem appj_f_twice (g F G h s j r : ℝ) (hh : h ≠ 0) (hs : 0 ≤ s) (hr : 0 < r) (hr2 : r ^ 2 = 1 + h ^ 2) :
    g * (2 * (1 + h ^ 2 * s)) * ((1 + h ^ 2) * (h ^ 2 * ((2 - j) * j * ((1 - s) / (1 + h ^ 2 * s)))) * G
        + j * (-(h ^ 2 * ((2 - j) * ((1 - s) / (1 + h ^ 2 * s))))
            + h ^ 4 * ((1 - s) / (1 + h ^ 2 * s)) * ((j - 2) * ((1 - s) / (1 + h ^ 2 * s)))) * F) / (h ^ 2 * r ^ 3) =
      8 * (j / 2 * (j / 2 - 1) * g) * (1 - s) * (2 * F / (2 * (1 + h ^ 2 * s)) - G) / r := by
  have a : 1 + h ^ 2 * s ≠ 0 := by positivity
  have r3 : r ^ 3 = (1 + h ^ 2) * r := by rw [← hr2]; ring
  have b : 1 + h ^ 2 ≠ 0 := by positivity
  have hr' := hr.ne'
  rw [r3]; field_simp; ring

/-- Γ(1+x) = x(x-1)Γ(x-1), used in `appj_f_twice` with x = j/2 -/
theorem gamma_step (x : ℝ) (h0 : x ≠ 0) (h1 : x - 1 ≠ 0) : Gamma (1 + x) = x * (x - 1) * Gamma (x - 1) := by
  rw [add_comm, Gamma_add_one h0]
  have := Gamma_add_one h1
  rw [sub_add_cancel] at this
  rw [this]; ring

/-- 1601.00127, (upr) at j = 1: 1/Γ((j-1)/2) = 0, so the undeformed primary scalar with j = 1 vanishes (Mathlib has Γ(0) = 0 and 1/0 = 0;
the statement is therefore about the limit) -/
theorem upr_at_one : Filter.Tendsto (fun x : ℝ => (Gamma x)⁻¹) (nhdsWithin 0 {0}ᶜ) (nhds 0) := by
  have e : ∀ x ∈ ({0}ᶜ : Set ℝ), (Gamma x)⁻¹ = x * (Gamma (x + 1))⁻¹ := by
    intro x hx
    have hx' : x ≠ 0 := hx
    rw [Gamma_add_one hx', mul_inv, ← mul_assoc, mul_inv_cancel₀ hx', one_mul]
  have c : ContinuousAt (fun x : ℝ => x * (Gamma (x + 1))⁻¹) 0 := by
    have d : ContinuousAt Gamma ((0:ℝ) + 1) := by
      refine (differentiableAt_Gamma ?_).continuousAt
      intro m hm
      have : (0:ℝ) ≤ m := Nat.cast_nonneg m
      linarith
    have d' : ContinuousAt (fun x : ℝ => Gamma (x + 1)) 0 := ContinuousAt.comp (g := Gamma) (f := fun x : ℝ => x + 1) d (by fun_prop)
    exact continuousAt_id.mul (d'.inv₀ (by simp))
  have t := c.tendsto
  simp only [zero_mul] at t
  exact (t.mono_left nhdsWithin_le_nhds).congr' (Filter.eventuallyEq_of_mem self_mem_nhdsWithin fun x hx => (e x hx).symm)

/-- the undeformed primary scalar with j = 2: the derivative of √(χ(χ_p-χ)(χ-χ_m)) relates the moments of χ^(3/2), χ^(1/2) and χ^(-1/2) -/
theorem moment_relation (p m c : ℝ) (h0 : 0 < c) (h1 : c < p) (h2 : m < c) :
    HasDerivAt (fun c : ℝ => √(c * ((p - c) * (c - m))))
      ((-3 * c ^ 2 + 2 * (p + m) * c - p * m) / (2 * √(c * ((p - c) * (c - m))))) c := by
  have pos : 0 < c * ((p - c) * (c - m)) := mul_pos h0 (mul_pos (by linarith) (by linarith))
  have i := hasDerivAt_id' c
  have d := i.mul ((i.const_sub p).mul (i.sub_const m))
  refine (d.sqrt pos.ne').congr_deriv ?_
  congr 1
  simp only [Pi.mul_apply]; ring

/-- hence, with M₀, M₂, M₄ the moments of χ^(-1/2), χ^(1/2), χ^(3/2): (χ_m+2χ_p)/3 M₂ - M₄ = χ_m(χ_p M₀ - M₂)/3, which is
(2/3) χ_m √χ_p (K(1-ε)-E(1-ε)) and starts with ε log ε. (upr) has a pole at j = 2 -/
theorem primary_two (p m M0 M2 M4 : ℝ) (k : -3 * M4 + 2 * (p + m) * M2 - p * m * M0 = 0) :
    (m + 2 * p) / 3 * M2 - M4 = m * (p * M0 - M2) / 3 := by linarith

end MagnonEta
