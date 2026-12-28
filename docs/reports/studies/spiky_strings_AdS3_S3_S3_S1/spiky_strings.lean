/-! Rigid strings on S³ x S¹ with NS-NS flux q, and section 4 of arXiv:2209.07379. x = r₂², T = r₁'² + r₂'², D = 1 - a², a = α₂,
A₁ = aω₂ + qω₃, A₂ = aω₃ + qω₂; D f₁' = w/(1-x) + A₁, D f₂' = v/x + A₂, D ψ' = u + aν; g = α/(1-α), e = αω₀². -/
open Real
namespace Spiky

/-- the equations of φ₂ and φ₃: ∂L/∂f₁' = (1-x)(aω₂ - D f₁') - q x ω₃ and ∂L/∂f₂' = x(aω₃ - D f₂') + q x ω₂ are constant -/
theorem phases (a q o2 o3 w v x D : ℝ) (hx : x ≠ 0) (h1 : 1 - x ≠ 0) (hD : D ≠ 0) :
    (1 - x) * (a * o2 - D * ((w / (1 - x) + (a * o2 + q * o3)) / D)) - q * x * o3 = -(w + q * o3) ∧
      x * (a * o3 - D * ((v / x + (a * o3 + q * o2)) / D)) + q * x * o2 = -v := by
  constructor <;> · field_simp; ring

/-- the two Virasoro constraints, K = T + Σ G f'², S = Σ G ω f', W = Σ G ω² -/
theorem virasoro (a K S W e : ℝ) (h1 : (1 + a ^ 2) * K + 2 * a * S + W = e) (h2 : a * K + S = 0) : (1 - a ^ 2) * K + W = e := by
  linear_combination h1 - 2 * a * h2

/-- the first integral. The terms with the constants of motion are negative; for q = 0 this corrects (4.22) -/
theorem first_integral (a q o2 o3 n w v u g e x T : ℝ) (hx : x ≠ 0) (h1 : 1 - x ≠ 0) (hD : 1 - a ^ 2 ≠ 0)
    (c : (1 - a ^ 2) * (T + (1 - x) * ((w / (1 - x) + (a * o2 + q * o3)) / (1 - a ^ 2)) ^ 2 + x * ((v / x + (a * o3 + q * o2)) / (1 - a ^ 2)) ^ 2
        + g * ((u + a * n) / (1 - a ^ 2)) ^ 2) + (o2 ^ 2 * (1 - x) + o3 ^ 2 * x + g * n ^ 2) = e) :
    (1 - a ^ 2) ^ 2 * T = (1 - a ^ 2) * (e - o2 ^ 2 * (1 - x) - o3 ^ 2 * x - g * n ^ 2) - (w + (a * o2 + q * o3) * (1 - x)) ^ 2 / (1 - x)
      - (v + (a * o3 + q * o2) * x) ^ 2 / x - g * (u + a * n) ^ 2 := by
  rw [← c]; field_simp; ring

/-- the leading coefficient of the cubic -/
theorem leading (a q o2 o3 : ℝ) :
    ((1 - a ^ 2) * o2 ^ 2 + (a * o2 + q * o3) ^ 2) - ((1 - a ^ 2) * o3 ^ 2 + (a * o3 + q * o2) ^ 2) = (1 - q ^ 2) * (o2 ^ 2 - o3 ^ 2) := by
  ring

/-- the shape does not depend on q. p₁ = A₁/D, p₂ = A₂/D and k fix the shape together with w/D, v/D; a₀ is the value of a without flux.
For each q the string with 1 - a² = (1-q²)(1-a₀²) and these frequencies has the same p₁, p₂, k -/
theorem same_shape (q a a0 p1 p2 k : ℝ) (hq : 1 - q ^ 2 ≠ 0) (h0 : a0 ≠ 0) (hk : p1 ^ 2 - p2 ^ 2 = a0 ^ 2 * k) (ha : a ^ 2 = q ^ 2 + (1 - q ^ 2) * a0 ^ 2) :
    1 - a ^ 2 = (1 - q ^ 2) * (1 - a0 ^ 2) ∧
    a * ((1 - a ^ 2) * (a * p1 - q * p2) / (a ^ 2 - q ^ 2)) + q * ((1 - a ^ 2) * (a * p2 - q * p1) / (a ^ 2 - q ^ 2)) = (1 - a ^ 2) * p1 ∧
    a * ((1 - a ^ 2) * (a * p2 - q * p1) / (a ^ 2 - q ^ 2)) + q * ((1 - a ^ 2) * (a * p1 - q * p2) / (a ^ 2 - q ^ 2)) = (1 - a ^ 2) * p2 ∧
    (1 - q ^ 2) * (((1 - a ^ 2) * (a * p1 - q * p2) / (a ^ 2 - q ^ 2)) ^ 2 - ((1 - a ^ 2) * (a * p2 - q * p1) / (a ^ 2 - q ^ 2)) ^ 2) = k * (1 - a ^ 2) ^ 2 := by
  have e : a ^ 2 - q ^ 2 = (1 - q ^ 2) * a0 ^ 2 := by linear_combination ha
  have hd : a ^ 2 - q ^ 2 ≠ 0 := by rw [e]; exact mul_ne_zero hq (pow_ne_zero 2 h0)
  refine ⟨by linear_combination -ha, by field_simp; ring, by field_simp; ring, ?_⟩
  field_simp
  linear_combination ((1 - q ^ 2) * (1 - a ^ 2) ^ 2 * (a ^ 2 - q ^ 2)) * hk - (k * (1 - a ^ 2) ^ 2 * (a ^ 2 - q ^ 2)) * e

/-- arXiv:1311.1794, (2.5), maps a string without flux to one with flux by σ± → (1±q)σ±, which turns a₀ into (a₀+q)/(1+a₀q). This a is not
the one of same_shape, except for a₀ = 0, q = 0 or a₀q = -2: the map does not keep the shape -/
theorem known_map (q a0 : ℝ) (hq : 1 - q ^ 2 ≠ 0) (h0 : 1 - a0 ^ 2 ≠ 0) (h : 1 + a0 * q ≠ 0) :
    1 - ((a0 + q) / (1 + a0 * q)) ^ 2 = (1 - q ^ 2) * (1 - a0 ^ 2) / (1 + a0 * q) ^ 2 ∧
      (1 - ((a0 + q) / (1 + a0 * q)) ^ 2 = (1 - q ^ 2) * (1 - a0 ^ 2) ↔ a0 * q * (2 + a0 * q) = 0) := by
  have e : 1 - ((a0 + q) / (1 + a0 * q)) ^ 2 = (1 - q ^ 2) * (1 - a0 ^ 2) / (1 + a0 * q) ^ 2 := by field_simp; ring
  refine ⟨e, ?_⟩
  rw [e, div_eq_iff (pow_ne_zero 2 h)]
  constructor
  · intro k
    have : (1 - q ^ 2) * (1 - a0 ^ 2) * (a0 * q * (2 + a0 * q)) = 0 := by linear_combination -k
    exact (mul_eq_zero.mp this).resolve_left (mul_ne_zero hq h0)
  · intro k; linear_combination (-(1 - q ^ 2) * (1 - a0 ^ 2)) * k

/-- a sharp spike, X_σ = 0, needs f₁' = f₂' = ψ' = 0 there: with a winding on S¹ (ψ' = m ≠ 0) there is none -/
theorem spike_conditions (T F1 F2 P g x : ℝ) (hT : 0 ≤ T) (hg : 0 < g) (h0 : 0 < x) (h1 : x < 1)
    (h : T + (1 - x) * F1 ^ 2 + x * F2 ^ 2 + g * P ^ 2 = 0) : T = 0 ∧ F1 = 0 ∧ F2 = 0 ∧ P = 0 := by
  have a1 : 0 ≤ (1 - x) * F1 ^ 2 := mul_nonneg (by linarith) (sq_nonneg _)
  have a2 : 0 ≤ x * F2 ^ 2 := mul_nonneg h0.le (sq_nonneg _)
  have a3 : 0 ≤ g * P ^ 2 := mul_nonneg hg.le (sq_nonneg _)
  refine ⟨by linarith, ?_, ?_, ?_⟩
  · exact pow_eq_zero_iff two_ne_zero |>.mp ((mul_eq_zero.mp (by linarith : (1 - x) * F1 ^ 2 = 0)).resolve_left (by linarith))
  · exact pow_eq_zero_iff two_ne_zero |>.mp ((mul_eq_zero.mp (by linarith : x * F2 ^ 2 = 0)).resolve_left h0.ne')
  · exact pow_eq_zero_iff two_ne_zero |>.mp ((mul_eq_zero.mp (by linarith : g * P ^ 2 = 0)).resolve_left hg.ne')

/-- at a spike the point moves with the speed of light, e = ω₂²(1-x₀) + ω₃²x₀ + gν², and then the second Virasoro constraint holds.
The momentum on S¹, ν, is free: it does not remove the spike -/
theorem spike_virasoro (a q o2 o3 n g x0 : ℝ) :
    a * (o2 ^ 2 * (1 - x0) + o3 ^ 2 * x0 + g * n ^ 2) + o2 * (-(a * o2 + q * o3) * (1 - x0)) + o3 * (-(a * o3 + q * o2) * x0) + g * n * (-(a * n)) + q * o2 * o3 = 0 := by
  ring

/-- the first integral of a string with spikes at x₀ -/
theorem spike_integral (D o2 o3 A1 A2 g n x x0 : ℝ) (hx : x ≠ 0) (h1 : 1 - x ≠ 0) :
    D * ((o2 ^ 2 * (1 - x0) + o3 ^ 2 * x0 + g * n ^ 2) - o2 ^ 2 * (1 - x) - o3 ^ 2 * x - g * n ^ 2) - (-A1 * (1 - x0) + A1 * (1 - x)) ^ 2 / (1 - x) - (-A2 * x0 + A2 * x) ^ 2 / x =
      (x - x0) * (D * (o2 ^ 2 - o3 ^ 2) - (x - x0) * (A1 ^ 2 / (1 - x) + A2 ^ 2 / x)) := by
  field_simp; ring

/-- the spikes are at the lower end of x if D(ω₂² - ω₃²) > 0, and at the upper end if it is negative -/
theorem spike_side (c B x x0 : ℝ) (hB : 0 ≤ B) (h : 0 ≤ (x - x0) * (c - (x - x0) * B)) : 0 ≤ c * (x - x0) := by
  nlinarith [mul_nonneg hB (sq_nonneg (x - x0))]

/-- without winding of φ₃, v<1/x> + A₂ = 0, a spike needs A₂ = 0, because <1/x> ≠ 1/x₀. Without flux A₂ = aω₃, so that J₂ = 0 -/
theorem spike_no_winding (A2 v I x0 : ℝ) (hI : x0 * I ≠ 1) (hs : v = -A2 * x0) (hw : v * I + A2 = 0) : A2 = 0 ∧ v = 0 := by
  have h : A2 * (1 - x0 * I) = 0 := by rw [hs] at hw; linear_combination hw
  have h2 : A2 = 0 := (mul_eq_zero.mp h).resolve_right (fun h => hI (by linarith))
  exact ⟨h2, by rw [hs, h2]; ring⟩

/-- y = 1/(1-2x), so x = (y-1)/(2y): the interval 0 < y < 1 of the paper is not on the sphere -/
theorem y_not_on_sphere (y : ℝ) (h0 : 0 < y) (h1 : y < 1) : (y - 1) / (2 * y) < 0 := div_neg_of_neg_of_pos (by linarith) (by linarith)

/-- (4.29), (4.32) and √(-2a) in (4.33): with a < 0 and all roots at most 1 the printed (4.32) allows only v₂ = 0 -/
theorem printed_roots (a y1 y2 y3 v : ℝ) (ha : a < 0) (h1 : y1 ≤ 1) (h2 : y2 ≤ 1) (h3 : y3 ≤ 1) (hv : v ^ 2 = a / 8 * ((1 - y1) * (1 - y2) * (1 - y3))) : v = 0 := by
  have p : 0 ≤ (1 - y1) * (1 - y2) * (1 - y3) := mul_nonneg (mul_nonneg (by linarith) (by linarith)) (by linarith)
  have : v ^ 2 ≤ 0 := by rw [hv]; exact mul_nonpos_of_nonpos_of_nonneg (by linarith) p
  exact pow_eq_zero_iff two_ne_zero |>.mp (le_antisymm this (sq_nonneg v))

/-- the square of (4.42), corrected: P(y) under the root and √y for y^(3/2). B2 = β₁'², c = 2v₁ + aω₂, o = aω₂ -/
theorem slope (P y D c o B2 F1 : ℝ) (hy : 1 < y) (hD : D ≠ 0) (hB : B2 * (4 * y ^ 2 * (y ^ 2 - 1)) = 2 * y * P / D ^ 2) (hF : F1 = (c * y + o) / (D * (y + 1))) (hc : c * y + o ≠ 0) :
    B2 / F1 ^ 2 = P * (y + 1) / (2 * y * (y - 1) * (c * y + o) ^ 2) := by
  have h1 : y ≠ 0 := by linarith
  have h2 : y - 1 ≠ 0 := by linarith
  have h3 : y + 1 ≠ 0 := by linarith
  have h4 : y ^ 2 - 1 ≠ 0 := by rw [show y ^ 2 - 1 = (y - 1) * (y + 1) by ring]; exact mul_ne_zero h2 h3
  have hB2 : B2 = 2 * y * P / D ^ 2 / (4 * y ^ 2 * ((y - 1) * (y + 1))) := by
    rw [eq_div_iff (mul_ne_zero (mul_ne_zero four_ne_zero (pow_ne_zero 2 h1)) (mul_ne_zero h2 h3)), ← hB]; ring
  rw [hB2, hF]; field_simp; ring

/-- the value of y₂ which the paper excludes, -aω₂/(2v₁ + aω₂), is y at a zero x₀ of f₁': it is larger than 1 for 0 < x₀ < 1/2 -/
theorem excluded_value (o x0 : ℝ) (ho : o ≠ 0) (h0 : 0 < x0) (h1 : x0 < 1 / 2) :
    -o / (2 * (-o * (1 - x0)) + o) = 1 / (1 - 2 * x0) ∧ 1 < 1 / (1 - 2 * x0) := by
  have h : 0 < 1 - 2 * x0 := by linarith
  constructor
  · rw [show 2 * (-o * (1 - x0)) + o = -o * (1 - 2 * x0) by ring]; field_simp
  · rw [lt_div_iff₀ h]; linarith

end Spiky
