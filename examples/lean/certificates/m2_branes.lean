/-!
# M2-branes in a generic background and in AdS4 x S7 and AdS7 x S4

The algebra behind hep-th/0507149 and hep-th/0309215 (P. Bozhilov). `s = sn^2` and the derivative of `sn u` is `sqrt((1 - s)(1 - m s))` for the
modulus `k^2 = m`.
-/
namespace M2Branes

/-- The third constraint of hep-th/0507149, `-(G_02 - l1 G_12 - l2 G_22)`, for one isometry direction with metric `g`, `h`, `k` along `(mu mu)`, `(mu a)`, `(a a)`:
the last term has a minus sign. -/
theorem third_constraint (g h k a b c z l1 l2 : ℝ) :
    -((a * h * z + a * c * g) - l1 * (b * h * z + b * c * g) - l2 * (k * z ^ 2 + 2 * c * h * z + c ^ 2 * g)) =
      l2 * k * z ^ 2 + (l2 * c - (a - l1 * b - l2 * c)) * h * z - c * (a - l1 * b - l2 * c) * g := by
  ring

/-- The constraint (Ia): `G_00 = 0` relates the densities of `E`, `S` and `J`. For the integrals over an area `V`, `j^2` is `J^2/V`. -/
theorem null_membrane (t b p c2 s2 L B l0 V : ℝ) (hl : l0 ≠ 0) (hL : L ≠ 0) (hB : B ≠ 0) (hV : V ≠ 0)
    (h : -(t ^ 2 * c2) + b ^ 2 * s2 + B ^ 2 * p ^ 2 = 0) :
    t * (V * (L ^ 2 * t * c2 / (2 * l0))) =
      b * (V * (L ^ 2 * b * s2 / (2 * l0))) + 2 * l0 / (L ^ 2 * B ^ 2) * ((V * (L ^ 2 * B ^ 2 * p / (2 * l0))) ^ 2 / V) := by
  field_simp
  linear_combination -h

/-- The first solution at fixed `alpha`: `tanh rho = sn` gives `rho'^2 = (1 - m s)/(1 - s)`; the constraint is `cosh^2 - q sinh^2 = (1 - q s)/(1 - s)` with
`q = (L3/L0)^2 sin^2`. So `m = q`, and the printed `1 - q` is the complementary modulus. -/
theorem first_modulus (m q s : ℝ) (h0 : 0 < s) (h1 : s < 1) (h : (1 - m * s) / (1 - s) = 1 / (1 - s) - q * (s / (1 - s))) : m = q := by
  have h2 : 1 - s ≠ 0 := by intro h3; linarith
  field_simp at h
  have h4 : s * (m - q) = 0 := by linarith
  rcases mul_eq_zero.mp h4 with h5 | h5
  · linarith
  · linarith

/-- The second solution, `tanh^2 rho = s/(1 + k)`: the constraint `rho'^2 = 1 - k sinh^2 rho` holds for `m = 1/(1 + k)`. -/
theorem second_modulus (k s : ℝ) (hk : 0 < k) (h0 : 0 ≤ s) (h1 : s < 1) :
    (1 - s) * (1 - 1 / (1 + k) * s) / (1 - s / (1 + k)) ^ 2 = 1 - k * (s / (1 + k) / (1 - s / (1 + k))) := by
  have h2 : 1 + k ≠ 0 := by positivity
  have h3 : 1 + k - s ≠ 0 := by intro h4; linarith
  have h5 : 1 - s / (1 + k) = (1 + k - s) / (1 + k) := by field_simp
  have h6 : 1 - 1 / (1 + k) * s = (1 + k - s) / (1 + k) := by field_simp
  rw [h5, h6]
  field_simp
  ring

/-- The general solution: `(d cosh rho/d sigma)^2` factorises with `A^2 (A^2 - 1) = q^2`. -/
theorem general_roots (c A q : ℝ) (h : A ^ 2 * (A ^ 2 - 1) = q ^ 2) :
    c ^ 2 * (c ^ 2 - 1) - q ^ 2 = (c ^ 2 - A ^ 2) * (c ^ 2 + A ^ 2 - 1) := by
  linear_combination h

/-- The factor of the bracket in the energy of the general solution: `int du/cn^2` has the prefactor `1/(1 - k^2)`, and with `k^2 = (A^2 - 1)/(2 A^2 - 1)`
and `C^2 K^2 = L^2 t^2 (2 A^2 - 1)` the factor is `pi C K^2/(l0 t)`, twice the printed one. -/
theorem energy_factor (A2 C K L t l0 p : ℝ) (hA : 1 ≤ A2) (hC : C ≠ 0) (ht : t ≠ 0) (hl : l0 ≠ 0) (h : C ^ 2 * K ^ 2 = L ^ 2 * t ^ 2 * (2 * A2 - 1)) :
    p * L ^ 2 * t / l0 * (A2 / C) / (1 - (A2 - 1) / (2 * A2 - 1)) = p * C * K ^ 2 / (l0 * t) := by
  have h1 : 2 * A2 - 1 ≠ 0 := by intro h2; linarith
  have h3 : A2 ≠ 0 := by intro h2; linarith
  have h4 : 1 - (A2 - 1) / (2 * A2 - 1) = A2 / (2 * A2 - 1) := by
    rw [eq_div_iff h1, sub_mul, div_mul_cancel₀ _ h1]; ring
  rw [h4]
  field_simp
  linear_combination -p * h

/-- Linear gauges of hep-th/0309215: a momentum `P = g x/(2 l0)`, `x = L_0 - l^i L_i`, that is constant while the metric component `g` changes is zero. -/
theorem linear_gauge (g1 g2 x l0 : ℝ) (hl : l0 ≠ 0) (hg : g1 ≠ g2) (h : g1 * x / (2 * l0) = g2 * x / (2 * l0)) : x = 0 := by
  field_simp at h
  have h1 : (g1 - g2) * x = 0 := by linarith
  exact (mul_eq_zero.mp h1).resolve_left (sub_ne_zero.mpr hg)

/-- The first integrals of two coordinates solve the constraint: `K_1 y_1^2 + K_2 y_2^2 = U`. -/
theorem first_integrals (K1 K2 U D a1 y1 y2 : ℝ) (h1 : K1 ≠ 0) (h2 : K2 ≠ 0) (e1 : (K1 * y1) ^ 2 = K1 * (-(2 * a1 * y1) - D / K2))
    (e2 : (K2 * y2) ^ 2 = D + K2 * (U + 2 * a1 * y1)) : K1 * y1 ^ 2 + K2 * y2 ^ 2 = U := by
  have f1 : K1 * y1 ^ 2 = -(2 * a1 * y1) - D / K2 := by
    apply mul_left_cancel₀ h1; linear_combination e1
  have f2 : K2 * y2 ^ 2 = D / K2 + (U + 2 * a1 * y1) := by
    apply mul_left_cancel₀ h2; rw [mul_add, mul_div_cancel₀ _ h2]; linear_combination e2
  rw [f1, f2]; ring

/-- (3.24) from `F_1 = -4 D_4`: the term with `p_2^2 + p_3^2` has a minus sign. `v = l0/(2 pi)^2`, `w = (l_p R)^6 (l0 T)^2 [..] sinh^2`. -/
theorem radial_integral (d v E2 p2 c2 s2 w : ℝ) :
    -4 * (d - v ^ 2 * (E2 / c2 - 2 * p2 / s2) - 16 * w) = (2 * v) ^ 2 * (E2 / c2 - 2 * p2 / s2) + 2 ^ 6 * w - 4 * d := by
  ring

/-- `E = p_2 D_23/D_03` and `E = -p_3 D_23/D_02` follow from `L_i . p = 0`, `i = 1, 2`. -/
theorem charges_from_windings (E p2 p3 a0 a2 a3 b0 b2 b3 : ℝ) (h1 : -(a0 * E) + a2 * p2 + a3 * p3 = 0) (h2 : -(b0 * E) + b2 * p2 + b3 * p3 = 0) :
    E * (a0 * b3 - a3 * b0) = p2 * (a2 * b3 - a3 * b2) ∧ E * (a0 * b2 - a2 * b0) = -(p3 * (a2 * b3 - a3 * b2)) := by
  constructor
  · linear_combination -b3 * h1 + a3 * h2
  · linear_combination -b2 * h1 + a2 * h2

end M2Branes
