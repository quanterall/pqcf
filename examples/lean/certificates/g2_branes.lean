/-!
# Membranes on a G2 manifold and the strings and D2-branes of its type IIA reduction

The algebra behind hep-th/0511253 and hep-th/0605157 (P. Bozhilov). `l = 3 r_0/2`;
`A^2 = (r - l)(r + 3l)/12`, `B^2 = (r + l)(r - 3l)/12`, `C^2 = (r^2 - 9l^2)/(r^2 - l^2)`, `D = r/3`.
-/
namespace G2Branes

/-- The `D` equation of the first-order system of G2 holonomy, `C D' = (A^2 + B^2 - D^2)/(2AB)`, squared. -/
theorem d_equation (r l : ℝ) (h : r ^ 2 - l ^ 2 ≠ 0) :
    9 * ((r - l) * (r + 3 * l) / 12 + (r + l) * (r - 3 * l) / 12 - r ^ 2 / 9) ^ 2 =
      4 * ((r - l) * (r + 3 * l) / 12) * ((r + l) * (r - 3 * l) / 12) * ((r ^ 2 - 9 * l ^ 2) / (r ^ 2 - l ^ 2)) := by
  field_simp
  ring

/-- The circle `q C g^6`: its first-order equation `q C C' = (q C)^2/4 (1/B^2 - 1/A^2)`, with `C C' = 8 l^2 r/(r^2 - l^2)^2`,
holds only for `q = 2l/3 = r_0`. So the coefficient of `(g^6)^2` is `r_0^2 C^2`, not `r_0 C^2`. -/
theorem circle_size (q r l : ℝ) (hq : q ≠ 0) (hl : 0 < l) (hr : 3 * l < r)
    (h : q * (8 * l ^ 2 * r / (r ^ 2 - l ^ 2) ^ 2) =
      q ^ 2 * ((r ^ 2 - 9 * l ^ 2) / (r ^ 2 - l ^ 2)) / 4 *
        (1 / ((r + l) * (r - 3 * l) / 12) - 1 / ((r - l) * (r + 3 * l) / 12))) :
    q = 2 * l / 3 := by
  have h1 : r - l ≠ 0 := by intro h0; linarith
  have h2 : r + l ≠ 0 := by intro h0; linarith
  have h3 : r - 3 * l ≠ 0 := by intro h0; linarith
  have h4 : r + 3 * l ≠ 0 := by intro h0; linarith
  have h5 : r ≠ 0 := by intro h0; linarith
  have h6 : r ^ 2 - l ^ 2 ≠ 0 := by
    have : r ^ 2 - l ^ 2 = (r - l) * (r + l) := by ring
    rw [this]; exact mul_ne_zero h1 h2
  have e : q ^ 2 * ((r ^ 2 - 9 * l ^ 2) / (r ^ 2 - l ^ 2)) / 4 *
        (1 / ((r + l) * (r - 3 * l) / 12) - 1 / ((r - l) * (r + 3 * l) / 12)) =
      q ^ 2 * (12 * l * r) / (r ^ 2 - l ^ 2) ^ 2 := by
    have k1 : r ^ 2 - l ^ 2 = (r - l) * (r + l) := by ring
    have k2 : r ^ 2 - 9 * l ^ 2 = (r - 3 * l) * (r + 3 * l) := by ring
    rw [k1, k2]
    field_simp
    ring
  rw [e] at h
  field_simp at h
  linarith

/-- The turning points of a brane that rotates in two angles: with `r_1 + r_2 = 2l (b - a)/(a + b)` the potential
`a (A(r_1)^2 - A(r)^2) + b (B(r_1)^2 - B(r)^2)` is `(a + b)(r_1 - r)(r - r_2)/12`. -/
theorem turning_points (a b l r r1 r2 : ℝ) (h : (a + b) * (r1 + r2) = 2 * l * (b - a)) :
    a * ((r1 - l) * (r1 + 3 * l) / 12 - (r - l) * (r + 3 * l) / 12) +
      b * ((r1 + l) * (r1 - 3 * l) / 12 - (r + l) * (r - 3 * l) / 12) =
      (a + b) * (r1 - r) * (r - r2) / 12 := by
  linear_combination ((r1 - r) / 12) * h

/-- The cubic of the fifth membrane: its coefficients contain `x = L_1^psi/L_1^-`, not `L_1^psi` alone. -/
theorem fifth_cubic (p m l t : ℝ) (hm : m ≠ 0) :
    m ^ 2 * ((t - l) * (t + 3 * l) / 12) * ((t - l) * (t + l)) + (4 * l / 3) ^ 2 * p ^ 2 * ((t - 3 * l) * (t + 3 * l)) =
      m ^ 2 * (t + 3 * l) / 12 *
        (t ^ 3 - l * t ^ 2 - l ^ 2 * (1 - 64 / 3 * (p / m) ^ 2) * t + l ^ 3 * (1 - 64 * (p / m) ^ 2)) := by
  field_simp
  ring

/-- The quadratic of the second D2-brane, `K_rr ~ a A^2 + b B^2`: the linear term is `+ 2l (a - b)/(a + b) t`. -/
theorem second_quadratic (a b l t : ℝ) (h : a + b ≠ 0) :
    a * ((t - l) * (t + 3 * l) / 12) + b * ((t + l) * (t - 3 * l) / 12) =
      (a + b) / 12 * (t ^ 2 + 2 * l * ((a - b) / (a + b)) * t - 3 * l ^ 2) := by
  field_simp
  ring

/-- The fourth D2-brane: `v^2 = L^2 (A^2 + B^2) + d D^2` at `r_1` gives `r_1^2 = 9 (2 v^2 + L^2 l^2)/(3 L^2 + 2 d)`. -/
theorem fourth_turning_point (v2 L2 d l r1 : ℝ) (h : 3 * L2 + 2 * d ≠ 0)
    (hv : v2 = L2 * ((r1 - l) * (r1 + 3 * l) / 12 + (r1 + l) * (r1 - 3 * l) / 12) + d * (r1 ^ 2 / 9)) :
    r1 ^ 2 = 9 * (2 * v2 + L2 * l ^ 2) / (3 * L2 + 2 * d) := by
  rw [eq_div_iff h, hv]
  ring

/-- The third and seventh membranes: `E^2 - P^2 = k^2 (1 - e)/(1 - 2e)^2` with `e = 8 l^2/r_1^2`, because the mean of `C^2` is
`1 - 2e`. The next term is `+ 3e`: the relation is `E^2 - P^2 > k^2`, against the printed minus sign. -/
theorem next_term_positive (e : ℝ) (h0 : 0 < e) (h1 : e < 1 / 2) :
    1 + 3 * e < (1 - e) / (1 - 2 * e) ^ 2 := by
  have h2 : 0 < 1 - 2 * e := by linarith
  rw [lt_div_iff₀ (by positivity)]
  nlinarith [mul_pos (pow_pos h0 2) (show (0 : ℝ) < 2 - 3 * e by linarith)]

/-- The first D2-brane: the limits of `E`, `P_1`, `P_2` give the factor `24 = 2^3 3`, not `2^3/3^5`; `a = pi^2 T_D2`, `s = L_+^2 + L_-^2`,
`N = L1^2 E^2 - (L1.P)^2`. -/
theorem first_d2_relation (E2 P2 a M N s v2 Q : ℝ) (hs : s ≠ 0) (hE : E2 - P2 = 12 * a ^ 2 * M * v2 / s)
    (hQ : Q = 2 * s * (3 * a ^ 2 * M * v2 ^ 2 / s ^ 3)) (hN : M * E2 = N) :
    E2 * (E2 - P2) ^ 2 = 2 ^ 3 * 3 * a ^ 2 * N * Q := by
  rw [hE, hQ, ← hN]
  field_simp
  ring

/-- The eighth membrane: with `P^2 = (4a)^2 v^4/(3 s^2)` and `E^2 - P^2 = (64/3) a^2 v^2/s` the factor is `256/3`, not `128/3`;
`a = pi^2 T_2 l_11^3 l L`. -/
theorem eighth_relation (D a s v2 Q : ℝ) (hs : s ≠ 0) (hD : D = 64 / 3 * a ^ 2 * v2 / s)
    (hQ : Q = (4 * a) ^ 2 * v2 ^ 2 / (3 * s ^ 2)) : D ^ 2 = 256 / 3 * a ^ 2 * Q := by
  rw [hD, hQ]
  field_simp
  ring

/-- Strings and D2-branes that rotate in `phi_1`, `phi_2`: the momenta `P = 2 I G L` and `s = 2 L.G.L` give the printed quadratic form over
`Delta = 3 - c1^2 - c2^2 - c1^2 c2^2`. -/
theorem two_momenta (c1 c2 x y i : ℝ) :
    (3 - c2 ^ 2) * (2 * i * ((1 - c1 ^ 2 / 3) * x + 2 / 3 * c1 * c2 * y)) ^ 2 +
        (3 - c1 ^ 2) * (2 * i * ((1 - c2 ^ 2 / 3) * y + 2 / 3 * c1 * c2 * x)) ^ 2 -
        4 * (2 * i * ((1 - c1 ^ 2 / 3) * x + 2 / 3 * c1 * c2 * y)) * (2 * i * ((1 - c2 ^ 2 / 3) * y + 2 / 3 * c1 * c2 * x)) * c1 * c2 =
      (3 - c1 ^ 2 - c2 ^ 2 - c1 ^ 2 * c2 ^ 2) * (4 * i ^ 2) *
        ((1 - c1 ^ 2 / 3) * x ^ 2 + (1 - c2 ^ 2 / 3) * y ^ 2 + 4 / 3 * c1 * c2 * x * y) := by
  ring

/-! ## Angles that are kept constant

`A^2 + B^2 = (r^2 - 3 l^2)/6`, `A^2 - B^2 = l r/3`, `D^2 = r^2/9`.  An equation of motion of a constant angle must hold for all `r`
that the brane reaches.  It is enough to use it at `r = 4l, 5l, 6l`. -/

/-- `theta_2`, for rotation in `theta_1` and `phi_2`: `c`, `s` = cos, sin of `theta_2`, `k = theta_1' sin psi_1`, `w = phi_2'`. Only `c = 0` or `s = 0` is possible -/
theorem theta_phi_angle (c s w k l : ℝ) (hl : 0 < l) (hw : w ≠ 0)
    (h : ∀ r, 3 * l < r → c * (((r ^ 2 - 3 * l ^ 2) / 6 - r ^ 2 / 9) * s * w - l * r / 3 * k) = 0) : c = 0 ∨ s = 0 := by
  have h4 := h (4 * l) (by linarith)
  have h5 := h (5 * l) (by linarith)
  have e : l ^ 2 * w * (c * s) = 0 := by linear_combination (-90 / 29) * h4 + (72 / 29) * h5
  have hl2 : l ^ 2 * w ≠ 0 := mul_ne_zero (pow_ne_zero 2 hl.ne') hw
  exact mul_eq_zero.mp ((mul_eq_zero.mp e).resolve_left hl2)

/-- `phi_1` is fixed while `theta_1` moves: its momentum changes with `theta_1`, unless `c2 = cos theta_2 = 0` and `e s2 = 0`, `e = cos psi_1` -/
theorem fixed_phi (c1 s1 c2 s2 e l : ℝ) (hl : 0 < l) (h1 : c1 ≠ 0) (h2 : s1 ≠ 0)
    (h : ∀ r, 3 * l < r → l * r / 3 * e * c1 * s2 - r ^ 2 / 9 * s1 * c2 = 0) : c2 = 0 ∧ e * s2 = 0 := by
  have h4 := h (4 * l) (by linarith)
  have h6 := h (6 * l) (by linarith)
  have hl2 : l ^ 2 ≠ 0 := pow_ne_zero 2 hl.ne'
  constructor
  · have e1 : (l ^ 2 * s1) * c2 = 0 := by linear_combination (9 / 8) * h4 - (3 / 4) * h6
    exact (mul_eq_zero.mp e1).resolve_left (mul_ne_zero hl2 h2)
  · have e2 : (l ^ 2 * c1) * (e * s2) = 0 := by linear_combination (9 / 4) * h4 - h6
    exact (mul_eq_zero.mp e2).resolve_left (mul_ne_zero hl2 h1)

/-- `theta_1` and `theta_2`, for rotation in `phi_1` and `phi_2` with velocities `u`, `v`: both angles are `pi/2`, or both are at a pole -/
theorem phi_phi_angles (c1 s1 c2 s2 e u v l : ℝ) (hl : 0 < l) (hu : u ≠ 0) (hv : v ≠ 0) (p1 : s1 ^ 2 + c1 ^ 2 = 1) (p2 : s2 ^ 2 + c2 ^ 2 = 1)
    (h : ∀ r, 3 * l < r → c1 * ((r ^ 2 - 3 * l ^ 2) / 6 * s1 * u + l * r / 3 * e * s2 * v) - r ^ 2 / 9 * s1 * (c1 * u + c2 * v) = 0)
    (g : ∀ r, 3 * l < r → c2 * ((r ^ 2 - 3 * l ^ 2) / 6 * s2 * v + l * r / 3 * e * s1 * u) - r ^ 2 / 9 * s2 * (c1 * u + c2 * v) = 0) :
    (c1 = 0 ∧ c2 = 0) ∨ (s1 = 0 ∧ s2 = 0) := by
  have hl2 : l ^ 2 ≠ 0 := pow_ne_zero 2 hl.ne'
  have three : ∀ a b d : ℝ, (∀ r, 3 * l < r → a * r ^ 2 + b * l * r + d * l ^ 2 = 0) → a = 0 ∧ d = 0 := by
    intro a b d q
    have q4 := q (4 * l) (by linarith)
    have q5 := q (5 * l) (by linarith)
    have q6 := q (6 * l) (by linarith)
    constructor
    · have : l ^ 2 * a = 0 := by linear_combination (1 / 2) * q4 - q5 + (1 / 2) * q6
      exact (mul_eq_zero.mp this).resolve_left hl2
    · have : l ^ 2 * d = 0 := by linear_combination 15 * q4 - 24 * q5 + 10 * q6
      exact (mul_eq_zero.mp this).resolve_left hl2
  obtain ⟨a1, d1⟩ := three (c1 * s1 * u / 6 - s1 * (c1 * u + c2 * v) / 9) (c1 * e * s2 * v / 3) (-(c1 * s1 * u / 2)) (by
    intro r hr
    linear_combination h r hr)
  obtain ⟨a2, d2⟩ := three (c2 * s2 * v / 6 - s2 * (c1 * u + c2 * v) / 9) (c2 * e * s1 * u / 3) (-(c2 * s2 * v / 2)) (by
    intro r hr
    linear_combination g r hr)
  have k1 : s1 * c2 = 0 := by
    have : v * (s1 * c2) = 0 := by linear_combination (-9) * a1 - d1
    exact (mul_eq_zero.mp this).resolve_left hv
  have k2 : s2 * c1 = 0 := by
    have : u * (s2 * c1) = 0 := by linear_combination (-9) * a2 - d2
    exact (mul_eq_zero.mp this).resolve_left hu
  have k3 : c1 * s1 = 0 := by
    have : u * (c1 * s1) = 0 := by linear_combination (-2) * d1
    exact (mul_eq_zero.mp this).resolve_left hu
  by_cases z : s1 = 0
  · right
    have c : c1 ≠ 0 := by
      intro c
      rw [z, c] at p1
      norm_num at p1
    exact ⟨z, (mul_eq_zero.mp k2).resolve_right c⟩
  · left
    exact ⟨(mul_eq_zero.mp k3).resolve_right z, (mul_eq_zero.mp k1).resolve_left z⟩

/-- The fifth and sixth membrane: `(2l/3)^2 C^2 (psi' + psit' + cos theta phi' + cos thetat phit')^2`, wound with `psi' = psit' = w` and `phi' = a`, has at
`theta = thetat = pi/2` a derivative by `theta` that is not zero, `k = (2l/3)^2 C^2`; no other term of the metric has one there -/
theorem wound_theta (k w a b : ℝ) (hk : k ≠ 0) (hw : w ≠ 0) (ha : a ≠ 0) :
    HasDerivAt (fun x => k * (2 * w + Real.cos x * a + Real.cos (Real.pi / 2) * b) ^ 2) (-(4 * k * w * a)) (Real.pi / 2) ∧ -(4 * k * w * a) ≠ 0 := by
  constructor
  · have h := ((((Real.hasDerivAt_cos (Real.pi / 2)).mul_const a).const_add (2 * w)).add_const (Real.cos (Real.pi / 2) * b)).pow 2
    have h2 := h.const_mul k
    convert h2 using 1
    simp [Real.cos_pi_div_two, Real.sin_pi_div_two]
    ring
  · exact neg_ne_zero.mpr (mul_ne_zero (mul_ne_zero (mul_ne_zero four_ne_zero hk) hw) ha)

end G2Branes
