/-!
# Propagators and Z decay amplitudes of arXiv:hep-ph/0209297

The propagator of a vector boson of mass M in the gauge x (the paper's xi) is A d + B p p with A = 1/(p^2 + M^2) and B = A (x^2 - 1)/(p^2 + x^2 M^2), in
the paper's metric. The operator of the free field is (p^2 + M^2) d + (1/x^2 - 1) p p. s stands for p^2, w for M^2.
a, d are the paper's a_f and delta_f, b is the velocity of the fermion, m its mass, M the mass of the Z boson, L, Q, D the form factors.
-/

namespace PqcfSancProject

/-- the propagator is the inverse of the free field's operator: the part with the unit matrix gives 1 and the part with p p gives 0 -/
theorem propagator_inverse (s w x : ℝ) (hx : x ≠ 0) (h1 : s + w ≠ 0) (h2 : s + x ^ 2 * w ≠ 0) :
    (s + w) * (1 / (s + w)) = 1 ∧
    (s + w) * (1 / (s + w) * ((x ^ 2 - 1) / (s + x ^ 2 * w))) + (1 / x ^ 2 - 1) * (1 / (s + w)) +
      (1 / x ^ 2 - 1) * (1 / (s + w) * ((x ^ 2 - 1) / (s + x ^ 2 * w))) * s = 0 := by
  constructor
  · field_simp
  · obtain ⟨u, hu⟩ : ∃ u, u = s + w := ⟨_, rfl⟩
    obtain ⟨v, hv⟩ : ∃ v, v = s + x ^ 2 * w := ⟨_, rfl⟩
    rw [← hu] at h1 ⊢
    rw [← hv] at h2 ⊢
    field_simp
    simp only [hu, hv]
    ring

/-- the part that depends on the gauge has its pole at the mass x M of the unphysical scalar -/
theorem gauge_part (s w x : ℝ) (hw : w ≠ 0) (h1 : s + w ≠ 0) (h2 : s + x ^ 2 * w ≠ 0) :
    1 / (s + w) * ((x ^ 2 - 1) / (s + x ^ 2 * w)) = 1 / (w * (s + w)) - 1 / (w * (s + x ^ 2 * w)) := by
  obtain ⟨u, hu⟩ : ∃ u, u = s + w := ⟨_, rfl⟩
  obtain ⟨v, hv⟩ : ∃ v, v = s + x ^ 2 * w := ⟨_, rfl⟩
  rw [← hu] at h1 ⊢
  rw [← hv] at h2 ⊢
  field_simp
  simp only [hu, hv]
  ring

/-- the photon: the same formula with M = 0 -/
theorem photon_inverse (s x : ℝ) (hx : x ≠ 0) (h : s ≠ 0) :
    s * (1 / s * ((x ^ 2 - 1) / s)) + (1 / x ^ 2 - 1) * (1 / s) + (1 / x ^ 2 - 1) * (1 / s * ((x ^ 2 - 1) / s)) * s = 0 := by
  field_simp
  ring

/-- the squares of the four printed amplitudes, without g^2/cw^2, at the lowest order: the known width with v = a + d -/
theorem width_lowest (a d b m M : ℝ) (hM : M ≠ 0) (hb : b ^ 2 = 1 - 4 * m ^ 2 / M ^ 2) :
    2 * (m * (a + d)) ^ 2 + M ^ 2 / 2 * ((a * (1 - b) + d) ^ 2 + (a * (1 + b) + d) ^ 2) =
    M ^ 2 * ((a + d) ^ 2 * (1 + 2 * m ^ 2 / M ^ 2) + a ^ 2 * b ^ 2) := by
  have h : M ^ 2 * (2 * m ^ 2 / M ^ 2) = 2 * m ^ 2 := by field_simp
  linear_combination -(a + d) ^ 2 * h

/-- the same with the three form factors: vector part V = a L + d Q, axial part a L, and the dipole part -/
theorem width_form_factors (a d b m M L Q D : ℝ) :
    2 * (m * (a * L + d * Q + a * b ^ 2 * M ^ 2 * D / 2)) ^ 2 +
      M ^ 2 / 2 * ((a * (1 - b) * L + d * Q) ^ 2 + (a * (1 + b) * L + d * Q) ^ 2) =
    2 * m ^ 2 * (a * L + d * Q + a * b ^ 2 * M ^ 2 * D / 2) ^ 2 + M ^ 2 * ((a * L + d * Q) ^ 2 + a ^ 2 * b ^ 2 * L ^ 2) := by
  ring

/-- the three amplitudes determine the three form factors: equal amplitudes, equal form factors -/
theorem independent (a d b m M L Q D L' Q' D' : ℝ) (ha : a ≠ 0) (hd : d ≠ 0) (hb : b ≠ 0) (hm : m ≠ 0) (hM : M ≠ 0)
    (h0 : m * (a * L + d * Q + a * b ^ 2 * M ^ 2 * D / 2) = m * (a * L' + d * Q' + a * b ^ 2 * M ^ 2 * D' / 2))
    (h1 : a * (1 - b) * L + d * Q = a * (1 - b) * L' + d * Q')
    (h2 : a * (1 + b) * L + d * Q = a * (1 + b) * L' + d * Q') : L = L' ∧ Q = Q' ∧ D = D' := by
  have e1 : (2 * a * b) * (L - L') = 0 := by linear_combination h2 - h1
  have hL : L = L' := by
    have := (mul_eq_zero.mp e1).resolve_left (mul_ne_zero (mul_ne_zero two_ne_zero ha) hb)
    linarith
  subst hL
  have e2 : d * (Q - Q') = 0 := by linear_combination h1
  have hQ : Q = Q' := by
    have := (mul_eq_zero.mp e2).resolve_left hd
    linarith
  subst hQ
  have e3 : (m * a * b ^ 2 * M ^ 2) * (D - D') = 0 := by linear_combination 2 * h0
  have hD : D = D' := by
    have := (mul_eq_zero.mp e3).resolve_left (mul_ne_zero (mul_ne_zero (mul_ne_zero hm ha) (pow_ne_zero 2 hb)) (pow_ne_zero 2 hM))
    linarith
  exact ⟨rfl, rfl, hD⟩

end PqcfSancProject
