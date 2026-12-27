/-!
# Hard photon radiation (PQCF pq_ee_hard, pq_ee_line, pq_ee_four): kinematics and sampling

Exact statements about the propagators, the phase space's variables and the sampling densities. The cross sections are Monte
Carlo estimates and are not certified.
-/

namespace PqcfEeHard

/-- the propagators after radiating k: (p - k)^2 - m^2 = k^2 - 2 p.k when p^2 = m^2 -/
theorem emission_denominator (E px py pz k0 kx ky kz m : ℝ) (h : E ^ 2 - px ^ 2 - py ^ 2 - pz ^ 2 = m ^ 2) :
    (E - k0) ^ 2 - (px - kx) ^ 2 - (py - ky) ^ 2 - (pz - kz) ^ 2 - m ^ 2
      = (k0 ^ 2 - kx ^ 2 - ky ^ 2 - kz ^ 2) - 2 * (E * k0 - px * kx - py * ky - pz * kz) := by
  linear_combination h

/-- the mass of the system recoiling against a photon of energy w at the energy R: R^2 - 2 R w -/
theorem recoil_mass (R w c : ℝ) : (R - w) ^ 2 - (w * c) ^ 2 - w ^ 2 * (1 - c ^ 2) = R ^ 2 - 2 * R * w := by
  ring

/-- the pair's boost along the axis of the photon maps the cut: c is the angle at rest, b the speed -/
theorem boosted_cut (b c C : ℝ) (h1 : 1 + b * c ≠ 0) (h2 : 1 - b * C ≠ 0) (h : c = (C - b) / (1 - b * C)) :
    c * (1 - b * C) = C - b ∧ (c + b) = C * (1 + b * c) := by
  have h3 : c * (1 - b * C) = C - b := by rw [h]; exact div_mul_cancel₀ _ h2
  constructor
  · exact h3
  · linear_combination h3

/-- 1 - tanh y = 2 / (1 + exp 2y), written with x = exp y: the photon's angle to a beam without cancellation -/
theorem collinear_angle (x : ℝ) (hx : 0 < x) : 1 - (x - x⁻¹) / (x + x⁻¹) = 2 / (1 + x ^ 2) := by
  have h : x ≠ 0 := hx.ne'
  have h2 : x + x⁻¹ ≠ 0 := by positivity
  have h3 : 1 + x ^ 2 ≠ 0 := by positivity
  field_simp
  try ring

/-- the momentum along the beam of a massless photon without cancellation: k0 - kz = kT^2 / (k0 + kz) -/
theorem light_cone (k0 kz t : ℝ) (h : k0 ^ 2 = t + kz ^ 2) (hp : k0 + kz ≠ 0) : k0 - kz = t / (k0 + kz) := by
  rw [eq_div_iff hp]
  linear_combination h

/-- the sampled cosine for the exchange in t solves its distribution's equation: X = 2 c / (1 - c^2) -/
theorem sampled_cosine (c : ℝ) (h1 : 1 - c ≠ 0) (h2 : 1 + c ≠ 0) :
    1 / (1 - c) - 1 / (1 + c) = 2 * c / (1 - c ^ 2) := by
  have h3 : 1 - c ^ 2 ≠ 0 := by
    have : 1 - c ^ 2 = (1 - c) * (1 + c) := by ring
    rw [this]
    exact mul_ne_zero h1 h2
  field_simp
  try ring

/-- the norm of that density on |c| < C -/
theorem exchange_norm (C : ℝ) (h1 : 1 - C ≠ 0) (h2 : 1 + C ≠ 0) (hC : C ≠ 0) :
    (1 - C ^ 2) / (2 * C) * (1 / (1 - C) - 1 / (1 + C)) = 1 := by
  field_simp
  try ring

/-- the weights that order equal photons add up to one, for two and for three -/
theorem photon_weights (a b c : ℝ) (h2 : a + b ≠ 0) (h3 : a + b + c ≠ 0) :
    b / (a + b) + a / (a + b) = 1 ∧ a / (a + b + c) + b / (a + b + c) + c / (a + b + c) = 1 := by
  constructor
  · rw [← add_div, add_comm b a, div_self h2]
  · rw [← add_div, ← add_div, div_self h3]

/-- the weights of the four helicity combinations add up to one; without polarisation they are equal -/
theorem polarisation_sum (p1 p2 A B C D : ℝ) :
    ((1 - p1) * (1 - p2) + (1 - p1) * (1 + p2) + (1 + p1) * (1 - p2) + (1 + p1) * (1 + p2)) / 4 = 1 ∧
    ((1 - 0) * (1 - 0) * A + (1 - 0) * (1 + 0) * B + (1 + 0) * (1 - 0) * C + (1 + 0) * (1 + 0) * D) / 4 = (A + B + C + D) / 4 := by
  constructor <;> ring

/-- beams of masses a and b with one momentum: the energies (r - d) / 2 and (r + d) / 2 with d = (b^2 - a^2) / r -/
theorem unequal_energies (r a b : ℝ) (h : r ≠ 0) :
    ((r - (b ^ 2 - a ^ 2) / r) / 2) ^ 2 - a ^ 2 = ((r - (b ^ 2 - a ^ 2) / r) / 2 + (b ^ 2 - a ^ 2) / r) ^ 2 - b ^ 2 := by
  field_simp
  ring

/-- the second beam's p.k from the collinear variable of the first, 1 + (p/e) c -/
theorem second_beam (w e d p c : ℝ) (h : e ≠ 0) : w * (e * (1 + p / e * c) + d) = w * ((e + d) + p * c) := by
  field_simp
  ring

/-- crossing the muon line exchanges s and u: with s + t + u = 0 both numbers are fixed by t and the angle -/
theorem crossing (s c : ℝ) : s + -s * (1 - c) / 2 + -s * (1 + c) / 2 = 0 := by
  ring

end PqcfEeHard
