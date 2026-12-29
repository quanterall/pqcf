/-!
# One photon in the decays of W, Z and Higgs bosons (PQCF pq_decay_photon)

z = 2 k / M is the photon's energy, y = k.p1 / (M k), x1 and x2 are the energies of the fermions over M / 2, b the velocity of the charged fermion in the
frame of the pair and c the cosine of its angle to the photon there. The PHOTOS weight is the one printed in arXiv:hep-ph/0607019, the correction weight the
one of arXiv:hep-ph/0303260.
-/

namespace PqcfDecayPhoton

/-- the pre-sampling factors WT1 WT2 cancel in the PHOTOS weight; l0, l are the phase-space roots without and with the photon, s the root of 1 - mR^2 -/
theorem presampling_cancels (z x l0 l s c g : ℝ) (hz : z ≠ 0) (hl0 : l0 ≠ 0) (hl : l ≠ 0) (hs : 1 - c * s ≠ 0) :
    g * (1 - s * c) / ((l0 / l * z) * (2 * (1 - c * s) / (1 + (1 - x) ^ 2) * (1 / z))) = g * (l / l0) * ((1 + (1 - x) ^ 2) / 2) := by
  have h : 1 + (1 - x) ^ 2 ≠ 0 := by positivity
  have h' : 1 - s * c ≠ 0 := by rwa [mul_comm s c]
  have e : 1 - c * s = 1 - s * c := by ring
  rw [e]
  field_simp

/-- the angular factor is the soft photon's b^2 sin^2 / (1 - b c)^2 when the mass term is 1 - b^2 -/
theorem angular_factor (b c : ℝ) (h : 1 - b * c ≠ 0) (h' : 1 + b * c ≠ 0) :
    (1 - (1 - b ^ 2) / (1 - b ^ 2 * c ^ 2)) * ((1 + b * c) / 2) / (1 - b * c) = b ^ 2 * (1 - c ^ 2) / (2 * (1 - b * c) ^ 2) := by
  have e : 1 - b ^ 2 * c ^ 2 = (1 - b * c) * (1 + b * c) := by ring
  rw [e]
  field_simp
  ring

/-- the velocity with a massless partner, r = m^2 / M^2 and pair mass squared M^2 (1 - x): the factor 1 - x stands above -/
theorem velocity (r x : ℝ) (hx : 1 - x ≠ 0) (h : 1 - x + r ≠ 0) :
    1 - ((1 - r / (1 - x)) / (1 + r / (1 - x))) ^ 2 = 4 * r * (1 - x) / (1 - x + r) ^ 2 := by
  have h2 : 1 + r / (1 - x) ≠ 0 := by
    have : 1 + r / (1 - x) = (1 - x + r) / (1 - x) := by field_simp
    rw [this]
    exact div_ne_zero h hx
  field_simp
  ring

/-- the correction weight for a massless lepton is - y z^2 -/
theorem weight_massless (M k E c : ℝ) (hM : M ≠ 0) (hk : k ≠ 0) :
    -8 * k * (1 - c) * (2 * E * k / (M ^ 3 * ((1 - 0) * (4 - 0)))) = -((k * E * (1 - c)) / (M * k)) * (2 * k / M) ^ 2 := by
  field_simp
  ring

/-- the truncated amplitude is never below the complete one: their difference for massless leptons, times (1 - y) / (y z^2), is not negative -/
theorem truncated_above (y z : ℝ) (hy0 : 0 ≤ y) (hy1 : y ≤ 1) (hz0 : 0 ≤ z) (hz1 : z ≤ 1) :
    0 ≤ (5 / 2 - 5 * y + 3 * y ^ 2) - z * (1 / 2 - y + y ^ 2) := by
  have h : 0 < 1 / 2 - y + y ^ 2 := by nlinarith [sq_nonneg (y - 1 / 2)]
  have h1 : z * (1 / 2 - y + y ^ 2) ≤ 1 / 2 - y + y ^ 2 := by nlinarith
  nlinarith [sq_nonneg (y - 1)]

/-- two massless fermions: the PHOTOS weights of both, with the interference weight of the soft factors, add up to the complete rate of a Higgs boson, whose
dependence on the angle is 1 / (y (1 - y)). The soft factors are those of k.p1 = y M k, k.p2 = (1 - y) M k in units of 1 / k^2 -/
theorem photos_higgs (y z : ℝ) (hy : y ≠ 0) (hy' : 1 - y ≠ 0) (hz : z ≠ 0) (hz' : 1 - z ≠ 0) :
    (1 + (1 - z) ^ 2) / 2 / z ^ 2 * ((1 - y) / (2 * y) + y / (2 * (1 - y))) *
      (((1 - z) / (y * (1 - y))) / (((1 - (1 - y) * z) / y - 1) + ((1 - y * z) / (1 - y) - 1))) =
    (1 + (1 - z) ^ 2) / z ^ 2 / (4 * y * (1 - y)) := by
  have h : (1 - y) ^ 2 + y ^ 2 ≠ 0 := by nlinarith [sq_nonneg (1 - 2 * y)]
  have e : ((1 - (1 - y) * z) / y - 1) + ((1 - y * z) / (1 - y) - 1) = (1 - z) * ((1 - y) ^ 2 + y ^ 2) / (y * (1 - y)) := by
    field_simp
    ring
  rw [e]
  field_simp
  ring

/-- along a fermion the mass term with the factor 2 (1 - x) / (1 + (1 - x)^2) gives the known rate: L from the peak, the mass term integrated to 1 -/
theorem collinear_rate (x L : ℝ) (hx : x ≠ 0) :
    (1 + (1 - x) ^ 2) / x * (L - 2 * (1 - x) / (1 + (1 - x) ^ 2)) = (1 + (1 - x) ^ 2) / x * (L - 1) + x := by
  have h : 1 + (1 - x) ^ 2 ≠ 0 := by positivity
  field_simp
  ring

end PqcfDecayPhoton
