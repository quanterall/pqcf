/-!
# A lepton pair, a Higgs boson and a photon (PQCF pq_h_gamma): the sums over spins, the lowest order and the arithmetic of the tables of arXiv:hep-ph/0702115.
-/

namespace PqcfHGamma

/-- one structure squared, vector (g = s / 2) or axial (g = s / 2 - 2 m): the trace over the lepton pair contracted; a = k q2, b = k q1, p = q1 q2 -/
theorem square_diagonal (a b p g m : ℝ) :
    -4 * (a ^ 2 * (2 * p - 2 * g) - 2 * a * (p * a + m * b) + 2 * m * a * b) = 8 * g * a ^ 2 := by
  ring

/-- the product of the two structures -/
theorem square_mixed (a b p g m : ℝ) :
    -4 * (a * b * (2 * p - 2 * g) - a * (m * a + p * b) - b * (p * a + m * b) + 2 * p * a * b) = 4 * (m * (a ^ 2 + b ^ 2) - 2 * a * b * (p - g)) := by
  ring

/-- vector couplings: the mixed term is proportional to the lepton's mass^2 -/
theorem mixed_vector (a b s m : ℝ) : 4 * (m * (a ^ 2 + b ^ 2) - 2 * a * b * ((s / 2 - m) - s / 2)) = 4 * m * (a + b) ^ 2 := by
  ring

/-- axial couplings -/
theorem mixed_axial (a b s m : ℝ) : 4 * (m * (a ^ 2 + b ^ 2) - 2 * a * b * ((s / 2 - m) - (s / 2 - 2 * m))) = 4 * m * (a - b) ^ 2 := by
  ring

/-- massless leptons: vector and axial parts add up to the two helicities -/
theorem helicities (l r : ℝ) : 2 * (((l + r) / 2) ^ 2 + ((r - l) / 2) ^ 2) = l ^ 2 + r ^ 2 := by
  ring

/-- the product with the lowest order: the parts with one photon and one lepton in the trace -/
theorem crossed (a b v w : ℝ) (ha : a ≠ 0) (hb : b ≠ 0) :
    8 * (a + b) * (a * v + b * w) * (1 / (2 * b) + 1 / (2 * a)) = 4 * (a + b) ^ 2 * (v / b + w / a) := by
  field_simp
  ring

/-- the discriminant of the W box vanishes at y = (2 r - s) / (h - s) and (- 2 r - s) / (h - s), r^2 = s -/
theorem box_discriminant (s h r y : ℝ) (hr : r ^ 2 = s) (hh : h - s ≠ 0) :
    (s * (1 - y) + h * y) ^ 2 - 4 * s = (h - s) ^ 2 * (y - (2 * r - s) / (h - s)) * (y - (-2 * r - s) / (h - s)) := by
  subst hr
  field_simp
  ring

/-- the square of the pair's mass for a photon of the energy e in the rest frame of the Higgs boson: 10 GeV give 139.642 GeV, 1 GeV 148.997 GeV -/
theorem photon_cuts : |(139642 / 1000 : ℚ) ^ 2 - (150 ^ 2 - 2 * 150 * 10)| < 2 / 10 ∧ |(148997 / 1000 : ℚ) ^ 2 - (150 ^ 2 - 2 * 150 * 1)| < 2 / 10 := by
  constructor <;> rw [abs_lt] <;> constructor <;> norm_num

/-- the columns of the G_mu scheme of tables 2 and 3 are those with alpha(0) times one number, 1.03515, within the printed digits -/
theorem scheme_ratio : |(24325 : ℚ) / 23499 - 103515 / 100000| < 1 / 10000 ∧ |(18152 : ℚ) / 17536 - 103515 / 100000| < 1 / 10000
    ∧ |(159822 : ℚ) / 154394 - 103515 / 100000| < 1 / 10000 ∧ |(12112 : ℚ) / 11701 - 103515 / 100000| < 1 / 10000 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> rw [abs_lt] <;> constructor <;> norm_num

/-- the printed sums of table 2 are below the printed loops of table 3 plus the printed lowest order, by 0.108 of the lowest order in both rows -/
theorem sum_gap : |((154394 : ℚ) / 100000 + 23499 / 100000 - 17536 / 10000) / (23499 / 100000) - 108 / 1000| < 1 / 1000
    ∧ |((154394 : ℚ) / 100000 + 89737 / 1000000 - 16239 / 10000) / (89737 / 1000000) - 108 / 1000| < 1 / 1000 := by
  constructor <;> rw [abs_lt] <;> constructor <;> norm_num

end PqcfHGamma
