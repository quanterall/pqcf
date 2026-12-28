/-!
# Neutrino scattering on quarks with one-loop corrections (PQCF pq_nu_dis): how the parts add up, the kinematics of the lepton's logarithm and
the couplings of the neutral current, for the comparison with arXiv:hep-ph/0407203.
Q = the incoming quark's charge, z = zeta(2), A = ln y, B = ln(1 - y), in units of alpha / pi.
-/

namespace PqcfNuDis

/-- neutrinos: the constants zeta(2) of the virtual, soft and hard parts add up to those of the paper's sum -/
theorem zeta_neutrino (Q z : ℝ) : (2 + Q) ^ 2 * z - (1 + Q + Q ^ 2) * z - (1 + Q) ^ 2 * z = 2 * z + Q * z - Q ^ 2 * z := by
  ring

/-- antineutrinos: they do with (2 - Q)^2 in the virtual part, the neutrino's with the other sign of the charge -/
theorem zeta_antineutrino (Q z : ℝ) : (2 - Q) ^ 2 * z - (1 - Q + Q ^ 2) * z - (1 - Q) ^ 2 * z = 2 * z - Q * z - Q ^ 2 * z := by
  ring

/-- and with the printed 4 - Q + Q^2 the sum is larger by 3 Q zeta(2) -/
theorem zeta_printed (Q z : ℝ) :
    (4 - Q + Q ^ 2) * z - (1 - Q + Q ^ 2) * z - (1 - Q) ^ 2 * z = 2 * z - Q * z - Q ^ 2 * z + 3 * Q * z := by
  ring

/-- so the printed parts and the printed sum agree only for a neutral quark -/
theorem printed_contradiction (Q z : ℝ) (hz : z ≠ 0)
    (h : (4 - Q + Q ^ 2) * z - (1 - Q + Q ^ 2) * z - (1 - Q) ^ 2 * z = 2 * z - Q * z - Q ^ 2 * z) : Q = 0 := by
  have h1 : Q * z = 0 := by linarith [zeta_printed Q z]
  exact (mul_eq_zero.mp h1).resolve_right hz

/-- the lepton's logarithm: virtual, soft and hard parts add up to that of the splitting function, half of 2 A - B + 3/2 - y -/
theorem lepton_logarithm (A B y : ℝ) : 1 / 4 + 1 / 2 + (2 * A - B - y) / 2 = 3 / 4 - y / 2 - B / 2 + A := by
  ring

/-- a lepton that keeps the part x of its energy: 1 - y' = (1 - y) / x with y' = (x + y - 1) / x -/
theorem fragmentation (x y : ℝ) (h : x ≠ 0) : 1 - (x + y - 1) / x = (1 - y) / x := by
  rw [eq_div_iff h, sub_mul, div_mul_cancel₀ _ h]
  ring

/-- antineutrinos, second order: with the term - A B and the reflection of the dilogarithm, L' = Li2(1 - y) = z - A B - L, the bracket has
A B twice -/
theorem second_order (A B L L' z : ℝ) (h : L' = z - A * B - L) :
    L' - A * B + A ^ 2 + B ^ 2 / 2 - 2 * z = A ^ 2 + B ^ 2 / 2 - z - 2 * A * B - L := by
  rw [h]
  ring

/-- the MS-bar subtraction: int x [(1 + x^2) / (1 - x)]_+ = - 4/3, and with - 2 ln(1 - x) it is 2 int (1 + x^2) ln(1 - x) = - 29/9 -/
theorem msbar_constant (L : ℝ) :
    -(4 / 3) * (L - 1) + 2 * (-1 - (1 + 1 / 2 + 1 / 3) / 3) = -(4 / 3) * L - 17 / 9 := by
  ring

/-- the ZZ boxes in rho: with c_f the quark's charge q the printed combination is 2 I (gL^2 + gR^2), gL = I - s q, gR = - s q, I^2 = 1/4 -/
theorem boxes (I s q : ℝ) (h : I ^ 2 = 1 / 4) :
    2 * I * ((I - s * q) ^ 2 + (s * q) ^ 2) = I / 2 - s * q + 4 * I * s ^ 2 * q ^ 2 := by
  linear_combination (2 * I - 4 * s * q) * h

/-- with a colour factor 3 in the place of the charge it is not, for a down quark at s = 1/4 -/
theorem not_colour :
    (2 : ℚ) * (-1 / 2) * ((-1 / 2 + 1 / 4 * (1 / 3)) ^ 2 + (1 / 4 * (1 / 3)) ^ 2) ≠ (-1 / 2) / 2 - 1 / 4 * 3 + 4 * (-1 / 2) * (1 / 4) ^ 2 * 3 ^ 2 := by
  norm_num

/-- table 1: the change from the Fermi constant to alpha(0) is negative in the paper and positive in hep-ph/0310364, of the same size within 0.004 -/
theorem scheme :
    (-5816 : ℚ) / 100000 - 71 / 100000 < 0 ∧ (0 : ℚ) < 589 / 10000 - 11 / 10000 ∧
      |((5816 : ℚ) + 71) / 100000 - (589 - 11) / 10000| < 4 / 1000 ∧ |((3743 : ℚ) + 2315) / 100000 - (842 - 272) / 10000| < 4 / 1000 := by
  refine ⟨by norm_num, by norm_num, ?_, ?_⟩ <;> rw [abs_lt] <;> constructor <;> norm_num

end PqcfNuDis
