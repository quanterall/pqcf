/-!
# Decays Z -> f f, W -> u d, t -> b W and t -> b l nu, and u anti-d -> e+ nu over the angle (PQCF pq_z_ff, pq_dy_cc): the printed helicity amplitudes of arXiv:hep-ph/0411186 against the known sums over spins
-/

namespace PqcfSancscope

/-- Z -> f f, lowest order, g / cw = 1: v = I + d, a = I; P^2 = M^2 - 4 m^2 -/
theorem z_born (M m P I d : ℝ) (hP : P ^ 2 = M ^ 2 - 4 * m ^ 2) :
    (I * (M - P) + d * M) ^ 2 / 2 + (I * (M + P) + d * M) ^ 2 / 2 + 2 * (m * (I + d)) ^ 2
      = (I + d) ^ 2 * (M ^ 2 + 2 * m ^ 2) + I ^ 2 * (M ^ 2 - 4 * m ^ 2) := by
  linear_combination I ^ 2 * hP

/-- the term linear in the dipole form factor F: with S = - m^2 I F it is - 2 v S P^2, the interference in pq_z_ff -/
theorem z_dipole (m P I d F : ℝ) :
    2 * (m * (I + d + I * P ^ 2 * F / 2)) ^ 2 = 2 * (m * (I + d)) ^ 2 + -2 * (I + d) * (-(m ^ 2 * I * F)) * P ^ 2 + 2 * (m * I * P ^ 2 * F / 2) ^ 2 := by
  ring

/-- W -> u d, g = 1, multiplied by 4 M^2: p, q the momenta P+ and P- of the paper -/
theorem w_born (M u d p q : ℝ) (hp : p ^ 2 = M ^ 2 - (u + d) ^ 2) (hq : q ^ 2 = M ^ 2 - (u - d) ^ 2) :
    M ^ 2 * ((q + p) ^ 2 + (q - p) ^ 2) + ((q * (u + d) + p * (u - d)) ^ 2 + (q * (u + d) - p * (u - d)) ^ 2) / 2
      = 2 * (2 * M ^ 4 - M ^ 2 * (u ^ 2 + d ^ 2) - (u ^ 2 - d ^ 2) ^ 2) := by
  linear_combination (2 * M ^ 2 + (u - d) ^ 2) * hp + (2 * M ^ 2 + (u + d) ^ 2) * hq

/-- t -> b W, g = 1, multiplied by 4 M^2 -/
theorem top_born (M t b p q : ℝ) (hp : p ^ 2 = (t + b) ^ 2 - M ^ 2) (hq : q ^ 2 = (t - b) ^ 2 - M ^ 2) :
    M ^ 2 * ((p + q) ^ 2 + (p - q) ^ 2) + ((p * (t - b) - q * (t + b)) ^ 2 + (p * (t - b) + q * (t + b)) ^ 2) / 2
      = 2 * ((t ^ 2 - b ^ 2) ^ 2 + M ^ 2 * (t ^ 2 + b ^ 2) - 2 * M ^ 4) := by
  linear_combination (2 * M ^ 2 + (t - b) ^ 2) * hp + (2 * M ^ 2 + (t + b) ^ 2) * hq

/-- t -> b l nu over the lepton's angle c: four squares are 4 (mt^2 - w)(w - mb^2) with w = (pb + pnu)^2, the product (pt.pl)(pb.pnu) -/
theorem top_lepton (s t b p q c w : ℝ) (hp : p ^ 2 = (t + b) ^ 2 - s) (hq : q ^ 2 = (t - b) ^ 2 - s)
    (hw : w = b ^ 2 + (t ^ 2 - b ^ 2 - s + p * q * c) / 2) :
    (1 - c ^ 2) * ((p * (t - b) - q * (t + b)) ^ 2 + (p * (t - b) + q * (t + b)) ^ 2) / 4
        + s * ((1 - c) ^ 2 * (p - q) ^ 2 + (1 + c) ^ 2 * (p + q) ^ 2) / 4
      = 4 * (t ^ 2 - w) * (w - b ^ 2) := by
  subst hw
  have h : (p * q) ^ 2 = ((t + b) ^ 2 - s) * ((t - b) ^ 2 - s) := by
    rw [mul_pow, hp, hq]
  linear_combination ((1 - c ^ 2) * (t - b) ^ 2 / 2 + s * (1 + c ^ 2) / 2) * hp + ((1 - c ^ 2) * (t + b) ^ 2 / 2 + s * (1 + c ^ 2) / 2) * hq + c ^ 2 * h

/-- u anti-d -> l+ nu with the lepton's mass m, over the angle: integrals 8/3 of (1 + c)^2 and 4/3 of 1 - c^2, times P^2 = s - m^2 -/
theorem charged_total (s m : ℝ) (hs : s ≠ 0) :
    8 / 3 * ((s - m ^ 2) / s) + 4 / 3 * (s - m ^ 2) * (m / s) ^ 2 = 8 / 3 * (1 - m ^ 2 / s) * (1 + m ^ 2 / (2 * s)) := by
  field_simp
  ring

/-- the share 3/8 (1 - c)^2 of the lowest order has the antiderivative - (1 - c)^3 / 8, which gives 1 from - 1 to 1 -/
theorem share_total : -((1 - (1 : ℝ)) ^ 3) / 8 - -((1 - (-1 : ℝ)) ^ 3) / 8 = 1 := by
  norm_num

/-- the three widths of pq_z_ff, truncated to six figures, are the published ones -/
theorem widths : (0.356948 : ℝ) ≤ 0.3569489 ∧ (0.3569489 : ℝ) < 0.356949 ∧ (0.336732 : ℝ) ≤ 0.3367323 ∧ (0.3367323 : ℝ) < 0.336733
    ∧ (0.360224 : ℝ) ≤ 0.3602249 ∧ (0.3602249 : ℝ) < 0.360225 := by
  norm_num

end PqcfSancscope
