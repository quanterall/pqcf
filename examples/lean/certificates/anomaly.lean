/-!
# The ten-dimensional anomaly polynomial and the Green-Schwarz factorisation (PQCF pq_anomaly, plan BR3;
# certification L9)

I12 below is pq_anomaly:ten_d/0's polynomial (from Â(R) and the gravitino, dilatino and gaugino characters) in the
power sums r_k = Σ y_i^(2k) of the curvature and t_k = Tr_adj F^(2k), with n = dim G. Certified here:
- its pure gravitational term (tr R⁶) vanishes exactly for n = 496;
- for SO(32) (t1 = 30 v2, t2 = 24 v4 + 3 v2², t3 = 15 v2 v4, with v_k the vector traces: the trace identities
  pq_liealg proves from the root system) and for E8 × E8 (t_k = a_k + b_k with E8's Tr F⁴ = (Tr F²)²/100,
  Tr F⁶ = (Tr F²)³/7200) it is (tr R² − Tr F²/30) × X8, the factors as pq_sym_factor prints them.
The derivation of I12 from the characteristic classes and the irreducibility for a generic group are not certified
here.
-/

namespace PqcfAnomaly

def I12 (n r1 r2 r3 t1 t2 t3 : ℚ) : ℚ := ((((31 : ℚ) / 11340) * r3) + (((1 : ℚ) / 720) * t3) + (((-1 : ℚ) / 181440) * n * r3) + (((-7 : ℚ) / 2160) * r1 * r2) + (((-1 : ℚ) / 576) * r1 * t2) + (((1 : ℚ) / 5760) * r2 * t1) + (((-1 : ℚ) / 69120) * n * r1 * r2) + (((1 : ℚ) / 1296) * (r1 ^ 3)) + (((1 : ℚ) / 2304) * (r1 ^ 2) * t1) + (((-1 : ℚ) / 82944) * n * (r1 ^ 3)))

theorem gravitational (n r3 : ℚ) : I12 n 0 0 r3 0 0 0 = (31 / 11340 - n / 181440) * r3 := by
  unfold I12; ring

theorem cancels_at_496 (n : ℚ) : (31 / 11340 - n / 181440 = 0) ↔ n = 496 := by
  constructor <;> intro h <;> linarith

theorem so32 (r1 r2 r3 v2 v4 : ℚ) :
    I12 496 r1 r2 r3 (30 * v2) (24 * v4 + 3 * v2 ^ 2) (15 * v2 * v4) = ((-1 : ℚ) / 384) * ((2 * r1) + ((-1) * v2)) * ((2 * r2) + (8 * v4) + (1 * (r1 ^ 2)) + ((-2) * r1 * v2)) := by
  unfold I12; ring

theorem e8_e8 (r1 r2 r3 a b : ℚ) :
    I12 496 r1 r2 r3 (a + b) ((a ^ 2 + b ^ 2) / 100) ((a ^ 3 + b ^ 3) / 7200) = ((-1 : ℚ) / 5184000) * (((-1) * a) + ((-1) * b) + (60 * r1)) * ((900 * r2) + (1 * (a ^ 2)) + ((-1) * a * b) + ((-30) * a * r1) + (1 * (b ^ 2)) + ((-30) * b * r1) + (450 * (r1 ^ 2))) := by
  unfold I12; ring

end PqcfAnomaly
