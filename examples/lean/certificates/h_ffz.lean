/-!
# A light fermion pair, a Higgs and a Z boson (PQCF pq_h_ffz, pq_zh_int): the crossed kinematics, the lowest order with masses, the photons' angular distribution, the inner integral of a box, and two formulas of arXiv:hep-ph/0506120.
-/

namespace PqcfHFfz

/-- the invariants of the decay: with t = z + (h - z - s - r c) / 2 and r^2 = lambda(h, z, s) the product (z - t)(z - u) of the crossed annihilation amplitude gives the angular distribution lambda sin^2 -/
theorem crossed_kinematics (s z h r c t u : ℝ) (hr : r ^ 2 = (h - z - s) ^ 2 - 4 * z * s)
    (ht : t = z + (h - z - s - r * c) / 2) (hu : u = z + h - s - t) :
    (z - t) * (z - u) = s * z + ((h - z - s) ^ 2 - 4 * z * s) * (1 - c ^ 2) / 4 := by
  subst hu
  subst ht
  have h1 : r ^ 2 * c ^ 2 = ((h - z - s) ^ 2 - 4 * z * s) * c ^ 2 := by rw [hr]
  linear_combination (-1 / 4) * h1

/-- the lowest order with the lepton's mass, from the pair's current and the sums over the Z's polarisations, is the paper's formula; f = m^2, masses squared in units of the Higgs boson's -/
theorem massive_born (s z f c v a : ℝ) (hs : s ≠ 0) (hz : z ≠ 0) :
    8 * z * ((v ^ 2 + a ^ 2) * (((1 - z - s) ^ 2 - 4 * z * s) / (4 * z) * (1 - s / z) ^ 2
          - (s * (1 - 4 * f / s) + c ^ 2 * (1 - 4 * f / s) * ((1 - z - s) ^ 2 - 4 * z * s) / (4 * z))) / 2
        - (-3 - ((1 - z - s) ^ 2 - 4 * z * s) / (4 * z) * (2 / z - s / z ^ 2)) * (v ^ 2 * s / 2 + a ^ 2 * (s / 2 - 2 * f)))
      = ((v ^ 2 + a ^ 2) * ((1 - c ^ 2) * (1 - 4 * f / s) + 4 * f / s) - 8 * a ^ 2 * f / z) * ((1 - s) ^ 2 - 2 * s * z - 1 + (1 - z) ^ 2)
        + 8 * (v ^ 2 + a ^ 2) * s * z * (1 + 2 * f / s)
        + 4 * a ^ 2 * f / z * (s * z * (1 - s / z) ^ 2 + s * (-2 * s / z - 2 + 1 / z) - 12 * z ^ 2) := by
  field_simp
  ring

/-- the photons' correction by angle: the transverse and the longitudinal structure function, 1/4 and 1/2 of alpha/pi, for a transverse (weight T) and a longitudinal (weight L) virtual Z give one formula; S = sin^2 -/
theorem photon_angles (T L S : ℝ) :
    T * ((2 - S) / 4 + S) + L * (S / 4 + (1 - S)) = ((L - T) + 3 / 2 * (2 * T)) - 3 / 4 * ((L - T) * S + 2 * T) := by
  ring

/-- over all angles (sin^2 integrates to 4/3, 1 to 2) it is 3/4 of the lowest order -/
theorem photon_total (a b : ℝ) : 2 * (a + 3 / 2 * b) - 3 / 4 * (4 / 3 * a + 2 * b) = 3 / 4 * (4 / 3 * a + 2 * b) := by
  ring

/-- the paper's virtual, soft and hard parts proportional to the lowest order add up to - 3/4 for any logarithms: l = log(s/m^2), k = log(m^2/lambda^2), w = log(2 omega/m), d = Li2(1) -/
theorem photon_parts (l k w d : ℝ) :
    (-(k * (l - 1)) + 1 / 2 * l * (3 - l) + 4 * d - 2) + ((k + 2 * w - l) * (l - 1) - d + 1)
      + (-(2 * w * (l - 1)) - 1 / 2 * l * (5 - 3 * l) - 3 * d + 1 / 4) = -3 / 4 := by
  ring

/-- with + 1 in place of - 3/4, as the sum is printed, the total is not 3/4 for the coefficients of the threshold a = 0, b = 1 -/
theorem printed_sum : ¬ (2 * ((0 : ℝ) + 3 / 2 * 1) + 1 * (4 / 3 * 0 + 2 * 1) = 3 / 4 * (4 / 3 * 0 + 2 * 1)) := by
  norm_num

/-- partial fractions of the box with two massless lines: the denominator a b + z c of its last integral -/
theorem box_fractions (x a b c z : ℝ) (h1 : a * x + c ≠ 0) (h2 : b - z * x ≠ 0) :
    a / (a * x + c) + z / (b - z * x) = (a * b + z * c) / ((a * x + c) * (b - z * x)) := by
  rw [div_add_div _ _ h1 h2]
  congr 1
  ring

/-- the square of the structure k1(al) q(nu) and its product with g(al, nu) have the common factor y - s z, y = (z - t)(z - u), and x = q.k1 between them -/
theorem second_structure (s z x y : ℝ) (hz : z ≠ 0) :
    (y - s * z) * (x ^ 2 - s * z) / (2 * z) = x * (x * (y - s * z) / (2 * z)) - s * (y - s * z) / 2 := by
  field_simp

end PqcfHFfz
