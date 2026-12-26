/-!
# Weak corrections to e- e+ -> Z Z (PQCF pq_ee_weak_zz): the pieces that are exact

The coefficients of 1/eps of the counterterms are those of ee_weak_gz.lean (self-energies of arXiv:0709.1075, three families);
the loops' own poles are computed by pq_dirac and pq_ibp: -2 for the self-energy and for the wave function, 4 with one outer Z on
the inner fermion, 12 with one on the W, 0 for the rest. x is sw^2 and y is cw^2.
-/

namespace PqcfEeWeakZz

/-- the charge's renormalisation -/
noncomputable def ze : ℝ := 23 / 6 - 2

/-- the Z's field renormalisation -/
noncomputable def zz (x y : ℝ) : ℝ :=
  -(2 / 3 * (6 - 12 * x + 16 * x ^ 2) / (x * y) - (18 * y ^ 2 + 2 * y - 1 / 2) / (6 * x * y) + 1 / (12 * x * y))

/-- sw cw times the photon-Z mixing at the Z's mass -/
noncomputable def az (x y : ℝ) : ℝ := -2 * (-(2 / 3) * (6 - 16 * x) + (15 * y + 1 / 2) / 3)

/-- the bosons' masses with m = sum of N m_f^2 / mW^2 over the fermions -/
noncomputable def mz (x y m : ℝ) : ℝ :=
  2 / 3 * (6 - 12 * x + 16 * x ^ 2) / (x * y) - m / (2 * x)
    - (18 * y ^ 2 + 2 * y - 1 / 2 + 24 * y ^ 2 - 12 * y) / (6 * x * y) + 13 / (12 * x * y)

noncomputable def mw (x y m : ℝ) : ℝ :=
  4 / x - m / (2 * x) - 10 / 3 - (40 * y + 35 - 12 / y) / (12 * x) + 13 / (12 * x)

/-- delta sw / sw -/
noncomputable def ds (x y m : ℝ) : ℝ := y / (2 * x) * (mz x y m - mw x y m)

/-- the poles cancel for a right-handed electron, for any fermion masses -/
theorem poles_right (x m : ℝ) (hx : x ≠ 0) (hy : 1 - x ≠ 0) :
    4 * ze + 2 * zz x (1 - x) + 2 * az x (1 - x) / x + 4 * ds x (1 - x) m / (1 - x) = 0 := by
  have hm : ds x (1 - x) m = ds x (1 - x) 0 := by
    unfold ds mz mw
    ring
  rw [hm]
  unfold ze az zz ds mz mw
  field_simp
  ring

/-- and for a left-handed one: g = sw cw g- = x - 1/2, the neutrino's coupling over it 1/(2 g), the W's -y/g -/
theorem poles_left (x g m : ℝ) (hx : x ≠ 0) (hy : 1 - x ≠ 0) (hg : g ≠ 0) (h : x = g + 1 / 2) :
    4 * ze + 2 * zz x (1 - x) + 2 * az x (1 - x) / g + 4 * ds x (1 - x) m / (2 * (1 - x) * g)
      + (-2 - 2 + 4 * (1 / 2 / g) + 12 * (-(1 - x) / g)) / (2 * x) = 0 := by
  have hm : ds x (1 - x) m = ds x (1 - x) 0 := by
    unfold ds mz mw
    ring
  rw [hm]
  unfold ze az zz ds mz mw
  field_simp
  rw [h]
  ring

/-- the poles of the Z between the electron's lines cancel among themselves -/
theorem poles_z : (-2 : ℝ) - 2 + 4 = 0 := by
  norm_num

/-- the triangles' anomaly in a family, up to common factors: one axial coupling I3 and two vector ones I3 - 2 x Q -/
theorem anomaly_vector (x : ℝ) :
    1 / 2 * (1 / 2) ^ 2 + -1 / 2 * (-1 / 2 + 2 * x) ^ 2 + 3 * (1 / 2) * (1 / 2 - 2 * x * (2 / 3)) ^ 2
      + 3 * (-1 / 2) * (-1 / 2 + 2 * x * (1 / 3)) ^ 2 = 0 := by
  ring

/-- and three axial ones -/
theorem anomaly_axial : (1 / 2 : ℝ) ^ 3 + (-1 / 2) ^ 3 + 3 * (1 / 2) ^ 3 + 3 * (-1 / 2) ^ 3 = 0 := by
  norm_num

/-- the box with a boson and three massless lines in Feynman parameters, x0 = 1, x1 + x3 = u, is linear in x2 -/
theorem box_linear (x1 x2 x3 u s t z : ℝ) (h : x1 + x3 = u) :
    (1 + x1 + x2 + x3) * 1 - x2 * t - x1 * x2 * z - x2 * x3 * z - x1 * x3 * s = (1 + u - x1 * x3 * s) + x2 * (1 - t - u * z) := by
  rw [← h]
  ring

/-- the logarithm of the inner integral without cancellation: (1 - b)/(1 + b) = (1 - b^2)/(1 + b)^2 -/
theorem inner_log (b : ℝ) (h : 1 + b ≠ 0) : (1 - b) / (1 + b) = (1 - b ^ 2) / (1 + b) ^ 2 := by
  field_simp
  ring

/-- the angular shape of the triangles vanishes where the outer bosons' angle solves t u = z (s - z)(s - 2 z)/(s + 2 z) -/
theorem triangle_zero (s z : ℝ) (h : s + 2 * z ≠ 0) :
    (s + 2 * z) * (z * (s - z) * (s - 2 * z) / (s + 2 * z)) - z * (s - z) * (s - 2 * z) = 0 := by
  field_simp
  ring

end PqcfEeWeakZz
