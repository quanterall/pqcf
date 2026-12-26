/-!
# Weak corrections to e- e+ -> gamma Z (PQCF pq_ew, pq_ee_weak_gz): the pieces that are exact

The coefficients of 1/eps of the counterterms are those of A. Denner's self-energies (arXiv:0709.1075) for three families; the
loops' own poles, 2 (Z), 6, 0, 4, 2 (the four W structures) and -2 (wave function), are computed by pq_dirac and pq_ibp. x is
sw^2 and y is cw^2.
-/

namespace PqcfEeWeakGz

/-- the photon: charge and field renormalisation -/
noncomputable def ze : ℝ := 23 / 6 - 2
noncomputable def aa : ℝ := -(23 / 3)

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

/-- the fermion masses do not enter -/
theorem mass_cancels (x y m : ℝ) : ds x y m = ds x y 0 := by
  unfold ds mz mw
  ring

/-- the poles cancel for a right-handed electron -/
theorem poles_right (x m : ℝ) (hx : x ≠ 0) (hy : 1 - x ≠ 0) :
    4 * ze + aa + 4 + az x (1 - x) / x + zz x (1 - x) + 2 * ds x (1 - x) m / (1 - x) = 0 := by
  rw [mass_cancels]
  unfold ze aa az zz ds mz mw
  field_simp
  ring

/-- and for a left-handed one, with the W's diagrams; g = sw cw g- = x - 1/2 -/
theorem poles_left (x g m : ℝ) (hx : x ≠ 0) (hy : 1 - x ≠ 0) (hg : g ≠ 0) (h : x = g + 1 / 2) :
    4 * ze + aa + 4 * g / x + az x (1 - x) / g + zz x (1 - x) + 2 * ds x (1 - x) m / (2 * (1 - x) * g)
      + (6 * (-(1 - x) / g) + 4 + 2 * (1 / 2 / g) - 2) / (2 * x) = 0 := by
  rw [mass_cancels]
  unfold ze aa az zz ds mz mw
  field_simp
  rw [h]
  ring

/-- the electron's coupling: delta g- / g- of the mixing angle's counterterm d, times sw cw g- -/
theorem left_coupling (x y d : ℝ) (hy : y ≠ 0) (h : x + y = 1) :
    x / y * d - 1 / 2 * ((x - y) / y) * d = 1 / (2 * y) * d := by
  have e : x = 1 - y := by linarith
  rw [e]
  field_simp
  ring

/-- the triangles' anomaly cancels in a family: photon-photon-Z, N Q^2 I3 -/
theorem anomaly_photon : (3 : ℝ) * (2 / 3) ^ 2 * (1 / 2) + 3 * (-1 / 3) ^ 2 * (-1 / 2) + (-1) ^ 2 * (-1 / 2) = 0 := by
  norm_num

/-- and photon-Z-Z, N Q I3 (I3 - 2 sw^2 Q) -/
theorem anomaly_z (x : ℝ) :
    3 * (2 / 3) * (1 / 2) * (1 / 2 - 2 * x * (2 / 3)) + 3 * (-1 / 3) * (-1 / 2) * (-1 / 2 - 2 * x * (-1 / 3))
      + (-1) * (-1 / 2) * (-1 / 2 - 2 * x * (-1)) = 0 := by
  ring

/-- the light-fermion logarithm in B0: |X| + r and |X| - r have the product 4 a b, so the form without cancellation is exact -/
theorem stable_root (X r a b : ℝ) (h : r ^ 2 = X ^ 2 - 4 * a * b) : (X + r) * (X - r) = 4 * a * b := by
  linear_combination -h

/-- the unpolarised correction from the two helicities, Born weights p and q -/
theorem unpolarised (p q l r : ℝ) (h : p + q ≠ 0) : (p * l + q * r) / (p + q) = l + q / (p + q) * (r - l) := by
  field_simp
  ring

end PqcfEeWeakGz
