/-!
# Weak corrections to e- e+ -> Z H (PQCF pq_ee_weak_zh): the pieces that are exact

The coefficients of 1/eps of the counterterms are those of ee_weak_gz.lean (self-energies of arXiv:0709.1075, three families); the
loops' own poles are computed by pq_dirac and pq_ibp: -4 + 7/(4 x) - 3/(4 y) for Z -> Z H with bosons and ghosts, m/(2 x) with
fermions, -2 cw/sw for photon -> Z H, and for the electron's vertex 1 with one boson, 3 with two, -1 for its wave function.
x is sw^2, y is cw^2, m the sum of N m_f^2 / mW^2 over the fermions.
-/

namespace PqcfEeWeakZh

/-- the charge's renormalisation -/
noncomputable def ze : ℝ := 23 / 6 - 2

/-- the Z's field renormalisation -/
noncomputable def zz (x y : ℝ) : ℝ :=
  -(2 / 3 * (6 - 12 * x + 16 * x ^ 2) / (x * y) - (18 * y ^ 2 + 2 * y - 1 / 2) / (6 * x * y) + 1 / (12 * x * y))

/-- sw cw times the photon-Z mixing at the Z's mass -/
noncomputable def az (x y : ℝ) : ℝ := -2 * (-(2 / 3) * (6 - 16 * x) + (15 * y + 1 / 2) / 3)

/-- the bosons' masses -/
noncomputable def mz (x y m : ℝ) : ℝ :=
  2 / 3 * (6 - 12 * x + 16 * x ^ 2) / (x * y) - m / (2 * x)
    - (18 * y ^ 2 + 2 * y - 1 / 2 + 24 * y ^ 2 - 12 * y) / (6 * x * y) + 13 / (12 * x * y)

noncomputable def mw (x y m : ℝ) : ℝ :=
  4 / x - m / (2 * x) - 10 / 3 - (40 * y + 35 - 12 / y) / (12 * x) + 13 / (12 * x)

/-- delta sw / sw -/
noncomputable def ds (x y m : ℝ) : ℝ := y / (2 * x) * (mz x y m - mw x y m)

/-- the Higgs boson's field renormalisation -/
noncomputable def zh (x y m : ℝ) : ℝ := -m / (2 * x) + 1 / x + 1 / (2 * x * y)

/-- the pole of the vertex Z -> Z H cancels its counterterm, for any sw^2 and fermion masses -/
theorem poles_vertex (x m : ℝ) (hx : x ≠ 0) (hy : 1 - x ≠ 0) :
    ze + (2 * x - (1 - x)) / (1 - x) * ds x (1 - x) m + mw x (1 - x) m / 2 + zh x (1 - x) m / 2 + zz x (1 - x)
      + (-4 + 7 / (4 * x) - 3 / (4 * (1 - x))) + m / (2 * x) = 0 := by
  unfold ze zz ds mz mw zh
  field_simp
  ring

/-- the pole of photon -> Z H cancels the mixing's counterterm: s = sw, c = cw, the self-energy at k^2 = 0 has the pole 2/(s c) -/
theorem poles_photon (s c : ℝ) (hs : s ≠ 0) (hc : c ≠ 0) : -2 * (c / s) + 2 * c ^ 2 * (2 / (s * c)) / 2 = 0 := by
  field_simp
  ring

/-- the electron's vertex, right-handed: the loop with a Z and the wave function cancel, and so do the counterterms -/
theorem poles_right (x m : ℝ) (hx : x ≠ 0) (hy : 1 - x ≠ 0) :
    ze + zz x (1 - x) / 2 + az x (1 - x) / (2 * x) + ds x (1 - x) m / (1 - x) + (1 - 1) = 0 := by
  have hm : ds x (1 - x) m = ds x (1 - x) 0 := by
    unfold ds mz mw
    ring
  rw [hm]
  unfold ze az zz ds mz mw
  field_simp
  ring

/-- and left-handed: g = sw cw g- = x - 1/2, the neutrino's coupling over it 1/(2 g), the W's -y/g -/
theorem poles_left (x g m : ℝ) (hx : x ≠ 0) (hy : 1 - x ≠ 0) (hg : g ≠ 0) (h : x = g + 1 / 2) :
    ze + zz x (1 - x) / 2 + az x (1 - x) / (2 * g) + ds x (1 - x) m / (2 * (1 - x) * g)
      + (-1 + 1 / 2 / g + 3 * (-(1 - x) / g)) / (2 * x) = 0 := by
  have hm : ds x (1 - x) m = ds x (1 - x) 0 := by
    unfold ds mz mw
    ring
  rw [hm]
  unfold ze az zz ds mz mw
  field_simp
  rw [h]
  ring

/-- the axial coupling's square in the fermion loop: its pole is 8 N m_f^2 y/mW^2 times a^2 = 1/(16 x y) -/
theorem fermion_pole (x y n : ℝ) (hx : x ≠ 0) (hy : y ≠ 0) : 8 * (n * y) * (1 / (16 * (x * y))) = n / (2 * x) := by
  field_simp
  ring

/-- the determinant of the two form factors' projection, p = q.k1 and r = p^2/(s z) -/
theorem projection_det (d s z p r : ℝ) (h : r * (s * z) = p ^ 2) :
    (d - 2 + r) * (s * z * (1 - r) ^ 2) - (p * (1 - r)) ^ 2 = (d - 2) * (1 - r) ^ 2 * (s * z) := by
  rw [mul_pow, ← h]
  ring

/-- the discriminant of the inner integral is found from its values at 0, 1/2 and 1 -/
theorem quadratic_from_three (a b c y : ℝ) :
    let f : ℝ → ℝ := fun u => a * u ^ 2 + b * u + c
    let k := 2 * (f 0 + f 1 - 2 * f (1 / 2))
    f y = k * y ^ 2 + (f 1 - f 0 - k) * y + f 0 := by
  intro f k
  simp only [f, k]
  ring

end PqcfEeWeakZh
