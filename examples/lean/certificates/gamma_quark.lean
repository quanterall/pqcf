/-!
# gamma q -> q' l l at a proton collider (PQCF pq_dy_gq), for the comparison with arXiv:1011.5444
-/

namespace PqcfGammaQuark

/-- the splitting of a photon into a quark and an antiquark is symmetric in the two -/
theorem splitting_symmetric (z : ℝ) : (1 - z) ^ 2 + (1 - (1 - z)) ^ 2 = z ^ 2 + (1 - z) ^ 2 := by
  ring

/-- a quark that radiates a photon with the fraction z: the kernel is that of the quark's radiation with z and 1 - z exchanged -/
theorem kernels (z : ℝ) : (1 + (1 - z) ^ 2) / z = (1 + (1 - z) ^ 2) / (1 - (1 - z)) := by
  congr 1
  ring

/-- the quark mass drops out: a collinear part A + B log(s / m^2), minus the changed densities' B log(mu^2 / m^2), depends on s / mu^2 only.
ls, lm, lu are the logarithms of s, m^2 and mu^2 -/
theorem mass_drops_out (A B ls lm lu : ℝ) : (A + B * (ls - lm)) - B * (lu - lm) = A + B * (ls - lu) := by
  ring

/-- the lowest order with changed densities, both beams -/
theorem changed_densities (q a dq da : ℝ) : (q + dq) * (a + da) - q * a - dq * da = q * da + dq * a := by
  ring

/-- the crossed photon: with k in the initial state the virtuality of the boson at the leptons is s1 - 2 k.Q, which is the squared difference of
the quarks' momenta. p2, f2: squared masses, pf, pk, fk: scalar products with p + k = f + Q -/
theorem virtuality (p2 f2 pf pk fk : ℝ) :
    (p2 + 2 * (pk - pf - fk) + f2) - 2 * (pk - fk) = p2 + f2 - 2 * pf := by
  ring

/-- the lowest order over both leptons' directions: the terms (1 - c)^2 and (1 + c)^2 are exchanged with c -/
theorem exchange (e d c : ℝ) : e * (1 - -c) ^ 2 + d * (1 + -c) ^ 2 = d * (1 - c) ^ 2 + e * (1 + c) ^ 2 := by
  ring

/-- two photons to a lepton pair: (1 + c^2) / (1 - c^2), flat in artanh c up to 1 + c^2 -/
theorem pair_angle (c : ℝ) (h : c ^ 2 ≠ 1) : (1 + c ^ 2) / (1 - c ^ 2) * (1 - c ^ 2) = 1 + c ^ 2 := by
  have : 1 - c ^ 2 ≠ 0 := fun e => h (by linarith)
  field_simp

/-- the shares of two ways to choose a variable add up to one, whatever the densities -/
theorem shares (a b : ℝ) (h : a + b ≠ 0) : a * (1 / (a + b)) + b * (1 / (a + b)) = 1 := by
  field_simp

end PqcfGammaQuark
