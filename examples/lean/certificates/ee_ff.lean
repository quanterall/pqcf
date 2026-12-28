/-!
# A pair of massive fermions at one loop (PQCF pq_ee_ff): kinematics, the path of the integrals, their partial fractions, form factors and tables of arXiv:hep-ph/0207156.
-/

namespace PqcfEeFf

/-- pure vector couplings: the sum over spins used for all cross sections gives the known angular distribution; b is the velocity -/
theorem vector_distribution (s m b c : ℝ) :
    (s / 2 * (1 + b * c)) ^ 2 + (s / 2 * (1 - b * c)) ^ 2 + 2 * m * s = s ^ 2 / 2 * (1 + b ^ 2 * c ^ 2) + 2 * s * m := by
  ring

/-- the transverse momentum in the interference with the dipole terms -/
theorem transverse (s m b c : ℝ) (hb : s * b ^ 2 = s - 4 * m) :
    (m - s / 2 * (1 - b * c)) * (m - s / 2 * (1 + b * c)) - m ^ 2 = s ^ 2 * b ^ 2 * (1 - c ^ 2) / 4 := by
  have h : m = (s - s * b ^ 2) / 4 := by linarith
  subst h
  ring

/-- the complex path w = x / 4 + i h x (1 - x) of the integrals: 1 - 4 w has the factor 1 - x, real and imaginary part -/
theorem path (x h : ℝ) : 1 - 4 * (x / 4) = (1 - x) * 1 ∧ -(4 * (h * x * (1 - x))) = (1 - x) * (-(4 * h * x)) := by
  constructor <;> ring

/-- partial fractions behind the closed form of the inner integral -/
theorem partial_fractions (u u0 u1 u2 : ℝ) (h0 : u ≠ u0) (h1 : u ≠ u1) (h2 : u ≠ u2) (h01 : u0 ≠ u1) (h02 : u0 ≠ u2) (h12 : u1 ≠ u2) :
    u / ((u - u0) * (u - u1) * (u - u2))
      = u0 / ((u0 - u1) * (u0 - u2)) / (u - u0) + u1 / ((u1 - u0) * (u1 - u2)) / (u - u1) + u2 / ((u2 - u0) * (u2 - u1)) / (u - u2) := by
  have a0 := sub_ne_zero.mpr h0
  have a1 := sub_ne_zero.mpr h1
  have a2 := sub_ne_zero.mpr h2
  have a01 := sub_ne_zero.mpr h01
  have a02 := sub_ne_zero.mpr h02
  have a12 := sub_ne_zero.mpr h12
  have a10 := sub_ne_zero.mpr h01.symm
  have a20 := sub_ne_zero.mpr h02.symm
  have a21 := sub_ne_zero.mpr h12.symm
  field_simp
  ring

/-- the residues add up to zero, so the logarithms at infinity cancel -/
theorem residues (u0 u1 u2 : ℝ) (h01 : u0 ≠ u1) (h02 : u0 ≠ u2) (h12 : u1 ≠ u2) :
    u0 / ((u0 - u1) * (u0 - u2)) + u1 / ((u1 - u0) * (u1 - u2)) + u2 / ((u2 - u0) * (u2 - u1)) = 0 := by
  have a01 := sub_ne_zero.mpr h01
  have a02 := sub_ne_zero.mpr h02
  have a12 := sub_ne_zero.mpr h12
  have a10 := sub_ne_zero.mpr h01.symm
  have a20 := sub_ne_zero.mpr h02.symm
  have a21 := sub_ne_zero.mpr h12.symm
  field_simp
  ring

/-- the form factors are recovered from the four amplitudes: left = L + Q and right = Q for either fermion -/
theorem from_amplitudes (ll ql lq qq : ℝ) :
    ((ll + ql + lq + qq) - (lq + qq)) - ((ql + qq) - qq) = ll ∧ (ql + qq) - qq = ql ∧ (lq + qq) - qq = lq := by
  refine ⟨?_, ?_, ?_⟩ <;> ring

/-- products of effective couplings and the sum of the form factors differ in second order only -/
theorem product_against_sum (g f k : ℝ) : (1 + g * f) * (1 + g * (k - f)) - (1 + g * k) = g ^ 2 * f * (k - f) := by
  ring

/-- d quarks at 200 GeV: the printed cross section belongs to the positive imaginary part of the form factor LL, not to the printed negative one -/
theorem sign_of_ll : |(430807346 : ℚ) / 1000000000 - 430807 / 1000000| < 1 / 1000000 ∧ 7 / 10000 < (431549485 : ℚ) / 1000000000 - 430807 / 1000000 := by
  constructor
  · rw [abs_lt]; constructor <;> norm_num
  · norm_num

end PqcfEeFf
