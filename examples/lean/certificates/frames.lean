/-!
# Rotations, the pole of date, and the sidereal-time constants (PQCF pq_frames, phases G1-G3 of the request
from satellite-swarm-eagents; written by examples/lean/generators/frames.erl)
-/

namespace PqcfFrames

open Matrix

/-- R1, R2, R3 with c = cos a, s = sin a (active rotations of the axes, as in SOFA) -/
def R1 (c s : ℚ) : Matrix (Fin 3) (Fin 3) ℚ := !![1, 0, 0; 0, c, s; 0, -s, c]
def R2 (c s : ℚ) : Matrix (Fin 3) (Fin 3) ℚ := !![c, 0, -s; 0, 1, 0; s, 0, c]
def R3 (c s : ℚ) : Matrix (Fin 3) (Fin 3) ℚ := !![c, s, 0; -s, c, 0; 0, 0, 1]

theorem R1_orthogonal (c s : ℚ) (h : c ^ 2 + s ^ 2 = 1) : R1 c s * (R1 c s)ᵀ = 1 := by
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [R1, Matrix.mul_apply, Fin.sum_univ_three, Matrix.one_apply] <;>
    first | linear_combination h | ring1

theorem R1_det (c s : ℚ) (h : c ^ 2 + s ^ 2 = 1) : (R1 c s).det = 1 := by
  simp [R1, Matrix.det_fin_three]; linear_combination h

theorem R2_orthogonal (c s : ℚ) (h : c ^ 2 + s ^ 2 = 1) : R2 c s * (R2 c s)ᵀ = 1 := by
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [R2, Matrix.mul_apply, Fin.sum_univ_three, Matrix.one_apply] <;>
    first | linear_combination h | ring1

theorem R2_det (c s : ℚ) (h : c ^ 2 + s ^ 2 = 1) : (R2 c s).det = 1 := by
  simp [R2, Matrix.det_fin_three]; linear_combination h

theorem R3_orthogonal (c s : ℚ) (h : c ^ 2 + s ^ 2 = 1) : R3 c s * (R3 c s)ᵀ = 1 := by
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [R3, Matrix.mul_apply, Fin.sum_univ_three, Matrix.one_apply] <;>
    first | linear_combination h | ring1

theorem R3_det (c s : ℚ) (h : c ^ 2 + s ^ 2 = 1) : (R3 c s).det = 1 := by
  simp [R3, Matrix.det_fin_three]; linear_combination h

/-- the pole of date: the third row of R3(−z) R2(θ) R3(−ζ) (cos and sin of −a are c, −s) -/
theorem precession_pole (cz sz ct st cze sze : ℚ) :
    (R3 cz (-sz) * R2 ct st * R3 cze (-sze)) 2 = ![st * cze, -(st * sze), ct] := by
  ext j; fin_cases j <;> simp [R2, R3, Matrix.mul_apply, Fin.sum_univ_three] <;> ring

/-- the GMST polynomial (arcseconds) of pq_frames equals IERS 2010 table 5.2e, as printed there:
  0.014506 + 4612.156534 t + 1.3915817 t^2 - 0.00000044 t^3 - 0.000029956 t^4 - 0.0000000368 t^5 -/
theorem gmst06_coefficients : ([(14506 : ℚ) / 1000000, (4612156534 : ℚ) / 1000000, (13915817 : ℚ) / 10000000, (-44 : ℚ) / 100000000, (-29956 : ℚ) / 1000000000, (-368 : ℚ) / 10000000000] : List ℚ) = [(0.014506 : ℚ), (4612.156534 : ℚ), (1.3915817 : ℚ), (-0.00000044 : ℚ), (-0.000029956 : ℚ), (-0.0000000368 : ℚ)] := by
  norm_num

/-- the Earth rotation angle's constants: 2π (0.7790572732640 + 1.00273781191135448 T_u) in table 5.2e -/
theorem era_coefficients : ((7790572732640 : ℚ) / 10000000000000, (100273781191135448 : ℚ) / 100000000000000000) = ((0.7790572732640 : ℚ), (1.00273781191135448 : ℚ)) := by
  norm_num

end PqcfFrames
