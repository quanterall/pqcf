/-! arXiv:1212.3485, (vqe0) and (ncoeffs): singlet scalars on the string levels q = 1..10 between one-spin giant magnons on R×S²,
to first order in ε, for every momentum p and every J₁. Written by comparison/bozhilov/tools/levels_lean.py.
A pair (a, b) stands for a + bε + (higher order); s = sin(p/2), l = 𝒥₁, cos p = 1-2s². Input, not proved here: the expansions
K(1-ε) = Λ + (Λ-1)ε/4, E(1-ε) = 1 + (Λ-1/2)ε/2 with Λ = log(4/√ε), and v(ε) at fixed p; both are checked numerically.
Result: the printed leading terms are right. The printed coefficients of ε lack the O(ε) term δ of 𝒥₁(ε): printed - Aq₂ δ is right. -/
namespace MagnonLevels

def mul (a b : ℝ × ℝ) : ℝ × ℝ := (a.1 * b.1, a.1 * b.2 + a.2 * b.1)
infixl:70 " ⊙ " => mul
def sc (r : ℝ) (a : ℝ × ℝ) : ℝ × ℝ := (r * a.1, r * a.2)
def one : ℝ × ℝ := (1, 0)

section
variable (s l : ℝ)
/-- Λ at leading order, v², 1-v², χ_p, χ_m = 1-W, W, √χ_p, 1/√χ_p, 1/√W, 1/(1-v²) -/
noncomputable def L0 : ℝ := 1 + l / (2 * s)
noncomputable def v2 : ℝ × ℝ := (1 - s ^ 2, (1 - s ^ 2) * s ^ 2 * (1 - 2 * L0 s l) / 2)
noncomputable def w : ℝ × ℝ := one - v2 s l
noncomputable def cp : ℝ × ℝ := w s l ⊙ (1, 1 - s ^ 2)
def k2 : ℝ × ℝ := (1, -s ^ 2)
def cm : ℝ × ℝ := one - k2 s
noncomputable def rp : ℝ × ℝ := (s, (cp s l).2 / (2 * s))
noncomputable def irp : ℝ × ℝ := (1 / s, -(rp s l).2 / s ^ 2)
noncomputable def ik : ℝ × ℝ := (1, s ^ 2 / 2)
noncomputable def wi : ℝ × ℝ := (1 / s ^ 2, -(w s l).2 / s ^ 4)
/-- Λ to first order at fixed 𝒥₁ (theorem `charge`), K, E -/
noncomputable def L1 : ℝ := -(L0 s l - 1) / 4 + (L0 s l - 1 / 2) / 2 - (rp s l).2 * (L0 s l - 1) / s
noncomputable def Kj : ℝ × ℝ := (L0 s l, L1 s l + (L0 s l - 1) / 4)
noncomputable def Ej : ℝ × ℝ := (1, (L0 s l - 1 / 2) / 2)
/-- M n = ∫ χⁿ dχ/√(χ(χ_p-χ)(χ-χ_m)): M 0 = 2K/√χ_p, M 1 = 2√χ_p E, the others by `moment_step` -/
noncomputable def M : ℕ → ℝ × ℝ
  | 0 => sc 2 (Kj s l ⊙ irp s l)
  | 1 => sc 2 (rp s l ⊙ Ej s l)
  | n + 2 => sc (1 / (2 * n + 3)) (sc (2 * n + 2) ((cp s l + cm s) ⊙ M (n + 1)) - sc (2 * n + 1) (cp s l ⊙ cm s ⊙ M n))
/-- 2-(1+v²)W -/
noncomputable def A : ℝ × ℝ := sc 2 one - (one + v2 s l) ⊙ k2 s
end

/-- the recursion: the derivative of χⁿ√R/χ·χ, R = χ(p-χ)(χ-m), written with R/χ and its derivative -/
theorem moment_step (n p m c : ℝ) :
    n * ((p - c) * (c - m)) * c + ((p - c) * (c - m) + c * (p + m - 2 * c)) / 2 * c =
      -((2 * n + 3) * c ^ 3 - (2 * n + 2) * (p + m) * c ^ 2 + (2 * n + 1) * (p * m) * c) / 2 := by ring

variable (s l : ℝ) (hs : s ≠ 0)
include hs

theorem roots : rp s l ⊙ rp s l = cp s l ∧ rp s l ⊙ irp s l = one ∧ ik s ⊙ ik s ⊙ k2 s = one ∧ w s l ⊙ wi s l = one := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> ext <;> simp [mul, rp, irp, ik, k2, cp, w, wi, v2, one] <;> field_simp <;> ring

/-- 𝒥₁ = 2√χ_p (K-E) has no first-order term -/
theorem charge : sc 2 (rp s l ⊙ (Kj s l - Ej s l)) = (l, 0) := by
  ext <;> simp [mul, sc, Kj, Ej, L1, rp, L0] <;> field_simp <;> ring

theorem S_eq : cp s l + cm s = (s ^ 2, -l*s ^ 3/2 + l*s/2 - 3*s ^ 4/2 + 5*s ^ 2/2) := by
  ext <;> simp [mul, cp, cm, k2, w, v2, L0, one] <;> field_simp <;> ring
theorem P_eq : cp s l ⊙ cm s = (0, s ^ 4) := by
  ext <;> simp [mul, cp, cm, k2, w, v2, L0, one] <;> field_simp <;> ring
theorem A_eq : A s l = (s ^ 2, -l*s ^ 3/2 + l*s/2 - 3*s ^ 4/2 + 5*s ^ 2/2) := by
  ext <;> simp [mul, sc, A, k2, v2, L0, one] <;> field_simp <;> ring
theorem M0 : M s l 0 = (l/s ^ 2 + 2/s, l ^ 2/(2*s) - l ^ 2/(2*s ^ 3) + 2*l - 3*l/(2*s ^ 2) + 3*s/2 - 1/s) := by
  ext <;> simp [M, mul, sc, Kj, Ej, L1, irp, rp, cp, w, v2, L0, one] <;> field_simp <;> ring
theorem M1 : M s l 1 = (2*s, -l*s ^ 2/2 + l - 3*s ^ 3/2 + 2*s) := by
  ext <;> simp [M, mul, sc, Kj, Ej, L1, irp, rp, cp, w, v2, L0, one] <;> field_simp <;> ring
theorem M2 : M s l 2 = (4*s ^ 3/3, -l*s ^ 4 + l*s ^ 2 - 3*s ^ 5 + 4*s ^ 3) := by
  rw [M, S_eq s l hs, P_eq s l hs, M1 s l hs, M0 s l hs]
  ext <;> simp [mul, sc] <;> field_simp <;> ring
theorem M3 : M s l 3 = (16*s ^ 5/15, -4*l*s ^ 6/3 + 4*l*s ^ 4/3 - 4*s ^ 7 + 14*s ^ 5/3) := by
  rw [M, S_eq s l hs, P_eq s l hs, M2 s l hs, M1 s l hs]
  ext <;> simp [mul, sc] <;> field_simp <;> ring
theorem M4 : M s l 4 = (32*s ^ 7/35, -8*l*s ^ 8/5 + 8*l*s ^ 6/5 - 24*s ^ 9/5 + 16*s ^ 7/3) := by
  rw [M, S_eq s l hs, P_eq s l hs, M3 s l hs, M2 s l hs]
  ext <;> simp [mul, sc] <;> field_simp <;> ring
theorem M5 : M s l 5 = (256*s ^ 9/315, -64*l*s ^ 10/35 + 64*l*s ^ 8/35 - 192*s ^ 11/35 + 208*s ^ 9/35) := by
  rw [M, S_eq s l hs, P_eq s l hs, M4 s l hs, M3 s l hs]
  ext <;> simp [mul, sc] <;> field_simp <;> ring
theorem M6 : M s l 6 = (512*s ^ 11/693, -128*l*s ^ 12/63 + 128*l*s ^ 10/63 - 128*s ^ 13/21 + 2048*s ^ 11/315) := by
  rw [M, S_eq s l hs, P_eq s l hs, M5 s l hs, M4 s l hs]
  ext <;> simp [mul, sc] <;> field_simp <;> ring
theorem M7 : M s l 7 = (2048*s ^ 13/3003, -512*l*s ^ 14/231 + 512*l*s ^ 12/231 - 512*s ^ 15/77 + 4864*s ^ 13/693) := by
  rw [M, S_eq s l hs, P_eq s l hs, M6 s l hs, M5 s l hs]
  ext <;> simp [mul, sc] <;> field_simp <;> ring
theorem M8 : M s l 8 = (4096*s ^ 15/6435, -1024*l*s ^ 16/429 + 1024*l*s ^ 14/429 - 1024*s ^ 17/143 + 2048*s ^ 15/273) := by
  rw [M, S_eq s l hs, P_eq s l hs, M7 s l hs, M6 s l hs]
  ext <;> simp [mul, sc] <;> field_simp <;> ring
theorem M9 : M s l 9 = (65536*s ^ 17/109395, -16384*l*s ^ 18/6435 + 16384*l*s ^ 16/6435 - 16384*s ^ 19/2145 + 10240*s ^ 17/1287) := by
  rw [M, S_eq s l hs, P_eq s l hs, M8 s l hs, M7 s l hs]
  ext <;> simp [mul, sc] <;> field_simp <;> ring
theorem M10 : M s l 10 = (131072*s ^ 19/230945, -32768*l*s ^ 20/12155 + 32768*l*s ^ 18/12155 - 98304*s ^ 21/12155 + 917504*s ^ 19/109395) := by
  rw [M, S_eq s l hs, P_eq s l hs, M9 s l hs, M8 s l hs]
  ext <;> simp [mul, sc] <;> field_simp <;> ring

/-- q = 1: ∫(2χ-A)^q before the prefactor, and then the bracket {..}/Aq₀ with the corrected coefficients -/
theorem N1 : sc (-1) (A s l ⊙ M s l 0) + sc (2) (M s l 1) = (-l + 2*s, -l*s ^ 2/2 - 3*s ^ 3/2) := by
  rw [A_eq s l hs, M0 s l hs, M1 s l hs]
  ext <;> simp [mul, sc] <;> field_simp <;> ring
theorem level1 : ik s ⊙ (sc (-1) (A s l ⊙ M s l 0) + sc (2) (M s l 1)) =
    ((16 * s + -8 * l) / 8, ((-2 + 2 * (1 - 2 * s ^ 2)) * s + (-4 + 4 * (1 - 2 * s ^ 2)) * l) / 8) := by
  rw [N1 s l hs]
  ext <;> simp [mul, wi, ik, w, v2, L0, one] <;> field_simp <;> ring

/-- q = 2: ∫(2χ-A)^q before the prefactor, and then the bracket {..}/Aq₀ with the corrected coefficients -/
theorem N2 : sc (1) (A s l ⊙ A s l ⊙ M s l 0) + sc (-4) (A s l ⊙ M s l 1) + sc (4) (M s l 2) = (l*s ^ 2 - 2*s ^ 3/3, -l ^ 2*s ^ 3/2 + l ^ 2*s/2 - l*s ^ 4 + 3*l*s ^ 2/2 + 3*s ^ 5/2 - 3*s ^ 3) := by
  rw [A_eq s l hs, M0 s l hs, M1 s l hs, M2 s l hs]
  ext <;> simp [mul, sc] <;> field_simp <;> ring
theorem level2 : wi s l ⊙ ik s ⊙ (sc (1) (A s l ⊙ A s l ⊙ M s l 0) + sc (-4) (A s l ⊙ M s l 1) + sc (4) (M s l 2)) =
    ((-16 * s + 24 * l) / 24, ((-54 + -10 * (1 - 2 * s ^ 2)) * s + (28 + 4 * (1 - 2 * s ^ 2)) * l) / 24) := by
  rw [N2 s l hs]
  ext <;> simp [mul, wi, ik, w, v2, L0, one] <;> field_simp <;> ring

/-- q = 3: ∫(2χ-A)^q before the prefactor, and then the bracket {..}/Aq₀ with the corrected coefficients -/
theorem N3 : sc (-1) (A s l ⊙ A s l ⊙ A s l ⊙ M s l 0) + sc (6) (A s l ⊙ A s l ⊙ M s l 1) + sc (-12) (A s l ⊙ M s l 2) + sc (8) (M s l 3) = (-l*s ^ 4 + 38*s ^ 5/15, l ^ 2*s ^ 5 - l ^ 2*s ^ 3 - l*s ^ 6/6 - l*s ^ 4/3 - 19*s ^ 7/2 + 22*s ^ 5/3) := by
  rw [A_eq s l hs, M0 s l hs, M1 s l hs, M2 s l hs, M3 s l hs]
  ext <;> simp [mul, sc] <;> field_simp <;> ring
theorem level3 : wi s l ⊙ wi s l ⊙ ik s ⊙ (sc (-1) (A s l ⊙ A s l ⊙ A s l ⊙ M s l 0) + sc (6) (A s l ⊙ A s l ⊙ M s l 1) + sc (-12) (A s l ⊙ M s l 2) + sc (8) (M s l 3)) =
    ((152 * s + -60 * l) / 60, ((117 + 171 * (1 - 2 * s ^ 2)) * s + (-86 + -26 * (1 - 2 * s ^ 2)) * l) / 60) := by
  rw [N3 s l hs]
  ext <;> simp [mul, wi, ik, w, v2, L0, one] <;> field_simp <;> ring

/-- q = 4: ∫(2χ-A)^q before the prefactor, and then the bracket {..}/Aq₀ with the corrected coefficients -/
theorem N4 : sc (1) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 0) + sc (-8) (A s l ⊙ A s l ⊙ A s l ⊙ M s l 1) + sc (24) (A s l ⊙ A s l ⊙ M s l 2) + sc (-32) (A s l ⊙ M s l 3) + sc (16) (M s l 4) = (l*s ^ 6 - 158*s ^ 7/105, -3*l ^ 2*s ^ 7/2 + 3*l ^ 2*s ^ 5/2 - 28*l*s ^ 8/15 + 71*l*s ^ 6/30 + 79*s ^ 9/10 - 31*s ^ 7/3) := by
  rw [A_eq s l hs, M0 s l hs, M1 s l hs, M2 s l hs, M3 s l hs, M4 s l hs]
  ext <;> simp [mul, sc] <;> field_simp <;> ring
theorem level4 : wi s l ⊙ wi s l ⊙ wi s l ⊙ ik s ⊙ (sc (1) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 0) + sc (-8) (A s l ⊙ A s l ⊙ A s l ⊙ M s l 1) + sc (24) (A s l ⊙ A s l ⊙ M s l 2) + sc (-32) (A s l ⊙ M s l 3) + sc (16) (M s l 4)) =
    ((-632 * s + 420 * l) / 420, ((-2365 + -1027 * (1 - 2 * s ^ 2)) * s + (866 + 446 * (1 - 2 * s ^ 2)) * l) / 420) := by
  rw [N4 s l hs]
  ext <;> simp [mul, wi, ik, w, v2, L0, one] <;> field_simp <;> ring

/-- q = 5: ∫(2χ-A)^q before the prefactor, and then the bracket {..}/Aq₀ with the corrected coefficients -/
theorem N5 : sc (-1) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 0) + sc (10) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 1) + sc (-40) (A s l ⊙ A s l ⊙ A s l ⊙ M s l 2) + sc (80) (A s l ⊙ A s l ⊙ M s l 3) + sc (-80) (A s l ⊙ M s l 4) + sc (32) (M s l 5) = (-l*s ^ 8 + 902*s ^ 9/315, 2*l ^ 2*s ^ 9 - 2*l ^ 2*s ^ 7 - 31*l*s ^ 10/70 - 2*l*s ^ 8/35 - 1353*s ^ 11/70 + 1748*s ^ 9/105) := by
  rw [A_eq s l hs, M0 s l hs, M1 s l hs, M2 s l hs, M3 s l hs, M4 s l hs, M5 s l hs]
  ext <;> simp [mul, sc] <;> field_simp <;> ring
theorem level5 : wi s l ⊙ wi s l ⊙ wi s l ⊙ wi s l ⊙ ik s ⊙ (sc (-1) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 0) + sc (10) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 1) + sc (-40) (A s l ⊙ A s l ⊙ A s l ⊙ M s l 2) + sc (80) (A s l ⊙ A s l ⊙ M s l 3) + sc (-80) (A s l ⊙ M s l 4) + sc (32) (M s l 5)) =
    ((7216 * s + -2520 * l) / 2520, ((12186 + 15334 * (1 - 2 * s ^ 2)) * s + (-6028 + -3508 * (1 - 2 * s ^ 2)) * l) / 2520) := by
  rw [N5 s l hs]
  ext <;> simp [mul, wi, ik, w, v2, L0, one] <;> field_simp <;> ring

/-- q = 6: ∫(2χ-A)^q before the prefactor, and then the bracket {..}/Aq₀ with the corrected coefficients -/
theorem N6 : sc (1) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 0) + sc (-12) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 1) + sc (60) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 2) + sc (-160) (A s l ⊙ A s l ⊙ A s l ⊙ M s l 3) + sc (240) (A s l ⊙ A s l ⊙ M s l 4) + sc (-192) (A s l ⊙ M s l 5) + sc (64) (M s l 6) = (l*s ^ 10 - 986*s ^ 11/495, -5*l ^ 2*s ^ 11/2 + 5*l ^ 2*s ^ 9/2 - 91*l*s ^ 12/45 + 227*l*s ^ 10/90 + 493*s ^ 13/30 - 6157*s ^ 11/315) := by
  rw [A_eq s l hs, M0 s l hs, M1 s l hs, M2 s l hs, M3 s l hs, M4 s l hs, M5 s l hs, M6 s l hs]
  ext <;> simp [mul, sc] <;> field_simp <;> ring
theorem level6 : wi s l ⊙ wi s l ⊙ wi s l ⊙ wi s l ⊙ wi s l ⊙ ik s ⊙ (sc (1) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 0) + sc (-12) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 1) + sc (60) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 2) + sc (-160) (A s l ⊙ A s l ⊙ A s l ⊙ M s l 3) + sc (240) (A s l ⊙ A s l ⊙ M s l 4) + sc (-192) (A s l ⊙ M s l 5) + sc (64) (M s l 6)) =
    ((-55216 * s + 27720 * l) / 27720, ((-258834 + -144942 * (1 - 2 * s ^ 2)) * s + (83188 + 55468 * (1 - 2 * s ^ 2)) * l) / 27720) := by
  rw [N6 s l hs]
  ext <;> simp [mul, wi, ik, w, v2, L0, one] <;> field_simp <;> ring

/-- q = 7: ∫(2χ-A)^q before the prefactor, and then the bracket {..}/Aq₀ with the corrected coefficients -/
theorem N7 : sc (-1) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 0) + sc (14) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 1) + sc (-84) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 2) + sc (280) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 3) + sc (-560) (A s l ⊙ A s l ⊙ A s l ⊙ M s l 4) + sc (672) (A s l ⊙ A s l ⊙ M s l 5) + sc (-448) (A s l ⊙ M s l 6) + sc (128) (M s l 7) = (-l*s ^ 12 + 139826*s ^ 13/45045, 3*l ^ 2*s ^ 13 - 3*l ^ 2*s ^ 11 - 7543*l*s ^ 14/6930 + 2039*l*s ^ 12/3465 - 69913*s ^ 15/2310 + 18814*s ^ 13/693) := by
  rw [A_eq s l hs, M0 s l hs, M1 s l hs, M2 s l hs, M3 s l hs, M4 s l hs, M5 s l hs, M6 s l hs, M7 s l hs]
  ext <;> simp [mul, sc] <;> field_simp <;> ring
theorem level7 : wi s l ⊙ wi s l ⊙ wi s l ⊙ wi s l ⊙ wi s l ⊙ wi s l ⊙ ik s ⊙ (sc (-1) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 0) + sc (14) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 1) + sc (-84) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 2) + sc (280) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 3) + sc (-560) (A s l ⊙ A s l ⊙ A s l ⊙ M s l 4) + sc (672) (A s l ⊙ A s l ⊙ M s l 5) + sc (-448) (A s l ⊙ M s l 6) + sc (128) (M s l 7)) =
    ((559304 * s + -180180 * l) / 180180, ((1465903 + 1747825 * (1 - 2 * s ^ 2)) * s + (-605762 + -425582 * (1 - 2 * s ^ 2)) * l) / 180180) := by
  rw [N7 s l hs]
  ext <;> simp [mul, wi, ik, w, v2, L0, one] <;> field_simp <;> ring

/-- q = 8: ∫(2χ-A)^q before the prefactor, and then the bracket {..}/Aq₀ with the corrected coefficients -/
theorem N8 : sc (1) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 0) + sc (-16) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 1) + sc (112) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 2) + sc (-448) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 3) + sc (1120) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 4) + sc (-1792) (A s l ⊙ A s l ⊙ A s l ⊙ M s l 5) + sc (1792) (A s l ⊙ A s l ⊙ M s l 6) + sc (-1024) (A s l ⊙ M s l 7) + sc (256) (M s l 8) = (l*s ^ 14 - 35026*s ^ 15/15015, -7*l ^ 2*s ^ 15/2 + 7*l ^ 2*s ^ 13/2 - 1754*l*s ^ 16/1001 + 4509*l*s ^ 14/2002 + 52539*s ^ 17/2002 - 1347389*s ^ 15/45045) := by
  rw [A_eq s l hs, M0 s l hs, M1 s l hs, M2 s l hs, M3 s l hs, M4 s l hs, M5 s l hs, M6 s l hs, M7 s l hs, M8 s l hs]
  ext <;> simp [mul, sc] <;> field_simp <;> ring
theorem level8 : wi s l ⊙ wi s l ⊙ wi s l ⊙ wi s l ⊙ wi s l ⊙ wi s l ⊙ wi s l ⊙ ik s ⊙ (sc (1) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 0) + sc (-16) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 1) + sc (112) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 2) + sc (-448) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 3) + sc (1120) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 4) + sc (-1792) (A s l ⊙ A s l ⊙ A s l ⊙ M s l 5) + sc (1792) (A s l ⊙ A s l ⊙ M s l 6) + sc (-1024) (A s l ⊙ M s l 7) + sc (256) (M s l 8)) =
    ((-420312 * s + 180180 * l) / 180180, ((-2394833 + -1523631 * (1 - 2 * s ^ 2)) * s + (713226 + 533046 * (1 - 2 * s ^ 2)) * l) / 180180) := by
  rw [N8 s l hs]
  ext <;> simp [mul, wi, ik, w, v2, L0, one] <;> field_simp <;> ring

/-- q = 9: ∫(2χ-A)^q before the prefactor, and then the bracket {..}/Aq₀ with the corrected coefficients -/
theorem N9 : sc (-1) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 0) + sc (18) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 1) + sc (-144) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 2) + sc (672) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 3) + sc (-2016) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 4) + sc (4032) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 5) + sc (-5376) (A s l ⊙ A s l ⊙ A s l ⊙ M s l 6) + sc (4608) (A s l ⊙ A s l ⊙ M s l 7) + sc (-2304) (A s l ⊙ M s l 8) + sc (512) (M s l 9) = (-l*s ^ 16 + 2522474*s ^ 17/765765, 4*l ^ 2*s ^ 17 - 4*l ^ 2*s ^ 15 - 180157*l*s ^ 18/90090 + 67556*l*s ^ 16/45045 - 1261237*s ^ 19/30030 + 1734088*s ^ 17/45045) := by
  rw [A_eq s l hs, M0 s l hs, M1 s l hs, M2 s l hs, M3 s l hs, M4 s l hs, M5 s l hs, M6 s l hs, M7 s l hs, M8 s l hs, M9 s l hs]
  ext <;> simp [mul, sc] <;> field_simp <;> ring
theorem level9 : wi s l ⊙ wi s l ⊙ wi s l ⊙ wi s l ⊙ wi s l ⊙ wi s l ⊙ wi s l ⊙ wi s l ⊙ ik s ⊙ (sc (-1) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 0) + sc (18) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 1) + sc (-144) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 2) + sc (672) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 3) + sc (-2016) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 4) + sc (4032) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 5) + sc (-5376) (A s l ⊙ A s l ⊙ A s l ⊙ M s l 6) + sc (4608) (A s l ⊙ A s l ⊙ M s l 7) + sc (-2304) (A s l ⊙ M s l 8) + sc (512) (M s l 9)) =
    ((10089896 * s + -3063060 * l) / 3063060, ((35937579 + 41620821 * (1 - 2 * s ^ 2)) * s + (-13288298 + -10225238 * (1 - 2 * s ^ 2)) * l) / 3063060) := by
  rw [N9 s l hs]
  ext <;> simp [mul, wi, ik, w, v2, L0, one] <;> field_simp <;> ring

/-- q = 10: ∫(2χ-A)^q before the prefactor, and then the bracket {..}/Aq₀ with the corrected coefficients -/
theorem N10 : sc (1) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 0) + sc (-20) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 1) + sc (180) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 2) + sc (-960) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 3) + sc (3360) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 4) + sc (-8064) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 5) + sc (13440) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 6) + sc (-15360) (A s l ⊙ A s l ⊙ A s l ⊙ M s l 7) + sc (11520) (A s l ⊙ A s l ⊙ M s l 8) + sc (-5120) (A s l ⊙ M s l 9) + sc (1024) (M s l 10) = (l*s ^ 18 - 37739402*s ^ 19/14549535, -9*l ^ 2*s ^ 19/2 + 9*l ^ 2*s ^ 17/2 - 902977*l*s ^ 20/765765 + 2571719*l*s ^ 18/1531530 + 18869701*s ^ 21/510510 - 31482071*s ^ 19/765765) := by
  rw [A_eq s l hs, M0 s l hs, M1 s l hs, M2 s l hs, M3 s l hs, M4 s l hs, M5 s l hs, M6 s l hs, M7 s l hs, M8 s l hs, M9 s l hs, M10 s l hs]
  ext <;> simp [mul, sc] <;> field_simp <;> ring
theorem level10 : wi s l ⊙ wi s l ⊙ wi s l ⊙ wi s l ⊙ wi s l ⊙ wi s l ⊙ wi s l ⊙ wi s l ⊙ wi s l ⊙ ik s ⊙ (sc (1) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 0) + sc (-20) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 1) + sc (180) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 2) + sc (-960) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 3) + sc (3360) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 4) + sc (-8064) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 5) + sc (13440) (A s l ⊙ A s l ⊙ A s l ⊙ A s l ⊙ M s l 6) + sc (-15360) (A s l ⊙ A s l ⊙ A s l ⊙ M s l 7) + sc (11520) (A s l ⊙ A s l ⊙ M s l 8) + sc (-5120) (A s l ⊙ M s l 9) + sc (1024) (M s l 10)) =
    ((-301915216 * s + 116396280 * l) / 116396280, ((-2030298446 + -1396357874 * (1 - 2 * s ^ 2)) * s + (573341068 + 456944788 * (1 - 2 * s ^ 2)) * l) / 116396280) := by
  rw [N10 s l hs]
  ext <;> simp [mul, wi, ik, w, v2, L0, one] <;> field_simp <;> ring

omit s l hs
/-- the printed coefficients (Aq₃..Aq₇) and the corrected ones differ by Aq₂ δ with δ = -s/2 + l(1+3c)/8 + l²(1+c)/(8s), q = 1..10 -/
def printed : List (ℚ × ℚ × ℚ × ℚ × ℚ × ℚ) := [(-8, 2, 2, -5, 1, -1), (24, -66, -10, 31, 13, 3), (-60, 147, 171, -187/2, -97/2, -15/2), (420, -2575, -1027, 1837/2, 1207/2, 105/2), (-2520, 13446, 15334, -6343, -4453, -315), (27720, -272694, -144942, 86653, 65863, 3465), (-180180, 1555993, 1747825, -1256569/2, -986299/2, -45045/2), (180180, -2484923, -1523631, 1471497/2, 1201227/2, 45045/2), (-3063060, 37469109, 41620821, -27342361/2, -22747771/2, -765765/2), (116396280, -2088496586, -1396357874, 587890603, 500593393, 14549535)]
def corrected : List (ℚ × ℚ × ℚ × ℚ) := [(-2, 2, -4, 4), (-54, -10, 28, 4), (117, 171, -86, -26), (-2365, -1027, 866, 446), (12186, 15334, -6028, -3508), (-258834, -144942, 83188, 55468), (1465903, 1747825, -605762, -425582), (-2394833, -1523631, 713226, 533046), (35937579, 41620821, -13288298, -10225238), (-2030298446, -1396357874, 573341068, 456944788)]
theorem table : printed.map (fun (a2, a3, a4, a5, a6, a7) => (a3 + a2 / 2, a4, a5 - a2 / 8, a6 - 3 * a2 / 8, a7 - a2 / 8)) =
    corrected.map (fun (b3, b4, b5, b6) => (b3, b4, b5, b6, 0)) := by
  norm_num [printed, corrected]
theorem delta_step (a2 a3 a4 a5 a6 a7 c s l : ℝ) (h : s ≠ 0) :
    (a3 + a4 * c) * s + (a5 + a6 * c) * l + a7 / s * (1 + c) * l ^ 2 - a2 * (-s / 2 + l * (1 + 3 * c) / 8 + l ^ 2 * (1 + c) / (8 * s)) =
      ((a3 + a2 / 2) + a4 * c) * s + ((a5 - a2 / 8) + (a6 - 3 * a2 / 8) * c) * l + (a7 - a2 / 8) / s * (1 + c) * l ^ 2 := by
  field_simp; ring

/-- arXiv:1304.2139, pp. 14-15: the coefficients of ε cos Φ, and the constant term, for the TsT-deformed background, q = 1..5. Left the
printed ones minus A₂ δ(Φ), δ(Φ) = -s/2 + cos Φ (l(1+3c) + l²(1+c)/s)/8; right the corrected ones. The terms with γ̃ sin Φ do not change.
Here c = cos p, F = cos Φ, cot²(p/2) = (1+c)/(1-c), 1-c = 2s² -/
theorem twisted (s l c F : ℝ) (h : s ≠ 0) (hc : c = 1 - 2 * s ^ 2) :
    let d := -s / 2 + F * (l * (1 + 3 * c) + l ^ 2 * (1 + c) / s) / 8
    let ct := (1 + c) / (2 * s ^ 2)
    s * (4 - (2 * (1 - c + l ^ 2 * ct) + l * (5 - c) / s) * F) + 8 * d = F * (-2 * (1 - c) * s - 4 * (1 - c) * l) ∧
    12 * s + (2 * (27 + 5 * c) * s - l * (31 + 13 * c + 3 * l * (1 + c) / s)) * F + 24 * d = F * (2 * (27 + 5 * c) * s - 4 * (7 + c) * l) ∧
    60 * s + (18 * (13 + 19 * c) * s - l * (187 + 97 * c + 15 * l * (1 + c) / s)) * F + 120 * d =
      F * (18 * (13 + 19 * c) * s - 4 * (43 + 13 * c) * l) ∧
    s * (420 + (4730 + 2054 * c - l * (1837 + 1207 * c) / s - 210 * l ^ 2 * ct) * F) + 840 * d =
      F * ((4730 + 2054 * c) * s - 4 * (433 + 223 * c) * l) ∧
    1260 * s + (2 * (6093 + 7667 * c) * s - l * (6343 + 4453 * c + 315 * l * (1 + c) / s)) * F + 2520 * d =
      F * (2 * (6093 + 7667 * c) * s - 4 * (1507 + 877 * c) * l) := by
  subst hc
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> field_simp <;> ring

end MagnonLevels
