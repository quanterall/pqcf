/-! arXiv:1712.04816: the leading finite-size corrections (3.17), (3.18), (4.5), (5.5)-(5.7), as exact first-order algebra in ε.
A pair (a, b) stands for a + bε + (higher order); s = sin(p/2), l = J₁/T. Input, not proved here: the standard expansions
K(1-ε) = Λ + (Λ-1)ε/4, E(1-ε) = 1 + (Λ-1/2)ε/2 with Λ = log(4/√ε), and v from (3.14) (both checked numerically with PQCF).
The overall Gamma factors: (3.17) has √πΓ(2)/Γ(5/2) = 4/3, (3.18) 16/15, (4.5) √πΓ(1)/Γ(3/2) = 2; (5.x) omit √πΓ/Γ.
ε = 16 exp(-l/s - 2), so a coefficient of exp(..) in the paper is 16 times the second component here. -/
namespace ABexp

def mul (a b : ℝ × ℝ) : ℝ × ℝ := (a.1 * b.1, a.1 * b.2 + a.2 * b.1)
infixl:70 " ⊙ " => mul
def sc (r : ℝ) (a : ℝ × ℝ) : ℝ × ℝ := (r * a.1, r * a.2)
def one : ℝ × ℝ := (1, 0)

section
variable (s l : ℝ)
/-- Λ at leading order, from (3.15) -/
noncomputable def L0 : ℝ := 1 + l / (2 * s)
/-- v², from (3.14) with cos²(p/2) = 1 - s² -/
noncomputable def v2 : ℝ × ℝ := (1 - s ^ 2, (1 - s ^ 2) * s ^ 2 * (1 - 2 * L0 s l) / 2)
noncomputable def w : ℝ × ℝ := one - v2 s l
/-- 1/(1-v²) -/
noncomputable def wi : ℝ × ℝ := (1 / s ^ 2, -(w s l).2 / s ^ 4)
/-- χ_p = (1-v²)/(1-v²ε), κ² = (1-ε)/(1-v²ε), χ_m = 1-κ² -/
noncomputable def cp : ℝ × ℝ := w s l ⊙ (1, 1 - s ^ 2)
def k2 : ℝ × ℝ := (1, -s ^ 2)
def cm : ℝ × ℝ := one - k2 s
/-- √χ_p, 1/√χ_p, 1/κ -/
noncomputable def rp : ℝ × ℝ := (s, (cp s l).2 / (2 * s))
noncomputable def irp : ℝ × ℝ := (1 / s, -(rp s l).2 / s ^ 2)
noncomputable def ik : ℝ × ℝ := (1, s ^ 2 / 2)
/-- Λ to first order at fixed J₁: fixed by theorem `charge` -/
noncomputable def L1 : ℝ := -(L0 s l - 1) / 4 + (L0 s l - 1 / 2) / 2 - (rp s l).2 * (L0 s l - 1) / s
noncomputable def Kj : ℝ × ℝ := (L0 s l, L1 s l + (L0 s l - 1) / 4)
noncomputable def Ej : ℝ × ℝ := (1, (L0 s l - 1 / 2) / 2)
/-- M_n = ∫ χ^n dχ/√(χ(χ_p-χ)(χ-χ_m)): M₀, M₁ by K, E, the others by `moment_step` -/
noncomputable def M0 : ℝ × ℝ := sc 2 (Kj s l ⊙ irp s l)
noncomputable def M1 : ℝ × ℝ := sc 2 (rp s l ⊙ Ej s l)
noncomputable def M2 : ℝ × ℝ := sc (1 / 3) (sc 2 ((cp s l + cm s) ⊙ M1 s l) - cp s l ⊙ cm s ⊙ M0 s l)
noncomputable def M3 : ℝ × ℝ := sc (1 / 5) (sc 4 ((cp s l + cm s) ⊙ M2 s l) - sc 3 (cp s l ⊙ cm s ⊙ M1 s l))
/-- (1+v²)κ²/2 - 1 -/
noncomputable def al : ℝ × ℝ := sc (1 / 2) ((one + v2 s l) ⊙ k2 s) - one

/-- (3.7) with κ²+χ-1 = χ-χ_m: j = 0 and j = 2 -/
noncomputable def dil0 : ℝ × ℝ := sc (4 / 3) (ik s ⊙ (M1 s l - cm s ⊙ M0 s l))
noncomputable def dil2 : ℝ × ℝ :=
  sc (4 / 15) (ik s ⊙ ((M1 s l - cm s ⊙ M0 s l) - (M2 s l - cm s ⊙ M1 s l)))
/-- (4.4) at j = Δ = 2 with Γ((Δ+1)/2) -/
noncomputable def pr2 : ℝ × ℝ :=
  let b := sc (2 / 3) (k2 s ⊙ w s l) + cm s
  sc (1 / 2) (ik s ⊙ ((b ⊙ M0 s l - M1 s l) - (b ⊙ M1 s l - M2 s l)))
/-- (5.3) with 2^(q-1) in the numerator -/
noncomputable def q1 : ℝ × ℝ := ik s ⊙ (M1 s l + al s l ⊙ M0 s l)
noncomputable def q2 : ℝ × ℝ :=
  sc 2 (wi s l ⊙ ik s ⊙ (M2 s l + sc 2 (al s l ⊙ M1 s l) + al s l ⊙ al s l ⊙ M0 s l))
noncomputable def q3 : ℝ × ℝ :=
  sc 4 (wi s l ⊙ wi s l ⊙ ik s ⊙ (M3 s l + sc 3 (al s l ⊙ M2 s l) + sc 3 (al s l ⊙ al s l ⊙ M1 s l)
    + al s l ⊙ al s l ⊙ al s l ⊙ M0 s l))
end

/-- the recursion for the moments: derivatives of √R and χ√R, R = χ(p-χ)(χ-m) -/
theorem moment_step (p m c : ℝ) :
    let R := c * (p - c) * (c - m)
    let R' := (p - c) * (c - m) - c * (c - m) + c * (p - c)
    R' / 2 = -(3 * c ^ 2 - 2 * (p + m) * c + p * m) / 2 ∧
      R + c * R' / 2 = -(5 * c ^ 3 - 4 * (p + m) * c ^ 2 + 3 * (p * m) * c) / 2 := by
  constructor <;> ring

variable (s l : ℝ) (hs : s ≠ 0)
include hs

/-- the square roots and inverses above are what they are called -/
theorem roots : rp s l ⊙ rp s l = cp s l ∧ rp s l ⊙ irp s l = one ∧ ik s ⊙ ik s ⊙ k2 s = one ∧ w s l ⊙ wi s l = one := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> ext <;> simp [mul, rp, irp, ik, k2, cp, w, wi, v2, one] <;> field_simp <;> ring

/-- (3.9): 2√χ_p (K - E) = J₁/T with no first-order term -/
theorem charge : sc 2 (rp s l ⊙ (Kj s l - Ej s l)) = (l, 0) := by
  ext <;> simp [mul, sc, Kj, Ej, L1, rp, L0] <;> field_simp <;> ring

/-- (3.17) as printed -/
theorem eq_3_17 : dil0 s l = (8 / 3 * s, 8 / 3 * s * (-4 * s * (s + l)) / 16) := by
  ext <;> simp [dil0, mul, sc, M1, M0, Kj, Ej, L1, irp, rp, ik, cm, k2, cp, w, v2, L0, one] <;> field_simp <;> ring

/-- (3.18) as printed: cos p = 1-2s², cos 2p = 2cos²p-1, sin(3p/2) = 3s-4s³ -/
theorem eq_3_18 : dil2 s l = (8 / 45 * s * (2 + (1 - 2 * s ^ 2)),
    8 / 45 * s * (2 * (1 - 2 * s ^ 2) + 7 * (2 * (1 - 2 * s ^ 2) ^ 2 - 1) - 9
      - 18 * l * (s + (3 * s - 4 * s ^ 3) / 3)) / 16) := by
  ext <;> simp [dil2, mul, sc, M2, M1, M0, Kj, Ej, L1, irp, rp, ik, cm, k2, cp, w, v2, L0, one] <;> field_simp <;> ring

/-- (4.5): the printed leading term, and the corrected coefficient (4/3)s²(l+s) of exp(..) -/
theorem eq_4_5_corrected : pr2 s l = ((l - s) / 3, 4 / 3 * s ^ 2 * (l + s) / 16) := by
  ext <;> simp [pr2, mul, sc, M2, M1, M0, Kj, Ej, L1, irp, rp, ik, cm, k2, cp, w, v2, L0, one] <;> field_simp <;> ring

/-- (5.5): the printed leading term, and the corrected coefficient -4s²(2l+s) -/
theorem eq_5_5_corrected : q1 s l = (s - l / 2, -4 * s ^ 2 * (2 * l + s) / 16) := by
  ext <;> simp [q1, al, mul, sc, M1, M0, Kj, Ej, L1, irp, rp, ik, cm, k2, cp, w, v2, L0, one] <;> field_simp <;> ring

/-- (5.6): 4 times the printed leading term, and the corrected coefficient -/
theorem eq_5_6_corrected : q2 s l = (l / 2 - s / 3, (l * (32 / 3 - 8 / 3 * s ^ 2) + 20 / 3 * s ^ 3 - 64 / 3 * s) / 16) := by
  ext <;> simp [q2, al, wi, mul, sc, M2, M1, M0, Kj, Ej, L1, irp, rp, ik, cm, k2, cp, w, v2, L0, one] <;> field_simp <;> ring

/-- (5.7): 16 times (38s - 15l)/480, and the corrected coefficient -/
theorem eq_5_7_corrected : q3 s l = (19 / 15 * s - l / 2,
    (l * (104 / 15 * s ^ 2 - 224 / 15) - 228 / 5 * s ^ 3 + 192 / 5 * s) / 16) := by
  ext <;> simp [q3, al, wi, mul, sc, M3, M2, M1, M0, Kj, Ej, L1, irp, rp, ik, cm, k2, cp, w, v2, L0, one] <;> field_simp <;> ring

omit s l hs
/-- the printed coefficients at sin(p/2) = 3/5, J₁/T = 1 (cos p = 7/25, sin(3p/2) = 117/125, cot²(p/2) = 16/9) are not these;
(5.6), (5.7) also after multiplying by the missing 4, 16 -/
theorem printed_4_5_false : 16 * (pr2 (3/5) 1).2 ≠
    1 / (6 * (3/5)) * ((2 * (7/25) ^ 2 - 1) + 4 * (1 + 1 ^ 2) * (7/25) + 4 * 1 ^ 2 - 5 + 4 * 1 * (3/5 + 117/125) : ℝ) := by
  rw [eq_4_5_corrected _ _ (by norm_num)]; norm_num
theorem printed_5_5_false : 16 * (q1 (3/5) 1).2 ≠
    -(1 * (5 - 7/25 + 2 * 1 / (3/5)) - 2 * (3/5) * (1 + 7/25 + 1 ^ 2) : ℝ) := by
  rw [eq_5_5_corrected _ _ (by norm_num)]; norm_num
theorem printed_5_6_false : 16 * (q2 (3/5) 1).2 ≠
    4 * (1 / 24 * (2 * (1/2 * (31 + 13 * (7/25) + 6 * (1/2) / (3/5)) - 2 * (33 + 5 * (7/25) + 3 * 1 ^ 2) * (3/5))) : ℝ) := by
  rw [eq_5_6_corrected _ _ (by norm_num)]; norm_num
theorem printed_5_7_false : 16 * (q3 (3/5) 1).2 ≠
    16 * (1 / 480 * (-15 * 1 * (12 * (49 + 57 * (7/25) - 5 * 1 ^ 2 * (16/9)) - 2 * 1 * (187 + 97 * (7/25)) / (3/5))) : ℝ) := by
  rw [eq_5_7_corrected _ _ (by norm_num)]; norm_num

end ABexp
