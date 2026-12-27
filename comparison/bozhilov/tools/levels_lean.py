#!/usr/bin/env python3
"""Writes examples/lean/certificates/magnon_levels.lean to stdout: the coefficients of eps for the string levels q = 1..10 of
arXiv:1212.3485 from the expansions of K and E. SymPy only finds the closed forms; Lean proves them.
  docker run --rm --network none -v $PWD:/p:ro --entrypoint python pqcf-oracle /p/comparison/bozhilov/tools/levels_lean.py"""
from sympy import symbols, Rational as Q, factor, expand, binomial, together, fraction, Poly
s, l = symbols('s l')
mul = lambda a, b: (a[0]*b[0], a[0]*b[1] + a[1]*b[0])
sc = lambda r, a: (r*a[0], r*a[1])
add = lambda a, b: (a[0]+b[0], a[1]+b[1])
clean = lambda a: tuple(expand(together(x)) for x in a)
L0 = 1 + l/(2*s); v2 = (1-s**2, (1-s**2)*s**2*(1-2*L0)/2); w = (s**2, -v2[1])
cp = clean(mul(w, (1, 1-s**2))); cm = (0, s**2); rp = (s, cp[1]/(2*s)); irp = (1/s, -rp[1]/s**2); ik = (1, s**2/2); k2 = (1, -s**2)
L1 = -(L0-1)/4 + (L0-Q(1, 2))/2 - rp[1]*(L0-1)/s
K = (L0, L1 + (L0-1)/4); E = (1, (L0-Q(1, 2))/2)
M = [clean(sc(2, mul(K, irp))), clean(sc(2, mul(rp, E)))]
S, P = clean(add(cp, cm)), clean(mul(cp, cm))
for n in range(2, 11):
    M.append(clean(sc(Q(1, 2*n-1), add(sc(2*(n-1), mul(S, M[n-1])), sc(-(2*n-3), mul(P, M[n-2]))))))
al = clean(add(sc(Q(1, 2), mul(add((1, 0), v2), k2)), (-1, 0)))      # A/2 = 1-(1+v^2)W/2 is -al
A = sc(-2, al)
wi = (1/s**2, -w[1]/s**4)
A0 = [8, 24, 60, 420, 2520, 27720, 180180, 180180, 3063060, 116396280]
A1 = [16, -16, 152, -632, 7216, -55216, 559304, -420312, 10089896, -301915216]
A2 = [-8, 24, -60, 420, -2520, 27720, -180180, 180180, -3063060, 116396280]
A3 = [2, -66, 147, -2575, 13446, -272694, 1555993, -2484923, 37469109, -2088496586]
A4 = [2, -10, 171, -1027, 15334, -144942, 1747825, -1523631, 41620821, -1396357874]
A5 = [-5, 31, -Q(187, 2), Q(1837, 2), -6343, 86653, -Q(1256569, 2), Q(3*490499, 2), -Q(27342361, 2), 587890603]
A6 = [1, 13, -Q(97, 2), Q(1207, 2), -4453, 65863, -Q(986299, 2), Q(3*400409, 2), -Q(22747771, 2), 500593393]
A7 = [-1, 3, -Q(15, 2), Q(105, 2), -315, 3465, -Q(45045, 2), Q(3*15015, 2), -Q(765765, 2), 14549535]
pw = lambda a, n: (a[0]**n, n*a[0]**(n-1)*a[1] if n else 0)
def lean(e):
    e = expand(e); t = str(e).replace('**', ' ^ ')
    return t
pr = lambda a: '(%s, %s)' % (lean(a[0]), lean(a[1]))
out = []
p = out.append
p('''/-! arXiv:1212.3485, (vqe0) and (ncoeffs): singlet scalars on the string levels q = 1..10 between one-spin giant magnons on R×S²,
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
''')
p('theorem S_eq : cp s l + cm s = %s := by\n  ext <;> simp [mul, cp, cm, k2, w, v2, L0, one] <;> field_simp <;> ring' % pr(S))
p('theorem P_eq : cp s l ⊙ cm s = %s := by\n  ext <;> simp [mul, cp, cm, k2, w, v2, L0, one] <;> field_simp <;> ring' % pr(P))
p('theorem A_eq : A s l = %s := by\n  ext <;> simp [mul, sc, A, k2, v2, L0, one] <;> field_simp <;> ring' % pr(clean(A)))
for n in range(11):
    if n < 2:
        p('theorem M%d : M s l %d = %s := by\n  ext <;> simp [M, mul, sc, Kj, Ej, L1, irp, rp, cp, w, v2, L0, one] <;> field_simp <;> ring' % (n, n, pr(M[n])))
    else:
        p('theorem M%d : M s l %d = %s := by\n  rw [M, S_eq s l hs, P_eq s l hs, M%d s l hs, M%d s l hs]\n  ext <;> simp [mul, sc] <;> field_simp <;> ring' % (n, n, pr(M[n]), n-1, n-2))
p('')
for q in range(1, 11):
    # (1-v^2)^(1-q)/sqrt(W) * sum binom (-A)^(q-i) (2)^i M_i, over q: bracket {..}/Aq0
    N = (0, 0)
    for i in range(q+1):
        N = add(N, sc((-1)**(q-i)*binomial(q, i)*2**i, mul(pw(A, q-i), M[i])))
    N = clean(N)
    F = clean(mul(mul(pw(wi, q-1), ik), N))
    sgn = 1
    i = q-1; c = 1-2*s**2
    lead = expand((A1[i]*s + A2[i]*l)/Q(A0[i]))
    a3, a4, a5, a6 = A3[i]+Q(A2[i], 2), A4[i], A5[i]-Q(A2[i], 8), A6[i]-Q(3*A2[i], 8)
    cor = expand(((a3+a4*c)*s + (a5+a6*c)*l)/Q(A0[i]))
    ok = expand(F[0]-lead) == 0 and expand(F[1]-cor) == 0
    import sys
    print('q', q, ok, 'ratio', together(F[0]/lead).simplify(), a3, a4, a5, a6, A7[i]-Q(A2[i], 8), file=sys.stderr)
    if '--check' in sys.argv: continue
    terms = ' + '.join('sc %s (%sM s l %d)' % ('(%d)' % ((-1)**(q-i2)*binomial(q, i2)*2**i2), 'A s l ⊙ '*(q-i2), i2) for i2 in range(q+1))
    p('''/-- q = %d: ∫(2χ-A)^q before the prefactor, and then the bracket {{..}}/Aq₀ with the corrected coefficients -/
theorem N%d : %s = %s := by
  rw [A_eq s l hs, %s]
  ext <;> simp [mul, sc] <;> field_simp <;> ring
theorem level%d : %sik s ⊙ (%s) =
    ((%s * s + %s * l) / %s, ((%s + %s * (1 - 2 * s ^ 2)) * s + (%s + %s * (1 - 2 * s ^ 2)) * l) / %s) := by
  rw [N%d s l hs]
  ext <;> simp [mul, wi, ik, w, v2, L0, one] <;> field_simp <;> ring
'''.replace('{{', '{').replace('}}', '}') % (q, q, terms, pr(N), ', '.join('M%d s l hs' % i2 for i2 in range(q+1)), q, 'wi s l ⊙ '*(q-1), terms,
       A1[i], A2[i], A0[i], a3, a4, a5, a6, A0[i], q))
p('''omit s l hs
/-- the printed coefficients (Aq₃..Aq₇) and the corrected ones differ by Aq₂ δ with δ = -s/2 + l(1+3c)/8 + l²(1+c)/(8s), q = 1..10 -/
def printed : List (ℚ × ℚ × ℚ × ℚ × ℚ × ℚ) := [%s]
def corrected : List (ℚ × ℚ × ℚ × ℚ) := [%s]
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

end MagnonLevels''' % (', '.join('(%s, %s, %s, %s, %s, %s)' % t for t in zip(A2, A3, A4, A5, A6, A7)),
     ', '.join('(%s, %s, %s, %s)' % (a3+Q(a2, 2), a4, a5-Q(a2, 8), a6-Q(3*a2, 8)) for a2, a3, a4, a5, a6 in zip(A2, A3, A4, A5, A6))))
print('\n'.join(out))
