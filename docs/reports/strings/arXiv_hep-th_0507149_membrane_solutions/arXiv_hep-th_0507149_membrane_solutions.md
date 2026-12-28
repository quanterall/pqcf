# Membrane solutions in M-theory, recalculated and checked with Lean 4: the formulas of hep-th/0507149

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the reduction of membrane dynamics in a generic background and the exact solutions on AdS₄ × S⁷, published by Bozhilov [1]. The reference values are computed in PQCF from the membrane action, its momenta and its Euler-Lagrange equations. Of 57 formulas compared, 51 agree with the paper: the reduced Lagrangian, the momenta, the equations of motion, and the general solution with its trajectory. Corrections are needed for a sign in (2.20), the moduli of two solutions with one Jacobi function, and the energy of the general solution. The central steps are also proved in Lean 4.

**Keywords:** M-theory, membranes, AdS/CFT, exact solutions, elliptic functions, PQCF, Rust, Lean 4, reproduction

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], classical solutions with large charges describe operators of the dual field theory at strong coupling [5] [6]. For M-theory, the classical solutions are membranes. They were studied on AdS₇ × S⁴ [7] [8] [9] [10], on manifolds of G₂ holonomy [11], and on products of anti-de Sitter spaces and spheres [12] [13].

The paper [1] gives a method for membranes whose shape depends on one coordinate σ of the worldvolume. It extends [14], where the dynamics depends on the time only. The example is a membrane on AdS₄ × S⁷. Later papers of the author apply the method to G₂ manifolds [15].

## 2. What is compared

- **Compared**: in Section 2, the constraints, the induced fields, the reduced Lagrangian with K, A and V, the constants of the motion, the momenta, the equations of motion and the constraints on the ansatz; in Section 3, the induced fields, the null membrane, the Lagrangians, and all solutions, by their first-order equations.
- **Not checked numerically**: the first integrals (2.22) and (2.23) for two coordinates. Lean shows for one coordinate Zα that they solve the constraint.
- **Not checked**: the equivalence with the actions of Nambu-Goto and Polyakov in general, and the equations of motion (2.4) before the reduction. After the reduction, the equations of motion are checked.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s reduced formulas. The gauge-fixed action (2.1) is evaluated on three tangent vectors. The constraints are its derivatives by the multipliers, and the momenta its derivatives by the velocities. Every solution is inserted into the first-order equation that follows from the constraint. The derivative by σ is a difference quotient.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [16]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The generic background.** It has five coordinates. No field depends on three of them. The components of the metric and of the 3-form are polynomials in the other two, with rational coefficients. There is no symmetry that could hide a wrong index or sign. The index sums of the paper are written out by the file einstein.py. The equations of motion are the Euler-Lagrange equations of the action, taken by difference quotients with the step 2⁻⁶⁰.

**Lean 4** [17] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [18] and were checked with lean-check [19].

## 4. Results

51 of the 57 comparisons agree with the paper as printed. The corrected forms of the other six agree.

**S.: section without equation numbers. Coordinates 0, 3, 4 are the xμ, and 1, 2 the xᵃ. (Ia) and (Ib) are the two ansatzes, (3.1) and (3.2).**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 2.5 | constraint of λ⁰, from ∂L/∂λ⁰ | 5.5461943 | 5.5461943 | agrees |
| 2.6 | constraint of λ¹, from ∂L/∂λ¹ | −1.0278392 | −1.0278392 | agrees |
| 2.6 | constraint of λ², from ∂L/∂λ² | 3.1095236 | 3.1095236 | agrees |
| 2.7 | the same with (2.6) used | 4.1006391 | 4.1006391 | agrees |
| 2.11 | induced metric G₀₀ | −4.588302 | −4.588302 | agrees |
| 2.11 | induced metric G₁₁ | 7.1305864 | 7.1305864 | agrees |
| 2.11 | induced metric G₂₂ | 7.1085645 | 7.1085645 | agrees |
| 2.11 | induced metric G₀₁ | 1.3171903 | 1.3171903 | agrees |
| 2.11 | induced metric G₀₂ | 4.2100911 | 4.2100911 | agrees |
| 2.11 | induced metric G₁₂ | 4.8223229 | 4.8223229 | agrees |
| 2.11 | B₀₁₂ | 1.7721206 | 1.7721206 | agrees |
| 2.12 | Lagrangian | −3.1625255 | −3.1625255 | agrees |
| S.2 | K₁₁ | −4.613516 | −4.613516 | agrees |
| S.2 | K₁₂ | −0.40063402 | −0.40063402 | agrees |
| S.2 | K₂₂ | −3.3966815 | −3.3966815 | agrees |
| S.2 | A₁ | 0.062448787 | 0.062448787 | agrees |
| S.2 | A₂ | −0.14654292 | −0.14654292 | agrees |
| S.2 | V | 6.1805517 | 6.1805517 | agrees |
| 2.15 | 2λ⁰ P²₀ | −6.3316109 | −6.3316109 | agrees |
| 2.15 | 2λ⁰ P²₃ | 2.4499274 | 2.4499274 | agrees |
| 2.15 | 2λ⁰ P²₄ | −5.4653586 | −5.4653586 | agrees |
| 2.16 | 2λ⁰ P₀, density | −3.3579759 | −3.3579759 | agrees |
| 2.16 | 2λ⁰ P₃, density | 0.90318377 | 0.90318377 | agrees |
| 2.16 | 2λ⁰ P₄, density | 1.2044766 | 1.2044766 | agrees |
| 2.17 | equation of motion, a = 1 | −0.71199857 | −0.71199857 | agrees |
| 2.17 | equation of motion, a = 2 | 0.9472769 | 0.9472769 | agrees |
| 2.18 | K(ab)Z′ᵃZ′ᵇ + U on the constraints | 0 | 0 | agrees |
| 2.19 | constraint, -(G₀₁ - λⁱ Gᵢ₁) | −0.14247896 | −0.14247896 | agrees |
| 2.20 | constraint, -(G₀₂ - λⁱ Gᵢ₂) | 3.1097831 | −4.1851072 | differs |
| S.2 | second constraint for λ² = 0 | −2.6340023 | 2.7633943 | differs |
| S.3 | induced metric G₀₀ | −2.387174 | −2.387174 | agrees |
| S.3 | induced metric G₁₁ | 1.7748104 | 1.7748104 | agrees |
| S.3 | induced metric G₂₂ | 3.8834798 | 3.8834798 | agrees |
| S.3 | induced metric G₀₁ | 1.6944463 | 1.6944463 | agrees |
| S.3 | induced metric G₀₂ | 1.8951955 | 1.8951955 | agrees |
| S.3 | induced metric G₁₂ | 2.0857283 | 2.0857283 | agrees |
| S.3 | B₀₁₂ | −0.13752692 | −0.13752692 | agrees |
| S.3 | (Ia): G₀₀ on the trajectory ρ(α) | 0 | 0 | agrees |
| S.3 | (Ia): Λ₀⁰ E by S and J | 4981.1463 | 134.66973 | differs |
| S.3 | (Ib): Nambu-Goto Lagrangian | −0.73696067 | −0.73696067 | agrees |
| S.3 | (Ib): Lagrangian | −1.5193485 | −1.5193485 | agrees |
| S.3 | (Ib): K₁₁ | −0.41173611 | −0.41173611 | agrees |
| S.3 | (Ib): K₂₂ | −0.32474954 | −0.32474954 | agrees |
| S.3 | (Ib): V | 3.7973303 | 3.7973303 | agrees |
| S.3 | (Ib): E, density | 2.5154047 | 2.5154047 | agrees |
| S.3 | (Ib): S, density | 0.2557319 | 0.2557319 | agrees |
| S.3 | α = 0: dρ/dσ | 7.1445606 | 7.1445606 | agrees |
| S.3 | α = α₀, first solution: dρ/dσ | 2.354946 | 2.4529052 | differs |
| S.3 | α = α₀, second solution: dρ/dσ | 2.3179882 | 2.2753112 | differs |
| S.3 | ρ = ρ₀: dα/dσ | 3.4650351 | 3.4650351 | agrees |
| 3.3 | equation of motion of ρ | 2.1467652 | 2.1467652 | agrees |
| 3.4 | equation of motion of α | −0.0066961005 | −0.0066961005 | agrees |
| S.3 | ρ, (3.3) with the constraint, for (K₁₁ρ′)² | 0 | 0 | agrees |
| S.3 | α, (3.4) with the constraint, for (K₂₂α′)² | 0 | 0 | agrees |
| S.3 | general solution: d cosh ρ/dσ | 0.066586915 | 0.066586915 | agrees |
| S.3 | the trajectory α(ρ) | 0.52672561 | 0.52672561 | agrees |
| S.3 | energy of the general solution | 56.339442 | 99.95366 | differs |

## 5. The corrections

**The third constraint.** The last term of (2.20) must have a minus sign:

λ² g(ab) Z′ᵃZ′ᵇ + (λ²Λ₂ − (Λ₀ − λⁱΛᵢ)) g(μa) Z′ᵃ − Λ₂ (Λ₀ − λⁱΛᵢ) g(μν) = 0,

where the indices μ and ν of Λ are omitted. For λ² = 0 the second condition is then (Λ₀ − λ¹Λ₁)(g(μa)Z′ᵃ + Λ₂g(μν)) = 0, with a plus sign. The two solutions that the paper gives, Λ₀ = λ¹Λ₁ and the block-diagonal case, are not affected.

**The null membrane.** In the relation of E, S and J, the last term must be divided by the area V of the worldvolume, (2π)² for two periods 2π, because it is quadratic in J. For densities the printed form is right.

**The solutions with fixed α.** Let q = (Λ₀³/Λ₀⁰)² sin²α₀.

- For q &lt; 1, tanh ρ = sn(σ/A) solves the equation if the modulus is k² = q. The paper gives k² = 1 − q, which is the complementary modulus.
- For q > 1, the printed form with 1/√(1 + k²) and k² = q − 1 is right outside sn. But the modulus of sn itself must be 1/(1 + k²) = 1/q. The paper uses the letter k for both.

The solutions for α = 0 and for fixed ρ are right.

**The energy of the general solution.** With E₀ as defined there and both periods 2π,

E = A²E₀ + (πCK²/(λ⁰Λ₀⁰)) {sn(2πC) dn(2πC)/cn(2πC) − E(φ, k)}, sin φ = sn(2πC).

The printed factor is half of this, and the printed integral E(k) is the complete one. The incomplete integral is needed, since the solution runs from σ = 0 to 2π. The formula holds as long as cn(Cσ) has no zero in this range.

## 6. What Lean 4 certifies

**The theorems of m2_branes.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| third_constraint | The third constraint, with the corrected sign of its last term |
| null_membrane | The relation of E, S and J of the null membrane, with the area V |
| first_modulus | The modulus of the first solution is (Λ₀³/Λ₀⁰)² sin²α₀ and no other |
| second_modulus | The second solution solves the constraint with the modulus 1/(1 + k²) |
| general_roots | The first integral of the general solution factorises with A |
| energy_factor | The factor in the energy of the general solution is twice the printed one |
| first_integrals | The first integrals for two coordinates solve the constraint |

**What is assumed.** The derivative of sn is taken from the literature. That the integrals and the equations of motion have the form used is checked numerically.

## 7. Limitations

- Agreement with the integrals shows that a formula follows from the metric and the ansatz. It does not test the dual gauge theory.
- The numerical comparison is made at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
- The differences, where there are any, have not been discussed with the author.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 8. How to reproduce the results

### What you need

A Linux machine, x86_64 or aarch64, with git and Docker. The numbers need about 3 GB of disk and 4 GB of memory. The Lean certificates need about 12 GB more disk and 8 GB of memory. No Mathematica, Maple or Python is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
git clone https://github.com/quanterall/erlang-lean4.git
cd pqcf
ls comparison/bozhilov/m2_branes.erl examples/lean/certificates/m2_branes.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0507149 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_hep-th_0507149_membrane_solutions/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary hep-th/0507149: 57 comparisons; printed form agrees in 51,
         differs in 6; of 6 corrected forms 6 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript hep-th/0507149
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| generic background | gmn/1, bmn/1 at x¹, x² = 3/7, 5/9; windings gp/0; Z′, Z″: v0/0, w0/0 |
| multipliers | λ⁰, λ¹, λ² = 2/3, 3/10, −1/5; T₂ = 3/8: pr0/0 |
| AdS₄ × S⁷ | l₁₁ = 5/4, B = 7/5, k = 8/3, T₂ = 3/10, λ⁰ = 2/3; ρ, α = 4/5, 7/10: example/1 |
| solutions | σ = A/3; Λ₀³ = 2/3 and 9/4: solutions/5; the general one with σ = 5/2: general/5 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(2.20) constraint, -(G_02 - lambda^i G_i2)
       3.109783127 -4.185107175 DIFFERS
       corrected -4.185107175 agrees
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  m2_branes.lean
```

The image takes 15 to 30 minutes to build the first time. The check takes one to two minutes. LEAN_CHECK_SRC is the folder of erlang-lean4; LEAN_CHECK_MEMORY (8g) is the memory limit. Every theorem must be reported as valid, and the last line must say that all certificates are valid. The script writes the verdicts to examples/lean/results/certificates-DATE.txt and overwrites a file of that name. Our output is in comparison/bozhilov/results/lean.txt.

A valid verdict means that Lean accepts the proof of the statement in the file. Whether the statement is the formula of the paper has to be judged by reading it; the comment before each theorem names its equation.

### Versions

**What our run used.**

| program | version |
|---|---|
| PQCF | the change that adds this report, with the kernel pq_mpk |
| Erlang/OTP, Rust | 27, 1.90.0 |
| erlang-lean4 | commit 43fd20e |
| Lean, Mathlib | 4.36.0, commit fc4f59e of Mathlib |
| machine | aarch64, 20 cores, of which at most 6 were used |

The program is in the folder comparison/bozhilov [20]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

## 9. Conclusion

The method of the paper is right, up to one sign in a constraint. The general solution on AdS₄ × S⁷ and its trajectory are right. Two special solutions need another modulus, and the energy needs a factor 2 and an incomplete integral.

## References

[1] P. Bozhilov. Membrane solutions in M-theory. JHEP 0508 (2005) 087. <https://arxiv.org/abs/hep-th/0507149>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. A semi-classical limit of the gauge/string correspondence. Nucl. Phys. B636, 99 (2002). <https://arxiv.org/abs/hep-th/0204051>

[6] S. Frolov, A. A. Tseytlin. Semiclassical quantization of rotating superstring in AdS₅ × S⁵. JHEP 0206, 007 (2002). <https://arxiv.org/abs/hep-th/0204226>

[7] E. Sezgin, P. Sundell. Massless Higher Spins and Holography. Nucl. Phys. B644, 303 (2002). <https://arxiv.org/abs/hep-th/0205131>

[8] M. Alishahiha, M. Ghasemkhani. Orbiting Membranes in M-theory on AdS₇ × S⁴ Background. JHEP 0208 (2002) 046. <https://arxiv.org/abs/hep-th/0206237>

[9] M. Alishahiha, A. E. Mosaffa. Circular Semiclassical String solutions on Confining AdS/CFT Backgrounds. JHEP 0210 (2002) 060. <https://arxiv.org/abs/hep-th/0210122>

[10] P. Bozhilov. M2-brane Solutions in AdS₇ × S⁴. JHEP 0310 (2003) 032. <https://arxiv.org/abs/hep-th/0309215>

[11] S. A. Hartnoll, C. Nunez. Rotating membranes on G₂ manifolds, logarithmic anomalous dimensions and N=1 duality. JHEP 0302, 049 (2003). <https://arxiv.org/abs/hep-th/0210218>

[12] J. Hoppe, S. Theisen. Spinning membranes on AdS(p) × S(q) (2004). <https://arxiv.org/abs/hep-th/0405170>

[13] J. Brugues, J. Rojo, J. G. Russo. Non-perturbative states in type II superstring theory from classical spinning membranes. Nucl. Phys. B710, 117 (2005). <https://arxiv.org/abs/hep-th/0408174>

[14] P. Bozhilov. Probe Branes Dynamics: Exact Solutions in General Backgrounds. Nucl.Phys. B656 (2003) 199-225. <https://arxiv.org/abs/hep-th/0211181>

[15] P. Bozhilov. Exact rotating membrane solutions on a G₂ manifold and their semiclassical limits. JHEP 0603, 001 (2006). <https://arxiv.org/abs/hep-th/0511253>

[16] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[17] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[18] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[19] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[20] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

