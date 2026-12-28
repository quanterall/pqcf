# Exact string solutions in general backgrounds with a 2-form field, recalculated and checked with Lean 4: the formulas of hep-th/0503026

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the reduction of string dynamics in backgrounds with a metric and a 2-form field that have isometries, and the exact solutions that follow, published by Bozhilov [1]. The reference values are computed in PQCF from the Polyakov Lagrangian, in a background without further symmetry. Of 132 formulas compared, 130 agree with the paper: all constraints, momenta, effective potentials, reduced equations and solutions, for the dependence on τ and on σ, and for tensionless strings. The other two rows come from one wrong sign, in an equation of motion that is not used later. The central steps are also proved in Lean 4.

**Keywords:** AdS/CFT, string theory, curved backgrounds, 2-form field, Killing vectors, exact solutions, PQCF, Rust, Lean 4, reproduction

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], classical solutions with large charges describe operators of the dual field theory at strong coupling [5] [6]. Many such solutions were found with a special ansatz in a special background: multi-spin strings in AdS₅ × S⁵ [7] [8], related to integrable systems [9] [10], rotating strings with a B field [11], strings in confining backgrounds [12] [13] and strings on AdS₅ × T¹¹ [14].

The paper [1] treats all of them together. The background has a metric and a 2-form that do not depend on some of the coordinates. The string is linear in one worldsheet coordinate, up to functions of the other. The equations of motion become those of a particle in an effective potential and an effective gauge field. Earlier papers of the author treat special cases [15] [16] [17] [18].

## 2. What is compared

- **Compared**: the equations of motion and constraints of the action (2.1); for both ansatzes, with and without the functions Y and Z of the isometric coordinates, the Lagrangian, induced fields, constraints, equations of motion, momenta, effective potentials and gauge fields, reduced equations, and the solutions that depend on one coordinate; most of these also in the parametrisation (2.29), with the limit T = 0 at the end.
- **Not checked numerically**: the first integrals (2.25) to (2.28) for more than one coordinate. Lean shows that (2.27) and (2.28) solve the constraint.
- **Signs**: we take the upper sign of ±. The momentum of ∂₁X, a script P in the paper, is written Π here.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s reduced formulas. The Lagrangian (2.1) is evaluated on two tangent vectors. The constraints are its derivatives by the worldsheet metric, the momenta its derivatives by the velocities, and the equations of motion its Euler-Lagrange equations. The effective gauge fields are the coefficients of the velocities in the Lagrangian, after the isometric velocities are eliminated at fixed momenta.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [19]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The generic background.** It has five coordinates, and three of them are isometries. All components of the metric and of the 2-form are nonzero polynomials in the other two, with rational coefficients. The index sums of the paper are written out by the file einstein.py.

**The constraint surface.** Some formulas hold only if both constraints do. For them, one velocity and one component of the worldsheet metric are chosen so that they hold. The worldsheet is Lorentzian at all points used.

**Lean 4** [20] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [21] and were checked with lean-check [22].

## 4. Results

130 of the 132 comparisons agree with the paper as printed. The other two rows come from one sign, and the corrected form agrees.

**S.2: Section 2, without equation number. Coordinates 0, 3, 4 are the isometries, and 1, 2 the others. L, μ and a are the free index. For zeros, the printed side is the claim.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 2.2 | equation of motion, L = 0 | −2.5881945 | −2.5881945 | agrees |
| 2.2 | equation of motion, L = 1 | 1.5978466 | 1.5978466 | agrees |
| 2.3 | constraint, k = l = 0, by varying γ₀₀ | −17.656251 | −17.656251 | agrees |
| 2.3 | constraint, k = l = 1, by varying γ₁₁ | −8.8079247 | −8.8079247 | agrees |
| 2.9 | Lagrangian, Y = 0 | −3.0575817 | −3.0575817 | agrees |
| 2.10 | G₀₀, Y = 0 | −11.366474 | −11.366474 | agrees |
| 2.10 | G₀₁, Y = 0 | 2.5755253 | 2.5755253 | agrees |
| 2.10 | G₁₁, Y = 0 | 8.8472442 | 8.8472442 | agrees |
| S.2 | B₀₁, Y = 0 | 2.4945425 | 2.4945425 | agrees |
| 2.11 | first constraint | 6.7279268 | 6.7279268 | agrees |
| 2.12 | second constraint | −0.32439027 | −0.32439027 | agrees |
| 2.13 | equation of motion, L = 0 | −0.10556499 | −0.10556499 | agrees |
| 2.13 | equation of motion, L = 1 | −5.5506068 | −5.5506068 | agrees |
| S.2 | momentum P₀ on the ansatz | −2.7973849 | −2.7973849 | agrees |
| S.2 | momentum P₁ on the ansatz | 0.36792269 | 0.36792269 | agrees |
| 2.14 | conserved momentum, μ = 0 | 10.309501 | 10.309501 | agrees |
| 2.14 | conserved momentum, μ = 3 | −1.6727112 | −1.6727112 | agrees |
| 2.19 | effective gauge field, a = 1 | −0.59390533 | −0.59390533 | agrees |
| 2.19 | effective gauge field, a = 2 | −1.1167237 | −1.1167237 | agrees |
| 2.18 | reduced equation of motion, a = 1 | 3.7004045 | 3.7004045 | agrees |
| 2.18 | reduced equation of motion, a = 2 | 1.4974817 | 1.4974817 | agrees |
| S.2 | reduced Lagrangian, Y = 0 | −3.0575817 | −3.0575817 | agrees |
| 2.15 | Λ₁·P on the constraint | 0 | 0 | agrees |
| 2.17 | effective potential: g(Y′, Y′) | 1.4632081 | 1.4632081 | agrees |
| 2.20 | dτ/dXᵃ for one coordinate | 1.6666667 | 1.6666667 | agrees |
| 2.23 | equation of motion for a diagonal metric | 3.988843 | 3.988843 | agrees |
| S.2 | first constraint by λ, Y = 0 | −9.9509154 | −9.9509154 | agrees |
| S.2 | second constraint by λ, Y = 0 | −0.078647962 | −0.078647962 | agrees |
| S.2 | equation of motion by λ, L = 0 | 0.77758451 | 0.28257479 | differs |
| S.2 | equation of motion by λ, L = 1 | 2.1811848 | 2.6079657 | differs |
| S.2 | momentum by λ, μ = 0 | −7.4046847 | −7.4046847 | agrees |
| S.2 | momentum by λ, μ = 3 | 1.0469876 | 1.0469876 | agrees |
| S.2 | effective potential by λ, Y = 0 | 1.4632081 | 1.4632081 | agrees |
| S.2 | effective gauge field by λ, a = 1 | −0.28671674 | −0.28671674 | agrees |
| S.2 | effective gauge field by λ, a = 2 | −0.46629889 | −0.46629889 | agrees |
| S.2 | Lagrangian, Y ≠ 0 | −3.339368 | −3.339368 | agrees |
| 2.30 | G₀₀, Y ≠ 0 | −12.767518 | −12.767518 | agrees |
| 2.30 | G₀₁, Y ≠ 0 | 3.1166434 | 3.1166434 | agrees |
| 2.30 | G₁₁, Y ≠ 0 | 8.8472442 | 8.8472442 | agrees |
| S.2 | B₀₁, Y ≠ 0 | 2.6600479 | 2.6600479 | agrees |
| 2.31 | first constraint | 8.8294925 | 8.8294925 | agrees |
| 2.32 | second constraint | −1.1360675 | −1.1360675 | agrees |
| 2.33 | equation of motion, L = 0 | 1.81371 | 1.81371 | agrees |
| 2.33 | equation of motion, L = 1 | −5.0405367 | −5.0405367 | agrees |
| 2.34 | conserved momentum, μ = 0 | 11.564447 | 11.564447 | agrees |
| 2.34 | conserved momentum, μ = 3 | −2.8248951 | −2.8248951 | agrees |
| 2.35 | equation of motion with U, a = 1 | 3.3603578 | 3.3603578 | agrees |
| 2.35 | equation of motion with U, a = 2 | 1.7046983 | 1.7046983 | agrees |
| 2.38 | velocity dY⁰/dτ by the momenta | 0.2 | 0.2 | agrees |
| 2.38 | velocity dY³/dτ by the momenta | 0.25 | 0.25 | agrees |
| 2.39 | reduced equation of motion, a = 1 | 3.3797697 | 3.3797697 | agrees |
| 2.39 | reduced equation of motion, a = 2 | 1.5548188 | 1.5548188 | agrees |
| S.2 | effective gauge field A(h), a = 1 | −0.553057 | −0.553057 | agrees |
| S.2 | effective gauge field A(h), a = 2 | −1.1507935 | −1.1507935 | agrees |
| 2.36 | constraint: g(Y′, Y′) | 1.4490906 | 1.4490906 | agrees |
| 2.40 | constraint: h(Y′, Y′) | 1.4213391 | 1.4213391 | agrees |
| S.2 | reduced Lagrangian, Y ≠ 0 | −3.2332191 | −3.2332191 | agrees |
| 2.41 | dτ/dXᵃ for one coordinate | 1.6666667 | 1.6666667 | agrees |
| 2.42 | dX⁰/dXᵃ, σ fixed | 3.3333333 | 3.3333333 | agrees |
| 2.42 | dX³/dXᵃ, σ fixed | 0.99132002 | 0.99132002 | agrees |
| S.2 | effective potential U(h) by λ | 1.4213391 | 1.4213391 | agrees |
| S.2 | effective gauge field A(h) by λ, a = 1 | −0.87992139 | −0.87992139 | agrees |
| S.2 | effective gauge field A(h) by λ, a = 2 | −1.6662446 | −1.6662446 | agrees |
| 2.45 | Lagrangian, Z = 0 | −4.163608 | −4.163608 | agrees |
| 2.46 | G₀₀, Z = 0 | −12.974065 | −12.974065 | agrees |
| 2.46 | G₀₁, Z = 0 | 2.0584321 | 2.0584321 | agrees |
| 2.46 | G₁₁, Z = 0 | 11.489021 | 11.489021 | agrees |
| S.2 | B₀₁, Z = 0 | 1.3829404 | 1.3829404 | agrees |
| 2.47 | first constraint | −6.0572396 | −6.0572396 | agrees |
| 2.48 | second constraint | −2.7881218 | −2.7881218 | agrees |
| 2.49 | equation of motion, L = 0 | −0.56094722 | −0.56094722 | agrees |
| 2.49 | equation of motion, L = 1 | 1.2854748 | 1.2854748 | agrees |
| S.2 | momentum P₁ on the ansatz | −0.43627156 | −0.43627156 | agrees |
| 2.50 | momentum P₀ | −2.9881299 | −2.9881299 | agrees |
| 2.50 | momentum P₃ | 0.34088121 | 0.34088121 | agrees |
| 2.52 | momentum density Π₀ of ∂₁X | 0.73305266 | 0.73305266 | agrees |
| 2.52 | momentum density Π₁ of ∂₁X | −0.81533183 | −0.81533183 | agrees |
| 2.53 | constant of the motion, μ = 0 | −2.7015971 | −2.7015971 | agrees |
| 2.53 | constant of the motion, μ = 3 | 4.8378668 | 4.8378668 | agrees |
| 2.58 | effective gauge field, a = 1 | 1.0776995 | 1.0776995 | agrees |
| 2.58 | effective gauge field, a = 2 | −1.4222187 | −1.4222187 | agrees |
| 2.57 | reduced equation of motion, a = 1 | 1.1018356 | 1.1018356 | agrees |
| 2.57 | reduced equation of motion, a = 2 | −0.52584528 | −0.52584528 | agrees |
| S.2 | reduced Lagrangian, Z = 0 | −4.163608 | −4.163608 | agrees |
| 2.54 | Λ₀·Π on the constraint | 0 | 0 | agrees |
| 2.56 | effective potential: g(Z′, Z′) | 1.4632081 | 1.4632081 | agrees |
| S.2 | dσ/dXᵃ for one coordinate | 1.6666667 | 1.6666667 | agrees |
| S.2 | Lagrangian by λ | −5.4991601 | −5.4991601 | agrees |
| S.2 | first constraint by λ, Z = 0 | −69.598884 | −69.598884 | agrees |
| S.2 | second constraint by λ, Z = 0 | −22.267939 | −22.267939 | agrees |
| S.2 | equation of motion by λ, σ, L = 0 | −0.46460034 | −0.46460034 | agrees |
| S.2 | equation of motion by λ, σ, L = 1 | 2.1965825 | 2.1965825 | agrees |
| S.2 | momentum P₀ by λ | −5.7500882 | −5.7500882 | agrees |
| S.2 | momentum P₃ by λ | 0.56230336 | 0.56230336 | agrees |
| S.2 | constant Π₀ by λ | 1.7222502 | 1.7222502 | agrees |
| S.2 | constant Π₃ by λ | −0.70036935 | −0.70036935 | agrees |
| S.2 | effective potential by λ, Z = 0 | 1.4632081 | 1.4632081 | agrees |
| S.2 | effective gauge field by λ, σ, a = 1 | 1.8840262 | 1.8840262 | agrees |
| S.2 | effective gauge field by λ, σ, a = 2 | −3.192183 | −3.192183 | agrees |
| S.2 | Lagrangian, Z ≠ 0 | −4.3076785 | −4.3076785 | agrees |
| 2.59 | G₀₀, Z ≠ 0 | −12.974065 | −12.974065 | agrees |
| 2.59 | G₀₁, Z ≠ 0 | 1.2213821 | 1.2213821 | agrees |
| 2.59 | G₁₁, Z ≠ 0 | 12.844313 | 12.844313 | agrees |
| S.2 | B₀₁, Z ≠ 0 | 1.328534 | 1.328534 | agrees |
| 2.60 | first constraint | −4.476065 | −4.476065 | agrees |
| 2.61 | second constraint | −3.7646801 | −3.7646801 | agrees |
| 2.62 | equation of motion, L = 0 | −2.0537167 | −2.0537167 | agrees |
| 2.62 | equation of motion, L = 1 | 0.44300617 | 0.44300617 | agrees |
| 2.63 | momentum P₀ | 10.714812 | 10.714812 | agrees |
| 2.63 | momentum P₁ | 1.6159795 | 1.6159795 | agrees |
| 2.64 | momentum Π₀ | −3.6776664 | −3.6776664 | agrees |
| 2.64 | momentum Π₁ | 2.9809764 | 2.9809764 | agrees |
| 2.65 | derivative dZ⁰/dσ by the constants | 0.2 | 0.2 | agrees |
| 2.65 | derivative dZ³/dσ by the constants | 0.25 | 0.25 | agrees |
| 2.66 | reduced equation of motion, a = 1 | 0.31877224 | 0.31877224 | agrees |
| 2.66 | reduced equation of motion, a = 2 | −0.42362072 | −0.42362072 | agrees |
| S.2 | effective gauge field A(g), a = 1 | 1.1185479 | 1.1185479 | agrees |
| S.2 | effective gauge field A(g), a = 2 | −1.4562885 | −1.4562885 | agrees |
| 2.71 | momentum P₀ by the constants | −2.9073622 | −2.9073622 | agrees |
| 2.71 | momentum P₃ by the constants | 0.23505908 | 0.23505908 | agrees |
| 2.67 | constraint: h(Z′, Z′) | 1.4213391 | 1.4213391 | agrees |
| S.2 | reduced Lagrangian, Z ≠ 0 | −7.0906781 | −7.0906781 | agrees |
| 2.68 | dσ/dXᵃ for one coordinate | 1.6666667 | 1.6666667 | agrees |
| 2.69 | dX⁰/dXᵃ, τ fixed | 0.57142857 | 0.57142857 | agrees |
| 2.69 | dX³/dXᵃ, τ fixed | 5.7495197 | 5.7495197 | agrees |
| 2.70 | dX⁰/dσ | 0.34285714 | 0.34285714 | agrees |
| 2.70 | dX³/dσ | 3.4497118 | 3.4497118 | agrees |
| S.2 | effective potential U(g) by λ | 1.4213391 | 1.4213391 | agrees |
| S.2 | effective gauge field A(g) by λ, a = 1 | 1.5496652 | 1.5496652 | agrees |
| S.2 | effective gauge field A(g) by λ, a = 2 | −2.2242664 | −2.2242664 | agrees |
| S.2 | dX⁰/dXᵃ for T = 0 | 1.9297002 | 1.9297002 | agrees |
| S.2 | dX³/dXᵃ for T = 0 | 8.3216628 | 8.3216628 | agrees |

## 5. The correction

**The equation of motion by λ, for Y = 0.** After (2.29), the paper writes (2.13) in the parametrisation by λ⁰ and λ¹. The right side is printed as

2λ⁰T Λ₁(ν) (H(L, ν, b) dY(b)/dτ + Λ₀(μ) H(L, μ, ν)),

summed over b, μ and ν.

The first term must be H(L, b, ν), as in (2.13). H is antisymmetric, so this is a change of sign of that term. The formulas after it, for the momenta, the potential and the gauge field, are right. So is the corresponding equation for the ansatz in σ.

## 6. What Lean 4 certifies

**The theorems of bfield_strings.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| lambda_determinant | The parametrisation (2.29) has the determinant −(2λ⁰T)² |
| field_strength_sign | The two signs of the term with H agree only if this term is zero |
| compatibility | The second constraint is Λ₁·P = 0, because b is antisymmetric |
| first_integrals | (2.27) and (2.28) solve the constraint (2.22), for two further coordinates |
| reduced_constraint | The velocity (2.38) turns (2.36) into (2.40), for one isometry |

**What is assumed.** The Euler-Lagrange equations and the effective potentials with several isometries are checked numerically and not in Lean.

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
ls comparison/bozhilov/strings_b.erl examples/lean/certificates/bfield_strings.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0503026 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_hep-th_0503026_strings_general_backgrounds/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which a few seconds are the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary hep-th/0503026: 132 comparisons; printed form agrees in 130,
         differs in 2; of 2 corrected forms 2 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript hep-th/0503026
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| generic background | gmn/1 in m2_branes.erl, bmn/1 in strings_b.erl, at x¹, x² = 3/7, 5/9 |
| worldsheet metric | γ⁰⁰, γ⁰¹, γ¹¹ = −3/2, 2/5, 7/6; T = 3/8: pr0/0 |
| ansatz | Λ₀ = (9/5, 1/2, −1/3), Λ₁ = (1/7, 7/4, 4/5): l0/0, l1/0; velocities v0/0, accelerations w0/0 |
| parametrisation (2.29) | λ⁰, λ¹ = 2/3, 3/10: tau0s/1, sig0s/1 |
| fields for (2.2), (2.3) | fld/1 in probe_strings.erl at τ, σ = 1/2, 2/3 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
S.2 equation of motion by lambda, L = 0 0.7775845076 0.2825747894 DIFFERS
       corrected 0.2825747894 agrees
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  bfield_strings.lean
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

The program is in the folder comparison/bozhilov [23]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

## 9. Conclusion

The reduction and the exact solutions are right for every metric and 2-form with isometries that we could test at once. They can be used as they are printed. Only one sign has to be changed, in an equation that the solutions do not use.

## References

[1] P. Bozhilov. String Solutions in General Backgrounds (2005). <https://arxiv.org/abs/hep-th/0503026>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. A semi-classical limit of the gauge/string correspondence. Nucl. Phys. B636, 99 (2002). <https://arxiv.org/abs/hep-th/0204051>

[6] S. Frolov, A. A. Tseytlin. Semiclassical quantization of rotating superstring in AdS₅ × S⁵. JHEP 0206, 007 (2002). <https://arxiv.org/abs/hep-th/0204226>

[7] S. Frolov, A. A. Tseytlin. Multi-spin string solutions in AdS₅ × S⁵. Nucl. Phys. B668, 77 (2003). <https://arxiv.org/abs/hep-th/0304255>

[8] S. Frolov, A. A. Tseytlin. Rotating string solutions: AdS/CFT duality in non-supersymmetric sectors. Phys. Lett. B570, 96 (2003). <https://arxiv.org/abs/hep-th/0306143>

[9] G. Arutyunov, S. Frolov, J. Russo, A. A. Tseytlin. Spinning strings in AdS₅ × S⁵ and integrable systems. Nucl. Phys. B671, 3 (2003). <https://arxiv.org/abs/hep-th/0307191>

[10] G. Arutyunov, J. Russo, A. A. Tseytlin. Spinning strings in AdS₅ × S⁵: new integrable system relations. Phys. Rev. D69, 086009 (2004). <https://arxiv.org/abs/hep-th/0311004>

[11] R. C. Rashkov, K. S. Viswanathan. Rotating Strings with B-field (2002). <https://arxiv.org/abs/hep-th/0211197>

[12] A. Armoni, J. L. F. Barbon, A. C. Petkou. Rotating Strings in Confining AdS/CFT Backgrounds. JHEP 0210 (2002) 069. <https://arxiv.org/abs/hep-th/0209224>

[13] F. Bigazzi, A. L. Cotrone, L. Martucci. Semiclassical spinning strings and confining gauge theories. Nucl.Phys. B694 (2004) 3-34. <https://arxiv.org/abs/hep-th/0403261>

[14] N. Kim. Multi-spin strings on AdS(5)xT(1,1) and operators of N=1 superconformal theory. Phys. Rev. D69, 126002 (2004). <https://arxiv.org/abs/hep-th/0312113>

[15] P. Bozhilov. Exact String Solutions in Curved Backgrounds (2000). <https://arxiv.org/abs/hep-th/0008006>

[16] P. Bozhilov. Exact String Solutions in Nontrivial Backgrounds. Phys.Rev. D65 (2002) 026004. <https://arxiv.org/abs/hep-th/0103154>

[17] D. Aleksandrova, P. Bozhilov. On the Classical String Solutions and String/Field Theory Duality. JHEP 0308 (2003) 018. <https://arxiv.org/abs/hep-th/0307113>

[18] D. Aleksandrova, P. Bozhilov. On the Classical String Solutions and String/Field Theory Duality II. Int.J.Mod.Phys. A19 (2004) 4475-4502. <https://arxiv.org/abs/hep-th/0308087>

[19] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[20] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[21] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[22] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[23] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

