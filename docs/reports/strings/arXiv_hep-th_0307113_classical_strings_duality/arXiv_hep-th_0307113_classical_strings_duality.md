# Classical string solutions and the string/field theory duality, recalculated and checked with Lean 4: the formulas of hep-th/0307113

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the exact string solutions in backgrounds with isometries and a 2-form field, and their examples in AdS₅ × S⁵, published by Aleksandrova and Bozhilov [1]. The reference values are computed in PQCF from the Polyakov Lagrangian, in a background without further symmetry and in the metrics of the examples. Of 88 formulas compared, 83 agree with the paper, among them all effective potentials and general solutions. Three others have corrected forms that agree: a sign in an equation of motion, and a term with the energy in a tensionless limit. The last two show that the energy is not conserved in the examples with t = τ and a constant worldsheet metric, unless the radius is constant. The central steps are also proved in Lean 4.

**Keywords:** AdS/CFT, string theory, pulsating strings, 2-form field, Killing vectors, tensionless strings, PQCF, Rust, Lean 4, reproduction

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], classical solutions with large charges describe operators of the dual field theory at strong coupling [5] [6]. Classical strings were first compared with operators of the dual field theory for a few special motions: rotating strings [6] [7], pulsating strings [8], strings in black holes [9] and strings with a B field [10] [11].

The paper [1] gives a general method. The background fields do not depend on some coordinates, and the string is linear in these, up to functions of τ. The other coordinates depend on τ only. The motion is then that of a particle in an effective potential. The worldsheet metric is constant but not fixed, so the tensionless limit can be taken [12]. The examples are pulsating strings in AdS₅ × S⁵. A second paper treats functions of σ [13], and a later one has both cases [14].

## 2. What is compared

- **Compared**: the equations of motion and constraints; for both ansatzes the constraints, equations of motion, momenta, effective potentials and gauge fields, reduced equations and solutions for one coordinate; the same in the parametrisation by λ⁰ and λ¹; and all formulas of the three examples.
- **Not checked numerically**: the first integrals (32) to (35) for more than one coordinate. A Lean certificate of the report on hep-th/0503026 treats the last two, for two further coordinates.
- **Signs**: we take the upper sign of ±.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s reduced formulas. The Lagrangian of Polyakov is evaluated on two tangent vectors. The constraints are its derivatives by the worldsheet metric, the momenta its derivatives by the velocities, and the equations of motion its Euler-Lagrange equations. In the examples, the same is done with their metrics, and the radial velocity follows from the constraint.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [15]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The generic background.** It has five coordinates, and three of them are isometries. All components of the metric and of the 2-form are nonzero polynomials in the other two, with rational coefficients. The index sums of the paper are written out by the file einstein.py.

**The examples.** The mixed component γ⁰¹ is zero in all of them. For these strings, the second constraint demands it.

**Lean 4** [16] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [17] and were checked with lean-check [18].

## 4. Results

83 of the 88 comparisons agree with the paper as printed. Of the other five, three have a corrected form that agrees. The last two are energies that are not conserved.

**S.: section without equation numbers. In Sections 2 and 3, coordinates 0, 3, 4 are the isometries, and 1, 2 the others. L, μ and a are the free index. For zeros, the printed side is the claim.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 6 | equation of motion, L = 0 | −2.5881945 | −2.5881945 | agrees |
| 6 | equation of motion, L = 1 | 1.5978466 | 1.5978466 | agrees |
| 8 | constraint, k = l = 0, by varying γ₀₀ | −17.656251 | −17.656251 | agrees |
| 8 | constraint, k = l = 1, by varying γ₁₁ | −8.8079247 | −8.8079247 | agrees |
| 16 | Lagrangian, Y = 0 | −3.0575817 | −3.0575817 | agrees |
| 17 | G₀₀, Y = 0 | −11.366474 | −11.366474 | agrees |
| 17 | G₀₁, Y = 0 | 2.5755253 | 2.5755253 | agrees |
| 17 | G₁₁, Y = 0 | 8.8472442 | 8.8472442 | agrees |
| 18 | first constraint | 6.7279268 | 6.7279268 | agrees |
| 19 | second constraint | −0.32439027 | −0.32439027 | agrees |
| 20 | equation of motion, L = 0 | −0.10556499 | −0.10556499 | agrees |
| 20 | equation of motion, L = 1 | −5.5506068 | −5.5506068 | agrees |
| S.2 | momentum P₀ on the ansatz | −2.7973849 | −2.7973849 | agrees |
| S.2 | momentum P₁ on the ansatz | 0.36792269 | 0.36792269 | agrees |
| 21 | conserved momentum, μ = 0 | 10.309501 | 10.309501 | agrees |
| 21 | conserved momentum, μ = 3 | −1.6727112 | −1.6727112 | agrees |
| 26 | effective gauge field, a = 1 | −0.59390533 | −0.59390533 | agrees |
| 26 | effective gauge field, a = 2 | −1.1167237 | −1.1167237 | agrees |
| 25 | reduced equation of motion, a = 1 | 3.7004045 | 3.7004045 | agrees |
| 25 | reduced equation of motion, a = 2 | 1.4974817 | 1.4974817 | agrees |
| 22 | Λ₁·P on the constraint | 0 | 0 | agrees |
| 24 | effective potential: g(Y′, Y′) | 1.4632081 | 1.4632081 | agrees |
| 27 | dτ/dXᵃ for one coordinate | 1.6666667 | 1.6666667 | agrees |
| 30 | equation of motion for a diagonal metric | 3.988843 | 3.988843 | agrees |
| S.2 | first constraint by λ, Y = 0 | −9.9509154 | −9.9509154 | agrees |
| S.2 | second constraint by λ, Y = 0 | −0.078647962 | −0.078647962 | agrees |
| S.2 | equation of motion by λ, L = 0 | 0.77758451 | 0.28257479 | differs |
| S.2 | equation of motion by λ, L = 1 | 2.1811848 | 2.6079657 | differs |
| S.2 | momentum by λ, μ = 0 | −7.4046847 | −7.4046847 | agrees |
| S.2 | momentum by λ, μ = 3 | 1.0469876 | 1.0469876 | agrees |
| S.2 | effective potential by λ, Y = 0 | 1.4632081 | 1.4632081 | agrees |
| S.2 | effective gauge field by λ, a = 1 | −0.28671674 | −0.28671674 | agrees |
| S.2 | effective gauge field by λ, a = 2 | −0.46629889 | −0.46629889 | agrees |
| S.3 | Lagrangian, Y ≠ 0 | −3.339368 | −3.339368 | agrees |
| 37 | G₀₀, Y ≠ 0 | −12.767518 | −12.767518 | agrees |
| 37 | G₀₁, Y ≠ 0 | 3.1166434 | 3.1166434 | agrees |
| 37 | G₁₁, Y ≠ 0 | 8.8472442 | 8.8472442 | agrees |
| 38 | first constraint | 8.8294925 | 8.8294925 | agrees |
| 39 | second constraint | −1.1360675 | −1.1360675 | agrees |
| 40 | equation of motion, L = 0 | 1.81371 | 1.81371 | agrees |
| 40 | equation of motion, L = 1 | −5.0405367 | −5.0405367 | agrees |
| 41 | conserved momentum, μ = 0 | 11.564447 | 11.564447 | agrees |
| 41 | conserved momentum, μ = 3 | −2.8248951 | −2.8248951 | agrees |
| 42 | equation of motion with U, a = 1 | 3.3603578 | 3.3603578 | agrees |
| 42 | equation of motion with U, a = 2 | 1.7046983 | 1.7046983 | agrees |
| 45 | velocity dY⁰/dτ by the momenta | 0.2 | 0.2 | agrees |
| 45 | velocity dY³/dτ by the momenta | 0.25 | 0.25 | agrees |
| 46 | reduced equation of motion, a = 1 | 3.3797697 | 3.3797697 | agrees |
| 46 | reduced equation of motion, a = 2 | 1.5548188 | 1.5548188 | agrees |
| S.3 | effective gauge field A(h), a = 1 | −0.553057 | −0.553057 | agrees |
| S.3 | effective gauge field A(h), a = 2 | −1.1507935 | −1.1507935 | agrees |
| 43 | constraint: g(Y′, Y′) | 1.4490906 | 1.4490906 | agrees |
| 47 | constraint: h(Y′, Y′) | 1.4213391 | 1.4213391 | agrees |
| 48 | dτ/dXᵃ for one coordinate | 1.6666667 | 1.6666667 | agrees |
| 49 | dX⁰/dXᵃ, σ fixed | 3.3333333 | 3.3333333 | agrees |
| 49 | dX³/dXᵃ, σ fixed | 0.99132002 | 0.99132002 | agrees |
| S.3 | effective potential U(h) by λ | 1.4213391 | 1.4213391 | agrees |
| S.3 | effective gauge field A(h) by λ, a = 1 | −0.87992139 | −0.87992139 | agrees |
| S.3 | effective gauge field A(h) by λ, a = 2 | −1.6662446 | −1.6662446 | agrees |
| 28 | equation of motion for a diagonal metric | 1.5174946 | 1.5174946 | agrees |
| S.4 | circular string: G₀₀ | −1.7367817 | −1.7367817 | agrees |
| S.4 | circular string: G₁₁ | 0.95463393 | 0.95463393 | agrees |
| S.4 | circular string: Nambu-Goto Lagrangian | −4.5067047 | −4.5067047 | agrees |
| S.4 | circular string: E by R and T | 7.8847956 | 7.8847956 | agrees |
| S.4 | circular string: E by the coupling | 7.8847956 | 7.8847956 | agrees |
| S.4 | circular string, t = τ: dE/dρ on the solution | 0 | 7.2873987 | differs |
| S.4 | circular string: dτ/dρ | 1.1205969 | 1.1205969 | agrees |
| S.4 | circular string: dτ/dρ, conformal gauge | 1.2303794 | 1.2303794 | agrees |
| S.4 | circular string: dτ/dρ for T = 0 | 0.34291829 | 0.30086938 | differs |
| S.4 | string on S⁵: G₀₀ | −1.5631706 | −1.5631706 | agrees |
| S.4 | string on S⁵: G₁₁ | 1.8091398 | 1.8091398 | agrees |
| S.4 | string on S⁵: Nambu-Goto Lagrangian | −5.8858244 | −5.8858244 | agrees |
| S.4 | string on S⁵: dτ/dρ at fixed θ₁ | 1.6417933 | 1.6417933 | agrees |
| S.4 | string on S⁵: dτ/dθ₁ at fixed ρ | 1.6417933 | 1.6417933 | agrees |
| S.4 | string on S⁵: (dθ₁/dτ)² | 0.16 | 0.16 | agrees |
| S.4 | string on S⁵: equation of motion of ρ | −0.5876006 | −0.5876006 | agrees |
| S.4 | string on S⁵: equation of motion of θ₁ | −0.8746269 | −0.8746269 | agrees |
| S.4 | string on S⁵, t = τ: dE/dρ on the solution | 0 | 7.2873987 | differs |
| S.4 | oscillating string: G₀₀ | −3.0342719 | −3.0342719 | agrees |
| S.4 | oscillating string: G₁₁ | 0.95463393 | 0.95463393 | agrees |
| S.4 | oscillating string: Nambu-Goto Lagrangian | −5.9568096 | −5.9568096 | agrees |
| S.4 | oscillating string: E | 10.137594 | 10.137594 | agrees |
| S.4 | oscillating string: equation of motion of ρ | −1.9996408 | −1.9996408 | agrees |
| S.4 | oscillating string: (dρ/dτ)² at another ρ | 1.8945975 | 1.8945975 | agrees |
| S.4 | oscillating string: dτ/dρ | −0.78404526 | −0.78404526 | agrees |
| S.4 | oscillating string: dX⁰/dρ | −1.0080582 | −1.0080582 | agrees |
| S.4 | oscillating string: dτ/dρ for T = 0 | 0.68974802 | 0.68974802 | agrees |
| S.4 | oscillating string: dX⁰/dρ for T = 0 | −0.88681888 | −0.88681888 | agrees |

## 5. The corrections

**The equation of motion by λ, for Y = 0.** The right side is printed as

2λ⁰T Λ₁(ν) (H(L, ν, b) dY(b)/dτ + Λ₀(μ) H(L, μ, ν)),

summed over b, μ and ν. The first term must be H(L, b, ν), as in (20). H is antisymmetric, so its sign changes. The same misprint is in [14]. The solutions do not use this equation.

**The tensionless circular string.** For T = 0, the paper has the root of −cosh²ρ + (λ¹)²m²sinh²ρ. The term with the energy is missing there: 2E/√(−λγ) tends to 2λ⁰E/(πR²) and not to zero. With it, the root agrees with the constraint.

## 6. Time and energy in the first two examples

The circular string and the string on S⁵ are described with t = τ. The energy is then

E = −√(−λγ) γ⁰⁰ cosh²ρ.

The components of γ are constants in this paper, so E is constant only if ρ is. The equation of motion of t says the same. A string that moves in ρ is therefore not a solution of this form. The printed integrals with a constant E satisfy the constraint only at the point where E is computed, and there we compare them.

The same holds for the two separated integrals of the string on S⁵. They solve the equations of motion of ρ and θ₁. But the constraint demands that the sum of their constants is 2cosh²ρ. Lean proves this.

For θ₁ alone, with ρ fixed, the energy is constant, and the integral is a solution if the equation of motion of ρ also holds. This is so for ρ = 0.

The remedy is in the paper itself. In the third example, t is a function of τ. All its formulas are right, also with a constant energy at another ρ. The choice t = τ is possible too, but then the worldsheet metric cannot be constant, as in the Nambu-Goto action of [8].

## 7. What Lean 4 certifies

**The theorems of duality_strings.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| circular_time | A constant energy k cosh²ρ fixes ρ |
| separation_constraint | The separated integrals solve the constraint only for d² + e = 2 cosh²ρ |
| circular_tensionless | The term with E changes the sign of cosh²ρ |
| oscillating_string | (dρ/dτ)² at fixed energy, for t(τ) |

**What is assumed.** The Euler-Lagrange equations and the effective potentials with several isometries are checked numerically and not in Lean.

## 8. Limitations

- Agreement with the integrals shows that a formula follows from the metric and the ansatz. It does not test the dual gauge theory.
- The numerical comparison is made at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
- The differences, where there are any, have not been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 9. How to reproduce the results

### What you need

A Linux machine, x86_64 or aarch64, with git and Docker. The numbers need about 3 GB of disk and 4 GB of memory. The Lean certificates need about 12 GB more disk and 8 GB of memory. No Mathematica, Maple or Python is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
git clone https://github.com/quanterall/erlang-lean4.git
cd pqcf
ls comparison/bozhilov/duality.erl examples/lean/certificates/duality_strings.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0307113 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_hep-th_0307113_classical_strings_duality/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which a few seconds are the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary hep-th/0307113: 88 comparisons; printed form agrees in 83,
         differs in 5; of 3 corrected forms 3 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript hep-th/0307113
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| generic background | gmn/1 in m2_branes.erl, bmn/1 in strings_b.erl, at x¹, x² = 3/7, 5/9 |
| worldsheet metric | γ⁰⁰, γ⁰¹, γ¹¹ = −3/2, 2/5, 7/6; T = 3/8: pr0/0 in strings_b.erl |
| ansatz | Λ₀ = (9/5, 1/2, −1/3), Λ₁ = (1/7, 7/4, 4/5): l0/0, l1/0 in strings_b.erl |
| examples | R, α′, m = 5/4, 2/7, 3/2: rr/0, al/0, wm/0; γ⁰¹ = 0: prs/0 |
| point of the examples | ρ = 1/2, θ₁ = 4/5: circ/1, circ2/1, osc/1 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
S.4 circular string: dtau/drho for T = 0 0.3429182858 0.3008693760 DIFFERS
       corrected 0.3008693760 agrees
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  duality_strings.lean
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

The program is in the folder comparison/bozhilov [19]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

## 10. Conclusion

The general method and its solutions are right, for every metric and 2-form with isometries that we could test at once. The example with t(τ) is right too. In the two examples with t = τ, a moving string is not a solution with a constant worldsheet metric. There, the general ansatz (2) must be used.

## References

[1] D. Aleksandrova, P. Bozhilov. On the Classical String Solutions and String/Field Theory Duality. JHEP 0308 (2003) 018. <https://arxiv.org/abs/hep-th/0307113>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. A semi-classical limit of the gauge/string correspondence. Nucl. Phys. B636, 99 (2002). <https://arxiv.org/abs/hep-th/0204051>

[6] S. Frolov, A. A. Tseytlin. Semiclassical quantization of rotating superstring in AdS₅ × S⁵. JHEP 0206, 007 (2002). <https://arxiv.org/abs/hep-th/0204226>

[7] J. G. Russo. Anomalous dimensions in gauge theories from rotating strings in AdS₅× S⁵. JHEP 0206 (2002) 038. <https://arxiv.org/abs/hep-th/0205244>

[8] J. A. Minahan. Circular Semiclassical String Solutions on AdS₅ × S⁵. Nucl.Phys. B648 (2003) 203-214. <https://arxiv.org/abs/hep-th/0209047>

[9] A. Armoni, J. L. F. Barbon, A. C. Petkou. Orbiting strings in AdS black holes and N=4 SYM at finite temperature. JHEP 0206 (2002) 058. <https://arxiv.org/abs/hep-th/0205280>

[10] R. C. Rashkov, K. S. Viswanathan. Rotating Strings with B-field (2002). <https://arxiv.org/abs/hep-th/0211197>

[11] A. Loewy, Y. Oz. Large Spin Strings in AdS₃. Phys. Lett. B557, 253 (2003). <https://arxiv.org/abs/hep-th/0212147>

[12] J. Isberg, U. Lindström, B. Sundborg, G. Theodoridis. Classical and Quantized Tensionless Strings. Nucl.Phys. B411 (1994) 122-156. <https://arxiv.org/abs/hep-th/9307108>

[13] D. Aleksandrova, P. Bozhilov. On the Classical String Solutions and String/Field Theory Duality II. Int.J.Mod.Phys. A19 (2004) 4475-4502. <https://arxiv.org/abs/hep-th/0308087>

[14] P. Bozhilov. String Solutions in General Backgrounds (2005). <https://arxiv.org/abs/hep-th/0503026>

[15] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[16] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[17] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[18] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[19] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

