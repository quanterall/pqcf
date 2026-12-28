# Exact string solutions and the open string on a D-brane in non-constant fields, recalculated and checked with Lean 4: the formulas of hep-th/0111103

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the exact string solutions in non-constant background fields, and their use for an open string on a D-brane, published by Bozhilov [1]. The reference values are computed in PQCF from the Lagrangian of the string, in a background without further symmetry. Of 96 formulas compared, 90 agree with the paper, among them the solutions, the constraints and all Poisson brackets. The other six have corrected forms that agree: a sign for one of the two directions in an example, and the boundary conditions, which hold only if the metric does not mix the directions along and across the brane. We also find that the new solutions need constant ratios of the velocities, which restricts the background. The central steps are also proved in Lean 4.

**Keywords:** string theory, D-branes, open strings, 2-form field, exact solutions, Poisson brackets, Virasoro algebra, PQCF, Rust, Lean 4, reproduction

## 1. Introduction

An open string that ends on a D-brane in a constant 2-form field B has noncommuting end points [2] [3] [4] [5]. The brane becomes a noncommutative space. For fields that are not constant, the question is harder [6] [7] [8] [9] [10].

The paper [1] first asks which exact solutions a string has in such fields. Three kinds are described: solutions that hold in every background and move in one direction [11] [12], solutions that use isometries of the background [13], and new ones that move in both directions. Then it asks which of them satisfy the boundary conditions of an open string. Only the last kind does. At the end, the condition for these solutions is added to the constraints, and the Poisson brackets are computed. A second paper continues this [14]. The solutions with isometries are treated in full in [15].

## 2. What is compared

- **Compared**: the equations of motion and constraints; the solutions in the variables u and v; the ansatz with isometries, its constraints, first integrals and reduced equations; the condition (11), and both examples for it; the momenta, the boundary conditions and their solution; the constraints I₀, I₁ and I(L), and all brackets.
- **Not checked numerically**: the example (10) with left-movers and right-movers in different coordinates, which is quoted from [11].
- **Signs**: we take the upper sign of ± where the two cases do not differ.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s reduced formulas. The Lagrangian of the string is evaluated on two tangent vectors. The momenta and the boundary terms are its derivatives by them, and the equations of motion its Euler-Lagrange equations. The constraints I₀ and I₁ come from the variation of λ⁰ and λ¹.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [16]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The generic background.** It has five coordinates, and three of them are isometries. All components of the metric and of the 2-form are nonzero polynomials in the other two, with rational coefficients. The index sums of the paper are written out by the file einstein.py.

**The brackets.** Let A and B be functions of X, P and X′ = ∂₁X. The bracket of ∫εA and ∫ηB has a part with εη′ and a part with εη. Both are computed from the derivatives of A and B on a path X(σ), P(σ). For {f(σ₁) + f(σ₂)}∂δ, they must be 2f and f′.

**Modes.** The solution of the boundary conditions is a sum over modes with complex exponentials. We compare the real part of one mode, with the linear part.

**Lean 4** [17] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [18] and were checked with lean-check [19].

## 4. Results

90 of the 96 comparisons agree with the paper as printed. The other six have a corrected form that agrees.

**S.: section without equation numbers. Coordinates 0, 3, 4 are along the brane, and 1, 2 across. L, M, K, a are the free index. For zeros, the printed side is the claim; where a row is about several equations, it is the sum of their squares.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 2 | equation of motion, L = 0 | −2.5881945 | −2.5881945 | agrees |
| 2 | equation of motion, L = 1 | 1.5978466 | 1.5978466 | agrees |
| 3 | constraint, k = l = 0, by varying γ₀₀ | −17.656251 | −17.656251 | agrees |
| 3 | constraint, k = l = 1, by varying γ₁₁ | −8.8079247 | −8.8079247 | agrees |
| S.2 | square of the gradient of u₊ | 0 | 0 | agrees |
| S.2 | equation of motion for F(u₊) | 0 | 0 | agrees |
| S.2 | square of the gradient of u₋ | 0 | 0 | agrees |
| S.2 | equation of motion for F(u₋) | 0 | 0 | agrees |
| S.2 | square of the gradient of v₊ | 0 | 0 | agrees |
| S.2 | equation of motion for F(v₊) | 0 | 0 | agrees |
| S.2 | square of the gradient of v₋ | 0 | 0 | agrees |
| S.2 | equation of motion for F(v₋) | 0 | 0 | agrees |
| 11 | equation of motion for F₊(u₊) + F₋(u₋), L = 0 | 0.39064171 | 0.39064171 | agrees |
| 11 | equation of motion for F₊(u₊) + F₋(u₋), L = 1 | −0.6831526 | −0.6831526 | agrees |
| 11 | equation of motion for F₊(v₊) + F₋(v₋), L = 0 | 0.47832403 | 0.47832403 | agrees |
| 11 | equation of motion for F₊(v₊) + F₋(v₋), L = 1 | 0.11429506 | 0.11429506 | agrees |
| S.2 | first example, equation 1 | −0.42208428 | −0.42208428 | agrees |
| S.2 | first example, equation 2 | 0.1766167 | 0.1766167 | agrees |
| S.2 | first example, equation 3 | −0.33278219 | −0.33278219 | agrees |
| S.2 | first example, equation 4 | 1.436749 | 1.436749 | agrees |
| S.2 | first example, equation 5 | 0.38793651 | 0.38793651 | agrees |
| S.2 | first example, the equations on solution 1 | 0 | 0 | agrees |
| S.2 | first example, the equations on solution 2 | 0 | 0 | agrees |
| S.2 | first example, solution 3, second and last expression | −1.5131173 | −1.5131173 | agrees |
| S.2 | first example, solution 3, third and last expression | −1.5131173 | −1.5131173 | agrees |
| S.2 | first example, the equations on solution 3 | 0 | 0 | agrees |
| S.2 | second example, the equations on solution 1 | 0 | 0 | agrees |
| S.2 | second example, the equations on solution 2 | 0 | 0 | agrees |
| S.2 | second example, the equations on solution 3 | 0 | 0 | agrees |
| S.2 | second example, the equations on solution 4 | 0 | 0 | agrees |
| S.2 | (∂₀ + ∂₁)X⁰ for the first of these solutions | 1.3495018 | 1.3495018 | agrees |
| S.2 | (∂₀ − ∂₁)X⁰ for the first of these solutions | −0.94210504 | 0.94210504 | differs |
| S.2 | (∂₀ + ∂₁)X¹ for the first of these solutions | 0.64759252 | 0.64759252 | agrees |
| S.2 | (∂₀ − ∂₁)X¹ for the first of these solutions | −0.45209289 | 0.45209289 | differs |
| 13 | momentum P₀ | −2.1440575 | −2.1440575 | agrees |
| 13 | momentum P₁ | 0.94540588 | 0.94540588 | agrees |
| 14 | boundary term of the action for X⁰, ∂₀X(a) = 0 | −2.8072396 | −2.6504527 | differs |
| 14 | boundary term of the action for X³, ∂₀X(a) = 0 | −1.0594201 | −1.1507841 | differs |
| S.3 | I₀ by varying λ⁰ | −2.3555246 | −2.3555246 | agrees |
| S.3 | I₁ by varying λ¹, first form | −2.0445507 | −2.0445507 | agrees |
| S.3 | I₁ by varying λ¹, second form | −2.0445507 | −2.0445507 | agrees |
| S.3 | I(L) by the equation of motion, L = 0 | 0.11317542 | 0.11317542 | agrees |
| S.3 | I(L) by the equation of motion, L = 1 | −0.2149218 | −0.2149218 | agrees |
| S.3 | I by K, S and R | −0.035903796 | −0.035903796 | agrees |
| S.3 | I by M and N | −0.035903796 | −0.035903796 | agrees |
| S.3 | M⁰ = ∂I/∂P | 0.046526861 | 0.046526861 | agrees |
| S.3 | M¹ = ∂I/∂P | 0.030323281 | 0.030323281 | agrees |
| S.3 | N₀ = ∂I/∂X′ | 0.090838049 | 0.090838049 | agrees |
| S.3 | N₁ = ∂I/∂X′ | −0.053389953 | −0.053389953 | agrees |
| S.3 | bracket of M⁰(J₁) and M¹(J₂): derivative of δ | −0.0030697533 | −0.0030697533 | agrees |
| S.3 | bracket of N₀(J₁) and N₁(J₂): derivative of δ | 0.010884579 | 0.010884579 | agrees |
| S.3 | bracket of M⁰(J₁) and N₁(J₂): derivative of δ | −0.007810299 | −0.007810299 | agrees |
| S.3 | bracket of M¹(J₁) and M²(J₂): derivative of δ | 0.0026114237 | 0.0026114237 | agrees |
| S.3 | bracket of N₁(J₁) and N₂(J₂): derivative of δ | 0.00076570317 | 0.00076570317 | agrees |
| S.3 | bracket of M¹(J₁) and N₂(J₂): derivative of δ | 0.0029274476 | 0.0029274476 | agrees |
| S.3 | bracket of M⁰ and P₁, derivative of δ | −0.00036893657 | −0.00036893657 | agrees |
| S.3 | bracket of M⁰ and P₁, δ | 0.0041351474 | 0.0041351474 | agrees |
| S.3 | bracket of N₀ and P₁, derivative of δ | 0.012646703 | 0.012646703 | agrees |
| S.3 | bracket of N₀ and P₁, δ | 0.034789677 | 0.034789677 | agrees |
| S.3 | bracket of M⁰ and X′¹, derivative of δ | 0.0074486728 | 0.0074486728 | agrees |
| S.3 | bracket of M⁰ and X′¹, δ | 0.0015768977 | 0.0015768977 | agrees |
| S.3 | bracket of N₀ and X′¹, derivative of δ | 0.010361789 | 0.010361789 | agrees |
| S.3 | bracket of N₀ and X′¹, δ | 0.01110608 | 0.01110608 | agrees |
| S.3 | M⁰ for I₀ | −0.12539513 | −0.12539513 | agrees |
| S.3 | M¹ for I₀ | 0.40977585 | 0.40977585 | agrees |
| S.3 | N₀ for I₀ | −0.37762326 | −0.37762326 | agrees |
| S.3 | N₁ for I₀ | 0.30162499 | 0.30162499 | agrees |
| S.3 | bracket of I₀ and I₀, derivative of δ | 0.89508929 | 0.89508929 | agrees |
| S.3 | bracket of I₀ and I₀, δ | 0.16906728 | 0.16906728 | agrees |
| S.3 | bracket of I₁ and I₁, derivative of δ | 1.5912698 | 1.5912698 | agrees |
| S.3 | bracket of I₁ and I₁, δ | 0.30056406 | 0.30056406 | agrees |
| S.3 | bracket of I₀ and I₁, derivative of δ | 1.5746533 | 1.5746533 | agrees |
| S.3 | bracket of I₀ and I₁, δ | −1.0021813 | −1.0021813 | agrees |
| 17 | the part with δ is antisymmetric in J₁, J₂ | −0.00045884644 | −0.00045884644 | agrees |
| 5 | first constraint, minus a multiple of the second | −3.5310226 | −3.5310226 | agrees |
| 6 | second constraint on the ansatz | −6.1588569 | −6.1588569 | agrees |
| S.2 | equation of motion on the ansatz, K = 0 | −0.81612309 | −0.81612309 | agrees |
| S.2 | equation of motion on the ansatz, K = 1 | 1.345659 | 1.345659 | agrees |
| 7 | 2 λ⁰ times the momentum p₀ | −7.0277645 | −7.0277645 | agrees |
| 7 | 2 λ⁰ times the momentum p₃ | 1.5959364 | 1.5959364 | agrees |
| 8 | reduced equation of motion, a = 1 | 4.4346599 | 4.4346599 | agrees |
| 8 | reduced equation of motion, a = 2 | 0.79088135 | 0.79088135 | agrees |
| 8 | constraint by h(ab) and V | 0.96698401 | 0.96698401 | agrees |
| S.2 | equation of motion for diagonal h(ab), a = 1 | 5.3031287 | 5.3031287 | agrees |
| 16 | boundary term for F₊, M = 0 | −6.1508902 | −6.1508902 | agrees |
| 16 | boundary term for F₊, M = 3 | 0.87784357 | 0.87784357 | agrees |
| 16 | boundary term for F₋, M = 0 | −6.2410053 | −6.2410053 | agrees |
| 16 | boundary term for F₋, M = 3 | 2.1514641 | 2.1514641 | agrees |
| S.3 | boundary condition for g(μa) = 0, M = 0, σ = 0 | 0 | 0 | agrees |
| S.3 | boundary condition for g(μa) = 0, M = 3, σ = 0 | 0 | 0 | agrees |
| S.3 | boundary condition for g(μa) = 0, M = 0, σ = π | 0 | 0 | agrees |
| S.3 | boundary condition for g(μa) = 0, M = 3, σ = π | 0 | 0 | agrees |
| S.3 | boundary condition for g(μa) ≠ 0, M = 0 | 0.059494682 | 0 | differs |
| S.3 | boundary condition for g(μa) ≠ 0, M = 3 | −0.32116558 | 0 | differs |
| S.3 | X(a) − q(a) at σ = π, a = 1 | 0 | 0 | agrees |
| S.3 | wave equation for X⁰ and X¹ | 0 | 0 | agrees |

## 5. The corrections

**The second example.** The coordinates X⁰, X¹ and r vary, and the solution is ∂₀X⁰ = f ∂₁r, ∂₁X⁰ = f ∂₀r, or the same with −f. The paper concludes that (∂₀ ± ∂₁)X⁰ = f (∂₀ ± ∂₁)r. With the lower sign, the right side must be −f (∂₀ − ∂₁)r. The same holds for X¹ with h. With the same sign for both, the equation of motion of X⁰ would not hold.

**The boundary condition (14).** The sum over ν in the first term covers only the coordinates along the brane. But ∂₁X(a) is not zero at the ends. For a metric with components g(μa), the term √(−γ) γ¹¹ g(μa) ∂₁X(a) is missing. It vanishes for g(μa) = 0.

**The solution in Section 3.** For the same reason, it satisfies the boundary conditions only for g(μa) = 0. In the general case, g⁻¹B′ must be replaced by n⁻¹B′, where n is the part g(μν) of the metric along the brane. The sine then also has the term −n⁻¹(μν) g(νa) b(a). The fields of a D-brane usually have g(μa) = 0, and then nothing changes.

## 6. A condition on the examples

The paper looks for solutions of the form F₊ + F₋, each part with its own variable. So every coordinate satisfies the wave equation. For ∂₀X⁰ = f(r) ∂₁r and ∂₁X⁰ = f(r) ∂₀r, this has a consequence. The mixed derivative of X⁰ can be computed in two ways, and they agree only for

f′(r) (∂₀r + ∂₁r)(∂₀r − ∂₁r) = 0.

If r is not chiral, f must be constant. Lean proves this. The paper calculates f and h from the metric as functions of r, and does not state that they have to be constant. For example, f² must be the same number at every r. The same holds for the ratio of ∂₀X⁰ and ∂₁r in the first example. The solutions exist, but in fewer backgrounds than the text suggests.

## 7. What the brackets show

All brackets of the paper are right. The brackets of I₀ and I₁ close, for every metric and 2-form with these isometries, as in flat space. The brackets with the new constraint I(L) do not close, and the paper says so. Its general form with M and N is correct, with symmetrisation of weight one.

## 8. What Lean 4 certifies

**The theorems of open_strings.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| null_direction | u and v are null directions of the worldsheet metric |
| second_example | f² and h² solve the constraint and the equation of motion of r |
| chiral_signs | The two chiral derivatives of X⁰ have opposite signs |
| constant_slope | f must be constant if r is a non-chiral solution |
| chiral_open_string | A chiral open string has constant ends, for two dimensions |
| extra_constraint | I(L) is the condition for non-chiral solutions, for two dimensions |
| bracket_zero | The 2-form cancels in the bracket of I₀ with itself |

**What is assumed.** The Euler-Lagrange equations, the modes and the brackets with I(L) are checked numerically and not in Lean.

## 9. Limitations

- Agreement shows that a formula follows from the action of the string. We do not ask if the background fields solve the equations of supergravity.
- The numerical comparison is made at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
- The differences, where there are any, have not been discussed with the author.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 10. How to reproduce the results

### What you need

A Linux machine, x86_64 or aarch64, with git and Docker. The numbers need about 3 GB of disk and 4 GB of memory. The Lean certificates need about 12 GB more disk and 8 GB of memory. No Mathematica, Maple or Python is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
git clone https://github.com/quanterall/erlang-lean4.git
cd pqcf
ls comparison/bozhilov/open_strings.erl examples/lean/certificates/open_strings.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0111103 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_hep-th_0111103_open_string_fields/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which a few seconds are the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary hep-th/0111103: 96 comparisons; printed form agrees in 90,
         differs in 6; of 6 corrected forms 6 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript hep-th/0111103
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| generic background | gmn/1 in m2_branes.erl, bmn/1 in strings_b.erl, at x¹, x² = 3/7, 5/9 |
| worldsheet metric | γ⁰⁰, γ⁰¹, γ¹¹ = −3/2, 2/5, 7/6; T = 3/8: pr0/0 in strings_b.erl; conformal gauge for the modes |
| first and second example | metric, its derivatives and the velocities: first/1, second/1 |
| mode | number k = 2; amplitudes az/0, ak/0, bk/0; τ = 3/7: modes/2 |
| phase space | P = (2/5, −3/4, 1/6, 5/9, 2/7), X′ = (1/4, −3/7, 2/5, 1/8, 5/6): pp/0, x1/0 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
S.2 (d_0 - d_1) X^0 for the first of these solutions
       -0.9421050413 0.9421050413 DIFFERS
       corrected 0.9421050413 agrees
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  open_strings.lean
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

## 11. Conclusion

The classification of the solutions is right, and so are the constraints and all their brackets. One sign in the second example has to be changed. The boundary conditions and their solution need g(μa) = 0, which is usual for D-branes but not stated. The new solutions exist only if the ratios of the velocities are constant.

## References

[1] P. Bozhilov. Exact String Solutions and the Open String - D-Brane System in Non-Constant Background Fields I (2001). <https://arxiv.org/abs/hep-th/0111103>

[2] F. Ardalan, H. Arfaei, M. M. Sheikh-Jabbari. Noncommutative Geometry From Strings and Branes. JHEP 9902, 016 (1999). <https://arxiv.org/abs/hep-th/9810072>

[3] C.-S. Chu, P.-M. Ho. Noncommutative Open String and D-brane. Nucl.Phys. B550 (1999) 151-168. <https://arxiv.org/abs/hep-th/9812219>

[4] V. Schomerus. D-branes and Deformation Quantization. JHEP 9906 (1999) 030. <https://arxiv.org/abs/hep-th/9903205>

[5] N. Seiberg, E. Witten. String Theory and Noncommutative Geometry. JHEP 9909, 032 (1999). <https://arxiv.org/abs/hep-th/9908142>

[6] C.-S. Chu, P.-M. Ho, Y.-C. Kao. Worldvolume Uncertainty Relations for D-Branes. Phys. Rev. D 60, 126003 (1999). <https://arxiv.org/abs/hep-th/9904133>

[7] P.-M. Ho, Y.-T. Yeh. Noncommutative D-Brane in Non-Constant NS-NS B Field Background. Phys.Rev.Lett. 85 (2000) 5523-5526. <https://arxiv.org/abs/hep-th/0005159>

[8] L. Cornalba, R. Schiappa. Nonassociative Star Product Deformations for D-brane Worldvolumes in Curved Backgrounds. Commun.Math.Phys. 225 (2002) 33-66. <https://arxiv.org/abs/hep-th/0101219>

[9] M. Herbst, A. Kling, M. Kreuzer. Star Products from Open Strings in Curved Backgrounds. JHEP 0109 (2001) 014. <https://arxiv.org/abs/hep-th/0106159>

[10] K. Hayasaka, R. Nakayama. An Associative and Noncommutative Product for the Low Energy Effective Theory of a D-Brane in Curved Backgrounds and Bi-Local Fields. Nucl.Phys. B624 (2002) 307-326. <https://arxiv.org/abs/hep-th/0109125>

[11] O. A. Mattos, V. O. Rivelles. Non-Perturbative Solutions of String Theory in Gravitational Backgrounds. Phys.Rev.Lett. 70 (1993) 1583-1586. <https://arxiv.org/abs/hep-th/9210116>

[12] P. Bozhilov. Null Branes in Curved Backgrounds. Phys.Rev. D60 (1999) 125011. <https://arxiv.org/abs/hep-th/9904208>

[13] P. Bozhilov. Exact String Solutions in Nontrivial Backgrounds. Phys.Rev. D65 (2002) 026004. <https://arxiv.org/abs/hep-th/0103154>

[14] P. Bozhilov. On the Open String Ending on D-brane (2003). <https://arxiv.org/abs/hep-th/0312093>

[15] P. Bozhilov. String Solutions in General Backgrounds (2005). <https://arxiv.org/abs/hep-th/0503026>

[16] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[17] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[18] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[19] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[20] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

