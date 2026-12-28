# Finite-size giant magnons with dilatons and primary scalars of any momentum, recalculated and checked with Lean 4: the formulas of arXiv:1107.2645

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the structure constants of two finite-size dyonic giant magnons with a dilaton or a primary scalar operator of momentum j, in AdS₅ × S⁵ and in its TsT deformation, published by Bozhilov [1]. All 23 comparisons with worldsheet integrals, computed in PQCF to about 45 digits for j = 1, 2, 3, agree with the paper as printed. We add one result: for the primary scalar with j = 1 the hypergeometric form reduces to π²u²/√((1 − u²)W). It vanishes for one spin at every size. Lean 4 proves this as a theorem about the integral, and certifies the parametrisation of the infinite-size limit.

**Keywords:** AdS/CFT, giant magnons, three-point functions, finite-size corrections, PQCF, Rust, Lean 4, reproduction, hypergeometric functions

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], a three-point function of two heavy string states and one light state is computed at strong coupling from the light state’s vertex operator on the classical solution of the heavy ones [5] [6] [7]. The heavy states here are giant magnons [8], with one or two angular momenta [9], of finite size [10]. The first finite-size results were for the dilaton at zero momentum, in AdS₅ × S⁵ [11] [12] and in its deformation [13]. The paper [1] goes further in two ways: the dilaton has momentum j, and the light state can be a primary scalar operator, whose three-point functions among themselves are known from supergravity [14]. The deformed background is that of Lunin and Maldacena [15].

## 2. What is compared

The deformation parameter is written γ with a tilde in the paper; the PDF of this report shows it as a plain γ.

- **Compared**: the Lagrangians (2.5) and (3.4); the structure constants (2.10) and (2.13), with ₂F₁, and (3.7) and (3.10), with the Appell function F₁; the infinite-size limits (2.14), (2.16) and (3.11); each for j = 1, 2, 3.
- **Not checked**: the physical input: the vertex operators (2.7) and (2.11), and the normalisation.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s closed forms. The vertex on the solution depends on the worldsheet time only through a power of 1/cosh and on the space coordinate only through χ = cos²θ. The structure constant is then a product of integrals. They are computed by tanh-sinh quadrature [16] at more than 390 bits, to a relative accuracy of about 1e-45. The charges and angles are integrals of the densities on the same solution.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [17]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The infinite-size limits** are computed from the same vertex at ε = 0, where the integrals become Beta functions.

**Lean 4** [18] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [19] and were checked with lean-check [20].

## 4. Results

All 23 comparisons agree with the paper as printed.

**All comparisons for j = 1 and 2, to 8 digits. For j = 3 all agree as well. The row marked “new” is the formula of the next section.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 2.5 | Lagrangian on the solution, χ=2/5 | −0.32142857 | −0.32142857 | agrees |
| 3.4 | deformed Lagrangian on the solution, χ=2/5 | −0.33563516 | −0.33563516 | agrees |
| new | primary scalar, j=1: π²u²/√((1−u²)W) | 1.7677396 | 1.7677396 | agrees |
| 2.10 | dilaton, j=1 | 2.9188419 | 2.9188419 | agrees |
| 2.13 | primary scalar, j=1 | 1.7677396 | 1.7677396 | agrees |
| 3.7 | dilaton, deformed, j=1 | 2.8552759 | 2.8552759 | agrees |
| 3.10 | primary scalar, deformed, j=1 | 1.7772416 | 1.7772416 | agrees |
| 2.14 | primary scalar, infinite size, j=1 | 2.8576104 | 2.8576104 | agrees |
| 2.16 | the same in p, J₂, j=1 | 2.8576104 | 2.8576104 | agrees |
| 3.11 | the same, deformed, j=1 | 3.1457423 | 3.1457423 | agrees |
| 2.10 | dilaton, j=2 | 2.1570485 | 2.1570485 | agrees |
| 2.13 | primary scalar, j=2 | 1.2204102 | 1.2204102 | agrees |
| 3.7 | dilaton, deformed, j=2 | 2.1150034 | 2.1150034 | agrees |
| 3.10 | primary scalar, deformed, j=2 | 1.265493 | 1.265493 | agrees |
| 2.14 | primary scalar, infinite size, j=2 | 0.93452553 | 0.93452553 | agrees |
| 2.16 | the same in p, J₂, j=2 | 0.93452553 | 0.93452553 | agrees |
| 3.11 | the same, deformed, j=2 | 1.0287534 | 1.0287534 | agrees |

## 5. The primary scalar with j = 1

For j = 1 the integral is elementary. In (2.11) the term with the energy density has the factor 2 ∫ cosh⁻³ − ∫ cosh⁻¹, which is 0. In the other term the function of χ is

A − 2(1 − u²)χ, with A = 2 − (1 + v²)W,

divided by √((χp − χ)(χ − χm)). Its integral is π(A − (1 − u²)(χp + χm)) = πu², because of the sum of the roots. The result is

𝒞(j = 1) = c π² u² / √((1 − u²) W).

So this structure constant is exactly 0 for giant magnons with one spin, whatever their size. For the dyonic magnon it depends on ε only through u and W. The infinite-size limit agrees with (2.14).

## 6. What Lean 4 certifies

**The theorems that concern this paper. All are valid.**

| theorem | content |
|---|---|
| magnon_primary1.lean: moment0, moment1 | ∫ dχ/√((χp − χ)(χ − χm)) = π, and with a factor χ, π(χp + χm)/2, as integrals over the real numbers |
| primary1, primary1_one_spin | The χ-integral for j = 1 is πu², and 0 for one spin |
| magnon_algebra.lean: infinite_size | With v = sin p/√(𝒥₂² + 4 sin²(p/2)) and u = 𝒥₂/√(𝒥₂² + 4 sin²(p/2)): χp = sin²(p/2), and (2.14) equals (2.16) |
| first_integral, cubic, dilaton_integrand | The roots and the integrand, undeformed and deformed |

**What is assumed.** The integrals over the worldsheet time, and the hypergeometric forms for general j, are checked numerically and not in Lean.

## 7. Limitations

- Agreement with the integrals shows that a formula follows from the vertex and the solution. It does not show that these describe the dual gauge theory.
- The numerical comparison is made at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
- Values of j other than 1, 2 and 3 were not tried.
- The differences, where there are any, have not been discussed with the author.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 8. How to reproduce the results

### What you need

A Linux machine, x86_64 or aarch64, with git and Docker. The numbers need about 3 GB of disk and 4 GB of memory. The Lean certificates need about 12 GB more disk and 8 GB of memory. No Mathematica, Maple or Python is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
git clone https://github.com/quanterall/erlang-lean4.git
cd pqcf
ls comparison/bozhilov examples/lean/certificates/magnon_*.lean
```

The last command must list the program and three certificates. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1107.2645 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_1107.2645_magnon_momentum/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary 1107.2645: 24 comparisons; printed form agrees in 24,
         differs in 0; of 0 corrected forms 0 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript 1107.2645
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| dyonic solution | v = 3/10, u = 2/5, W = 19/20: und/0 in hhl_ads5.erl |
| deformed solution | v = 3/10, u = 2/5, W = 19/20, K = 1/50, γ̃ = 1/5: dfm/0 |
| infinite size | p = 1.3, 𝒥₂ = 0.7, γ̃ = 1/5: Inf in run/2 |
| momentum j | 1, 2, 3: the list at the end of run/2 |
| normalisation | c = 1 for all vertices |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(2.13) primary scalar, j=1  1.767739565  1.767739565  agrees  (8.9e-46)
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh magnon_algebra.lean magnon_primary1.lean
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

The program is in the folder comparison/bozhilov [21]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

The 24th comparison is the new formula.

## 9. Conclusion

All formulas of the paper that we compared are right as printed. The case j = 1 of the primary scalar has a simple exact form, now a theorem checked by Lean.

## References

[1] P. Bozhilov. More three-point correlators of giant magnons with finite size. JHEP 1108, 121 (2011). <https://arxiv.org/abs/1107.2645>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] K. Zarembo. Holographic three-point functions of semiclassical states. JHEP 1009, 030 (2010). <https://arxiv.org/abs/1008.1059>

[6] M. S. Costa, R. Monteiro, J. E. Santos, D. Zoakos. On three-point correlation functions in the gauge/gravity duality. JHEP 1011, 141 (2010). <https://arxiv.org/abs/1008.1070>

[7] R. Roiban, A. A. Tseytlin. On semiclassical computation of 3-point functions of closed string vertex operators in AdS₅ × S⁵. Phys. Rev. D 82, 106011 (2010). <https://arxiv.org/abs/1008.4921>

[8] D. M. Hofman, J. Maldacena. Giant Magnons. J. Phys. A39, 13095 (2006). <https://arxiv.org/abs/hep-th/0604135>

[9] H.-Y. Chen, N. Dorey, K. Okamura. Dyonic Giant Magnons. JHEP 0609, 024 (2006). <https://arxiv.org/abs/hep-th/0605155>

[10] G. Arutyunov, S. Frolov, M. Zamaklar. Finite-size Effects from Giant Magnons. Nucl. Phys. B778, 1 (2007). <https://arxiv.org/abs/hep-th/0606126>

[11] C. Ahn, P. Bozhilov. Three-point Correlation functions of Giant magnons with finite size. Phys. Lett. B702, 286 (2011). <https://arxiv.org/abs/1105.3084>

[12] B.-H. Lee, C. Park. Finite size effect on the magnon's correlation functions (2011). <https://arxiv.org/abs/1105.3279>

[13] C. Ahn, P. Bozhilov. Three-point Correlation Function of Giant Magnons in the Lunin-Maldacena background (2011). <https://arxiv.org/abs/1106.5656>

[14] S. Lee, S. Minwalla, M. Rangamani, N. Seiberg. Three-Point Functions of Chiral Operators in D=4, N=4 SYM at Large N. Adv. Theor. Math. Phys. 2, 697 (1998). <https://arxiv.org/abs/hep-th/9806074>

[15] O. Lunin, J. Maldacena. Deforming field theories with U(1) × U(1) global symmetry and their gravity duals. JHEP 0505, 033 (2005). <https://arxiv.org/abs/hep-th/0502086>

[16] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[17] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[18] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[19] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[20] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[21] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

