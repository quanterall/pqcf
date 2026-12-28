# Three-point functions of finite-size giant magnons and the dilaton, recalculated and checked with Lean 4: the formulas of arXiv:1105.3084

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the structure constants of two finite-size giant magnons and the zero-momentum dilaton in AdS₅ × S⁵ published by Ahn and Bozhilov [1]. All 43 comparisons, of closed forms, charges and expansions with worldsheet integrals computed in PQCF to about 45 digits, agree with the paper, except for one sign: in (3.6) the product χp χm contains +v²W², not −v²W². The error is confined to that line. The paper’s main statement, that the structure constant is (16/3) times the derivative of the dimension with respect to the coupling, holds for the dyonic magnon at every size tested, not only to leading order in ε as shown in the paper. Lean 4 certifies the corrected relation, and the reduction of the integral to (2.4) once its two moments are given.

**Keywords:** AdS/CFT, giant magnons, three-point functions, finite-size corrections, PQCF, Rust, Lean 4, reproduction

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], a three-point function of two heavy string states and one light state is computed at strong coupling from the light state’s vertex operator on the classical solution of the heavy ones [5] [6] [7]. The heavy states here are giant magnons [8], with one or two angular momenta [9], of finite size [10]. Hernández treated infinite magnons [11]. The paper [1] computes the first finite-size case, with the dilaton at zero momentum as the light state, that is, the Lagrangian. Lee and Park obtained finite-size results at the same time [12].

The coupling λ multiplies the Lagrangian. The structure constant must therefore be proportional to the derivative of the magnon’s dimension Δ with respect to λ [6]. This is a strong test, because the two sides are computed in different ways.

## 2. What is compared

- **Compared**: the integrand (2.3) and its dyonic form; the structure constants (2.4) and (3.2); the length L; the energy, momentum and angular momenta in (2.6), (3.3) and on page 9 of the arXiv version; the derivatives (2.8) and (2.9); the relation (2.5); the relations (3.6) between the roots; the expansions (2.12), (2.13), (3.7) to (3.12), and the dispersion relations.
- **Not checked**: the physical input: the vertex operator (1.4), the normalisation, and the comparison with Lüscher corrections known from other work [13] [14].

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s closed forms. The vertex on the solution depends on the worldsheet time only through a power of 1/cosh and on the space coordinate only through χ = cos²θ. The structure constant is then a product of integrals. They are computed by tanh-sinh quadrature [15] at more than 390 bits, to a relative accuracy of about 1e-45. The charges and angles are integrals of the densities on the same solution.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [16]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The derivative with respect to λ** at fixed J₁, J₂ and p is found from the exact charges: a linear system with the numerical derivatives by v, u and W.

**The expansions.** At ε = 2⁻⁶⁰, about 1e-18, the conditions on the charges and the momentum are solved for the parameters of the solution. The coefficient of ε is the exact value minus the leading term, divided by ε. The next order changes it by about 1e-14, relative to its size, or less.

**Lean 4** [17] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [18] and were checked with lean-check [19].

## 4. Results

42 of the 43 comparisons agree with the paper as printed.

**Closed forms: 14 of the 19 rows of the output, to 8 digits. l stands for λ in the output of the program.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 2.3 | ∂X ∂X, one spin, χ=1/2 | −0.12868132 | −0.12868132 | agrees |
| 2.4 | 𝒞₃ of the dilaton, one spin | 4.1166895 | 4.1166895 | agrees |
| 3.2 | 𝒞₃ of the dilaton, dyonic | 4.2447034 | 4.2447034 | agrees |
| 2.6 | E − J, one spin | 1.7714894 | 1.7714894 | agrees |
| 3.3 | J₁, dyonic | 3.5965236 | 3.5965236 | agrees |
| p.9 | J₂, dyonic | 0.89038169 | 0.89038169 | agrees |
| p.9 | p, dyonic | 2.4402951 | 2.4402951 | agrees |
| 2.8 | λ dv/dλ | −0.030573994 | −0.030573994 | agrees |
| 2.8 | λ dε/dλ | 0.19080847 | 0.19080847 | agrees |
| 2.9 | λ dΔ/dλ, one spin | 0.77187928 | 0.77187928 | agrees |
| 2.5 | 𝒞₃ = (16/3) λ dΔ/dλ, one spin, any ε | 4.1166895 | 4.1166895 | agrees |
| 2.5 | 𝒞₃ = (16/3) λ dΔ/dλ, dyonic, any ε | 4.2447034 | 4.2447034 | agrees |
| 3.6 | χp + χm | 0.9577381 | 0.9577381 | agrees |
| 3.6 | χp χm | −0.13895833 | 0.054434524 | differs |

**Coefficients of ε at the first point, p = 1.3 (𝒥₂ = 0.7 for the dyonic magnon). At p = 2.1 all agree as well.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 3.8 | v, coefficient of ε, p=1.3 | 1.7704888 | 1.7704888 | agrees |
| 3.8 | u, coefficient of ε, p=1.3 | −4.2458849 | −4.2458849 | agrees |
| 3.7 | χp, coefficient of ε, p=1.3 | 0.34955285 | 0.34955285 | agrees |
| 3.7 | χm1, p=1.3 | 0.36625059 | 0.36625059 | agrees |
| 3.7 | W_1, p=1.3 | −0.19143066 | −0.19143066 | agrees |
| 3.9 | ε/ε(J₁,J₂,p), p=1.3 | 1 | 1 | agrees |
| 3.11 | E − J₁, coefficient of ε, p=1.3 | −0.095936311 | −0.095936311 | agrees |
| 3.10 | dyonic 𝒞₃, coefficient of ε, p=1.3 | −0.63970023 | −0.63970023 | agrees |
| 3.12 | λ dΔ/dλ, coefficient of ε, p=1.3 | −0.63970023 | −0.63970023 | agrees |
| 2.12 | one spin 𝒞₃, coefficient of ε, p=1.3 | −3.9702863 | −3.9702863 | agrees |
| dispersion | one spin E − J, coefficient of ε, p=1.3 | −0.091562646 | −0.091562646 | agrees |
| 2.13 | λ dΔ/dλ, coefficient of ε, p=1.3 | −3.9702863 | −3.9702863 | agrees |

## 5. Correction

**The formula that differs, and what replaces it.**

| eq. | printed | correct |
|---|---|---|
| (3.6), second | χp χm = (1 − (1 + v²)W − v²W²) / (1 − u²) | χp χm = (1 − (1 + v²)W + v²W²) / (1 − u²) |

It is a misprint: the expansions (3.7) follow from the correct sign. With it, the numerator is (1 − W)(1 − v²W), the form given later in [20].

## 6. The derivative relation

Eq. (2.5) says 𝒞₃ = (32π/3) c √λ ∂Δ/∂λ. The paper proves it for one spin at every size, and for the dyonic magnon to leading order in ε, eqs. (3.10) and (3.12). We find that it holds for the dyonic magnon at finite ε too: at v = 3/10, u = 2/5, W = 19/20, where ε is 0.068, both sides are 4.244703364 and agree to 45 digits. This is what the general argument predicts.

## 7. What Lean 4 certifies

**The theorems of magnon_algebra.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| first_integral, chirel | For all v, u, W with u² ≠ 1: two different roots of the first integral have the printed sum and the corrected product |
| chirel_printed_false | The printed product is wrong whenever vW ≠ 0 |
| one_spin | For u = 0 the roots are 1 − v²W and 1 − W |
| dilaton_integrand | The integrand of 𝒞₃ is linear in χ, for the undeformed and the deformed background |
| dilaton_one_spin, dilaton_prefactor | (2.4) follows from the two moments 2K/√χp and 2√χp E |

**What is assumed.** The two moments, which are standard elliptic integrals, are not proved in Lean but checked numerically. So are the expansions and the relation (2.5).

## 8. Limitations

- Agreement with the integrals shows that a formula follows from the vertex and the solution. It does not show that these describe the dual gauge theory.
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
ls comparison/bozhilov examples/lean/certificates/magnon_*.lean
```

The last command must list the program and three certificates. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1105.3084 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_1105.3084_magnon_dilaton/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary 1105.3084: 43 comparisons; printed form agrees in 42,
         differs in 1; of 1 corrected forms 1 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript 1105.3084
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| dyonic solution | v = 3/10, u = 2/5, W = 19/20: und/0 in hhl_ads5.erl |
| one-spin solution | v = 3/10, u = 0, W = 81/100: one/0 |
| expansions | p = 1.3 with 𝒥₂ = 0.7, and p = 2.1 with 𝒥₂ = 1.6: points/0; ε = 2⁻⁶⁰: eps/0 |
| normalisation | c = 1 for all vertices |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(3.6) chi_p chi_m -0.1389583333 0.05443452381 DIFFERS
      corrected 0.05443452381 agrees (1.0e-99)
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh magnon_algebra.lean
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

## 10. Conclusion

The results of the paper are confirmed, with one sign corrected in an intermediate relation. Its main relation between the structure constant and the dimension holds more generally than the paper shows. One reference should also be corrected: “Correlation function of dyonic strings” is arXiv:1104.1896 [22], not 1104.1986.

## References

[1] C. Ahn, P. Bozhilov. Three-point Correlation functions of Giant magnons with finite size. Phys. Lett. B702, 286 (2011). <https://arxiv.org/abs/1105.3084>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] K. Zarembo. Holographic three-point functions of semiclassical states. JHEP 1009, 030 (2010). <https://arxiv.org/abs/1008.1059>

[6] M. S. Costa, R. Monteiro, J. E. Santos, D. Zoakos. On three-point correlation functions in the gauge/gravity duality. JHEP 1011, 141 (2010). <https://arxiv.org/abs/1008.1070>

[7] R. Roiban, A. A. Tseytlin. On semiclassical computation of 3-point functions of closed string vertex operators in AdS₅ × S⁵. Phys. Rev. D 82, 106011 (2010). <https://arxiv.org/abs/1008.4921>

[8] D. M. Hofman, J. Maldacena. Giant Magnons. J. Phys. A39, 13095 (2006). <https://arxiv.org/abs/hep-th/0604135>

[9] H.-Y. Chen, N. Dorey, K. Okamura. Dyonic Giant Magnons. JHEP 0609, 024 (2006). <https://arxiv.org/abs/hep-th/0605155>

[10] G. Arutyunov, S. Frolov, M. Zamaklar. Finite-size Effects from Giant Magnons. Nucl. Phys. B778, 1 (2007). <https://arxiv.org/abs/hep-th/0606126>

[11] R. Hernandez. Three-point correlators for giant magnons. JHEP 1105, 123 (2011). <https://arxiv.org/abs/1104.1160>

[12] B.-H. Lee, C. Park. Finite size effect on the magnon's correlation functions (2011). <https://arxiv.org/abs/1105.3279>

[13] R. A. Janik, T. Lukowski. Wrapping interactions at strong coupling – the giant magnon. Phys. Rev. D76, 126008 (2007). <https://arxiv.org/abs/0708.2208>

[14] Y. Hatsuda, R. Suzuki. Finite-Size Effects for Dyonic Giant Magnons. Nucl. Phys. B800, 349 (2008). <https://arxiv.org/abs/0801.0747>

[15] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[16] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[17] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[18] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[19] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[20] P. Bozhilov. Three-point correlators: finite-size giant magnons and singlet scalar operators on higher string levels (2011). <https://arxiv.org/abs/1108.3812>

[21] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

[22] X. Bai, B.-H. Lee, C. Park. Correlation function of dyonic strings. Phys. Rev. D84, 026009 (2011). <https://arxiv.org/abs/1104.1896>

