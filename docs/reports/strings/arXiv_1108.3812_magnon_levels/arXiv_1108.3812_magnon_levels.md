# Finite-size giant magnons and singlet scalars on higher string levels, recalculated and checked with Lean 4: the formulas of arXiv:1108.3812

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the structure constants of two finite-size giant magnons and a singlet scalar operator on a higher string level n = q − 1, in AdS₅ × S⁵ and in its TsT deformation, published by Bozhilov [1]. All 21 comparisons with worldsheet integrals, computed in PQCF to about 45 digits, agree with the paper as printed: the explicit results for q = 1, 2, 3 with one and two spins, those for q = 1, 2 in the deformed background, and the general formulas (2.10) and (3.13) for q = 1 to 4. Lean 4 certifies the roots, the Lagrangian and the reduction of the q-th power to moments.

**Keywords:** AdS/CFT, giant magnons, three-point functions, finite-size corrections, PQCF, Rust, Lean 4, reproduction, string levels

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], a three-point function of two heavy string states and one light state is computed at strong coupling from the light state’s vertex operator on the classical solution of the heavy ones [5] [6] [7]. The heavy states here are giant magnons [8], with one or two angular momenta [9], of finite size [10]. Here the light state is a singlet scalar made of q powers of the Lagrangian density of the sphere part, a string state on the level n = q − 1. For q = 1 it is massless; q = 2 is the first excited level, whose dimension at strong coupling was studied in [11]. The vertex is from Roiban and Tseytlin [7]. The paper [1] evaluates it on finite-size giant magnons, as was done before for the dilaton [12] and for primary scalars [13], also in the deformed background [14] [15].

## 2. What is compared

The deformation parameter is written γ with a tilde in the paper; the PDF of this report shows it as a plain γ.

- **Compared**: the Lagrangians (2.5) and (3.10); the product of the roots, (2.4), and the roots (2.11); the general formulas (2.10) and (3.13) for q = 1, 2, 3, 4; the explicit results on pages 6, 7 and 11 of the arXiv version.
- **Not checked**: the physical input: the vertex operator (1.1), its dimension (1.2), and the normalisation. The dimension enters only through two Gamma functions.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s closed forms. The vertex on the solution depends on the worldsheet time only through a power of 1/cosh and on the space coordinate only through χ = cos²θ. The structure constant is then a product of integrals. They are computed by tanh-sinh quadrature [16] at more than 390 bits, to a relative accuracy of about 1e-45. The charges and angles are integrals of the densities on the same solution.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [17]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The q-th power** of the Lagrangian is expanded with the binomial formula, and each power of χ is integrated separately.

**Lean 4** [18] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [19] and were checked with lean-check [20].

## 4. Results

All 21 comparisons agree with the paper as printed.

**All comparisons, to 8 digits. Δ = 4.3 for every q.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 2.5 | Lagrangian on the solution, χ=2/5 | −0.32142857 | −0.32142857 | agrees |
| 3.10 | deformed Lagrangian, χ=2/5 | −0.33563516 | −0.33563516 | agrees |
| 2.4 | χp χm | 0.054434524 | 0.054434524 | agrees |
| 2.11 | χp | 0.89705685 | 0.89705685 | agrees |
| 2.11 | χm | 0.060681242 | 0.060681242 | agrees |
| p.6 | one spin, q=1 | −0.9393349 | −0.9393349 | agrees |
| p.7 | dyonic, q=1 | −3.1547158 | −3.1547158 | agrees |
| p.6 | one spin, q=2 | 2.089851 | 2.089851 | agrees |
| p.7 | dyonic, q=2 | 3.456901 | 3.456901 | agrees |
| p.6 | one spin, q=3 | −0.47602386 | −0.47602386 | agrees |
| p.7 | dyonic, q=3 | −2.444117 | −2.444117 | agrees |
| p.11 | deformed, q=1 | −3.0105654 | −3.0105654 | agrees |
| p.11 | deformed, q=2 | 3.2128311 | 3.2128311 | agrees |
| 2.10 | general formula, q=1 | −3.1547158 | −3.1547158 | agrees |
| 3.13 | general formula, deformed, q=1 | −3.0105654 | −3.0105654 | agrees |
| 2.10 | general formula, q=2 | 3.456901 | 3.456901 | agrees |
| 3.13 | general formula, deformed, q=2 | 3.2128311 | 3.2128311 | agrees |
| 2.10 | general formula, q=3 | −2.444117 | −2.444117 | agrees |
| 3.13 | general formula, deformed, q=3 | −2.2741612 | −2.2741612 | agrees |
| 2.10 | general formula, q=4 | 2.3524725 | 2.3524725 | agrees |
| 3.13 | general formula, deformed, q=4 | 2.1363919 | 2.1363919 | agrees |

For given q, the general and the explicit formula are different expressions, with Appell functions in the one and K, E and ₂F₁ in the other. Both agree with the same integral.

## 5. What Lean 4 certifies

**The theorems of magnon_algebra.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| product_factorised, first_integral, chirel | For all v, u, W with u² ≠ 1: the sum and the product (1 − W)(1 − v²W)/(1 − u²) of the roots |
| cubic | The turning points in the deformed background are the roots of the cubic with the coefficients in (3.9) |
| levels | The brackets for q = 1, 2, 3 are the binomial expansion of the q-th power of the Lagrangian, in terms of its moments |

A further certificate, magnon_levels.lean, proves the closed forms of the leading finite-size terms for q = 1 to 10; it belongs to the report on [21].

**What is assumed.** That the moments are the printed elliptic and hypergeometric functions is checked numerically and not in Lean.

## 6. Limitations

- Agreement with the integrals shows that a formula follows from the vertex and the solution. It does not show that these describe the dual gauge theory.
- The numerical comparison is made at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
- Levels above q = 4 were not compared with the general formulas.
- The differences, where there are any, have not been discussed with the author.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 7. How to reproduce the results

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
sh comparison/bozhilov/run.sh 1108.3812 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_1108.3812_magnon_levels/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary 1108.3812: 21 comparisons; printed form agrees in 21,
         differs in 0; of 0 corrected forms 0 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript 1108.3812
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| dyonic solution | v = 3/10, u = 2/5, W = 19/20: und/0 in hhl_ads5.erl |
| one-spin solution | v = 3/10, u = 0, W = 81/100: one/0 |
| deformed solution | v = 3/10, u = 2/5, W = 19/20, K = 1/50, γ̃ = 1/5: dfm/0 |
| dimension of the singlets | Δ = 4.3 for every level: Dq in run/2 |
| normalisation | c = 1 for all vertices |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(2.10) general formula, q=2  3.456901006  3.456901006  agrees  (1.5e-45)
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

The program is in the folder comparison/bozhilov [22]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

## 8. Conclusion

All formulas of the paper that we compared are right as printed, in both backgrounds.

## References

[1] P. Bozhilov. Three-point correlators: finite-size giant magnons and singlet scalar operators on higher string levels (2011). <https://arxiv.org/abs/1108.3812>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] K. Zarembo. Holographic three-point functions of semiclassical states. JHEP 1009, 030 (2010). <https://arxiv.org/abs/1008.1059>

[6] M. S. Costa, R. Monteiro, J. E. Santos, D. Zoakos. On three-point correlation functions in the gauge/gravity duality. JHEP 1011, 141 (2010). <https://arxiv.org/abs/1008.1070>

[7] R. Roiban, A. A. Tseytlin. On semiclassical computation of 3-point functions of closed string vertex operators in AdS₅ × S⁵. Phys. Rev. D 82, 106011 (2010). <https://arxiv.org/abs/1008.4921>

[8] D. M. Hofman, J. Maldacena. Giant Magnons. J. Phys. A39, 13095 (2006). <https://arxiv.org/abs/hep-th/0604135>

[9] H.-Y. Chen, N. Dorey, K. Okamura. Dyonic Giant Magnons. JHEP 0609, 024 (2006). <https://arxiv.org/abs/hep-th/0605155>

[10] G. Arutyunov, S. Frolov, M. Zamaklar. Finite-size Effects from Giant Magnons. Nucl. Phys. B778, 1 (2007). <https://arxiv.org/abs/hep-th/0606126>

[11] R. Roiban, A. A. Tseytlin. Quantum strings in AdS₅ × S⁵: strong-coupling corrections to dimension of Konishi operator. JHEP 0911, 013 (2009). <https://arxiv.org/abs/0906.4294>

[12] C. Ahn, P. Bozhilov. Three-point Correlation functions of Giant magnons with finite size. Phys. Lett. B702, 286 (2011). <https://arxiv.org/abs/1105.3084>

[13] P. Bozhilov. More three-point correlators of giant magnons with finite size. JHEP 1108, 121 (2011). <https://arxiv.org/abs/1107.2645>

[14] O. Lunin, J. Maldacena. Deforming field theories with U(1) × U(1) global symmetry and their gravity duals. JHEP 0505, 033 (2005). <https://arxiv.org/abs/hep-th/0502086>

[15] C. Ahn, P. Bozhilov. Three-point Correlation Function of Giant Magnons in the Lunin-Maldacena background (2011). <https://arxiv.org/abs/1106.5656>

[16] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[17] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[18] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[19] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[20] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[21] P. Bozhilov. Leading finite-size effects on some three-point correlators in AdS₅ × S⁵ (2012). <https://arxiv.org/abs/1212.3485>

[22] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

