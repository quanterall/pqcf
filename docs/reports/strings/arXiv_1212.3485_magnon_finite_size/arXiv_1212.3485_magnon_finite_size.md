# Leading finite-size effects on three-point correlators in AdS₅ × S⁵, recalculated and checked with Lean 4: the formulas of arXiv:1212.3485

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the leading finite-size corrections to the structure constants of two giant magnons with a primary scalar, a dilaton of momentum j, or a singlet scalar on the string level n = q − 1, published by Bozhilov [1]. The reference values are worldsheet integrals computed in PQCF. The results for primary scalars and dilatons agree with the paper, except for one coefficient in the dilaton with j = 1. For the ten string levels in (3.14) and (3.15) the leading terms are right, but the coefficients of ε are not: they lack the term of order ε in the relation between ε and the angular momentum. With it, the coefficients change in a simple way and those of the squared angular momentum vanish. Lean 4 proves the corrected coefficients for all ten levels and every momentum, starting from the standard expansions of the elliptic integrals.

**Keywords:** AdS/CFT, giant magnons, three-point functions, finite-size corrections, PQCF, Rust, Lean 4, reproduction, Legendre polynomials

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], a three-point function of two heavy string states and one light state is computed at strong coupling from the light state’s vertex operator on the classical solution of the heavy ones [5] [6] [7]. The heavy states here are giant magnons [8], with one or two angular momenta [9], of finite size [10]. The exact structure constants of finite-size magnons were found in [11] and [12]. They are functions of the parameters of the solution. The paper [1] expresses them by the physical quantities: the momentum p and the angular momenta, for large but finite 𝒥₁. The corrections are proportional to ε ≈ 16 exp(−𝒥₁/sin(p/2) − 2) for one spin, as for the magnon’s energy [13].

## 2. What is compared

- **Compared**: the forms (3.4) and (3.11) with Legendre polynomials for odd j = 1, 3, 5; the expansions (3.7) to (3.10) for primary scalars and those on pages 12 and 13 of the arXiv version for dilatons, j = 1 to 4, with two spins; the one-spin results (3.5) for j = 2 to 10 and (3.13) for j = 1 to 8; the string levels (3.14) with (3.15), q = 1 to 10.
- **Not checked**: the physical input: the vertex operators (2.9) to (2.11), their dimensions, and the normalisation.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s closed forms. The vertex on the solution depends on the worldsheet time only through a power of 1/cosh and on the space coordinate only through χ = cos²θ. The structure constant is then a product of integrals. They are computed by tanh-sinh quadrature [14] at more than 390 bits, to a relative accuracy of about 1e-45. The charges and angles are integrals of the densities on the same solution.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [15]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The expansions.** At ε = 2⁻⁶⁰, about 1e-18, the conditions on the charges and the momentum are solved for the parameters of the solution. The coefficient of ε is the exact value minus the leading term, divided by ε. The next order changes it by about 1e-14, relative to its size, or less.

**Lean 4** [16] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [17] and were checked with lean-check [18].

## 4. Results

37 of the 59 comparisons agree with the paper as printed. The other 22 are one formula at two momenta and ten string levels at two momenta. All corrected forms agree.

**Primary scalars and dilatons: closed forms, and coefficients of ε at p = 1.3 (𝒥₂ = 0.7 for two spins).**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 3.4 | primary scalar, j=1, Legendre form | 1.7677396 | 1.7677396 | agrees |
| 3.11 | dilaton, j=1, Legendre form | 2.9188419 | 2.9188419 | agrees |
| 3.4 | primary scalar, j=3, Legendre form | 0.75521215 | 0.75521215 | agrees |
| 3.11 | dilaton, j=3, Legendre form | 1.6719754 | 1.6719754 | agrees |
| 3.4 | primary scalar, j=5, Legendre form | 0.3834321 | 0.3834321 | agrees |
| 3.11 | dilaton, j=5, Legendre form | 1.0991945 | 1.0991945 | agrees |
| 3.7 | primary j=1, dyonic, coefficient of ε, p=1.3 | −56.302872 | −56.302872 | agrees |
| 3.8 | primary j=2, dyonic, coefficient of ε, p=1.3 | 3.1559044 | 3.1559044 | agrees |
| 3.9 | primary j=3, dyonic, coefficient of ε, p=1.3 | −6.5926201 | −6.5926201 | agrees |
| 3.10 | primary j=4, dyonic, coefficient of ε, p=1.3 | −3.0780802 | −3.0780802 | agrees |
| p.12 | dilaton j=1, dyonic, coefficient of ε, p=1.3 | 0.80102826 | 4.0973066 | differs |
| p.12-13 | dilaton j=2, dyonic, coefficient of ε, p=1.3 | 2.2200363 | 2.2200363 | agrees |
| p.12-13 | dilaton j=3, dyonic, coefficient of ε, p=1.3 | 1.2296247 | 1.2296247 | agrees |
| p.12-13 | dilaton j=4, dyonic, coefficient of ε, p=1.3 | 0.69513241 | 0.69513241 | agrees |
| 3.5 | primary j=2, one spin, coefficient of ε, p=1.3 | 12.519205 | 12.519205 | agrees |
| 3.5 | primary j=3, one spin, coefficient of ε, p=1.3 | 0.33097593 | 0.33097593 | agrees |
| 3.5 | primary j=4, one spin, coefficient of ε, p=1.3 | 0.086591357 | 0.086591357 | agrees |
| 3.5 | primary j=5, one spin, coefficient of ε, p=1.3 | 0.030305032 | 0.030305032 | agrees |
| 3.5 | primary j=6, one spin, coefficient of ε, p=1.3 | 0.012081575 | 0.012081575 | agrees |
| 3.5 | primary j=8, one spin, coefficient of ε, p=1.3 | 0.0023599381 | 0.0023599381 | agrees |
| 3.13 | dilaton j=1, one spin, coefficient of ε, p=1.3 | 18.376945 | 18.376945 | agrees |
| 3.13 | dilaton j=2, one spin, coefficient of ε, p=1.3 | 13.236075 | 13.236075 | agrees |
| 3.13 | dilaton j=3, one spin, coefficient of ε, p=1.3 | 8.7701066 | 8.7701066 | agrees |
| 3.13 | dilaton j=4, one spin, coefficient of ε, p=1.3 | 5.6198826 | 5.6198826 | agrees |
| 3.13 | dilaton j=5, one spin, coefficient of ε, p=1.3 | 3.5387457 | 3.5387457 | agrees |
| 3.13 | dilaton j=6, one spin, coefficient of ε, p=1.3 | 2.2051548 | 2.2051548 | agrees |
| 3.13 | dilaton j=8, one spin, coefficient of ε, p=1.3 | 0.84087341 | 0.84087341 | agrees |

**The string levels at p = 1.3, without the common Gamma functions: the coefficient of ε. At p = 2.1 the verdicts are the same.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 3.14 | string level q=1, coefficient of ε, p=1.3 | −1496.2957 | −76.001826 | differs |
| 3.14 | string level q=2, coefficient of ε, p=1.3 | 4971.8373 | 710.95561 | differs |
| 3.14 | string level q=3, coefficient of ε, p=1.3 | −12936.76 | −2284.5558 | differs |
| 3.14 | string level q=4, coefficient of ε, p=1.3 | 98227.718 | 23662.289 | differs |
| 3.14 | string level q=5, coefficient of ε, p=1.3 | −616129.54 | −168736.97 | differs |
| 3.14 | string level q=6, coefficient of ε, p=1.3 | 7254250.7 | 2332932.4 | differs |
| 3.14 | string level q=7, coefficient of ε, p=1.3 | −49266660 | −17278091 | differs |
| 3.14 | string level q=8, coefficient of ε, p=1.3 | 52232746 | 20244177 | differs |
| 3.14 | string level q=9, coefficient of ε, p=1.3 | −9.2610718·10⁸ | −3.8230151·10⁸ | differs |
| 3.14 | string level q=10, coefficient of ε, p=1.3 | 3.7041957·10¹⁰ | 1.6377342·10¹⁰ | differs |

## 5. Corrections

### The dilaton with j = 1

In the expansion for two spins on page 12, in the factor of 8𝒥₁ sin²(p/2)√(𝒥₂² + 4 sin²(p/2)), the term

(8 − 16𝒥₂²) cos(2p) must be (8 − 6𝒥₂²) cos(2p).

We found the 6 by comparing with the integrals. It agrees at both momenta to 16 digits. For 𝒥₂ = 0 there is no difference.

### The string levels

Let s = sin(p/2). For one spin the exact relation between 𝒥₁ and ε is

𝒥₁ = −2s − s log(ε/16) + ε δ + …, with δ = −s/2 + 𝒥₁(1 + 3 cos p)/8 + 𝒥₁²(1 + cos p)/(8s).

The leading term of (3.14) contains Aq₂ 𝒥₁. If it is written with the exact 𝒥₁, the coefficient of ε changes by −Aq₂ δ. The paper leaves this out. Its coefficients would be right if 𝒥₁ stood for −2s − s log(ε/16) alone, but 𝒥₁ is the angular momentum, and in the paper’s other expansions the term is taken into account.

The corrected coefficients follow from the printed ones by one rule for all q:

Aq₃ + Aq₂/2, Aq₄, Aq₅ − Aq₂/8, Aq₆ − 3Aq₂/8, and Aq₇ − Aq₂/8 = 0.

So the terms with 𝒥₁² cancel for every q.

**The corrected coefficients in (3.15). Aq₀, Aq₁ and Aq₂ are right as printed, and Aq₇ = 0.**

| q | Aq₃ | Aq₄ | Aq₅ | Aq₆ |
|---|---|---|---|---|
| 1 | −2 | 2 | −4 | 4 |
| 2 | −54 | −10 | 28 | 4 |
| 3 | 117 | 171 | −86 | −26 |
| 4 | −2365 | −1027 | 866 | 446 |
| 5 | 12186 | 15334 | −6028 | −3508 |
| 6 | −258834 | −144942 | 83188 | 55468 |
| 7 | 1465903 | 1747825 | −605762 | −425582 |
| 8 | −2394833 | −1523631 | 713226 | 533046 |
| 9 | 35937579 | 41620821 | −13288298 | −10225238 |
| 10 | −2030298446 | −1396357874 | 573341068 | 456944788 |

For example, the first level is 𝒞 = c √π Γ(Δ/2)/Γ((1 + Δ)/2) { 2s − 𝒥₁ − (s²/2)(s + 2𝒥₁) ε }. The same omission was found in the later paper on AdS₄ × CP³ [19], where the first three levels have the same corrected form up to a factor 2 in the normalisation.

## 6. What Lean 4 certifies

**The theorems that concern this paper. All are valid.**

| theorem | content |
|---|---|
| magnon_levels.lean: level1 to level10 | For every p and 𝒥₁: the leading terms as printed, and the corrected coefficients of ε, for q = 1 to 10 |
| table, delta_step | The corrected table is the printed one changed by −Aq₂ δ; all Aq₇ vanish |
| charge, roots, M0 to M10, N1 to N10 | The steps: 𝒥₁ fixed to first order in ε, the moments of the integral and their recursion |
| magnon_primary1.lean: primary1_one_spin | The primary scalar with j = 1 is exactly 0 for one spin; the paper finds 0 to leading order |

**What is assumed.** The certificate is exact algebra at first order in ε. It starts from the known expansions of K and E near 1 and of v at fixed p, which are not proved in Lean but confirmed numerically. The dilaton with j = 1 is checked numerically only.

## 7. Limitations

- Agreement with the integrals shows that a formula follows from the vertex and the solution. It does not show that these describe the dual gauge theory.
- The numerical comparison is made at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
- For primary scalars with j above 10 and dilatons with j above 8 nothing was compared.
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
sh comparison/bozhilov/run.sh 1212.3485 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_1212.3485_magnon_finite_size/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary 1212.3485: 59 comparisons; printed form agrees in 37,
         differs in 22; of 22 corrected forms 22 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript 1212.3485
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| dyonic solution | v = 3/10, u = 2/5, W = 19/20: und/0 in hhl_ads5.erl (Legendre forms) |
| expansions | p = 1.3 with 𝒥₂ = 0.7, and p = 2.1 with 𝒥₂ = 1.6: points/0; ε = 2⁻⁶⁰: eps/0 |
| string levels | q = 1 to 10, 𝒥₂ = 0; the printed Aq in aq/0 |
| dimension of the singlets | Δ = 4.3 for every level: Dq in run/2 |
| normalisation | c = 1 for all vertices |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(3.14) string level q=1, coefficient of eps, p=1.3
       -1496.295716 -76.00182648 DIFFERS
       corrected -76.00182648 agrees (1.1e-17)
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  magnon_primary1.lean magnon_levels.lean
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

In the output for the string levels the curly bracket of (3.14) is given, before the division by Aq₀. magnon_levels.lean is written by comparison/bozhilov/tools/levels_lean.py, which finds the closed forms with SymPy; running it again is not needed to check them.

## 9. Conclusion

The finite-size corrections for primary scalars and dilatons are confirmed, with one coefficient changed. Those for the string levels need the coefficients given here, which are simpler than the printed ones and proved for all ten levels.

## References

[1] P. Bozhilov. Leading finite-size effects on some three-point correlators in AdS₅ × S⁵ (2012). <https://arxiv.org/abs/1212.3485>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] K. Zarembo. Holographic three-point functions of semiclassical states. JHEP 1009, 030 (2010). <https://arxiv.org/abs/1008.1059>

[6] M. S. Costa, R. Monteiro, J. E. Santos, D. Zoakos. On three-point correlation functions in the gauge/gravity duality. JHEP 1011, 141 (2010). <https://arxiv.org/abs/1008.1070>

[7] R. Roiban, A. A. Tseytlin. On semiclassical computation of 3-point functions of closed string vertex operators in AdS₅ × S⁵. Phys. Rev. D 82, 106011 (2010). <https://arxiv.org/abs/1008.4921>

[8] D. M. Hofman, J. Maldacena. Giant Magnons. J. Phys. A39, 13095 (2006). <https://arxiv.org/abs/hep-th/0604135>

[9] H.-Y. Chen, N. Dorey, K. Okamura. Dyonic Giant Magnons. JHEP 0609, 024 (2006). <https://arxiv.org/abs/hep-th/0605155>

[10] G. Arutyunov, S. Frolov, M. Zamaklar. Finite-size Effects from Giant Magnons. Nucl. Phys. B778, 1 (2007). <https://arxiv.org/abs/hep-th/0606126>

[11] P. Bozhilov. More three-point correlators of giant magnons with finite size. JHEP 1108, 121 (2011). <https://arxiv.org/abs/1107.2645>

[12] P. Bozhilov. Three-point correlators: finite-size giant magnons and singlet scalar operators on higher string levels (2011). <https://arxiv.org/abs/1108.3812>

[13] Y. Hatsuda, R. Suzuki. Finite-Size Effects for Dyonic Giant Magnons. Nucl. Phys. B800, 349 (2008). <https://arxiv.org/abs/0801.0747>

[14] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[15] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[16] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[17] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[18] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[19] C. Ahn, P. Bozhilov. Some semiclassical structure constants for AdS₄ × CP³ (2017). <https://arxiv.org/abs/1712.04816>

[20] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

