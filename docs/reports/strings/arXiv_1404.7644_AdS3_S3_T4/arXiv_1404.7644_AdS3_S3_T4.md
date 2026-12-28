# String solutions in AdS₃ × S³ × T⁴ with a B-field, recalculated and checked with Lean 4: the formulas of arXiv:1404.7644

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the string solutions in AdS₃ × S³ × T⁴ with NS-NS flux, and the finite-size correction to the energy of dyonic giant magnons on them, published by Ahn and Bozhilov [1]. The reference values are computed in PQCF at more than 390 bits from the metric, the B-field and the Virasoro constraints. The charges and the dispersion relation with its leading finite-size correction agree with the paper. Six formulas need corrections. Five are misprints that do not affect the results. The sixth is the first Virasoro constraint in the general solution, which lacks the contribution of the motion on T⁴. Lean 4 proves the cubic equations of both subspaces, the solution of the conditions at infinite size, and the corrected constraint.

**Keywords:** AdS/CFT, giant magnons, strings, finite-size corrections, PQCF, Rust, Lean 4, reproduction, AdS3/CFT2, NS-NS flux

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], classical strings with large charges describe operators of the dual field theory at strong coupling. Giant magnons [5], with one or two angular momenta [6], are dual to excitations of a spin chain. The correspondence for AdS₃ × S³ × T⁴ is believed to be integrable as well [7], also with NS-NS flux of any strength q [8]. Its S-matrix is discussed in [9] and [10]. Hoare, Stepanchuk and Tseytlin found the giant magnon and its dispersion relation at infinite size [11]. The paper [1] finds the general solution for a string ansatz on the whole background, and the leading correction at finite size, which generalises [12] and [13].

## 2. What is compared

- **Compared**: the first integral (4.3) and the relations (4.6) for the roots; the coordinates (4.9), (4.10) over half a period; the energy, the angular momenta and the angle, (4.11) to (4.15); all expansion coefficients (4.19) to (4.25); the dispersion relation at infinite size (4.1) and with its correction, in the forms (4.26), (4.27), (4.30), (4.31) and (4.32); in Appendix A, the roots, coordinates and charges on AdS₃ and S³, the angular momentum on T⁴ and the two Virasoro constraints.
- **Not checked**: the background itself, and the solutions as functions of time through Jacobi’s function dn.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s closed forms. The energy, the angular momenta and the angles are integrals over χ, the square of the cosine of the non-isometric angle, of the densities that follow from the metric and the first integrals. They are computed by tanh-sinh quadrature [14] at more than 390 bits, to a relative accuracy of about 1e-45.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [15]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The expansions.** The conditions on the charges and angles are solved for the parameters of the solution at six values of ε between 2⁻⁵⁰ and 2⁻⁹⁰. A linear system gives the coefficients of ε and ε log ε. Its accuracy is better than 1e-15.

**Lean 4** [16] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [17] and were checked with lean-check [18].

## 4. Results

60 of the 67 comparisons agree with the paper as printed. The other seven come from six formulas, one of them at two sets of parameters.

**Magnon at v = 3/10, u = 2/5, W = 19/20, K = 1/50, q = 1/5; expansions at Δφ₁ = p = 1.3, J₂ = 0.7, q = 1/5, T = 1. At p = 2.1, J₂ = 1.6, q = 2/5 the verdicts are the same.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 4.3 | chi'^2, χ=3/10 | 0.15493153 | 0.15493153 | agrees |
| 4.6 | χp + χm + χn | 0.88315972 | 0.88315972 | agrees |
| 4.6 | sum of products of two roots | 0.040710565 | 0.040710565 | agrees |
| 4.6 | χp χm χn | −0.00049603175 | −0.00049603175 | agrees |
| 4.9 | φ₁ from χp to χm | 2.2018133 | 1.1009067 | differs |
| 4.10 | φ₂ from χp to χm | −1.2303321 | −0.61516603 | differs |
| 4.11 | E | 5.7411252 | 5.7411252 | agrees |
| 4.12 | J₁ | 3.8305387 | 3.8305387 | agrees |
| 4.13 | J₂ | 1.2627018 | 1.2627018 | agrees |
| 4.15 | Δφ₁ | 2.2018133 | 2.2018133 | agrees |
| A.12 | S³: χp + χm + χn | 0.99913194 | 0.99913194 | agrees |
| A.12 | S³: sum of products of two roots | 0.082465278 | 0.082465278 | agrees |
| A.12 | S³: χp χm χn | −0.014467593 | −0.014467593 | agrees |
| A.15 | φ₁ from χp to χm | 1.0887204 | 1.0887204 | agrees |
| A.16 | φ₂ from χp to χm | 0.68783319 | −1.3795909 | differs |
| A.17 | J₁ | 2.2406032 | 2.2406032 | agrees |
| A.18 | J₂ | 1.3797955 | 1.3797955 | agrees |
| A.4 | AdS³: yp + ym + yn | 2.5093006 | 2.0926339 | differs |
| A.4 | AdS³: sum of products of two roots | −3.3193824 | −3.3193824 | agrees |
| A.4 | AdS³: yp ym yn | −0.041852679 | −0.041852679 | agrees |
| A.6 | t from yp to ym | −0.25447343 | −0.25447343 | agrees |
| A.7 | phi from yp to ym | 1.244663 | 1.244663 | agrees |
| A.8 | E | 3.317575 | 3.317575 | agrees |
| A.9 | S | 3.2186362 | 3.2186362 | agrees |
| A.23 | T⁴: Cθ for given C_r (first Virasoro constraint) | −1.7 | −7.0125234 | differs |
| A.23 | T⁴: Virasoro constraint G₀₁, from the metric (= 0) | −1.2876368e−119 | 0 | agrees |
| A.22 | T⁴: angular momentum, L = pi | 0.62831853 | 0.62831853 | agrees |
| 4.28 | u₀, p=1.3 | 0.3478503 | 0.3478503 | agrees |
| 4.29 | v₀, p=1.3 | 0.66171867 | 0.66171867 | agrees |
| 4.20 | J₂, p=1.3 | 0.7 | 0.7 | agrees |
| 4.21 | Δφ₁, p=1.3 | 1.3 | 1.3 | agrees |
| 4.19 | χp0, p=1.3 | 0.36625059 | 0.36625059 | agrees |
| 4.19 | χp1, p=1.3 | 0.11444256 | 0.11444256 | agrees |
| 4.19 | χp2, p=1.3 | 0.00058176235 | 0.00058176235 | agrees |
| 4.19 | W₁, p=1.3 | −0.20136376 | −0.20136376 | agrees |
| 4.22 | u₁, p=1.3 | −0.17626562 | −0.27562655 | differs |
| 4.23 | v₁, p=1.3 | 0.068191078 | 0.068191078 | agrees |
| 4.24 | u₂, p=1.3 | 0.10950877 | 0.10950877 | agrees |
| 4.25 | v₂, p=1.3 | −0.053928789 | −0.053928789 | agrees |
| 4.1 | E − J₁, infinite size, p=1.3 | 1.264912 | 1.264912 | agrees |
| 4.26 | E − J₁, coefficient of ε, p=1.3 | −0.10180464 | −0.10180464 | agrees |
| 4.27 | ε by J₁, u₀, v₀, p=1.3 | 1 | 1 | agrees |
| 4.30 | E − J₁ by J₂, Δφ₁: coefficient of ε, p=1.3 | −0.10180464 | −0.10180464 | agrees |
| 4.31 | ε by J₁, J₂, Δφ₁, p=1.3 | 1 | 1 | agrees |
| 4.32 | one spin: E − J₁, leading term, p=1.3 | 1.2140849 | 1.2140849 | agrees |
| 4.32 | one spin: coefficient of ε, p=1.3 | −0.10606664 | −0.10606664 | agrees |
| 4.32 | one spin: ε by J₁, p=1.3 | 1 | 1 | agrees |

## 5. Corrections

**Formulas that differ from the reference, and what replaces them.**

| eq. | printed | correct |
|---|---|---|
| (4.9), (4.10) | the factor 2/√(…) in front | 1/√(…), as in (A.15) and (A.16) |
| (4.22), u₁ | 1 − u₀² in the denominator | 1 − v₀², as in (4.24) |
| (A.4), sum of the roots | + 2q(C_φ Λ_t + C_t Λ_φ) + q²α(Λ_t)² | − 2qα(C_φ Λ_t + C_t Λ_φ) − q²α²(Λ_t)², and α² with (Λ_φ)², (Λ_t)² |
| (A.16), second term | C_φ₁/χp | C_φ₂/χp |
| (A.23), first equation | C_r + C_θ = 0 | C_r + C_θ = −Σ (C_i² + α²Λ_i²)/(α² − β²) |

In (4.9) and (4.10) the factor 2 is right for a full period, as in (4.15).

**The Virasoro constraint.** The sum runs over the four coordinates of T⁴. The paper’s effective potential has a part for AdS₃ and a part for S³ only. The part of T⁴ is constant, so that it does not change the equations of motion, but it enters the constraint. The printed form holds only for strings at rest on T⁴, with C_i = Λ_i = 0. The giant magnons of Section 4 are of this kind, so the results for them are not affected. The second equation of (A.23) is right.

## 6. What Lean 4 certifies

**The theorems of string_reductions.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| cubic_1404 | The first integral (4.3) with (4.4) is the cubic with the coefficients (4.6), for all v, u, W, K, q |
| infinite_size | (4.28) and (4.29) satisfy the condition (4.21) on Δφ₁ |
| virasoro_torus | The corrected first equation of (A.23) |
| cubic_ads | The cubic for AdS₃ with the corrected signs in (A.4) |

**What is assumed.** The elliptic forms and the expansions are checked numerically and not in Lean. That the first integrals follow from the action is checked in the program, not in Lean.

## 7. Limitations

- Agreement with the integrals shows that a formula follows from the metric and the ansatz. It does not test the dual gauge theory.
- The numerical comparison is made at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
- The differences, where there are any, have not been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 8. How to reproduce the results

### What you need

A Linux machine, x86_64 or aarch64, with git and Docker. The numbers need about 3 GB of disk and 4 GB of memory. The Lean certificates need about 12 GB more disk and 8 GB of memory. No Mathematica, Maple or Python is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
git clone https://github.com/quanterall/erlang-lean4.git
cd pqcf
ls comparison/bozhilov/nr_strings.erl examples/lean/certificates/string_reductions.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1404.7644 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_1404.7644_AdS3_S3_T4/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary 1404.7644: 67 comparisons; printed form agrees in 60,
         differs in 7; of 7 corrected forms 7 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript 1404.7644
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| magnon | v = 3/10, u = 2/5, W = 19/20, K = 1/50, q = 1/5: run/2 in nr_strings.erl |
| expansions | (p, J₂, q) = (1.3, 0.7, 1/5) and (2.1, 1.6, 2/5): run/2; ε = 2⁻⁵⁰ to 2⁻⁹⁰: small/4 |
| general solution on S³ | constants in sphere/1 |
| general solution on AdS₃ | constants in ads/2 |
| motion on T⁴ | constants in torus/1 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(4.22) u_1, p=1.3 -0.1762656214 -0.2756265499 DIFFERS
       corrected -0.2756265499 agrees (1.3e-36)
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  string_reductions.lean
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

## 9. Conclusion

The dispersion relation of finite-size dyonic giant magnons on AdS₃ × S³ × T⁴ with NS-NS flux is confirmed. The general solution is right with the corrections above.

## References

[1] C. Ahn, P. Bozhilov. String solutions in AdS₃ × S³ × T⁴ with NS-NS B-field (2014). <https://arxiv.org/abs/1404.7644>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] D. M. Hofman, J. Maldacena. Giant Magnons. J. Phys. A39, 13095 (2006). <https://arxiv.org/abs/hep-th/0604135>

[6] H.-Y. Chen, N. Dorey, K. Okamura. Dyonic Giant Magnons. JHEP 0609, 024 (2006). <https://arxiv.org/abs/hep-th/0605155>

[7] A. Babichenko, B. Stefanski, K. Zarembo. Integrability and the AdS(3)/CFT(2) correspondence. JHEP 1003, 058 (2010). <https://arxiv.org/abs/0912.1723>

[8] A. Cagnazzo, K. Zarembo. B-field in AdS(3)/CFT(2) Correspondence and Integrability. JHEP 1211, 133 (2012). <https://arxiv.org/abs/1209.4049>

[9] C. Ahn, D. Bombardelli. Exact S-matrices for AdS₃/CFT₂ (2012). <https://arxiv.org/abs/1211.4512>

[10] T. Lloyd, B. Stefański. AdS₃/CFT₂, finite-gap equations and massless modes (2013). <https://arxiv.org/abs/1312.3268>

[11] B. Hoare, A. Stepanchuk, A. A. Tseytlin. Giant magnon solution and dispersion relation in string theory in AdS₃ × S³ × T⁴ with mixed flux (2013). <https://arxiv.org/abs/1311.1794>

[12] G. Arutyunov, S. Frolov, M. Zamaklar. Finite-size Effects from Giant Magnons. Nucl. Phys. B778, 1 (2007). <https://arxiv.org/abs/hep-th/0606126>

[13] Y. Hatsuda, R. Suzuki. Finite-Size Effects for Dyonic Giant Magnons. Nucl. Phys. B800, 349 (2008). <https://arxiv.org/abs/0801.0747>

[14] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[15] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[16] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[17] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[18] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[19] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

