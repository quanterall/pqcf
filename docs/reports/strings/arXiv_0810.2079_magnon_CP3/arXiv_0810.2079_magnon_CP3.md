# Finite-size effect of dyonic giant magnons in N = 6 super Chern-Simons theory, recalculated and checked with Lean 4: the formulas of arXiv:0810.2079

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the finite-size correction to the dispersion relation of dyonic giant magnons on AdS₄ × CP³, published by Ahn and Bozhilov [1]. The reference values are integrals computed in PQCF at more than 390 bits. The dispersion relation from classical strings, (2.18), agrees with the paper, and so do both angular momenta and the momentum. The energy in (2.15) is printed twice too large. The paper’s second derivation, from the S-matrix, is given in several forms on page 11. We find that they do not agree with each other as printed, and give the numerical factors, and the shift of the length by the charge Q, with which they do. Lean 4 proves these relations for all parameters.

**Keywords:** AdS/CFT, giant magnons, dispersion relation, finite-size corrections, PQCF, Rust, Lean 4, reproduction, Chern-Simons-matter theory, Lüscher corrections

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], giant magnons [5] are the strings dual to the elementary excitations of the spin chain. Bound states of them carry a second angular momentum [6] [7]. At finite size the dispersion relation has exponentially small corrections [8]. The superconformal Chern-Simons theory in three dimensions with N = 6 supersymmetry [9] is dual to strings on AdS₄ × CP³. The paper [1] computes the finite-size correction for a giant magnon with two angular momenta on CP³ in two ways: from the classical string, and from the S-matrix by Lüscher’s formula, as was done for AdS₅ × S⁵ in [10], [11] and [12]. The strings are described by the Neumann-Rosochatius system, an integrable reduction of the string equations [13] [14].

## 2. What is compared

- **Compared**: the turning points z₊ and z₋ on page 4; the energy, the angular momenta and the momentum, (2.15) and (2.17); the dispersion relation (2.18) and its form for one spin on page 7; the three forms of the contribution of one pole, on page 11, with each other and with the product of the factors given before them.
- **Not checked**: the S-matrix, its residue and the pole positions. We only test that the successive expressions are equal.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s closed forms. The energy, the angular momenta and the angles are integrals over χ, the square of the cosine of the non-isometric angle, of the densities that follow from the metric and the first integrals. They are computed by tanh-sinh quadrature [15] at more than 390 bits, to a relative accuracy of about 1e-45.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [16]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The expansions.** At ε = 2⁻⁶⁰, about 1e-18, the conditions on the charges and the momentum are solved for the parameters of the solution. The coefficient of ε is the exact value minus the leading term, divided by ε. The next order changes it by about 1e-14, relative to its size, or less.

**Lean 4** [17] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [18] and were checked with lean-check [19].

## 4. Results

The 11 comparisons of the string calculation agree, except for the energy in (2.15). Of the five comparisons between forms of the Lüscher term, four differ as printed. All corrected forms agree.

**Exact forms at v = 3/10, ω₂/ω₁ = 2/5, κ²/(4ω₁²) = 19/20; expansions for λ = 1/2; the Lüscher term at Q = 3, L = 7, g = 6/5, p = 1.3, with the first form as reference.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| p.4 | z₊² | 0.89705685 | 0.89705685 | agrees |
| p.4 | z₋² | 0.060681242 | 0.060681242 | agrees |
| 2.15 | E | 11.294248 | 5.6471241 | differs |
| 2.15 | J₁ | 3.5965236 | 3.5965236 | agrees |
| 2.15 | J₂ | 0.89038169 | 0.89038169 | agrees |
| 2.17 | p | 2.4402951 | 2.4402951 | agrees |
| 2.18 | E − J₁, leading term, p=1.3 | 1.398214 | 1.398214 | agrees |
| 2.18 | E − J₁, coefficient of ε, p=1.3 | −0.095936311 | −0.095936311 | agrees |
| 2.18 | E − J₁, leading term, p=2.1 | 2.3600195 | 2.3600195 | agrees |
| 2.18 | E − J₁, coefficient of ε, p=2.1 | −0.23988804 | −0.23988804 | agrees |
| p.7 | E − J₁, one spin, coefficient of ε, p=1.3 | −0.11082494 | −0.11082494 | agrees |
| p.11 | Lüscher term: exponent of the second form | −3.080471 | −2.0684842 | differs |
| p.11 | Lüscher term: exponent of the third form | −2.8274743 | −2.0684842 | differs |
| p.11 | Lüscher term: factor of the second form | 5.9207351 | 1.4801838 | differs |
| p.11 | Lüscher term: factor of the third form | 1.4801838 | 1.4801838 | agrees |
| p.11 | Lüscher term: product of the three factors | 5.9207351 | 1.4801838 | differs |

## 5. Corrections

Here s = sin(p/2), S = sinh(θ/2) = Q/(4gs) and C = cosh(θ/2).

**Formulas that differ from the reference, and what replaces them.**

| eq. | printed | correct |
|---|---|---|
| (2.15), energy | 2κ(1 − β²/α²)/(…) K | κ(1 − β²/α²)/(…) K |
| p. 11, second form, exponent | (L − Q)/(2gsC) + 1 | (L − Q)/(4gsC) + 1 |
| p. 11, second form, factor | 32 g s³/C | 8 g s³/C |
| p. 11, third form, exponent | L + √(Q² + 16g²s²) | L − Q + √(Q² + 16g²s²) |

**The energy.** With κ = 2ω₁ and infinite size, E − J₁ must be finite. With the printed factor 2 it is not. The dispersion relation (2.18) corresponds to the correct factor.

**The exponent.** The first form contains 1/sin((p − iθ)/2). Its real part is sC/(s² + S²). With it the exponent of the first form is

−(2s²C²/(s² + S²)) × ((L − Q)/(4gsC) + 1),

and the third form has the same value if L is replaced by L − Q. The paper identifies L with the angular momentum J₁ to obtain agreement with the string result (2.18). With the exponents corrected, the identification must be J₁ = L − Q.

**The factor.** The first and the third form have equal factors, 32g²s⁴/√(Q² + 16g²s²) = 8gs³/C, and two poles then give the 64g²s⁴/√(Q² + 16g²s²) of the final result, which agrees with (2.18) for g² = λ/2. The factors printed before them multiply to a different number: −4i in (3.12), the ratio of derivatives and −8ig in the residue give 32gs³/C. For the final result the residue would have to contain −2ig. We have not calculated the residue, so we cannot say where the factor 4 is lost.

## 6. What Lean 4 certifies

**The theorems of magnon_dispersion.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| pole_real_part | The real part of 1/sin(x − iy) is sin x cosh y/(sin²x + sinh²y) |
| luescher_exponents | The corrected second and third exponents equal the first, for all g ≠ 0, L, p and θ |
| luescher_prefactor | 32g²s⁴/(4gsC) = 8gs³/C |

**What is assumed.** The charges and the expansion that leads to (2.18) are checked numerically and not in Lean.

## 7. Limitations

- Agreement with the integrals shows that a formula follows from the metric and the ansatz. It does not test the dual gauge theory.
- The numerical comparison is made at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
- The S-matrix calculation was only tested for consistency between its printed steps.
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

The last command must list the program and five certificates. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 0810.2079 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_0810.2079_magnon_CP3/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary 0810.2079: 16 comparisons; printed form agrees in 11,
         differs in 5; of 5 corrected forms 5 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript 0810.2079
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| exact solution | v = 3/10, u = 2/5, W = 19/20, K = 0: x0/0 in magnons_fs.erl |
| expansions | p = 1.3, J = 0.7 and p = 2.1, J = 1.6, with J the finite angular momentum in the units of [@1005.2508]: points/0; ε = 2⁻⁶⁰: eps/0 |
| Lüscher term | Q = 3, L = 7, g = 6/5, p = 1.3: luescher/0 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(2.15) E 11.29424814 5.647124071 DIFFERS
       corrected 5.647124071 agrees (3.4e-47)
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  magnon_dispersion.lean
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

The finite-size correction from the classical string is confirmed. The final Lüscher result has the same form. The steps before it need the corrections above, and the length L in it stands for J₁ + Q.

## References

[1] C. Ahn, P. Bozhilov. Finite-size Effect of the Dyonic Giant Magnons in N=6 super Chern-Simons Theory. Phys. Rev. D79, 046008 (2009). <https://arxiv.org/abs/0810.2079>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] D. M. Hofman, J. Maldacena. Giant Magnons. J. Phys. A39, 13095 (2006). <https://arxiv.org/abs/hep-th/0604135>

[6] H.-Y. Chen, N. Dorey, K. Okamura. Dyonic Giant Magnons. JHEP 0609, 024 (2006). <https://arxiv.org/abs/hep-th/0605155>

[7] N. Dorey. Magnon Bound States and the AdS/CFT Correspondence. J. Phys. A39, 13119 (2006). <https://arxiv.org/abs/hep-th/0604175>

[8] G. Arutyunov, S. Frolov, M. Zamaklar. Finite-size Effects from Giant Magnons. Nucl. Phys. B778, 1 (2007). <https://arxiv.org/abs/hep-th/0606126>

[9] O. Aharony, O. Bergman, D. L. Jafferis, J. Maldacena. N=6 superconformal Chern-Simons-matter theories, M2-branes and their gravity duals. JHEP 0810, 091 (2008). <https://arxiv.org/abs/0806.1218>

[10] R. A. Janik, T. Lukowski. Wrapping interactions at strong coupling – the giant magnon. Phys. Rev. D76, 126008 (2007). <https://arxiv.org/abs/0708.2208>

[11] Y. Hatsuda, R. Suzuki. Finite-Size Effects for Dyonic Giant Magnons. Nucl. Phys. B800, 349 (2008). <https://arxiv.org/abs/0801.0747>

[12] Y. Hatsuda, R. Suzuki. Finite-Size Effects for Multi-Magnon States. JHEP 0809, 025 (2008). <https://arxiv.org/abs/0807.0643>

[13] G. Arutyunov, S. Frolov, J. Russo, A. A. Tseytlin. Spinning strings in AdS₅ × S⁵ and integrable systems. Nucl. Phys. B671, 3 (2003). <https://arxiv.org/abs/hep-th/0307191>

[14] G. Arutyunov, J. Russo, A. A. Tseytlin. Spinning strings in AdS₅ × S⁵: new integrable system relations. Phys. Rev. D69, 086009 (2004). <https://arxiv.org/abs/hep-th/0311004>

[15] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[16] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[17] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[18] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[19] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[20] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

