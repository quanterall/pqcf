# Semiclassical structure constants for AdS₄ × CP³ recalculated and checked with Lean 4: the formulas of arXiv:1712.04816

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the structure constants of two heavy giant magnons and one light operator in AdS₄ × CP³ published by Ahn and Bozhilov [1]. Every closed form is compared with its defining worldsheet integral, computed with PQCF to about 40 digits. The main results for the dilaton with momentum, eqs. (3.7), (3.18), (3.24) and (3.25), and for singlet operators on RP³, eq. (5.4), are confirmed. Other formulas are not right as printed: a factor √π in (3.16), a factor 4 in (4.3), a Gamma function in (4.4), (4.6) and (4.7), a power of 4 in (5.3), three coefficients in the appendix, and the leading finite-size corrections in (3.21), (4.5), (5.5), (5.6) and (5.7). We give a corrected form for each, and all of them agree with the integrals. Lean 4 certifies the algebra of the backgrounds, the four reductions of the Appell functions as theorems about integrals, and the corrected finite-size coefficients except (3.21), as algebra from the standard expansions of the elliptic integrals.

**Keywords:** AdS/CFT, ABJM, giant magnons, three-point functions, finite-size corrections, Appell functions, PQCF, Lean 4, reproduction

## 1. Introduction

In the semiclassical limit, a three-point function of two heavy string states and one light state is the light state's vertex operator evaluated on the classical solution of the heavy ones [2] [3] [4]. The paper [1] does this for finite-size giant magnons on the subspaces CP¹ and RP³ of CP³, and for three kinds of light states: the dilaton with momentum j, primary scalars, and singlet scalars on higher string levels. Giant magnons were found in [5], and those of finite size in [6]. Other three-point functions in this background are studied in [7], [8], [9] and [10]. The results are closed forms with hypergeometric functions, and expansions for a large but finite angular momentum J₁.

Such formulas can be checked completely: each one is an integral over the string worldsheet. We compute the integrals, compare, and where a formula differs we look for the correct one.

## 2. What is compared

- **Compared**: all closed forms for the structure constants (3.7), (3.16), (3.18), (3.24), (3.25), (4.4), (4.6), (4.7), (5.3), (5.4); the charges and the worldsheet momentum in (3.9), (3.10) and section 3.2; the expansions (3.14), (3.15), (3.17), (3.18), (3.20) with (3.21), (4.5), (5.5), (5.6), (5.7); the four reductions of Appell functions in the appendix. The algebra of sections 2 and 3 is checked for all parameters with Lean.
- **Not checked**: the physical input. This is the form of the vertex operators (3.1), (4.1), (5.1), the dimensions Δ = 4 + j, Δ = j and (5.2), the normalisation constants c, and the statement that (3.17) equals an earlier result.

We used version 2 of the arXiv paper, of 17 December 2017. We have not compared it with a version published in a journal.

## 3. Method

**The integrals.** On the giant magnon the vertex depends on the worldsheet time only through a power of 1/cosh and on the space coordinate only through χ. The structure constant is a product of two integrals. PQCF computes both by tanh-sinh quadrature [11] (pq_quad) with 400-bit numbers (pq_mp) [12]. This uses only the vertex and the solution (2.14) or (2.21), not the paper's closed forms.

**The closed forms** are computed by other methods: the Appell function by the paper's own double series (3.19), the hypergeometric function by its series, K and E by the arithmetic-geometric mean.

**The expansions.** For a given momentum p and ε = 1e-10, eq. (3.10) is solved for v, and J₁ follows from (3.9). The coefficient of the exponential is the exact value minus the leading term, divided by the exponential. The next order changes it by about 1e-8, relative to its size.

**Lean 4** [13] is a proof assistant: its small kernel checks every step of a proof. The certificates were checked with lean-check, a service around Lean 4.36.0 and the library Mathlib [14] [15].

## 4. Results

31 of the 60 comparisons agree with the paper as printed. The other 29 belong to the equations listed in the next section, and with the corrected forms all of them agree.

**Closed forms against their defining integrals: 19 of the 40 rows of the output, to 8 digits. Agreement means a relative difference below 1e-30.**

| eq. | quantity | printed form | integral | verdict |
|---|---|---|---|---|
| 3.7 | dilaton, CP¹, j=1 | 0.45388319 | 0.45388319 | agrees |
| 3.7 | dilaton, CP¹, j=2 | 0.16850778 | 0.16850778 | agrees |
| 3.16 | dilaton, CP¹, j=0, elliptic form | 2.2296525 | 1.2579467 | differs |
| 3.18 | dilaton, CP¹, j=2, elliptic form | 0.16850778 | 0.16850778 | agrees |
| 3.24 | dilaton 13, RP³, j=1 | 0.31609948 | 0.31609948 | agrees |
| 3.25 | dilaton 24, RP³, j=1 | 0.7154306 | 0.7154306 | agrees |
| 4.4 | primary scalar 13, CP¹, j=1 | 0.29336763 | 0.35949759 | differs |
| 4.4 | primary scalar 13, CP¹, j=2 | 0.23842394 | 0.26903261 | differs |
| 4.4 | primary scalar 13, CP¹, j=4 | 0.083660952 | 0.055773968 | differs |
| 4.6 | primary scalar 13, RP³, j=1 | 0.0023456505 | 0.0028743992 | differs |
| 4.7 | primary scalar 24, RP³, j=1 | 0.74253083 | 0.90990968 | differs |
| 5.3 | singlet, CP¹, q=1 | −0.23719488 | −0.23719488 | agrees |
| 5.3 | singlet, CP¹, q=2 | 0.15869291 | 0.63477165 | differs |
| 5.3 | singlet, CP¹, q=3 | −0.009232711 | −0.14772338 | differs |
| 5.4 | singlet, RP³, q=2 | 0.98495836 | 0.98495836 | agrees |
| App. | F₁(1/2; 1/2, −1; 1; x,y) | 1.6245002 | 1.6245002 | agrees |
| App. | F₁(1/2; −1/2, −1; 1; x,y) | 1.3477817 | 0.9261966 | differs |
| App. | F₁(1/2; 1/2, −2; 1; x,y) | −3.2613381 | 2.0235308 | differs |
| App. | F₁(1/2; −1/2, −2; 1; x,y) | 0.81162137 | 1.1002399 | differs |

The parameters are v = 4/5 and κ² = 9/10, on RP³ also u = 1/5; c = 1, and Δ = 5 in (5.3) and (5.4).

**The coefficient of exp(−J₁/(T sin(p/2)) − 2) at p = 1.3: as printed, and from the integrals at ε = 1e-10. c = 1; (5.5) to (5.7) without √π Γ(Δ/2)/Γ((Δ+1)/2).**

| eq. | quantity | printed | from the integral | verdict on the printed one |
|---|---|---|---|---|
| 3.17 | dilaton j=0 | −58.63009 | −58.63009 | agrees |
| 3.18 | dilaton j=2 | −27.07262 | −27.07262 | agrees |
| 3.21 | dilaton j=1 | 82.60645 | −45.6157 | differs; the corrected one agrees |
| 3.21 | dilaton j=3 | 13.06372 | −14.54715 | differs; the corrected one agrees |
| 4.5 | primary scalar j=2 | 312.6512 | 7.328761 | differs; the corrected one agrees |
| 5.5 | singlet q=1 | −501.0696 | −43.08597 | differs; the corrected one agrees |
| 5.6 | singlet q=2 | −2.696202 | 128.1272 | differs; the corrected one agrees |
| 5.7 | singlet q=3 | 13907.72 | −165.3725 | differs; the corrected one agrees |

At the second momentum, p = 1.0, the verdicts are the same.

## 5. Corrections

Here s = sin(p/2), ℓ = J₁/T, and X = exp(−ℓ/s − 2), so that ε = 16 X.

### Closed forms

**Formulas that differ from their integrals, and what replaces them.**

| eq. | printed | correct |
|---|---|---|
| (2.16) | ((v f′ − ω)² − f′)², twice | (v f′ − ω)² − f′²; a misplaced bracket, found by reading |
| (3.16) | the prefactor 8 √π c / (3 κ √χp) | 8 c / (3 κ √χp). Eq. (3.17), which follows from it, is right |
| (4.3), second line | the factor 1 / (2 (1 − v²)) | 2 / (1 − v²), as in (3.5) |
| (4.4), (4.6), (4.7) | Γ(Δ/2) / Γ((Δ + 2)/4) | Γ(Δ/2) / Γ((Δ + 1)/2). The leading term of (4.5) was computed with the right one |
| (5.3) | the prefactor 1 / (2^(q−1) (1 − v²)^(q−1)) | 2^(q−1) / (1 − v²)^(q−1). The printed form is too small by 4^(q−1) and right only for q = 1 |
| appendix, e₁⁻ | 2 (y + 3x − 6xy) / (3πx) | 2 (y + 3x − 2xy) / (3πx) |
| appendix, k₂⁺ | 2 (3x² − 6x + 2y² + xy²) / (3πx²) | 2 (3x² − 6xy + 2y² + xy²) / (3πx²) |
| appendix, k₂⁻ | 2y (x − 1)(y − 5x + 2xy) / (15πx²) | −4y (x − 1)(y − 5x + 2xy) / (15πx²) |

### Finite-size corrections

In (4.5) and (5.5) the leading terms are right and the coefficients of X are not. In (5.6) and (5.7) the leading terms also lack the factor 4^(q−1) of (5.3), and in (5.7) a bracket is misplaced: the leading term is 38 s − 15 ℓ, while the printed one multiplies 15 ℓ by X. The corrected results:

- **(4.5)**: C(2) = (c/3) { ℓ − s + 4 s² (ℓ + s) X }
- **(5.5)**: C(1) = N { s − ℓ/2 − 4 s² (2ℓ + s) X }
- **(5.6)**: C(2) = N { ℓ/2 − s/3 + (ℓ (32 − 8 s²)/3 + 20 s³/3 − 64 s/3) X }
- **(5.7)**: C(3) = N { 19 s/15 − ℓ/2 + (ℓ (104 s² − 224)/15 − 228 s³/5 + 192 s/5) X }

with N = c √π Γ(Δ/2) / Γ((Δ + 1)/2).

**Eq. (3.21)**, the correction for the dilaton with odd j, is replaced by a shorter expression:

𝒞 = (1/4)(γ + log 4) sec^j(p/2) − (1/4) F s ((1 + 3j) s + (1 + j) ℓ) − (√π/4) D

where F is the function ₂F₁ in (3.20) and D is the first of the two derivatives in (3.21), that with respect to the third parameter. The last term of the first line, the term with π^(3/2) and the derivative with respect to the second parameter drop out. We found this form by fitting the terms of (3.21) to exact values. It agrees with the integrals for j = 1 and 3 to the accuracy of the method, but it is not proved.

We do not know how the differences arose. That (3.17) and the expansion in (3.18) are right shows that the method of the paper works.

## 6. What Lean 4 certifies

**The three certificates, 41 theorems, all valid. They use only the standard axioms of Lean.**

| certificate | content |
|---|---|
| hhl_background.lean, 13 theorems | For all parameters: the solutions satisfy both Virasoro constraints on CP¹ and RP³; the cubics (2.14) and (2.21) with (2.22); the vertices (3.5), (3.22), (3.23); the parametrisation by ε; the prefactor of (5.3) for every q. Proved different from the right ones: the printed (4.3), constant of (3.16), prefactor of (5.3) for every q > 1, and quotient of Gamma functions of (4.4) at Δ = 2. |
| hhl_appell.lean, 15 theorems | F₁(1/2; ±1/2, −j; 1; x, y) = e E(x) + k K(x) for j = 1 and 2, every 0 &lt; x &lt; 1 and every y, with the corrected coefficients. The functions are defined by their integrals. The three printed coefficients are proved wrong at one point each. |
| hhl_expansions.lean, 13 theorems | The coefficients of (3.17) and (3.18) as printed, and the corrected ones of (4.5), (5.5), (5.6), (5.7), for every p and J₁. The printed coefficients are proved different at sin(p/2) = 3/5, J₁ = T. |

**What is assumed.** The third certificate is exact algebra at first order in ε. It starts from the known expansions of K and E near 1 and from (3.14); these are not proved in Lean but confirmed numerically. The step from the worldsheet integrals to the closed forms is checked numerically, not in Lean. Eq. (3.21) is not covered.

## 7. Conventions

Two points are not errors, but matter to anyone who uses the formulas:

- The text says that the integral over σ from −L to L is twice the integral over χ. Eq. (3.6) as displayed, and all results after it, contain this integral once. All structure constants are therefore half of what the definition gives. The factor is the same everywhere and can be put into c.
- On RP³ the charges J₁ and J₂ are half of those with the normalisation of (3.9). The one called J₁ belongs to the angle φ₂ and the one called J₂ to φ₁.

## 8. Limitations

- Agreement with the integrals shows that a formula follows from the paper's vertex and solution. It does not show that these describe the dual gauge theory.
- The numerical comparison is made at one set of parameters for the closed forms and at two momenta for the expansions. For the formulas certified by Lean the result holds in general.
- The differences have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 9. How to reproduce the results

### What you need

A Linux machine, x86_64 or aarch64, with git and Docker. The numbers need about 3 GB of disk and 4 GB of memory. The Lean certificates need about 12 GB more disk and 8 GB of memory. No Mathematica, Maple or Python is needed.

The files are part of PQCF from the change that adds this report: comparison/hhl (program and output) and examples/lean/certificates (the files hhl_*.lean). A checkout that has this report has them.

```sh
git clone https://github.com/quanterall/pqcf.git
git clone https://github.com/quanterall/erlang-lean4.git
cd pqcf
ls comparison/hhl examples/lean/certificates/hhl_*.lean
```

All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/hhl/run.sh > hhl.txt
diff hhl.txt comparison/hhl/results/hhl.txt
```

The first command takes a few minutes, once. The second took 35 seconds here, of which 7 are the calculation. The container has no network and works on a copy of the source. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary: 60 checks; printed form agrees in 31, differs in 29;
         of 30 proposed corrections 30 agree
```

(on one line). The environment variables CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) change the limits and the image; the defaults are in brackets. With Erlang/OTP 27 and rebar3 installed, Docker is not needed:

```sh
rebar3 compile
escript comparison/hhl/hhl.escript hhl.txt
```

The argument is the file for the output, which is also printed. Rust is not needed: without it the build skips the native library, which this calculation does not use.

### Input parameters

**The parameters, and where they are set in comparison/hhl/hhl.escript.**

| quantity | value and place |
|---|---|
| CP¹ magnon | v = 4/5, κ² = 9/10: B1 in run/1 |
| RP³ magnon | v = 4/5, κ² = 9/10, u = 1/5: B3 in run/1 |
| expansions | p = 1.3 and 1.0: Ps; ε = 1e-10: Ep in run/1 |
| momentum j, level q | the lists in run/1; Δ = 5 for the singlets |
| c, T | 1, 1 |
| precision | 150 bits for results (P), 400 bits inside the integrals (W) |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for the coefficients: Tol in run/1 |

Other values can be put in. The Appell series (3.19) needs χp &lt; 1/2, on CP¹ that is v² κ² > 1/2, and eq. (3.21) needs p &lt; π/2. The input must be exact, for example {4, 5} for 4/5.

### Reading the output

Each line has the equation, the quantity, a verdict on the printed form, the printed value, the value from the integral, and a verdict on the corrected form where there is one. For example:

```sh
5.3  singlet, CP1, q=2  DIFFERS  1.586929118856272e-1  6.347716475425088e-1  AGREES (rel. err. 6.6e-46)
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  hhl_background.lean hhl_appell.lean hhl_expansions.lean
```

The image takes 15 to 30 minutes to build the first time. The check took one minute here, mostly to load Mathlib. LEAN_CHECK_SRC is the folder of erlang-lean4; LEAN_CHECK_MEMORY (8g) is the memory limit. Every theorem must be reported as valid, and the last line must be:

```sh
summary: 3 of 3 certificates valid
```

The script writes the verdicts to examples/lean/results/certificates-DATE.txt. If that file exists already, it is overwritten. Our output is in comparison/hhl/results/lean.txt.

A valid verdict means that Lean accepts the proof of the statement in the file. Whether the statement is the formula of the paper has to be judged by reading it; each theorem names its equation.

### Versions

**What our run used.**

| program | version |
|---|---|
| PQCF, pq_mp and pq_quad | as at commit 942deee of github.com/quanterall/pqcf |
| Erlang/OTP | 27 |
| erlang-lean4 | commit 43fd20e; the image was built on 9 December 2026 from an earlier one, with an older PolyCert2.lean, which these certificates do not use |
| Lean, Mathlib | 4.36.0, commit fc4f59e of Mathlib |
| machine | aarch64, 20 cores, of which 6 were used |

The files and the full output are in the folder comparison/hhl [16].

## 10. Conclusion

The central results of the paper, the dilaton structure constants with momentum for finite-size giant magnons on CP¹ and RP³, are confirmed. The formulas for primary scalars and for singlets on CP¹ need the corrections given here, and so do five of the seven finite-size expansions. The appendix is right after three small changes, which are now theorems checked by Lean.

## References

[1] C. Ahn, P. Bozhilov. Some semiclassical structure constants for AdS₄ × CP³ (2017). <https://arxiv.org/abs/1712.04816>

[2] K. Zarembo. Holographic three-point functions of semiclassical states. JHEP 1009, 030 (2010). <https://arxiv.org/abs/1008.1059>

[3] M. S. Costa, R. Monteiro, J. E. Santos, D. Zoakos. On three-point correlation functions in the gauge/gravity duality. JHEP 1011, 141 (2010). <https://arxiv.org/abs/1008.1070>

[4] R. Roiban, A. A. Tseytlin. On semiclassical computation of 3-point functions of closed string vertex operators in AdS₅ × S⁵. Phys. Rev. D 82, 106011 (2010). <https://arxiv.org/abs/1008.4921>

[5] D. M. Hofman, J. Maldacena. Giant Magnons. J. Phys. A39, 13095 (2006). <https://arxiv.org/abs/hep-th/0604135>

[6] G. Arutyunov, S. Frolov, M. Zamaklar. Finite-size Effects from Giant Magnons. Nucl. Phys. B778, 1 (2007). <https://arxiv.org/abs/hep-th/0606126>

[7] D. Arnaudov, R. C. Rashkov. On semiclassical calculation of three-point functions in AdS₄ × CP³. Phys. Rev. D83, 066011 (2011). <https://arxiv.org/abs/1011.4669>

[8] S. Hirano, C. Kristjansen, D. Young. Giant Gravitons on AdS₄ × CP³ and their Holographic Three-point Functions. JHEP 1207, 006 (2012). <https://arxiv.org/abs/1205.1959>

[9] A. Bissi, C. Kristjansen, A. Martirosyan, M. Orselli. On Three-point Functions in the AdS₄/CFT₃ Correspondence. JHEP 1301, 137 (2013). <https://arxiv.org/abs/1211.1359>

[10] B.-H. Lee, B. Gwak, C. Park. Correlation functions of the ABJM model (2012). <https://arxiv.org/abs/1211.5838>

[11] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[12] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[13] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[14] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[15] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[16] Quanterall. PQCF's check of the structure constants of arXiv:1712.04816: program and output. <https://github.com/quanterall/pqcf/blob/main/comparison/hhl/README.md>

