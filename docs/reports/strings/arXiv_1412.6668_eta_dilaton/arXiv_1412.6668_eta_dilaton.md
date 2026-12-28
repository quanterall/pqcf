# A three-point function of two giant magnons and the dilaton in η-deformed AdS₅ × S⁵, recalculated and checked with Lean 4: the formulas of arXiv:1412.6668

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the structure constant of two finite-size giant magnons and the dilaton with zero momentum in η-deformed AdS₅ × S⁵, published by Ahn and Bozhilov [1]. The reference values are worldsheet integrals computed in PQCF at more than 390 bits. The exact structure constant, its relation to the derivative of the dimension by the coupling, and all expansions for large angular momentum agree with the paper. The only difference is the overall sign of the momentum in (2.17), which has no effect on the other results. Lean 4 proves the algebra of the dilaton’s density and the sign of the angle’s density.

**Keywords:** AdS/CFT, giant magnons, three-point functions, finite-size corrections, PQCF, Rust, Lean 4, reproduction, η-deformation, elliptic integrals

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], a three-point function of two heavy string states and one light state is computed at strong coupling from the light state’s vertex operator on the classical solution of the heavy ones [5] [6] [7]. The heavy states here are giant magnons [8], with one or two angular momenta [9], of finite size [10]. The string on AdS₅ × S⁵ has a deformation that keeps it integrable [11], of the type of the Yang-Baxter sigma models [12]. Its metric is written with the parameter h = 2η/(1 − η²) in [13], and its spectrum is studied in [14]. Truncations of the model and its supergravity background are the subject of [15] and [16]. The giant magnon on this background was found in [17]. The paper [1] computes its structure constant with the dilaton, as [18] does without deformation. It compares the result with the derivative of the dimension Δ = E − J₁ by the coupling g, to which it must be proportional [6].

## 2. What is compared

The parameter that the paper writes as η with a tilde is called h in this report: h = 2η/(1 − η²).

- **Compared**: the Lagrangian (2.9); the exact structure constant (2.14) and ε in (2.15); the angular momentum, the momentum and the energy, (2.16) to (2.18); the relation (2.19) to dΔ/dg; the limit without deformation; the expansions of Section 3 by χp and W, by v, by p and ε, and by p and J₁; the dispersion relation (3.10).
- **Not checked**: the deformed metric and the dilaton’s vertex, which are the physical input. The Mathematica program in the paper’s appendix was not run. The relation it tests was tested here by another method.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s closed forms. The vertex on the solution depends on the worldsheet time only through a power of 1/cosh and on the space coordinate only through χ = cos²θ. The structure constant is then a product of integrals. They are computed by tanh-sinh quadrature [19] at more than 390 bits, to a relative accuracy of about 1e-45. The charges and angles are integrals of the densities on the same solution.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [20]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The expansions.** At ε = 2⁻⁶⁰, about 1e-18, the conditions on the charges and the momentum are solved for the parameters of the solution. The coefficient of ε is the exact value minus the leading term, divided by ε. The next order changes it by about 1e-14, relative to its size, or less.

**Lean 4** [21] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [22] and were checked with lean-check [23].

## 4. Results

23 of the 24 comparisons with the paper agree as printed. The last one agrees after a change of sign.

**Exact forms at v = 3/10, W = 81/100, h = 3/4; expansions at p = 1.3, h = 0.75 and p = 2.2, h = 0.4.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 2.9 | Lagrangian on the solution, χ=2/5 | 0.17423077 | 0.17423077 | agrees |
| 2.14 | 𝒞₃ of the dilaton | 3.8313646 | 3.8313646 | agrees |
| 2.15 | eps | 0.1465652 | 0.1465652 | agrees |
| 2.21 | 𝒞₃ without deformation | 4.1166895 | 4.1166895 | agrees |
| 2.16 | J₁ | 1.7522067 | 1.7522067 | agrees |
| 2.17 | p | −2.3224752 | 2.3224752 | differs |
| 2.18 | E | 3.383658 | 3.383658 | agrees |
| 2.19 | 𝒞₃ = 8/(3 √(1+h²)) dΔ/dg, any ε | 3.8313646 | 3.8313646 | agrees |
| 3.2 | 𝒞₃ by χp, W, p=1.3, leading term | 3.1260038 | 3.1260038 | agrees |
| 3.2 | 𝒞₃ by χp, W, p=1.3, coefficient of ε | −18.179309 | −18.179309 | agrees |
| 3.4 | 𝒞₃ by v, p=1.3, leading term | 3.1260038 | 3.1260038 | agrees |
| 3.4 | 𝒞₃ by v, p=1.3, coefficient of ε | −18.179309 | −18.179309 | agrees |
| 3.7 | 𝒞₃ by p, ε, p=1.3, leading term | 3.1260038 | 3.1260038 | agrees |
| 3.7 | 𝒞₃ by p, ε, p=1.3, coefficient of ε | −18.179309 | −18.179309 | agrees |
| 3.9 | 𝒞₃ by p, J₁: coefficient of ε, p=1.3 | −18.179309 | −18.179309 | agrees |
| 3.10 | E − J₁ by p, J₁: coefficient of ε, p=1.3 | −0.19710199 | −0.19710199 | agrees |
| 3.2 | 𝒞₃ by χp, W, p=2.2, leading term | 4.657791 | 4.657791 | agrees |
| 3.2 | 𝒞₃ by χp, W, p=2.2, coefficient of ε | −44.632384 | −44.632384 | agrees |
| 3.4 | 𝒞₃ by v, p=2.2, leading term | 4.657791 | 4.657791 | agrees |
| 3.4 | 𝒞₃ by v, p=2.2, coefficient of ε | −44.632384 | −44.632384 | agrees |
| 3.7 | 𝒞₃ by p, ε, p=2.2, leading term | 4.657791 | 4.657791 | agrees |
| 3.7 | 𝒞₃ by p, ε, p=2.2, coefficient of ε | −44.632384 | −44.632384 | agrees |
| 3.9 | 𝒞₃ by p, J₁: coefficient of ε, p=2.2 | −44.632384 | −44.632384 | agrees |
| 3.10 | E − J₁ by p, J₁: coefficient of ε, p=2.2 | −0.41650085 | −0.41650085 | agrees |

**The relation (2.19).** The derivative at fixed J₁ and p is obtained from the exact charges at an arbitrary size, without expansion. Since E and J₁ are proportional to T = g√(1 + h²), it needs only the derivatives of the charges by v and W. The two sides agree to 45 digits.

## 5. Correction

**The formula that differs from the integral, and what replaces it.**

| eq. | printed | correct |
|---|---|---|
| (2.17) | K(1 − ε) − Π(n, 1 − ε), with n = (χp − χm)/(χp(1 − χm)) | Π(n, 1 − ε) − K(1 − ε) |

For n > 0 the printed difference is negative, so p comes out negative. The density of the angle is v(χ − χm)/((1 − χ)(1 − v²)), which is not negative for v > 0. The paper says that (2.17) is equivalent to the angle (3.25) of [17], and that angle is positive for the same parameters. The expansions in Section 3 take p positive, and (2.19) only keeps p fixed, so nothing else changes. With the opposite convention for the sign of p the printed form would be right.

## 6. What Lean 4 certifies

**The theorems of magnon_eta.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| one_spin_roots | The roots of the first integral are 1 + 1/h², 1 − v²W, 1 − W and 0 |
| dilaton_density | The density in the structure constant is 2(χ − χm)/(1 − v²) |
| angle_density_nonneg | The density of the angle is not negative for 0 ≤ v &lt; 1 and χm ≤ χ &lt; 1 |
| leading_solution | χp and W₁ at leading order, by h and p |

**What is assumed.** The elliptic forms, the expansions and the relation (2.19) are checked numerically and not in Lean.

## 7. Limitations

- Agreement with the integrals shows that a formula follows from the vertex and the solution. It does not show that these describe the dual gauge theory.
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
ls comparison/bozhilov examples/lean/certificates/magnon_*.lean
```

The last command must list the program and four certificates. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1412.6668 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_1412.6668_eta_dilaton/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary 1412.6668: 25 comparisons; printed form agrees in 24,
         differs in 1; of 1 corrected forms 1 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript 1412.6668
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| one-spin solution | v = 3/10, W = 81/100, u = K = 0: one/0 in eta_magnons.erl |
| deformation | h = 3/4, that is η = 1/3: h/0; the expansions use the values given with p |
| expansions | p = 1.3 with h = 0.75, and p = 2.2 with h = 0.4: points/0; ε = 2⁻⁶⁰: eps/0 |
| units | α = ω₁ = 1, g = 1, c = 1 for all vertices |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(2.17) p -2.322475156 2.322475156 DIFFERS
       corrected 2.322475156 agrees (1.9e-47)
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  magnon_eta.lean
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

The program is in the folder comparison/bozhilov [24]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

One of the 25 lines, marked “own”, compares two calculations of this program with each other and is not in the table above. In the output h is called eta.

## 9. Conclusion

The structure constant and its expansion are confirmed, and so is its relation to the derivative of the dimension, at finite size.

## References

[1] C. Ahn, P. Bozhilov. A HHL 3-point correlation function in the η-deformed AdS₅ × S⁵ (2014). <https://arxiv.org/abs/1412.6668>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] K. Zarembo. Holographic three-point functions of semiclassical states. JHEP 1009, 030 (2010). <https://arxiv.org/abs/1008.1059>

[6] M. S. Costa, R. Monteiro, J. E. Santos, D. Zoakos. On three-point correlation functions in the gauge/gravity duality. JHEP 1011, 141 (2010). <https://arxiv.org/abs/1008.1070>

[7] R. Roiban, A. A. Tseytlin. On semiclassical computation of 3-point functions of closed string vertex operators in AdS₅ × S⁵. Phys. Rev. D 82, 106011 (2010). <https://arxiv.org/abs/1008.4921>

[8] D. M. Hofman, J. Maldacena. Giant Magnons. J. Phys. A39, 13095 (2006). <https://arxiv.org/abs/hep-th/0604135>

[9] H.-Y. Chen, N. Dorey, K. Okamura. Dyonic Giant Magnons. JHEP 0609, 024 (2006). <https://arxiv.org/abs/hep-th/0605155>

[10] G. Arutyunov, S. Frolov, M. Zamaklar. Finite-size Effects from Giant Magnons. Nucl. Phys. B778, 1 (2007). <https://arxiv.org/abs/hep-th/0606126>

[11] F. Delduc, M. Magro, B. Vicedo. An integrable deformation of the AdS₅ × S⁵ superstring action. Phys. Rev. Lett. 112, 051601 (2014). <https://arxiv.org/abs/1309.5850>

[12] C. Klimcik. Yang-Baxter σ-models and dS/AdS T-duality. JHEP 0212, 051 (2002). <https://arxiv.org/abs/hep-th/0210095>

[13] G. Arutyunov, R. Borsato, S. Frolov. S-matrix for strings on η-deformed AdS₅ × S⁵. JHEP 1404, 002 (2014). <https://arxiv.org/abs/1312.3542>

[14] G. Arutyunov, M. de Leeuw, S. J. van Tongeren. On the exact spectrum and mirror duality of the (AdS₅ × S⁵)_η superstring. Theor. Math. Phys. 182, 23 (2015). <https://arxiv.org/abs/1403.6104>

[15] B. Hoare, R. Roiban, A. A. Tseytlin. On deformations of AdSₙ × Sⁿ supercosets (2014). <https://arxiv.org/abs/1403.5517>

[16] O. Lunin, R. Roiban, A. A. Tseytlin. Supergravity backgrounds for deformations of AdSₙ × Sⁿ supercoset string models (2014). <https://arxiv.org/abs/1411.1066>

[17] C. Ahn, P. Bozhilov. Finite-size giant magnons on η-deformed AdS₅ × S⁵ (2014). <https://arxiv.org/abs/1406.0628>

[18] C. Ahn, P. Bozhilov. Three-point Correlation functions of Giant magnons with finite size. Phys. Lett. B702, 286 (2011). <https://arxiv.org/abs/1105.3084>

[19] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[20] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[21] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[22] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[23] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[24] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

