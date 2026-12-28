# Finite-size giant magnons on γ-deformed AdS₄ × CP³, recalculated and checked with Lean 4: the formulas of arXiv:1106.3686

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the finite-size giant magnons with two angular momenta on γ-deformed AdS₄ × CP³, published by Ahn and Bozhilov [1]. The reference values are computed in PQCF at more than 390 bits from the metric, the Virasoro constraints and the momentum densities. The solution, the charges, the angles, the relation between the angle Φ and the winding, and the dispersion relation with its leading finite-size correction all agree with the paper. One intermediate coefficient, χp₁ in (3.4), needs an additional factor 1/(1 − u₀²). Lean 4 proves that the solution satisfies the second Virasoro constraint in the deformed background, for all parameters, and that the factor is missing.

**Keywords:** AdS/CFT, giant magnons, dispersion relation, finite-size corrections, PQCF, Rust, Lean 4, reproduction, Chern-Simons-matter theory, deformed CP³

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], giant magnons [5] are the strings dual to the elementary excitations of the spin chain. Bound states of them carry a second angular momentum [6] [7]. At finite size the dispersion relation has exponentially small corrections [8]. The superconformal Chern-Simons theory in three dimensions with N = 6 supersymmetry [9] is dual to strings on AdS₄ × CP³. Its deformation with one parameter γ, and the dual background, were found in [10]. The paper [1] studies strings on the subspace RP³ of the deformed CP³ and finds the finite-size giant magnons there. For AdS₅ × S⁵ the corresponding results are in [11] and [12].

## 2. What is compared

The deformation parameter, γ with a tilde in the paper, is written γ here.

- **Compared**: the first integrals (2.6) and (2.7), against both Virasoro constraints (2.2) and the conservation of the two currents, computed from the metric and the B-field; the relations (2.11) between the roots; the charges (2.13) to (2.15) and the angles (2.16) and (2.17); the expansion coefficients (3.4); the leading parameters (3.5) to (3.7); ε in (3.9); the dispersion relation in the forms (3.8), (3.10), (3.15) and, for one spin, (3.16); K₁ in (3.13) and Φ in (3.14).
- **Not checked**: the ten-dimensional background, from which the metric and the B-field on RP³ are taken, and the comparison with field theory.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s closed forms. The energy, the angular momenta and the angles are integrals over χ, the square of the cosine of the non-isometric angle, of the densities that follow from the metric and the first integrals. They are computed by tanh-sinh quadrature [13] at more than 390 bits, to a relative accuracy of about 1e-45.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [14]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The expansions.** At ε = 2⁻⁶⁰, about 1e-18, the conditions on the charges and the momentum are solved for the parameters of the solution. The coefficient of ε is the exact value minus the leading term, divided by ε. The next order changes it by about 1e-14, relative to its size, or less.

**Lean 4** [15] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [16] and were checked with lean-check [17].

## 4. Results

45 of the 47 comparisons agree with the paper as printed. The other two are one formula, at two sets of parameters.

**Exact forms at v = 3/10, u = 2/5, W = 19/20, K = 1/50, γ = 1/5; expansions at Ψ = p = 1.3, 𝒥₁ = 0.35, Φ = 0.6. At p = 2.1, 𝒥₁ = 0.8, Φ = 1.1 the verdicts are the same.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 2.7 | Virasoro constraint G₀₀ + G₁₁, χ=3/10, from the metric | 2.9800227e−47 | 0 | agrees |
| 2.8 | Virasoro constraint G₀₁, χ=3/10, from the metric (= 0) | 1.7662563e−48 | 0 | agrees |
| 2.6 | current of φ1 at χ=3/10 and 3/5 | −0.005 | −0.005 | agrees |
| 2.6 | current of φ2 at χ=3/10 and 3/5 | −0.06925 | −0.06925 | agrees |
| 2.11 | χp + χm + χn | 0.9577381 | 0.9577381 | agrees |
| 2.11 | sum of the products of two roots | 0.048605952 | 0.048605952 | agrees |
| 2.11 | χp χm χn | −0.00047619048 | −0.00047619048 | agrees |
| 2.13 | E | 2.7315398 | 2.7315398 | agrees |
| 2.14 | J₁ | 0.42385882 | 0.42385882 | agrees |
| 2.15 | J₂ | 1.7179083 | 1.7179083 | agrees |
| 2.16 | p1 | 1.4099059 | 1.4099059 | agrees |
| 2.17 | p2 | 4.4765337 | 4.4765337 | agrees |
| 3.7 | v₀, p=1.3 | 0.68913499 | 0.68913499 | agrees |
| 3.7 | u₀, p=1.3 | 0.50063868 | 0.50063868 | agrees |
| 3.7 | p2 = 2(Ψ - 2γ J₁), p=1.3 | 2.32 | 2.32 | agrees |
| 3.4 | χp0, p=1.3 | 0.36625059 | 0.36625059 | agrees |
| 3.4 | χp1, with the whole coefficients of v and u, p=1.3 | 2.5449195 | 3.3961199 | differs |
| 3.4 | χp2, against χp1 by v₁, u₁, p=1.3 | −0.97643235 | −0.97643235 | agrees |
| 3.4 | χm1, p=1.3 | 0.33426512 | 0.33426512 | agrees |
| 3.4 | χn1, p=1.3 | −0.031985467 | −0.031985467 | agrees |
| 3.4 | W₁, p=1.3 | −0.229178 | −0.229178 | agrees |
| 3.13 | K₁ by v₀, u₀ and by J₁, Ψ, p=1.3 | 0.054169716 | 0.054169716 | agrees |
| 3.5 | J₁, p=1.3 | 0.35 | 0.35 | agrees |
| 3.9 | ε/ε(J₂, v₀, u₀), p=1.3 | 1 | 1 | agrees |
| 3.8 | E − J₂, leading term, p=1.3 | 0.69910699 | 0.69910699 | agrees |
| 3.8 | E − J₂, coefficient of ε, p=1.3 | −0.039589827 | −0.039589827 | agrees |
| 3.10 | E − J₂ by K₁, coefficient of ε, p=1.3 | −0.039589827 | −0.039589827 | agrees |
| 3.15 | E − J₂ by Φ, coefficient of ε, p=1.3 | −0.039589827 | −0.039589827 | agrees |
| 3.14 | Φ by p1, J₁, J₂, p=1.3 | 0.6 | 0.6 | agrees |
| 3.16 | one spin: E − J₂, coefficient of ε, p=1.3 | −0.045733884 | −0.045733884 | agrees |

The square roots in (3.4) and (3.10) are taken as positive, which holds for cos Φ > 0. For cos Φ &lt; 0 the other sign is needed; the form (3.15), with cos Φ itself, holds in both cases.

## 5. Correction

**The formula that differs from the reference, and what replaces it.**

| eq. | printed | correct |
|---|---|---|
| (3.4), χp₁ | the prefactor v₀/((1 − v₀²)(1 − u₀²)(1 − v₀² − u₀²)) | v₀/((1 − v₀²)(1 − u₀²)²(1 − v₀² − u₀²)) |

The coefficient χp₂ in the same equation has the right factor, (1 − u₀²)² in the denominator. Both come from the expansion of χp = 1 − v²/(1 − u²), so that they must depend in the same way on v₁, u₁ and v₂, u₂. The later results, including the dispersion relation, are right and need no change.

## 6. What Lean 4 certifies

**The theorems of magnon_dispersion.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| virasoro01 | With (2.6) and (2.7), G₀₁ = 0 in the deformed background, for all v, W, γ, C₁, C₂, ω₁, ω₂ that satisfy (2.8) and all χ |
| chi_p_derivative | The derivative of 1 − v²/(1 − u²) is the printed χp₂ |
| chi_p1_factor | The terms with v₁ and u₁ in the printed χp₁ are (1 − u₀²) times this derivative |

**What is assumed.** The other Virasoro constraint, the elliptic forms and the expansions are checked numerically and not in Lean.

## 7. Limitations

- Agreement with the integrals shows that a formula follows from the metric and the ansatz. It does not test the dual gauge theory.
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

The last command must list the program and five certificates. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1106.3686 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_1106.3686_magnon_CP3_gamma/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary 1106.3686: 47 comparisons; printed form agrees in 45,
         differs in 2; of 2 corrected forms 2 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript 1106.3686
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| exact solution | v = 3/10, u = 2/5, W = 19/20, K = 1/50: x0/0 in magnons_fs.erl |
| deformation | γ = 1/5: g0/0 |
| expansions | p = 1.3, J = 0.7, Φ = 0.6 and p = 2.1, J = 1.6, Φ = 1.1, with J the finite angular momentum in the units of [@1005.2508]: points/0; ε = 2⁻⁶⁰: eps/0; in the units of this paper 𝒥₁ = J/2 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(3.15) E - J2 by Phi, coefficient of eps, p=1.3
       -0.03958982711 -0.03958982711 agrees (1.7e-16)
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

The program is in the folder comparison/bozhilov [18]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

## 9. Conclusion

The finite-size giant magnons on γ-deformed AdS₄ × CP³ and their dispersion relation are confirmed. One factor in an intermediate coefficient is corrected.

## References

[1] C. Ahn, P. Bozhilov. Finite-size Giant Magnons on AdS₄ × CP³_γ (2011). <https://arxiv.org/abs/1106.3686>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] D. M. Hofman, J. Maldacena. Giant Magnons. J. Phys. A39, 13095 (2006). <https://arxiv.org/abs/hep-th/0604135>

[6] H.-Y. Chen, N. Dorey, K. Okamura. Dyonic Giant Magnons. JHEP 0609, 024 (2006). <https://arxiv.org/abs/hep-th/0605155>

[7] N. Dorey. Magnon Bound States and the AdS/CFT Correspondence. J. Phys. A39, 13119 (2006). <https://arxiv.org/abs/hep-th/0604175>

[8] G. Arutyunov, S. Frolov, M. Zamaklar. Finite-size Effects from Giant Magnons. Nucl. Phys. B778, 1 (2007). <https://arxiv.org/abs/hep-th/0606126>

[9] O. Aharony, O. Bergman, D. L. Jafferis, J. Maldacena. N=6 superconformal Chern-Simons-matter theories, M2-branes and their gravity duals. JHEP 0810, 091 (2008). <https://arxiv.org/abs/0806.1218>

[10] E. Imeroni. On deformed gauge theories and their string/M-theory duals. JHEP 0810, 026 (2008). <https://arxiv.org/abs/0808.1271>

[11] D. V. Bykov, S. Frolov. Giant magnons in TsT-transformed AdS₅ × S⁵. JHEP 0807, 071 (2008). <https://arxiv.org/abs/0805.1070>

[12] C. Ahn, P. Bozhilov. Finite-Size Dyonic Giant Magnons in TsT-transformed AdS₅ × S⁵. JHEP 1007, 048 (2010). <https://arxiv.org/abs/1005.2508>

[13] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[14] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[15] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[16] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[17] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[18] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

