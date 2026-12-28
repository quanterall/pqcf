# A giant magnon-like solution in Sch₅ × S⁵, recalculated and checked with Lean 4: the formulas of arXiv:1711.09252

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the giant magnon-like string in the Schrödinger space Sch₅ × S⁵, published by Ahn and Bozhilov [1]. The reference values are integrals computed in PQCF at more than 390 bits. The solution, the conserved charges and the dispersion relation at infinite size agree with the paper. Its main result, the leading finite-size correction (4.20), is confirmed without deformation, β = 0. For β ≠ 0 it is not the leading correction: the paper expands in the ratio E/K of elliptic integrals, which vanishes only logarithmically with ε. The exact charges give a correction of order 1/J, much larger than the exponential one. We give it in closed form, and Lean 4 proves it.

**Keywords:** AdS/CFT, giant magnons, dispersion relation, finite-size corrections, PQCF, Rust, Lean 4, reproduction, Schrödinger space, dipole deformation

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], giant magnons [5] are the strings dual to the elementary excitations of the spin chain. Bound states of them carry a second angular momentum [6] [7]. At finite size the dispersion relation has exponentially small corrections [8]. The Schrödinger space Sch₅ × S⁵ is dual to a non-relativistic theory [9] [10] [11], a dipole deformation of N = 4 supersymmetric Yang-Mills theory, which is believed to remain integrable [12]. It belongs to the Yang-Baxter deformations [13] [14]. The paper [1] finds a string that is point-like in Sch₅ and a giant magnon on S². Other solutions are in [15]. The deformation and the motion in the other directions enter through one parameter, β² = (ω₁² + μ²m²)/ω².

## 2. What is compared

- **Compared**: the reduced Lagrangian (2.13); the first integrals (2.15) to (2.18), against both Virasoro constraints; the first integral (4.2); the charges (4.5) to (4.8) and the angle (4.9); the exact energy-charge relation (4.11); the angle at infinite size (3.8); the parameters (4.15) and ε in (4.19); the dispersion relation in the forms (4.17) and (4.20), with β = 0 and β² = 0.2941.
- **Not checked**: the background and its field theory dual.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s closed forms. The energy, the angular momenta and the angles are integrals over χ, the square of the cosine of the non-isometric angle, of the densities that follow from the metric and the first integrals. They are computed by tanh-sinh quadrature [16] at more than 390 bits, to a relative accuracy of about 1e-45.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [17]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The expansions.** At ε = 2⁻⁶⁰, about 1e-18, the conditions on the charges and the momentum are solved for the parameters of the solution. The coefficient of ε is the exact value minus the leading term, divided by ε. The next order changes it by about 1e-14, relative to its size, or less.

**Lean 4** [18] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [19] and were checked with lean-check [20].

## 4. Results

23 of the 27 comparisons agree with the paper as printed. The other four are two formulas, at two values of p.

**Exact forms at v = 3/10, W = 81/100, ω₁ = 1/2, μ = 3/10, m = 7/10, ω = T = 1. At p = 2.1 the verdicts are the same.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 2.16 | Virasoro constraint G₀₀ + G₁₁, χ=3/10 (= 0) | 1.51751e−46 | 0 | agrees |
| 2.17 | Virasoro constraint G₀₁, χ=3/10 (= 0) | 7.9635686e−48 | 0 | agrees |
| 2.18 | θ'^2, χ=3/10 | 0.11900047 | 0.11900047 | agrees |
| 4.2 | chi'^2, χ=3/10 | 0.099960391 | 0.099960391 | agrees |
| 2.13 | Lagrangian, χ=3/10 | −0.12087912 | −0.12087912 | agrees |
| 4.5 | E | 4.4611454 | 4.4611454 | agrees |
| 4.6 | M | 2.9719412 | 2.9719412 | agrees |
| 4.7 | J₁ | 2.1228151 | 2.1228151 | agrees |
| 4.8 | J | 2.0495778 | 2.0495778 | agrees |
| 4.9 | angle | 2.4277242 | 2.4277242 | agrees |
| 4.11 | E − √(μ²M² + J₁² + J²) | 1.3786087 | 1.3786087 | agrees |
| 3.8 | angle at infinite size, p=1.3 | 0.65 | 1.3 | differs |
| 4.15 | v: coefficient of ε, p=1.3 | −3.1606806 | −3.1606806 | agrees |
| 4.15 | W₁, p=1.3 | −0.36625059 | −0.36625059 | agrees |
| 4.19 | ε/ε(J,p), p=1.3 | 1 | 1 | agrees |
| 4.17 | β = 0: coefficient of ε, p=1.3 | −0.11082494 | −0.11082494 | agrees |
| 4.20 | β = 0: coefficient of ε, p=1.3 | −0.11082494 | −0.11082494 | agrees |
| 4.17 | β² = 0.2941: coefficient of ε from (4.12), p=1.3 | 0.055821549 | 0.055821549 | agrees |
| 4.20 | β² = 0.2941: E − √(…) at ε = 2⁻⁶⁰, p=1.3 | 1.0639844 | 1.0583374 | differs |

The last line is taken at 𝒥 = J/T = 25.6, where the exponential in (4.20) is smaller than 1e-17. The difference is in the third digit.

## 5. Corrections

**Formulas that differ from the reference, and what replaces them.**

| eq. | printed | correct |
|---|---|---|
| (3.8) | Δφ = arccos v | Δφ = 2 arccos v, as the next formula in the paper, v = cos(Δφ/2), requires |
| (4.20) | the leading correction for β ≠ 0 is exponential | it is of order 1/J, see below |

**The finite-size correction for β ≠ 0.** Let ℓ = ωL and s = sin(p/2), in units of the tension. All charges in (4.11) except J are proportional to ℓ, and J = ℓ − 2s, up to terms of order ε log ε. Then

(E − √(μ²M² + J₁² + J²))/T = √(1 + β²) ℓ − √(β²ℓ² + (ℓ − 2s)²), with ℓ = 𝒥 + 2s,

up to exponentially small terms. This is the corrected value in the table. For large 𝒥 it is

(2s/√(1 + β²)) × (1 − β² s/((1 + β²) 𝒥) + …).

The square of the last root in the exact form is (√(1 + β²)ℓ − 2s/√(1 + β²))² + 4s²β²/(1 + β²). The last term does not depend on ℓ. It is the reason for the correction, and it vanishes for β = 0.

**Where the paper’s derivation differs.** The exact relation (4.11) is right. Between (4.11) and (4.12) the square root is expanded to first order in E(1 − ε)/K(1 − ε). This ratio is about 2/log(16/ε), that is, of order 1/𝒥. The neglected second-order term, multiplied by K, is then of order 1/𝒥, while the terms kept are of order ε. For β = 0 the relation is linear in this ratio and nothing is neglected. The coefficient of ε in (4.17) does follow from (4.12).

The limit 𝒥 → ∞, (3.9), is not affected.

## 6. What Lean 4 certifies

**The theorems of magnon_dispersion.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| square_identity | The identity for β²ℓ² + (ℓ − 2s)² used above, for all ℓ, s and β |
| power_correction | For β ≠ 0, s > 0 and ℓ > 2s: the exact difference between 2s/√(1 + β²) and the energy combination, and that it is positive at every finite size |

**What is assumed.** That J = ℓ − 2s up to terms of order ε log ε follows from the expansions of K and E and is checked numerically, not in Lean.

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
sh comparison/bozhilov/run.sh 1711.09252 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_1711.09252_magnon_Schrodinger/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary 1711.09252: 27 comparisons; printed form agrees in 23,
         differs in 4; of 4 corrected forms 4 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript 1711.09252
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| exact solution | v = 3/10, W = 81/100, β² = 0.2941: run/2 and env11/3 in magnons_fs.erl |
| expansions | p = 1.3 and p = 2.1: points/0; ε = 2⁻⁶⁰: eps/0 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(4.20) beta^2 = 0.2941: E - sqrt(..) at eps = 2^-60, p=1.3
       1.063984352 1.058337385 DIFFERS
       corrected 1.058337385 agrees (1.2e-19)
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

The program is in the folder comparison/bozhilov [21]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

## 9. Conclusion

The solution and its dispersion relation at infinite size are confirmed. For β ≠ 0 the leading finite-size correction is a power of 1/J. The exponential correction of the paper is the leading one only without deformation.

## References

[1] C. Ahn, P. Bozhilov. Giant magnon-like solution in Sch₅ × S⁵. Phys. Rev. D98, 106005 (2018). <https://arxiv.org/abs/1711.09252>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] D. M. Hofman, J. Maldacena. Giant Magnons. J. Phys. A39, 13095 (2006). <https://arxiv.org/abs/hep-th/0604135>

[6] H.-Y. Chen, N. Dorey, K. Okamura. Dyonic Giant Magnons. JHEP 0609, 024 (2006). <https://arxiv.org/abs/hep-th/0605155>

[7] N. Dorey. Magnon Bound States and the AdS/CFT Correspondence. J. Phys. A39, 13119 (2006). <https://arxiv.org/abs/hep-th/0604175>

[8] G. Arutyunov, S. Frolov, M. Zamaklar. Finite-size Effects from Giant Magnons. Nucl. Phys. B778, 1 (2007). <https://arxiv.org/abs/hep-th/0606126>

[9] C. P. Herzog, M. Rangamani, S. F. Ross. Heating up Galilean holography. JHEP 0811, 080 (2008). <https://arxiv.org/abs/0807.1099>

[10] J. Maldacena, D. Martelli, Y. Tachikawa. Comments on string theory backgrounds with non-relativistic conformal symmetry. JHEP 0810, 072 (2008). <https://arxiv.org/abs/0807.1100>

[11] A. Adams, K. Balasubramanian, J. McGreevy. Hot Spacetimes for Cold Atoms. JHEP 0811, 059 (2008). <https://arxiv.org/abs/0807.1111>

[12] M. Guica, F. Levkovich-Maslyuk, K. Zarembo. Integrability in dipole-deformed N=4 super Yang-Mills. J. Phys. A50, 394001 (2017). <https://arxiv.org/abs/1706.07957>

[13] F. Delduc, M. Magro, B. Vicedo. An integrable deformation of the AdS₅ × S⁵ superstring action. Phys. Rev. Lett. 112, 051601 (2014). <https://arxiv.org/abs/1309.5850>

[14] T. Matsumoto, K. Yoshida. Schrödinger geometries arising from Yang-Baxter deformations (2015). <https://arxiv.org/abs/1502.00740>

[15] G. Georgiou, D. Zoakos. Giant magnons and spiky strings in the Schrodinger/dipole-deformed CFT correspondence (2017). <https://arxiv.org/abs/1712.03091>

[16] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[17] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[18] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[19] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[20] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[21] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

