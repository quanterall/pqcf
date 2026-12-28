# Three-point correlation functions in η-deformed AdS₅ × S⁵, recalculated and checked with Lean 4: the formulas of arXiv:1502.00610

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the structure constants of two finite-size giant magnons with a primary scalar, a dilaton of momentum j, or a singlet scalar on the string level n = q − 1, in η-deformed AdS₅ × S⁵, published by Bozhilov [1]. The reference values are worldsheet integrals computed in PQCF at more than 390 bits. All formulas with deformation, given by Appell’s function F₁ of two variables, agree with the paper for j = 1, 2, 3 and q = 1 to 4, and so do the special cases. One formula is wrong: the limit of the primary scalar without deformation, on page 8, is printed as the formula for the dilaton. The limit of the paper’s own general formula is correct, and we give it.

**Keywords:** AdS/CFT, giant magnons, three-point functions, finite-size corrections, PQCF, Rust, Lean 4, reproduction, η-deformation, Appell functions

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], a three-point function of two heavy string states and one light state is computed at strong coupling from the light state’s vertex operator on the classical solution of the heavy ones [5] [6] [7]. The heavy states here are giant magnons [8], with one or two angular momenta [9], of finite size [10]. The string on AdS₅ × S⁵ has a deformation that keeps it integrable [11], of the type of the Yang-Baxter sigma models [12]. Its metric is written with the parameter h = 2η/(1 − η²) in [13], and its spectrum is studied in [14]. Truncations of the model and its supergravity background are the subject of [15] and [16]. The giant magnon on this background was found in [17], and its structure constant with the dilaton at zero momentum in [18]. The paper [1] treats three more light states. Their vertices are those of the undeformed case [19] [20], with the Lagrangian of the deformed sphere.

## 2. What is compared

The parameter that the paper writes as η with a tilde is called h in this report: h = 2η/(1 − η²).

- **Compared**: the Lagrangian (3.8); the primary scalar (3.9) for j = 1, 2, 3, its limit for h → 0 and the case j = 1 on page 8; the dilaton (3.10) in both closed forms, its limit (3.11), and j = 1 on page 10; the singlet scalar (3.16) in both closed forms for q = 1 to 4; the cases q = 1 and 2 with and without deformation on pages 12 and 13.
- **Not checked**: the physical input: the metric, the vertices and their extension to the deformed background, which the paper presents as an assumption. The dimension of the singlets (3.14) enters as a free number.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s closed forms. The vertex on the solution depends on the worldsheet time only through a power of 1/cosh and on the space coordinate only through χ = cos²θ. The structure constant is then a product of integrals. They are computed by tanh-sinh quadrature [21] at more than 390 bits, to a relative accuracy of about 1e-45. The charges and angles are integrals of the densities on the same solution.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [22]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**Lean 4** [23] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [24] and were checked with lean-check [25].

## 4. Results

28 of the 31 comparisons agree with the paper as printed. The other three are one formula, at j = 1, 2, 3.

**All at v = 3/10 and κ² = W = 81/100; with deformation h = 3/4. Page numbers are those printed in the arXiv version.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 3.8 | ∂X ∂X, χ=2/5 | −0.34846154 | −0.34846154 | agrees |
| p.8 | primary scalar, j=1 | −0.30432454 | −0.30432454 | agrees |
| p.10 | dilaton, j=1 | 2.8413852 | 2.8413852 | agrees |
| p.10 | dilaton, j=1, no deformation | 3.0312023 | 3.0312023 | agrees |
| 3.9 | primary scalar, j=1 | −0.30432454 | −0.30432454 | agrees |
| p.8 | primary scalar, no deformation, j=1 | 3.0312023 | 4.1543122e−45 | differs |
| 3.10 | dilaton, second form, j=1 | 2.8413852 | 2.8413852 | agrees |
| 3.10 | dilaton, third form, j=1 | 2.8413852 | 2.8413852 | agrees |
| 3.11 | dilaton, no deformation, j=1 | 3.0312023 | 3.0312023 | agrees |
| 3.9 | primary scalar, j=2 | 0.39606259 | 0.39606259 | agrees |
| p.8 | primary scalar, no deformation, j=2 | 2.3432005 | 0.5769182 | differs |
| 3.10 | dilaton, second form, j=2 | 2.2092923 | 2.2092923 | agrees |
| 3.10 | dilaton, third form, j=2 | 2.2092923 | 2.2092923 | agrees |
| 3.11 | dilaton, no deformation, j=2 | 2.3432005 | 2.3432005 | agrees |
| 3.9 | primary scalar, j=3 | 0.28674389 | 0.28674389 | agrees |
| p.8 | primary scalar, no deformation, j=3 | 1.8763773 | 0.38395229 | differs |
| 3.10 | dilaton, second form, j=3 | 1.7775008 | 1.7775008 | agrees |
| 3.10 | dilaton, third form, j=3 | 1.7775008 | 1.7775008 | agrees |
| 3.11 | dilaton, no deformation, j=3 | 1.8763773 | 1.8763773 | agrees |
| 3.16 | general formula, second form, q=1 | −0.65324395 | −0.65324395 | agrees |
| 3.16 | general formula, third form, q=1 | −0.65324395 | −0.65324395 | agrees |
| 3.16 | general formula, second form, q=2 | 1.841195 | 1.841195 | agrees |
| 3.16 | general formula, third form, q=2 | 1.841195 | 1.841195 | agrees |
| 3.16 | general formula, second form, q=3 | −0.33227782 | −0.33227782 | agrees |
| 3.16 | general formula, third form, q=3 | −0.33227782 | −0.33227782 | agrees |
| 3.16 | general formula, second form, q=4 | 0.92163698 | 0.92163698 | agrees |
| 3.16 | general formula, third form, q=4 | 0.92163698 | 0.92163698 | agrees |
| p.12 | q=1 | −0.65324395 | −0.65324395 | agrees |
| p.12 | q=2 | 1.841195 | 1.841195 | agrees |
| p.12 | q=1, no deformation | −0.9393349 | −0.9393349 | agrees |
| p.13 | q=2, no deformation | 2.089851 | 2.089851 | agrees |

Appell’s function is computed from Euler’s integral for it, not from its series, so that arguments near 1 cause no difficulty.

## 5. Correction

The formula for the primary scalar in the limit h → 0, on page 8, has the prefactor and the bracket of the dilaton, (3.11). The limit of (3.9) is

𝒞 = 2π^(3/2) c Γ(j/2) (1 − v²κ²)^((j−1)/2) / (κ Γ((1 + j)/2)) × { (1 − (1 + jv²)κ²/(1 + j)) F(1/2, (1 − j)/2; 1; z) − (1 − v²κ²) F(1/2, −(1 + j)/2; 1; z) },

with z = (1 − v²)κ²/(1 − v²κ²) and F Gauss’s function. It agrees with the integral for j = 1, 2, 3. For j = 1 it is 0, as the paper itself says after the formula for j = 1, whereas the printed formula gives 3.03. The paper states that its limit coincides with the result of [19]; that is true of the corrected one.

## 6. What Lean 4 certifies

**The theorems of magnon_eta.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| one_spin_roots | The roots of the first integral |
| dilaton_density | The dilaton’s density is 2(χ − χm)/(1 − v²) |
| primary_density | The primary scalar’s density is the combination of the two integrals in the appendix, for every j |

**What is assumed.** That the integrals are the printed Appell functions is checked numerically and not in Lean. Mathlib does not have these functions.

## 7. Limitations

- Agreement with the integrals shows that a formula follows from the vertex and the solution. It does not show that these describe the dual gauge theory.
- The numerical comparison is made at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
- Only j = 1, 2, 3 and q = 1 to 4 were compared.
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
sh comparison/bozhilov/run.sh 1502.00610 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_1502.00610_eta_structure_constants/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary 1502.00610: 31 comparisons; printed form agrees in 28,
         differs in 3; of 3 corrected forms 3 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript 1502.00610
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| one-spin solution | v = 3/10, W = 81/100, u = K = 0: one/0 in eta_magnons.erl |
| deformation | h = 3/4, that is η = 1/3: h/0 |
| dimension of the singlets | Δ = 4.3 for every level: dq/0 |
| units | α = ω₁ = 1, g = 1, c = 1 for all vertices |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(3.9) primary scalar, j=2 0.3960625924 0.3960625924
      agrees (9.2e-45)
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

The program is in the folder comparison/bozhilov [26]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

In the output h is called eta. The sums (3.16) are the only formulas typed in by hand, in qf/4.

## 9. Conclusion

The structure constants with deformation are confirmed for all three light states. The undeformed limit of the primary scalar needs the formula given above.

## References

[1] P. Bozhilov. Some three-point correlation functions in the η-deformed AdS₅ × S⁵. Int. J. Mod. Phys. A30, 1550224 (2016). <https://arxiv.org/abs/1502.00610>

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

[18] C. Ahn, P. Bozhilov. A HHL 3-point correlation function in the η-deformed AdS₅ × S⁵ (2014). <https://arxiv.org/abs/1412.6668>

[19] P. Bozhilov. More three-point correlators of giant magnons with finite size. JHEP 1108, 121 (2011). <https://arxiv.org/abs/1107.2645>

[20] P. Bozhilov. Three-point correlators: finite-size giant magnons and singlet scalar operators on higher string levels (2011). <https://arxiv.org/abs/1108.3812>

[21] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[22] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[23] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[24] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[25] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[26] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

