# Leading finite-size corrections to structure constants in η-deformed AdS₅ × S⁵, recalculated and checked with Lean 4: the formulas of arXiv:1601.00127

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the leading finite-size corrections to the structure constants of two giant magnons with a dilaton of momentum j or a primary scalar in η-deformed AdS₅ × S⁵, published by Bozhilov [1]. The reference values are worldsheet integrals computed in PQCF. The exact forms, the parameters of the solution, the general formula for the dilaton, its case j = 2 and its limit without deformation agree with the paper. Two things need correction: a factor 4 in the dilaton formula for j = 1, and the part of the primary scalar’s correction that is proportional to f, which is counted twice, in the general formula and for j = 1. The corrected forms agree with the integrals. Lean 4 proves that the two terms with f are equal. For primary scalars with j = 2, where the printed formulas have a pole, we give the result without deformation.

**Keywords:** AdS/CFT, giant magnons, three-point functions, finite-size corrections, PQCF, Rust, Lean 4, reproduction, η-deformation, hypergeometric functions

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], a three-point function of two heavy string states and one light state is computed at strong coupling from the light state’s vertex operator on the classical solution of the heavy ones [5] [6] [7]. The heavy states here are giant magnons [8], with one or two angular momenta [9], of finite size [10]. The string on AdS₅ × S⁵ has a deformation that keeps it integrable [11], of the type of the Yang-Baxter sigma models [12]. Its metric is written with the parameter h = 2η/(1 − η²) in [13], and its spectrum is studied in [14]. Truncations of the model and its supergravity background are the subject of [15] and [16]. The giant magnon on this background was found in [17]. The paper [1] expands the structure constants of [18] for large but finite angular momentum, as [19] does without deformation. The corrections are of order exp(−f), where f grows linearly with J₁.

## 2. What is compared

The parameter that the paper writes as η with a tilde is called h in this report: h = 2η/(1 − η²).

- **Compared**: the exact forms (3.2) and (4.2) for j = 1, 2, 3; ε by v and W, (3.3); the parameters (3.5), (3.6) and f in (3.10); the dilaton (3.9) for j = 1, 2, 3 and its cases j = 1, (3.11), and j = 2, (3.12); the primary scalar (4.3) for j = 1, 3, 4 and its case j = 1, (4.4); the limits (5.1) for j = 1 to 4 and (5.3) for j = 1, 3, 4.
- **Not checked**: the physical input: the metric and the vertices.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s closed forms. The vertex on the solution depends on the worldsheet time only through a power of 1/cosh and on the space coordinate only through χ = cos²θ. The structure constant is then a product of integrals. They are computed by tanh-sinh quadrature [20] at more than 390 bits, to a relative accuracy of about 1e-45. The charges and angles are integrals of the densities on the same solution.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [21]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The expansions.** At ε = 2⁻⁶⁰, about 1e-18, the conditions on the charges and the momentum are solved for the parameters of the solution. The coefficient of ε is the exact value minus the leading term, divided by ε. The next order changes it by about 1e-14, relative to its size, or less.

**Lean 4** [22] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [23] and were checked with lean-check [24]. Where the printed formulas contain a Gamma function with a removable pole, j is taken at a distance of about 1e-30 from the integer.

## 4. Results

51 of the 61 comparisons agree. The ten that differ come from three formulas, and agree with the corrections. One of the 61 lines is our own formula for j = 2.

**Exact forms at v = 3/10, W = 81/100, h = 3/4; coefficients of ε at p = 1.3, h = 0.75. At p = 2.2, h = 0.4 the verdicts are the same.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 3.2 | dilaton, j=1 | 2.8413852 | 2.8413852 | agrees |
| 4.2 | primary scalar, j=1 | −0.30432454 | −0.30432454 | agrees |
| 3.2 | dilaton, j=2 | 2.2092923 | 2.2092923 | agrees |
| 4.2 | primary scalar, j=2 | 0.39606259 | 0.39606259 | agrees |
| 3.2 | dilaton, j=3 | 1.7775008 | 1.7775008 | agrees |
| 4.2 | primary scalar, j=3 | 0.28674389 | 0.28674389 | agrees |
| 3.3 | ε by v, W | 0.1465652 | 0.1465652 | agrees |
| 3.5 | W₁, p=1.3 | −0.57226654 | −0.57226654 | agrees |
| 3.6 | v, coefficient of ε, p=1.3 | −3.6933847 | −3.6933847 | agrees |
| 3.10 | 16 exp(−f)/ε, p=1.3 | 1 | 1 | agrees |
| 3.9 | dilaton j=1, p=1.3, coefficient of ε | 17.958838 | 17.958838 | agrees |
| 3.11 | dilaton j=1, p=1.3, coefficient of ε | 5.7391594 | 17.958838 | differs |
| 3.9 | dilaton j=2, p=1.3, coefficient of ε | 14.603666 | 14.603666 | agrees |
| 3.12 | dilaton j=2, p=1.3, coefficient of ε | 14.603666 | 14.603666 | agrees |
| 3.9 | dilaton j=3, p=1.3, coefficient of ε | 10.951145 | 10.951145 | agrees |
| 4.3 | primary j=1, p=1.3, coefficient of ε | −4.4723932 | −2.1718482 | differs |
| 4.4 | primary j=1, p=1.3, coefficient of ε | −4.4723932 | −2.1718482 | differs |
| 4.3 | primary j=3, p=1.3, coefficient of ε | 0.12966982 | 0.33908382 | differs |
| 4.3 | primary j=4, p=1.3, coefficient of ε | −0.013525363 | 0.075756049 | differs |
| 5.1 | dilaton j=1, no deformation, p=1.3, coefficient of ε | 18.376945 | 18.376945 | agrees |
| 5.3 | primary j=1, no deformation, p=1.3 | −2.4733112e−48 | 1.383403e−45 | agrees |
| 5.1 | dilaton j=2, no deformation, p=1.3, coefficient of ε | 13.236075 | 13.236075 | agrees |
| new | primary j=2, 64/3 sin²(p/2) J₁/g exp(−f), p=1.3 | 1.0858679e−17 | 1.0858679e−17 | agrees |
| 5.1 | dilaton j=3, no deformation, p=1.3, coefficient of ε | 8.7701066 | 8.7701066 | agrees |
| 5.3 | primary j=3, no deformation, p=1.3 | 2.8707586e−19 | 2.8707586e−19 | agrees |
| 5.1 | dilaton j=4, no deformation, p=1.3, coefficient of ε | 5.6198826 | 5.6198826 | agrees |
| 5.3 | primary j=4, no deformation, p=1.3 | 7.5106029e−20 | 7.5106029e−20 | agrees |

All leading terms agree too, to 15 digits or more.

## 5. Corrections

Here s = sin²(p/2), F₊ and F₋ are Gauss’s functions F(1/2, j/2; (1 + j)/2; z) and F(−1/2, j/2; (1 + j)/2; z), with z = h²/(h² + 1/s).

**Formulas that differ from the integrals, and what replaces them.**

| eq. | printed | correct |
|---|---|---|
| (3.11) | −4(4 + 5h² + 2h⁴ − h²(3 + 2h²) cos p) E, inside 4(…) | −(4 + 5h² + 2h⁴ − h²(3 + 2h²) cos p) E, inside 4(…) |
| (4.3) | the last term, 8Γ(1 + j/2) cos²(p/2) … f, in addition to the terms with f in the part before it | without the last term |
| (4.4) | 8h² cos²(p/2) (…) f | 4h² cos²(p/2) (…) f |

**Eq. (3.11).** The general formula (3.9) is right, and for j = 1 it gives the coefficient without the additional factor 4.

**Eqs. (4.3) and (4.4).** The coefficient of exp(−f) without f is right. The coefficient of f exp(−f) is exactly twice the correct one, for every j compared. The reason can be seen in (4.3). The terms with f in the long bracket with Γ(j/2 − 1) add up to

8 Γ(1 + j/2) cos²(p/2) (F₊/(1 + h²s) − F₋) / √(1 + h²),

up to a common factor, and this is the last term of (4.3). The same contribution appears in two forms. (4.4) follows from (4.3) and inherits the factor 2. The limit (5.3) is not affected, because the term vanishes for h → 0.

**Brackets.** As printed, the brackets of (4.3) and (4.4) do not close. In (4.3) we read the large square bracket as beginning before Γ(j/2 − 1) and containing all terms multiplied by exp(−f), with one parenthesis added. In (4.4) one parenthesis is added before the division by (h² + 1/s)². With this reading the terms without f agree with the integrals.

**The case j = 2.** Γ(j/2 − 1) makes (4.3) and (5.3) infinite at j = 2. The integral is finite. For general j its expansion also has a term of order ε to the power j/2, which cancels the pole at j = 2 and leaves ε log ε; (4.3) does not contain it. Without deformation the moments of χ can be reduced by partial integration, and the structure constant is exactly

𝒞 = (8/3) c χm √χp (K(1 − ε) − E(1 − ε)) / √W ≈ (64/3) c sin²(p/2) (J₁/g) exp(−f).

This is the line “new” in the table. With deformation we do not give a formula for j = 2.

## 6. What Lean 4 certifies

**The theorems of magnon_eta.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| appj_f_twice | The terms with f in the long bracket of (4.3) equal its last term, for all p, j, h ≠ 0 and all values of F₊ and F₋ |
| gamma_step | Γ(1 + x) = x(x − 1)Γ(x − 1), used with x = j/2 |
| fcd_at_one | The factor of E in (3.9) at j = 1 is the corrected one |
| fcd1_differs | The printed factor of (3.11) is different for every h and p |
| upr_at_one | 1/Γ(x) → 0 for x → 0, so (5.3) gives 0 for j = 1 |
| moment_relation, primary_two | The partial integration behind the exact form for j = 2, and what follows from it |

**What is assumed.** That F₊, F₋ and Appell’s functions give the integrals, and that the f-term is needed exactly once, is checked numerically and not in Lean.

## 7. Limitations

- Agreement with the integrals shows that a formula follows from the vertex and the solution. It does not show that these describe the dual gauge theory.
- The numerical comparison is made at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
- Only the values of j listed above were compared.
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
sh comparison/bozhilov/run.sh 1601.00127 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_1601.00127_eta_finite_size/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary 1601.00127: 61 comparisons; printed form agrees in 51,
         differs in 10; of 10 corrected forms 10 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript 1601.00127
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
(3.11) dilaton j=1, p=1.3, coefficient of eps
       5.739159352 17.95883768 DIFFERS
       corrected 17.95883768 agrees (2.4e-18)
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

The program is in the folder comparison/bozhilov [25]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

In the output h is called eta. In the Lean file F₊ and F₋ are F and G.

## 9. Conclusion

The dilaton’s corrections are confirmed, with one factor removed for j = 1. The primary scalar’s correction is right once the doubled term is counted once.

## References

[1] P. Bozhilov. Semiclassical structure constants in the η-deformed AdS₅ × S⁵: Leading finite-size corrections (2016). <https://arxiv.org/abs/1601.00127>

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

[18] P. Bozhilov. Some three-point correlation functions in the η-deformed AdS₅ × S⁵. Int. J. Mod. Phys. A30, 1550224 (2016). <https://arxiv.org/abs/1502.00610>

[19] P. Bozhilov. Leading finite-size effects on some three-point correlators in AdS₅ × S⁵ (2012). <https://arxiv.org/abs/1212.3485>

[20] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[21] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[22] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[23] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[24] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[25] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

