# Leading finite-size effects on three-point correlators in TsT-deformed AdS₅ × S⁵, recalculated and checked with Lean 4: the formulas of arXiv:1304.2139

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the leading finite-size corrections to the structure constants of two giant magnons with a primary scalar, a dilaton of momentum j, or a singlet scalar on the string level n = q − 1, in the TsT-deformed AdS₅ × S⁵ background, published by Bozhilov [1]. The reference values are worldsheet integrals computed in PQCF. The parameters of the solution and the results for primary scalars with j ≥ 3 agree with the paper, as do (A.2) and (A.5) for j = 1 and 2. Four things need correction: a misplaced factor in the final dilaton formula, after (3.18); the coefficients of ε for the five string levels, which lack the order-ε term of the angular momentum; (A.3), where the exact value is 0; and a bracket in (A.4). All corrected forms agree with the integrals. Lean 4 proves the vanishing in (A.3) as a theorem about an integral, and the simplified coefficients for the string levels.

**Keywords:** AdS/CFT, giant magnons, three-point functions, finite-size corrections, PQCF, Rust, Lean 4, reproduction, TsT transformation, Appell functions

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], a three-point function of two heavy string states and one light state is computed at strong coupling from the light state’s vertex operator on the classical solution of the heavy ones [5] [6] [7]. The heavy states here are giant magnons [8], with one or two angular momenta [9], of finite size [10]. The paper [1] treats them in the deformed background of Lunin and Maldacena [11], dual to a marginal deformation of the gauge theory [12]. It expands the exact structure constants of [13] and [14] for large but finite angular momentum 𝒥, as [15] does without deformation. The deformation enters through γ̃ and the twist Φ, as in the magnon’s energy [16].

## 2. What is compared

The deformation parameter is written γ with a tilde in the paper; the PDF of this report shows it as a plain γ.

- **Compared**: the dispersion relation (2.13); the parameters (3.6), (3.7), (3.9); the primary scalars (3.16) and (3.17) for j = 3, 4, 5; the final dilaton formula, after (3.18) on page 13 of the arXiv version, for j = 1, 2, 3; the string levels q = 1 to 5 on pages 14 and 15; the special cases j = 1 and 2 in the appendix, (A.2) to (A.5).
- **Not checked**: the physical input: the background, the vertex operators (2.16) to (2.18), and the normalisation. The intermediate formula (3.18) was not compared by the program.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s closed forms. The vertex on the solution depends on the worldsheet time only through a power of 1/cosh and on the space coordinate only through χ = cos²θ. The structure constant is then a product of integrals. They are computed by tanh-sinh quadrature [17] at more than 390 bits, to a relative accuracy of about 1e-45. The charges and angles are integrals of the densities on the same solution.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [18]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The expansions.** At ε = 2⁻⁶⁰, about 1e-18, the conditions on the charges and the momentum are solved for the parameters of the solution. The coefficient of ε is the exact value minus the leading term, divided by ε. The next order changes it by about 1e-14, relative to its size, or less.

**Lean 4** [19] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [20] and were checked with lean-check [21].

## 4. Results

32 of the 51 comparisons agree with the paper as printed. With the corrections, the other 19 agree too.

**Coefficients of ε at p = 1.3, Φ = 0.6, γ̃ = 0.2; (A.4) at one set of exact parameters. At p = 2.2, Φ = 1.1, γ̃ = 0.35 the verdicts are the same. The string levels are without the common Gamma functions.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 2.13 | E − J₁, coefficient of ε, p=1.3 | −0.091467768 | −0.091467768 | agrees |
| 3.9 | K_1, p=1.3 | 0.062576467 | 0.062576467 | agrees |
| 3.7 | v, coefficient of ε, p=1.3 | −2.6086223 | −2.6086223 | agrees |
| 3.7 | u, coefficient of ε, p=1.3 | 3.0169418 | 3.0169418 | agrees |
| 3.6 | χp, coefficient of ε, p=1.3 | 4.3449334 | 4.3449334 | agrees |
| 3.6 | χm1, p=1.3 | 0.33426512 | 0.33426512 | agrees |
| 3.6 | χn1, p=1.3 | −0.031985467 | −0.031985467 | agrees |
| 3.6 | W_1, p=1.3 | −0.30227965 | −0.30227965 | agrees |
| 3.17 | primary j=3, coefficient of ε, p=1.3 | 0.49523509 | 0.49523509 | agrees |
| 3.16 | A_1 + A_2 log ε, j=3, p=1.3 | 0.49523509 | 0.49523509 | agrees |
| 3.17 | primary j=4, coefficient of ε, p=1.3 | 0.17541091 | 0.17541091 | agrees |
| 3.16 | A_1 + A_2 log ε, j=4, p=1.3 | 0.17541091 | 0.17541091 | agrees |
| 3.17 | primary j=5, coefficient of ε, p=1.3 | 0.076362637 | 0.076362637 | agrees |
| 3.16 | A_1 + A_2 log ε, j=5, p=1.3 | 0.076362637 | 0.076362637 | agrees |
| p.13 | dilaton j=1, coefficient of ε, p=1.3 | 18.278176 | 14.591697 | differs |
| p.13 | dilaton j=2, coefficient of ε, p=1.3 | 21.658635 | 10.645784 | differs |
| p.13 | dilaton j=3, coefficient of ε, p=1.3 | 16.044166 | 7.0994883 | differs |
| p.14-15 | string level q=1, coefficient of ε, p=1.3 | −196.78421 | −9.2187834 | differs |
| p.14-15 | string level q=2, coefficient of ε, p=1.3 | 213.57937 | 26.01394 | differs |
| p.14-15 | string level q=3, coefficient of ε, p=1.3 | −223.32079 | −35.755358 | differs |
| p.14-15 | string level q=4, coefficient of ε, p=1.3 | 237.09905 | 49.533617 | differs |
| p.14-15 | string level q=5, coefficient of ε, p=1.3 | −250.10783 | −62.542402 | differs |
| A.5 | primary j=2, coefficient of ε, p=1.3 | 10.854582 | 10.854582 | agrees |
| A.4 | primary j=2, closed form | −1.8958107 | 1.265493 | differs |
| A.2 | primary j=1, over √ε, p=1.3 | −0.15962418 | −0.15962418 | agrees |
| A.3 | undeformed j=1, C/ε² at ε=1/1000, p=1.3 | −12.907574 | 9.2399335·10⁻⁴⁰ | differs |

## 5. Corrections

Here s = sin(p/2), c = cos p and F = cos Φ.

**Formulas that differ from the integrals, and what replaces them.**

| eq. | printed | correct |
|---|---|---|
| after (3.18) | (4 − j(1 + 3j)(1 + cos p) − j(1 + j)(1 + cos p) csc(p/2)) 𝒥 cos Φ | (4 − j(1 + 3j)(1 + cos p) − j(1 + j)(1 + cos p) csc(p/2) 𝒥) cos Φ; the factor 𝒥 belongs to the last term only |
| (A.3) | −(π²/4) s {3s + sin(3p/2) + 𝒥(1 + cos p)} ε² | 0 exactly, at every size |
| (A.4) | the bracket opened before (χm − χp)E(1 − ε) closes at the end of the formula | it closes after K(1 − ε) in the same line, before the term with 1 − u(u − γ̃(Ku − vW)) − γ̃K |

**Eq. (A.3).** Without deformation and with one spin the integral for j = 1 vanishes identically, because χp + χm = 2 − (1 + v²)W. At ε = 1/1000 the integral is 0 to 45 digits, while the printed term would be easy to see. With deformation the result is of order √ε, and (A.2) describes it correctly.

**The string levels.** The leading terms contain 𝒥, and the relation between 𝒥 and ε has a term of order ε:

𝒥 = −2s − s log(ε/16) + ε δ + …, with δ = −s/2 + cos Φ {𝒥(1 + 3 cos p) + 𝒥²(1 + cos p)/s}/8.

The printed coefficients leave out δ, as in [15]. With it, the terms without cos Φ and those with 𝒥² cancel, and the coefficients become short:

**The coefficient of ε for each q, in the curly bracket of the printed formula. The terms with γ̃ sin Φ are right as printed and are not repeated; for q = 1 and 4 a common factor s is multiplied out.**

| q | printed, terms without γ̃ | correct, terms without γ̃ |
|---|---|---|
| 1 | 4s − {2s(1 − c + 𝒥² cot²(p/2)) + 𝒥(5 − c)} F | −2(1 − c)(s + 2𝒥) F |
| 2 | 12s + {2(27 + 5c)s − 𝒥(31 + 13c) − 3𝒥²(1 + c)/s} F | {2(27 + 5c)s − 4(7 + c)𝒥} F |
| 3 | 60s + {18(13 + 19c)s − 𝒥(187 + 97c) − 15𝒥²(1 + c)/s} F | {18(13 + 19c)s − 4(43 + 13c)𝒥} F |
| 4 | 420s + {(4730 + 2054c)s − 𝒥(1837 + 1207c) − 210𝒥² s cot²(p/2)} F | {(4730 + 2054c)s − 4(433 + 223c)𝒥} F |
| 5 | 1260s + {2(6093 + 7667c)s − 𝒥(6343 + 4453c) − 315𝒥²(1 + c)/s} F | {2(6093 + 7667c)s − 4(1507 + 877c)𝒥} F |

For Φ = 0 and γ̃ = 0 these are the corrected coefficients for the undeformed background.

## 6. What Lean 4 certifies

**The theorems that concern this paper. All are valid.**

| theorem | content |
|---|---|
| magnon_primary1.lean: primary1_one_spin | The χ-integral for j = 1 with one spin is 0 for all v and W; moment0 and moment1 are its two parts |
| pr1u_bracket_pos | The printed bracket of (A.3) is positive for 0 &lt; p &lt; π and 𝒥 ≥ 0, so it is not 0 |
| magnon_levels.lean: twisted | For all p, 𝒥, Φ: the printed coefficients minus the leading coefficient times δ are the simplified ones above, q = 1 to 5 |
| level1 to level5 | The same without deformation, from the expansions of K and E |
| magnon_algebra.lean: cubic, dilaton_integrand | The roots and the Lagrangian in the deformed background |

**What is assumed.** The formula for δ with Φ, the dilaton formula and (A.4) are checked numerically and not in Lean. So are the expansions of K and E.

## 7. Limitations

- Agreement with the integrals shows that a formula follows from the vertex and the solution. It does not show that these describe the dual gauge theory.
- The numerical comparison is made at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
- Only j = 3, 4, 5 (primary scalars) and j = 1, 2, 3 (dilaton) were compared.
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
sh comparison/bozhilov/run.sh 1304.2139 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_1304.2139_magnon_TsT_finite_size/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary 1304.2139: 51 comparisons; printed form agrees in 32,
         differs in 19; of 19 corrected forms 19 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript 1304.2139
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| expansions | p = 1.3, Φ = 0.6, γ̃ = 0.2, and p = 2.2, Φ = 1.1, γ̃ = 0.35: twisted/0; ε = 2⁻⁶⁰: eps/0 |
| deformed solution | v = 3/10, u = 2/5, W = 19/20, K = 1/50, γ̃ = 1/5: dfm/0, for (A.4) |
| (A.3) | p = 1.3, Φ = γ̃ = 0, ε = 1/1000: at the end of run/2 |
| dimension of the singlets | Δ = 4.3 for every level: Dq in run/2 |
| normalisation | c = 1 for all vertices |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
p.13 dilaton j=2, coefficient of eps, p=1.3
       21.65863523 10.64578430 DIFFERS
       corrected 10.64578430 agrees (1.0e-16)
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  magnon_algebra.lean magnon_primary1.lean magnon_levels.lean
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

In the output and in the Lean files 𝒥 is called calJ and l.

## 9. Conclusion

The structure constants for primary scalars are confirmed. The dilaton formula is right once one factor is moved. The corrections for the string levels must include the order-ε term of the angular momentum, which makes them simpler.

## References

[1] P. Bozhilov. Leading finite-size effects on some three-point correlators in TsT-deformed AdS₅ × S⁵ (2013). <https://arxiv.org/abs/1304.2139>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] K. Zarembo. Holographic three-point functions of semiclassical states. JHEP 1009, 030 (2010). <https://arxiv.org/abs/1008.1059>

[6] M. S. Costa, R. Monteiro, J. E. Santos, D. Zoakos. On three-point correlation functions in the gauge/gravity duality. JHEP 1011, 141 (2010). <https://arxiv.org/abs/1008.1070>

[7] R. Roiban, A. A. Tseytlin. On semiclassical computation of 3-point functions of closed string vertex operators in AdS₅ × S⁵. Phys. Rev. D 82, 106011 (2010). <https://arxiv.org/abs/1008.4921>

[8] D. M. Hofman, J. Maldacena. Giant Magnons. J. Phys. A39, 13095 (2006). <https://arxiv.org/abs/hep-th/0604135>

[9] H.-Y. Chen, N. Dorey, K. Okamura. Dyonic Giant Magnons. JHEP 0609, 024 (2006). <https://arxiv.org/abs/hep-th/0605155>

[10] G. Arutyunov, S. Frolov, M. Zamaklar. Finite-size Effects from Giant Magnons. Nucl. Phys. B778, 1 (2007). <https://arxiv.org/abs/hep-th/0606126>

[11] O. Lunin, J. Maldacena. Deforming field theories with U(1) × U(1) global symmetry and their gravity duals. JHEP 0505, 033 (2005). <https://arxiv.org/abs/hep-th/0502086>

[12] R. G. Leigh, M. J. Strassler. Exactly Marginal Operators and Duality in Four Dimensional N=1 Supersymmetric Gauge Theory. Nucl. Phys. B447, 95 (1995). <https://arxiv.org/abs/hep-th/9503121>

[13] P. Bozhilov. More three-point correlators of giant magnons with finite size. JHEP 1108, 121 (2011). <https://arxiv.org/abs/1107.2645>

[14] P. Bozhilov. Three-point correlators: finite-size giant magnons and singlet scalar operators on higher string levels (2011). <https://arxiv.org/abs/1108.3812>

[15] P. Bozhilov. Leading finite-size effects on some three-point correlators in AdS₅ × S⁵ (2012). <https://arxiv.org/abs/1212.3485>

[16] C. Ahn, P. Bozhilov. Finite-Size Dyonic Giant Magnons in TsT-transformed AdS₅ × S⁵. JHEP 1007, 048 (2010). <https://arxiv.org/abs/1005.2508>

[17] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[18] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[19] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[20] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[21] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[22] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

