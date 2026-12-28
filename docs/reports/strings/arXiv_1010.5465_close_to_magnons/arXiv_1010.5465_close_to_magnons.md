# Close to the giant magnons, recalculated and checked with Lean 4: the subleading finite-size correction of arXiv:1010.5465

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the finite-size corrections to the energy of strings on R × S³ published by Bozhilov [1]. The reference values are computed in PQCF at more than 390 bits from integrals and from the exact solution at small ε. The exact charges and the leading correction, with one and two angular momenta, agree with the paper. Its subleading correction for one angular momentum does not. The paper notes that it contradicts the earlier result of Arutyunov, Frolov and Zamaklar for the ordinary giant magnon and leaves the reason open. We find that the earlier result is right. The paper leaves out one contribution: the next order of ε as a function of the angular momentum. For a non-zero additional angle its expansion also lacks terms of the form ε² log³ε, and three coefficients of ε² log²ε are wrong. We give the corrected subleading correction for every value of the additional angle.

**Keywords:** AdS/CFT, giant magnons, strings, finite-size corrections, PQCF, Rust, Lean 4, reproduction, Neumann-Rosochatius system

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], classical strings with large charges describe operators of the dual field theory at strong coupling. Giant magnons [5], with one or two angular momenta [6], are dual to excitations of a spin chain. At finite size their energy has corrections that are exponentially small in the angular momentum, related to wrapping interactions [7] [8]. Arutyunov, Frolov and Zamaklar calculated them from the classical string to the subleading order [9]. Other calculations are in [10], [11], [12] and [13]; the leading correction for two angular momenta is in [14].

The paper [1] uses the reduction to the Neumann-Rosochatius system [15] [16] [17] to study a more general string, with one more parameter. This is the same string that describes giant magnons on the TsT-deformed background [18] [19]. For one angular momentum it finds the subleading correction (5.3), and compares its limit (6.2) with the earlier (6.1). They do not agree.

## 2. What is compared

The angle written p with a tilde in the paper is called φ here.

- **Compared**: the cubic (3.1) and its roots; the energy, the angular momenta and the two angles, (3.7); all formulas of Section 4, for two angular momenta; the expansions of the elliptic integrals and all parameters in Appendix A; the relations of Section 5 and the dispersion relation (5.3); the two results (6.1) and (6.2) for the ordinary giant magnon.
- **Not checked**: the intermediate forms in Section 5 of the coefficients of ε² by other undetermined ones. Their final form in Appendix A is checked.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s closed forms. The energy, the angular momenta and the angles are integrals over χ, the square of the cosine of the non-isometric angle, of the densities that follow from the metric and the first integrals. They are computed by tanh-sinh quadrature [20] at more than 390 bits, to a relative accuracy of about 1e-45.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [21]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The expansions.** The conditions on the charges and angles are solved for the parameters of the solution at six values of ε between 2⁻⁵⁰ and 2⁻⁹⁰. A linear system gives the coefficients of ε and ε log ε, and of ε², ε² log ε, ε² log²ε and ε² log³ε. Its accuracy is better than 1e-8, relative to the value.

**Lean 4** [22] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [23] and were checked with lean-check [24].

## 4. Results

138 of the 154 comparisons agree with the paper as printed. The other 16 come from eight quantities, each at two sets of parameters. Table 1 shows the comparisons that are not in Appendix A, and from Appendix A those at the order ε².

**Exact forms at v = 3/10, u = 2/5, W = 19/20, K = 1/50. Expansions at p = 1.3, φ = 0.6, with two angular momenta 𝒥₂ = 0.7 and Φ = 0.6. At p = 2.1 the verdicts are the same.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 3.1 | cubic: coefficient of chi^2 | 0.9577381 | 0.9577381 | agrees |
| 3.1 | cubic: coefficient of chi | −0.048605952 | −0.048605952 | agrees |
| 3.1 | cubic: constant term | −0.00047619048 | −0.00047619048 | agrees |
| 3.2 | sum of products of two roots | 0.048605952 | 0.048605952 | agrees |
| 3.2 | χp χm χn | −0.00047619048 | −0.00047619048 | agrees |
| 3.7 | E | 5.4630795 | 5.4630795 | agrees |
| 3.7 | J₁ | 3.4358166 | 3.4358166 | agrees |
| 3.7 | J₂ | 0.84771763 | 0.84771763 | agrees |
| 3.7 | p | 2.4078104 | 2.4078104 | agrees |
| 3.7 | φ | 0.017789643 | 0.017789643 | agrees |
| 4.5 | v₀, p=1.3 | 0.68913499 | 0.68913499 | agrees |
| 4.5 | u₀, p=1.3 | 0.50063868 | 0.50063868 | agrees |
| 4.2 | χp0, p=1.3 | 0.36625059 | 0.36625059 | agrees |
| 4.2 | χp1, p=1.3 | 0.30205572 | 0.30205572 | agrees |
| 4.2 | χp2, p=1.3 | −0.074396517 | −0.074396517 | agrees |
| 4.2 | χm1, p=1.3 | 0.33426512 | 0.33426512 | agrees |
| 4.3 | sin p, p=1.3 | 0.96355819 | 0.96355819 | agrees |
| 4.4 | J₂, p=1.3 | 0.7 | 0.7 | agrees |
| 4.6 | E − J₁, leading term, p=1.3 | 1.398214 | 1.398214 | agrees |
| 4.6 | E − J₁, coefficient of ε, p=1.3 | −0.079179654 | −0.079179654 | agrees |
| 4.7 | ε by J₁, p=1.3 | 1 | 1 | agrees |
| 4.8 | E − J₁, coefficient of ε, p=1.3 | −0.079179654 | −0.079179654 | agrees |
| 4.16 | E − J₁ by Φ, coefficient of ε, p=1.3 | −0.079179654 | −0.079179654 | agrees |
| 4.10 | φ by K₁, χn1, p=1.3 | −27.701612 | −27.701612 | agrees |
| 4.12 | χn1 by Φ, p=1.3 | −0.031985467 | −0.031985467 | agrees |
| 4.14 | K₁ by Φ, Lambda = 1, p=1.3 | 0.054169716 | 0.054169716 | agrees |
| 4.15 | Φ, p=1.3 | 0.6 | 0.6 | agrees |
| p.9 | v₁ by χn1, p=1.3 | −0.10663891 | −0.10663891 | agrees |
| p.9 | v_2 by χn1, p=1.3 | 0.060159983 | 0.060159983 | agrees |
| p.9 | W₁ by χn1, p=1.3 | −0.30227965 | −0.30227965 | agrees |
| p.9 | K₁ by χn1, p=1.3 | 0.062576467 | 0.062576467 | agrees |
| p.9 | u₁, p=1.3 | 0.18855886 | 0.18855886 | agrees |
| p.9 | u₂, p=1.3 | −0.068008235 | −0.068008235 | agrees |
| App.A | one spin: χp20, p=1.3 | 0.18162616 | 0.18162616 | agrees |
| App.A | one spin: χp21, p=1.3 | −0.047451583 | −0.047451584 | agrees |
| App.A | one spin: χm20, p=1.3 | 0.31375452 | 0.31375452 | agrees |
| App.A | one spin: χm21, p=1.3 | −0.050721513 | −0.050721513 | agrees |
| App.A | one spin: χn20, p=1.3 | −0.079587514 | −0.079587514 | agrees |
| App.A | one spin: χn21, p=1.3 | 0.045063264 | 0.045063264 | agrees |
| App.A | one spin: v₂₀, p=1.3 | −0.040745603 | −0.0407456 | agrees |
| App.A | one spin: v₂₁, p=1.3 | 0.045019722 | 0.045019723 | agrees |
| App.A | one spin: u₂₀, p=1.3 | 0.14074383 | 0.14074384 | agrees |
| App.A | one spin: u₂₁, p=1.3 | −0.13234799 | −0.13234799 | agrees |
| App.A | one spin: W₂₀, p=1.3 | −0.26696075 | −0.26696075 | agrees |
| App.A | one spin: W₂₁, p=1.3 | 0.024158729 | 0.024158729 | agrees |
| App.A | one spin: K₂₀, p=1.3 | 0.13809115 | 0.13809115 | agrees |
| App.A | one spin: K₂₁, p=1.3 | −0.057011392 | −0.057011392 | agrees |
| App.A | one spin: χp22, p=1.3 | −0.0002147405 | −0.022330916 | differs |
| App.A | one spin: χp, term ε² log³ε, absent, p=1.3 | 0 | 0.0058623342 | differs |
| App.A | one spin: v₂₂, p=1.3 | −0.0039792609 | 0.0025473808 | differs |
| App.A | one spin: v, term ε² log³ε, absent, p=1.3 | 0 | −0.0036819831 | differs |
| App.A | one spin: u₂₂, p=1.3 | 0.025002262 | 0.049658971 | differs |
| App.A | one spin: u, term ε² log³ε, absent, p=1.3 | 0 | −0.0088930282 | differs |
| 5.3 | E − J₁, leading correction, over ε, p=1.3 | −0.091467768 | −0.091467768 | agrees |
| 5.3 | E − J₁, subleading term over exp(…), p=1.3 | 1409.1574 | −1582.1575 | differs |
| 4.9 | φ = 0: leading correction, over ε, p=1.3 | −0.11082494 | −0.11082494 | agrees |
| 6.1 | φ = 0: Arutyunov et al., subleading term, p=1.3 | −4469.4443 | −4469.4443 | agrees |
| 6.2 | φ = 0: subleading term over exp(…), p=1.3 | 3853.4912 | −4469.4443 | differs |
| 6.2 | φ = 0: explicit eps^2 terms alone, p=1.3 | 3853.4912 | 3853.4912 | agrees |

The subleading term of (5.3) is divided by exp(−4 − 2𝒥₁/sin(p/2)). At ε = 2⁻⁵⁸ it is known to about 15 digits.

## 5. The subleading correction

With s = sin(p/2) the energy is, to this order,

ℰ − 𝒥₁ = 2s (1 − 4 s² cos φ exp(−2 − 𝒥₁/s)) − X exp(−4 − 2𝒥₁/s),

with

X = s³ (20 + 4 cos p + (36 + 44 cos p) cos 2φ)

+ 𝒥₁ s² (8 + 8 cos p + (24 + 40 cos p) cos 2φ) + 8 𝒥₁² s (1 + cos p) cos 2φ.

We obtained the integers by solving linear systems for the coefficients of 1, cos p, cos φ, cos 2φ and their products from the exact solution at six pairs (p, φ), and then tested the formula at two other pairs, to 15 digits. It is therefore a numerical result with exact-looking coefficients, not a derivation.

At φ = 0 it is

X = 8s ((7 + 6 cos p) s² + 2𝒥₁ (2 + 3 cos p) s + 2𝒥₁² cos²(p/2)),

the result (6.1) of Arutyunov, Frolov and Zamaklar [9]. We also compared (6.1) directly with the exact giant magnon, u = K = 0; it agrees to 16 digits. So the discrepancy described in the paper’s conclusions is resolved in favour of the earlier result.

## 6. Where the paper’s expansion fails

The paper writes the terms of order ε² of v, u and χp as polynomials of second degree in log ε. The exact solution needs the third degree.

**The terms with the two highest powers of L = log(ε/16) at order ε²; C = cos p.**

| quantity | correct terms |
|---|---|
| v | cos(p/2) sin²(p/2)/128 × ((−14 − 10C + 12 cos 2φ) L² − 2(1 + C)(1 − cos 2φ) L³) |
| u | sin p sin φ cos φ/64 × ((2C − 4) L² − (1 + C) L³) |
| χp | sin²p/128 × ((4 + 3C − 4 cos 2φ + 3C cos 2φ) L² + (1 + C)(1 − cos 2φ) L³) |

The coefficients v₂₀, v₂₁, u₂₀, u₂₁, χp₂₀ and χp₂₁ of the paper, those without log²ε, agree with the exact solution in powers of log ε. Only v₂₂, u₂₂ and χp₂₂ do not, and the terms with log³ε are missing. The coefficients of W, K, χm and χn have no such terms and agree.

At φ = 0 the cubic terms vanish and all parameters of the paper are right. So the difference between (6.2) and (6.1) arises in the last step, where ε is replaced by 𝒥₁. At φ = 0,

ℰ − 𝒥₁ = 2s − s³ε/2 + (terms of order ε²).

The paper inserts ε = 16 exp(−2 − 𝒥₁/s) everywhere. This is right in the terms of order ε². In −s³ε/2, however, the next order of ε(𝒥₁) is needed too, because it gives another contribution of order ε². The numbers confirm this: the terms of order ε² alone, with the leading value of ε, are equal to (6.2) to 15 digits (last line of Table 1), and the two contributions together give (6.1).

## 7. What Lean 4 certifies

**The theorems of string_reductions.lean that concern this paper. Both are valid.**

| theorem | content |
|---|---|
| subleading_ordinary | X at φ = 0 is the bracket of (6.1), for all p and 𝒥₁ |
| printed_differs | (6.2) and (6.1) are different functions: they differ at p = π, 𝒥₁ = 0 |

**What is assumed.** The expansions and the integers in X are found numerically and are not proved in Lean.

## 8. Limitations

- Agreement with the integrals shows that a formula follows from the metric and the ansatz. It does not test the dual gauge theory.
- The numerical comparison is made at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
- The corrected X was fitted and tested numerically. It has no analytic derivation here.
- The differences, where there are any, have not been discussed with the author.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 9. How to reproduce the results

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
sh comparison/bozhilov/run.sh 1010.5465 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_1010.5465_close_to_magnons/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary 1010.5465: 154 comparisons; printed form agrees in 138,
         differs in 16; of 16 corrected forms 16 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript 1010.5465
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| exact solution | v = 3/10, u = 2/5, W = 19/20, K = 1/50: x0/0 in nr_strings.erl |
| two angular momenta | (p, 𝒥₂, Φ) = (1.3, 0.7, 0.6) and (2.1, 1.6, 1.1): run/2 |
| one angular momentum | (p, φ) = (1.3, 0.6) and (2.1, 1.1): run/2 |
| ε | 2⁻⁵⁰, 2⁻⁵⁸, …, 2⁻⁹⁰: lead/5 and sub/4; 2⁻⁶⁰ in afz/2 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(6.1) p-tilde=0: Arutyunov et al., subleading term, p=1.3
       -4469.444297 -4469.444297 agrees (2.5e-16)
(6.2) p-tilde=0: subleading term over exp(..), p=1.3
       3853.491202 -4469.444297 DIFFERS
       corrected -4469.444297 agrees (2.5e-16)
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

The program is in the folder comparison/bozhilov [25]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

## 10. Conclusion

The leading finite-size corrections of the paper are confirmed. The subleading one is replaced by X above. For the ordinary giant magnon it agrees with Arutyunov, Frolov and Zamaklar.

## References

[1] P. Bozhilov. Close to the Giant Magnons (2010). <https://arxiv.org/abs/1010.5465>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] D. M. Hofman, J. Maldacena. Giant Magnons. J. Phys. A39, 13095 (2006). <https://arxiv.org/abs/hep-th/0604135>

[6] H.-Y. Chen, N. Dorey, K. Okamura. Dyonic Giant Magnons. JHEP 0609, 024 (2006). <https://arxiv.org/abs/hep-th/0605155>

[7] J. Ambjorn, R. A. Janik, C. Kristjansen. Wrapping interactions and a new source of corrections to the spin-chain/string duality. Nucl. Phys. B736, 288 (2006). <https://arxiv.org/abs/hep-th/0510171>

[8] R. A. Janik, T. Lukowski. Wrapping interactions at strong coupling – the giant magnon. Phys. Rev. D76, 126008 (2007). <https://arxiv.org/abs/0708.2208>

[9] G. Arutyunov, S. Frolov, M. Zamaklar. Finite-size Effects from Giant Magnons. Nucl. Phys. B778, 1 (2007). <https://arxiv.org/abs/hep-th/0606126>

[10] D. Astolfi, V. Forini, G. Grignani, G. W. Semenoff. Gauge invariant finite size spectrum of the giant magnon. Phys. Lett. B651, 329 (2007). <https://arxiv.org/abs/hep-th/0702043>

[11] J. A. Minahan, O. O. Sax. Finite size effects for giant magnons on physical strings. Nucl. Phys. B801, 97 (2008). <https://arxiv.org/abs/0801.2064>

[12] B. Ramadanovic, G. W. Semenoff. Finite Size Giant Magnon (2008). <https://arxiv.org/abs/0803.4028>

[13] T. Klose, T. McLoughlin. Interacting finite-size magnons. J. Phys. A41, 285401 (2008). <https://arxiv.org/abs/0803.2324>

[14] Y. Hatsuda, R. Suzuki. Finite-Size Effects for Dyonic Giant Magnons. Nucl. Phys. B800, 349 (2008). <https://arxiv.org/abs/0801.0747>

[15] G. Arutyunov, S. Frolov, J. Russo, A. A. Tseytlin. Spinning strings in AdS₅ × S⁵ and integrable systems. Nucl. Phys. B671, 3 (2003). <https://arxiv.org/abs/hep-th/0307191>

[16] G. Arutyunov, J. Russo, A. A. Tseytlin. Spinning strings in AdS₅ × S⁵: new integrable system relations. Phys. Rev. D69, 086009 (2004). <https://arxiv.org/abs/hep-th/0311004>

[17] M. Kruczenski, J. Russo, A. A. Tseytlin. Spiky strings and giant magnons on S⁵. JHEP 0610, 002 (2006). <https://arxiv.org/abs/hep-th/0607044>

[18] D. V. Bykov, S. Frolov. Giant magnons in TsT-transformed AdS₅ × S⁵. JHEP 0807, 071 (2008). <https://arxiv.org/abs/0805.1070>

[19] C. Ahn, P. Bozhilov. Finite-Size Dyonic Giant Magnons in TsT-transformed AdS₅ × S⁵. JHEP 1007, 048 (2010). <https://arxiv.org/abs/1005.2508>

[20] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[21] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[22] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[23] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[24] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[25] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

