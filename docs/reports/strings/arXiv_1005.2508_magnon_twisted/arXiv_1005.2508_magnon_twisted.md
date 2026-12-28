# Finite-size dyonic giant magnons in TsT-transformed AdS₅ × S⁵, recalculated and checked with Lean 4: the formulas of arXiv:1005.2508

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the finite-size giant magnons with two angular momenta and twisted boundary conditions, which describe strings on the TsT-transformed AdS₅ × S⁵ background, published by Ahn and Bozhilov [1]. The reference values are integrals computed in PQCF at more than 390 bits. The dispersion relation with its leading finite-size correction agrees with the paper, and so do the energy, the angular momenta, the momentum and nearly all expansion coefficients. We determine the constant Λ, which the paper leaves open: it is 1/2 in the appendix. Three misprints are corrected: j² for u²j² in the cubic on page 6, a factor 2 in the twist angle δ, and sin²p for sin³p in one coefficient. Lean 4 proves the first and the last.

**Keywords:** AdS/CFT, giant magnons, dispersion relation, finite-size corrections, PQCF, Rust, Lean 4, reproduction, TsT transformation, twisted boundary conditions

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], giant magnons [5] are the strings dual to the elementary excitations of the spin chain. Bound states of them carry a second angular momentum [6] [7]. At finite size the dispersion relation has exponentially small corrections [8]. The Lunin-Maldacena background [9] is dual to a marginal deformation of the gauge theory [10]. It is obtained by TsT transformations [11], and strings on it can be described as strings on the undeformed background with twisted boundary conditions [12]. Bykov and Frolov used this to find the finite-size giant magnon with one angular momentum [13]. The paper [1] extends their result to two angular momenta. The strings are described by the Neumann-Rosochatius system, an integrable reduction of the string equations [14] [15].

## 2. What is compared

The paper’s v with a tilde is written v* in this report.

- **Compared**: the coefficients of the cubic above (3.11); the energy, the angular momenta, the momentum p and the twist δ, (4.1); the leading parameters (4.3) and (4.4); all expansion coefficients of Appendix A: of v, v*, ω and ν, A₂₁ and χn₁; ε on page 9; the relation (4.5) between δ and the angle Φ; the dispersion relation (4.6).
- **Not checked**: the action on the deformed background and the map to twisted boundary conditions, and the results of [13] quoted in Section 2.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s closed forms. The energy, the angular momenta and the angles are integrals over χ, the square of the cosine of the non-isometric angle, of the densities that follow from the metric and the first integrals. They are computed by tanh-sinh quadrature [16] at more than 390 bits, to a relative accuracy of about 1e-45.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [17]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The expansions.** At ε = 2⁻⁶⁰, about 1e-18, the conditions on the charges and the momentum are solved for the parameters of the solution. The coefficient of ε is the exact value minus the leading term, divided by ε. The next order changes it by about 1e-14, relative to its size, or less.

**Lean 4** [18] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [19] and were checked with lean-check [20].

## 4. Results

30 of the 36 comparisons agree with the paper, with Λ = 1/2 in the appendix. The other six come from four formulas and agree after correction.

**Exact forms at v = 3/10, u = 2/5, w² = 19/20, K = uvj = 1/50; expansions at p = 1.3, 𝒥₂ = 0.7, Φ = 0.6. At p = 2.1, 𝒥₂ = 1.6, Φ = 1.1 the verdicts are the same. “App.A” is Appendix A.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| p.6 | cubic: coefficient of chi^2 | 0.9577381 | 0.9577381 | agrees |
| p.6 | cubic: coefficient of chi | −0.046105952 | −0.048605952 | differs |
| p.6 | cubic: constant term | −0.00047619048 | −0.00047619048 | agrees |
| 4.1 | E | 5.4630795 | 5.4630795 | agrees |
| 4.1 | J₁ | 3.4358166 | 3.4358166 | agrees |
| 4.1 | J₂ | 0.84771763 | 0.84771763 | agrees |
| 4.1 | p | 2.4078104 | 2.4078104 | agrees |
| 4.1 | δ | 0.0088948217 | 0.017789643 | differs |
| 4.4 | v₀, p=1.3 | 0.68913499 | 0.68913499 | agrees |
| 4.4 | ν₀, p=1.3 | 0.50063868 | 0.50063868 | agrees |
| 4.3 | sin p, p=1.3 | 0.96355819 | 0.96355819 | agrees |
| 4.3 | J₂, p=1.3 | 0.7 | 0.7 | agrees |
| App.A | v: coefficient of ε, p=1.3 | −0.19938877 | −0.19938877 | agrees |
| App.A | v*: coefficient of ε, p=1.3 | −2.1375494 | −2.1457481 | differs |
| App.A | ω₁, p=1.3 | 0.114589 | 0.114589 | agrees |
| App.A | ν: coefficient of ε, p=1.3 | −3.3443782 | −3.3443782 | agrees |
| App.A | A₂₁, p=1.3 | −0.078605377 | −0.078605377 | agrees |
| App.A | χn1, p=1.3 | −0.031985467 | −0.031985467 | agrees |
| p.9 | ε/ε(J₁,J₂,p), p=1.3 | 1 | 1 | agrees |
| 4.5 | δ by Φ, J₁, J₂, p=1.3 | −14.307284 | −28.614567 | differs |
| 4.6 | E − J₁, leading term, p=1.3 | 1.398214 | 1.398214 | agrees |
| 4.6 | E − J₁, coefficient of ε, p=1.3 | −0.079179654 | −0.079179654 | agrees |

## 5. Corrections

**Formulas that differ from the reference, and what replaces them.**

| eq. | printed | correct |
|---|---|---|
| above (3.11) | v²{(w² − u²j)² − j²} in the coefficient of χ | v²{(w² − u²j)² − u²j²} |
| (4.1), δ | the factor 2κ̃v in front | 4κ̃v |
| (4.5) | 𝒥₂(…) sin p / 2 and ΛΦ | 𝒥₂(…) sin p and Φ |
| App. A, v* at order ε | (1 + log 16 cos Φ)(sin²p + sin 2p) | (1 + log 16 cos Φ)(sin³p + sin 2p) |

**The constant Λ.** The paper introduces Λ as a constant that does not depend on Φ, and does not give its value. The exact solution fixes it: with Λ = 1/2 the coefficients of v, ω, ν and A₂₁ agree with the solution to 16 digits or more, and with Λ = 1 they do not. The value is connected with the misprint in δ. If δ is taken with the printed factor, half the true one, then (4.5) holds as printed with Λ = 1/2. With the correct δ both sides are doubled, which gives the form in the table.

The authors’ later paper [21] says in a footnote that Λ = 1 and that the factor 1/2 in (4.5) is a misprint. For (4.5) this is the same as our correction. In the appendix, however, Λ = 1/2 is needed.

The dispersion relation (4.6) does not contain Λ and is right as printed.

## 6. What Lean 4 certifies

**The theorems of magnon_dispersion.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| cubic_1005 | The cubic follows from the energy constraint with u²j², for all v, u, w, j; the printed coefficient differs by −v²j²(1 − u²) |
| vt1_bracket | −2 sin p + sin³p + sin 2p = −8 cos(p/2) sin⁵(p/2), the form of the coefficient of v* at 𝒥₂ = 0 that the solution requires |

**What is assumed.** The elliptic forms, the expansions and the value of Λ are checked numerically and not in Lean.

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
sh comparison/bozhilov/run.sh 1005.2508 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_1005.2508_magnon_twisted/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary 1005.2508: 36 comparisons; printed form agrees in 30,
         differs in 6; of 6 corrected forms 6 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript 1005.2508
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| exact solution | v = 3/10, u = 2/5, W = 19/20, K = 1/50: x0/0 in magnons_fs.erl |
| expansions | p = 1.3, J = 0.7, Φ = 0.6 and p = 2.1, J = 1.6, Φ = 1.1, with J the finite angular momentum in the units of [@1005.2508]: points/0; ε = 2⁻⁶⁰: eps/0 |
| constant Λ | 1/2: in run/2 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(4.1) delta 0.008894821665 0.01778964333 DIFFERS
       corrected 0.01778964333 agrees (2.4e-45)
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

The program is in the folder comparison/bozhilov [22]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

## 9. Conclusion

The dispersion relation of finite-size dyonic giant magnons with twisted boundary conditions is confirmed. The open constant is 1/2, and three misprints in intermediate formulas are corrected.

## References

[1] C. Ahn, P. Bozhilov. Finite-Size Dyonic Giant Magnons in TsT-transformed AdS₅ × S⁵. JHEP 1007, 048 (2010). <https://arxiv.org/abs/1005.2508>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] D. M. Hofman, J. Maldacena. Giant Magnons. J. Phys. A39, 13095 (2006). <https://arxiv.org/abs/hep-th/0604135>

[6] H.-Y. Chen, N. Dorey, K. Okamura. Dyonic Giant Magnons. JHEP 0609, 024 (2006). <https://arxiv.org/abs/hep-th/0605155>

[7] N. Dorey. Magnon Bound States and the AdS/CFT Correspondence. J. Phys. A39, 13119 (2006). <https://arxiv.org/abs/hep-th/0604175>

[8] G. Arutyunov, S. Frolov, M. Zamaklar. Finite-size Effects from Giant Magnons. Nucl. Phys. B778, 1 (2007). <https://arxiv.org/abs/hep-th/0606126>

[9] O. Lunin, J. Maldacena. Deforming field theories with U(1) × U(1) global symmetry and their gravity duals. JHEP 0505, 033 (2005). <https://arxiv.org/abs/hep-th/0502086>

[10] R. G. Leigh, M. J. Strassler. Exactly Marginal Operators and Duality in Four Dimensional N=1 Supersymmetric Gauge Theory. Nucl. Phys. B447, 95 (1995). <https://arxiv.org/abs/hep-th/9503121>

[11] S. Frolov. Lax Pair for Strings in Lunin-Maldacena Background. JHEP 0505, 069 (2005). <https://arxiv.org/abs/hep-th/0503201>

[12] L. F. Alday, G. Arutyunov, S. Frolov. Green-Schwarz Strings in TsT-transformed backgrounds. JHEP 0606, 018 (2006). <https://arxiv.org/abs/hep-th/0512253>

[13] D. V. Bykov, S. Frolov. Giant magnons in TsT-transformed AdS₅ × S⁵. JHEP 0807, 071 (2008). <https://arxiv.org/abs/0805.1070>

[14] G. Arutyunov, S. Frolov, J. Russo, A. A. Tseytlin. Spinning strings in AdS₅ × S⁵ and integrable systems. Nucl. Phys. B671, 3 (2003). <https://arxiv.org/abs/hep-th/0307191>

[15] G. Arutyunov, J. Russo, A. A. Tseytlin. Spinning strings in AdS₅ × S⁵: new integrable system relations. Phys. Rev. D69, 086009 (2004). <https://arxiv.org/abs/hep-th/0311004>

[16] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[17] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[18] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[19] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[20] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[21] C. Ahn, P. Bozhilov. Finite-size Giant Magnons on AdS₄ × CP³_γ (2011). <https://arxiv.org/abs/1106.3686>

[22] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

