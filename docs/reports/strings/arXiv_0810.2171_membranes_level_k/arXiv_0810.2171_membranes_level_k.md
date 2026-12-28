# Membranes on AdS₄ × S⁷/Z_k, recalculated and checked with Lean 4: the formulas of arXiv:0810.2171

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the membrane configurations on R × S⁷/Z_k that behave like giant magnons and single spikes, published by Ahn and Bozhilov [1]. The reference values are computed in PQCF at more than 390 bits from integrals and from the exact solution at small ε. The dispersion relations with their leading finite-size corrections agree with the paper, and so does the effective tension as a function of the level k and the ’t Hooft coupling. The phases of the finite-size solutions are printed with a factor 2 that must be 1.

**Keywords:** AdS/CFT, giant magnons, strings, finite-size corrections, PQCF, Rust, Lean 4, reproduction, single spikes, complex sine-Gordon, membranes, ABJM theory

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], classical strings with large charges describe operators of the dual field theory at strong coupling. Giant magnons [5], with one or two angular momenta [6], are dual to excitations of a spin chain. The N = 6 Chern-Simons theory [7] at level k describes membranes at a singularity; its predecessors are in [8]. For finite k the dual description is M-theory on AdS₄ × S⁷/Z_k. Membranes whose dispersion relations are those of giant magnons were found in [9] [10], and their reduction to the Neumann-Rosochatius system in [11] [12].

The paper [1] extends the finite-size membranes on R × S⁷ [13] to every level k. In a limit they become strings on R × CP³ [14], for which [15] is a related study. The string on R × S³ is in [16] and [17].

## 2. What is compared

- **Compared**: the effective tension (A.3), against the energy and momenta of the membrane, and its form with λ and k in (4.2); the infinite solutions in Appendix A; the finite-size solution (A.5) with z₊ and z₋, and its phases; the charges and angles of magnon and spike; the dispersion relations (A.9), (A.10), (A.11) and the magnon’s with 𝒥₁(k), 𝒥₂(k) in Section 4.
- **By reading**: that for all six cases in (4.1) the two angular momenta are the combinations 2J_φ/k ± J in (4.2).
- **Not checked**: the reduction of the membrane action in Section 3. That the determinant of the metric leads to the system is used, not derived.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s closed forms. The energy, the angular momenta and the angles are integrals over χ, the square of the cosine of the non-isometric angle, of the densities that follow from the metric and the first integrals. They are computed by tanh-sinh quadrature [18] at more than 390 bits, to a relative accuracy of about 1e-45.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [19]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The system.** With χ = cos²θ and C₂ = 0, the coordinate χ moves between z₋² and z₊². The energy, the angular momenta and the angle are integrals over χ of densities that follow from the action. They are divided into those with |β| &lt; α, giant magnons, and those with |β| > α, single spikes. For phases that contain incomplete elliptic integrals, the derivative with respect to Cξ is compared, which is an algebraic function.

**The expansions.** The conditions on the charges and angles are solved for the parameters of the solution at six values of ε between 2⁻⁵⁰ and 2⁻⁹⁰. A linear system gives the coefficients of ε and ε log ε. Its accuracy is better than 1e-15.

**Lean 4** [20] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [21] and were checked with lean-check [22].

## 4. Results

37 of the 41 comparisons agree with the paper as printed.

**S.: section without equation numbers. Expansions at p = 1.3, 𝒥₂ = 0.7; at p = 0.8, 𝒥₂ = 0.4 the verdicts are the same. lt is the effective coupling (A.3), kt = κ/(2√(1 − r₀²)).**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| App.A.1 | z₊² (magnon) | 0.89705685 | 0.89705685 | agrees |
| App.A.1 | z₋² (magnon) | 0.060681242 | 0.060681242 | agrees |
| A.5 | C (magnon) | 1.6352774 | 1.6352774 | agrees |
| App.A.1 | μ₁′, by Cξ (magnon) | 1.1644653 | 0.58223267 | differs |
| App.A.1 | μ₂′, by Cξ (magnon) | −0.27647866 | −0.13823933 | differs |
| App.A.1 | z₊² (spike) | 0.55043828 | 0.55043828 | agrees |
| App.A.1 | z₋² (spike) | 0.071942671 | 0.071942671 | agrees |
| A.5 | C (spike) | −0.74722702 | −0.74722702 | agrees |
| App.A.1 | μ₁′, by Cξ (spike) | 1.7702732 | 0.88513661 | differs |
| App.A.1 | μ₂′, by Cξ (spike) | 1.8824178 | 0.94120888 | differs |
| A.6 | magnon: E | 5.6471241 | 5.6471241 | agrees |
| A.6 | magnon: J₁ | 3.5965236 | 3.5965236 | agrees |
| A.6 | magnon: J₂ | 0.89038169 | 0.89038169 | agrees |
| A.8 | magnon: p | 2.4402951 | 2.4402951 | agrees |
| App.A.1.2 | spike: E | 6.8458977 | 6.8458977 | agrees |
| App.A.1.2 | spike: J₁ | 1.4468926 | 1.4468926 | agrees |
| App.A.1.2 | spike: J₂ | −0.73112681 | −0.73112681 | agrees |
| App.A.1.2 | spike: Δφ, = −∫f₁′dξ | 5.4699121 | 5.4699121 | agrees |
| App.A | infinite magnon: sin²θ₀ | 0.10714286 | 0.10714286 | agrees |
| App.A | infinite magnon: D₀ | 1.631445 | 1.631445 | agrees |
| App.A | infinite spike: sin²θ₁ | 0.46502976 | 0.46502976 | agrees |
| App.A | infinite spike: D₁ | −0.73665317 | −0.73665317 | agrees |
| A.3 | energy: 2π √((1-r₀²)/lt) E/kt against 1/A | 1.1595547 | 1.1595547 | agrees |
| A.3 | momenta: 2π/√(lt) J/2 against 1/A | 1.1595547 | 1.1595547 | agrees |
| 4.2 | lt/π² = 8λk² {r₀ (1-r₀²) γ}², N=7, k=3 | 99.090432 | 99.090432 | agrees |
| A.11 | spike: E − Δφ, leading term, p=1.3 | 1.3 | 1.3 | agrees |
| A.11 | spike: E − Δφ, coefficient of ε, p=1.3 | 0.13921265 | 0.13921265 | agrees |
| A.10 | spike: E − Δφ by J₁, J₂: leading, p=1.3 | 1.3 | 1.3 | agrees |
| A.10 | spike: E − Δφ by J₁, J₂: ε term, p=1.3 | 0.13921265 | 0.13921265 | agrees |
| A.9 | magnon: E − J₁, leading term, p=1.3 | 1.398214 | 1.398214 | agrees |
| A.9 | magnon: E − J₁, coefficient of ε, p=1.3 | −0.095936311 | −0.095936311 | agrees |
| S.4 | magnon: E − J₁, leading term, p=1.3 | 1.398214 | 1.398214 | agrees |
| S.4 | magnon: E − J₁, coefficient of ε, p=1.3 | −0.095936311 | −0.095936311 | agrees |

The angle of the single spike is compared up to its sign: the printed form is minus the integral of the derivative of the phase over increasing ξ. This is a choice of direction.

## 5. Corrections

In μ₁ and μ₂ in Appendix A.1, between (A.5) and (A.6), the factor 2β/Ã must be β/Ã. This follows from (3.9): the derivative of μ₂ with respect to ξ is βω₂/(Ã² − β²), and that of Cξ is C. The angle (A.8), calculated from the same phase over a whole period, has the factor 2 correctly, because a period contains the way from one turning point to the other twice.

## 6. What Lean 4 certifies

**The theorems of magnon_spikes.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| first_integral | The first integral is (1 − u²)(z₊² − χ)(χ − z₋²) |
| discriminant | The square root in the formula for z₊² and z₋² |
| phase | The form of the phase φ₁, with the factor and the argument of Π |
| spike_angle | The angle in the dispersion relation as a function of 𝒥₁ and 𝒥₂ is p |
| spike_exponent | The exponents of the two forms of the correction are equal |

**What is assumed.** The elliptic integrals and the expansions in ε are checked numerically and not in Lean.

## 7. Limitations

- Agreement with the integrals shows that a formula follows from the metric and the ansatz. It does not test the dual gauge theory.
- The numerical comparison is made at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
- The reduction of the membrane to the one-dimensional system is taken from the paper.
- The differences, where there are any, have not been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 8. How to reproduce the results

### What you need

A Linux machine, x86_64 or aarch64, with git and Docker. The numbers need about 3 GB of disk and 4 GB of memory. The Lean certificates need about 12 GB more disk and 8 GB of memory. No Mathematica, Maple or Python is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
git clone https://github.com/quanterall/erlang-lean4.git
cd pqcf
ls comparison/bozhilov/magnons_spikes.erl examples/lean/certificates/magnon_spikes.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 0810.2171 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_0810.2171_membranes_level_k/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary 0810.2171: 41 comparisons; printed form agrees in 37,
         differs in 4; of 4 corrected forms 4 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript 0810.2171
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| magnon | v = −3/10, u = 2/5, w = 19/20: magnon/0 in magnons_spikes.erl |
| spike | v = 8/5, u = 2/5, w = 37/100: spike/0 |
| where | v = β/α, u = ω₂/ω₁, w = (κ/ω₁)², α = 7/10: al/0, ω₁ = 6/5: o1/0 |
| expansions | (p, 𝒥₂) = (1.3, 0.7) and (0.8, 0.4): points/0; ε = 2⁻⁵⁰ to 2⁻⁹⁰ |
| tension | r₀ = 3/5, γ = 2, N = 7, k = 3 and others: tension/1 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
App.A.1 mu_2', derivative with respect to C xi (spike)
       1.882417759 0.9412088795 DIFFERS
       corrected 0.9412088795 agrees (1.0e-99)
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  magnon_spikes.lean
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

The program is in the folder comparison/bozhilov [23]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

## 9. Conclusion

The dispersion relations of these membranes for every level k, with their leading finite-size corrections, are confirmed.

## References

[1] C. Ahn, P. Bozhilov. M2-brane Perspective on N=6 Super Chern-Simons Theory at Level k. JHEP 0812, 049 (2008). <https://arxiv.org/abs/0810.2171>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] D. M. Hofman, J. Maldacena. Giant Magnons. J. Phys. A39, 13095 (2006). <https://arxiv.org/abs/hep-th/0604135>

[6] H.-Y. Chen, N. Dorey, K. Okamura. Dyonic Giant Magnons. JHEP 0609, 024 (2006). <https://arxiv.org/abs/hep-th/0605155>

[7] O. Aharony, O. Bergman, D. L. Jafferis, J. Maldacena. N=6 superconformal Chern-Simons-matter theories, M2-branes and their gravity duals. JHEP 0810, 091 (2008). <https://arxiv.org/abs/0806.1218>

[8] J. Bagger, N. Lambert. Gauge Symmetry and Supersymmetry of Multiple M2-Branes. Phys. Rev. D77, 065008 (2008). <https://arxiv.org/abs/0711.0955>

[9] P. Bozhilov, R. C. Rashkov. Magnon-Like Dispersion Relation from M-Theory. Nucl. Phys. B768, 193 (2007). <https://arxiv.org/abs/hep-th/0607116>

[10] P. Bozhilov. A note on two-spin magnon-like energy-charge relations from M-theory viewpoint (2006). <https://arxiv.org/abs/hep-th/0612175>

[11] P. Bozhilov. Neumann and Neumann-Rosochatius integrable systems from membranes on AdS₄ × S⁷. JHEP 0708, 073 (2007). <https://arxiv.org/abs/0704.3082>

[12] P. Bozhilov, R. C. Rashkov. On the multi-spin magnon and spike solutions from membranes. Nucl. Phys. B794, 429 (2008). <https://arxiv.org/abs/0708.0325>

[13] C. Ahn, P. Bozhilov. Finite-size effects of Membranes on AdS₄ × S⁷. JHEP 0808, 054 (2008). <https://arxiv.org/abs/0807.0566>

[14] C. Ahn, P. Bozhilov, R. C. Rashkov. Neumann-Rosochatius integrable system for strings on AdS₄ × CP³. JHEP 0809, 017 (2008). <https://arxiv.org/abs/0807.3134>

[15] T. Lukowski, O. O. Sax. Finite size giant magnons in the SU(2) x SU(2) sector of AdS₄ × CP³. JHEP 0812, 073 (2008). <https://arxiv.org/abs/0810.1246>

[16] Y. Hatsuda, R. Suzuki. Finite-Size Effects for Dyonic Giant Magnons. Nucl. Phys. B800, 349 (2008). <https://arxiv.org/abs/0801.0747>

[17] C. Ahn, P. Bozhilov. Finite-size Effects for Single Spike. JHEP 0807, 105 (2008). <https://arxiv.org/abs/0806.1085>

[18] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[19] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[20] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[21] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[22] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[23] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

