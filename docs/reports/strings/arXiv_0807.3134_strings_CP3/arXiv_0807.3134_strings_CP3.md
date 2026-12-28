# Strings on AdS₄ × CP³ and the Neumann-Rosochatius system, recalculated and checked with Lean 4: the formulas of arXiv:0807.3134

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the giant magnons and single spikes with two angular momenta on R × CP³ published by Ahn, Bozhilov and Rashkov [1]. The reference values are computed in PQCF at more than 390 bits from integrals and from the exact solution at small ε. The dispersion relations of both, with their leading finite-size corrections, agree with the paper. The energy of the giant magnon is printed with a factor 2 too much; the formula for the spike is right. A factor 2 has to be removed from the phase of the solutions. In the appendix, κ must be replaced by κ/2 in the parameters of the single spike.

**Keywords:** AdS/CFT, giant magnons, strings, finite-size corrections, PQCF, Rust, Lean 4, reproduction, single spikes, complex sine-Gordon, ABJM theory

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], classical strings with large charges describe operators of the dual field theory at strong coupling. Giant magnons [5], with one or two angular momenta [6], are dual to excitations of a spin chain. The string dual of the N = 6 Chern-Simons theory [7] is a string on AdS₄ × CP³ [8]. The theory is believed to be integrable [9] [10] [11]. Giant magnons on CP³ with one angular momentum on each of two spheres are in [12], with finite-size corrections in [13]; see also [14] and [15].

The paper [1] reduces the string on R × CP³ to the Neumann-Rosochatius system [16] [17] [18] with two more conditions. It finds giant magnons and single spikes with two angular momenta, and their finite-size corrections. They agree with those on R × S³ [19] [20] after a change of units.

## 2. What is compared

- **Compared**: the first integral and C₁ in Section 3.1; the solution (3.2) with z₊ and z₋, and its phases; z₊ at infinite size; the charges and angles of Sections 3.3.1 and 3.3.2; both dispersion relations with their corrections, whose leading terms are (3.4) and the relation before (3.9); the parameters of magnon and spike in the appendix, (A.4) and (A.5).
- **Not checked**: the rest of the appendix, on more general strings.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s closed forms. The energy, the angular momenta and the angles are integrals over χ, the square of the cosine of the non-isometric angle, of the densities that follow from the metric and the first integrals. They are computed by tanh-sinh quadrature [21] at more than 390 bits, to a relative accuracy of about 1e-45.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [22]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The system.** With χ = cos²θ and C₂ = 0, the coordinate χ moves between z₋² and z₊². The energy, the angular momenta and the angle are integrals over χ of densities that follow from the action. They are divided into those with |β| &lt; α, giant magnons, and those with |β| > α, single spikes. For phases that contain incomplete elliptic integrals, the derivative with respect to Cξ is compared, which is an algebraic function.

**The expansions.** The conditions on the charges and angles are solved for the parameters of the solution at six values of ε between 2⁻⁵⁰ and 2⁻⁹⁰. A linear system gives the coefficients of ε and ε log ε. Its accuracy is better than 1e-15.

**Lean 4** [23] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [24] and were checked with lean-check [25].

## 4. Results

32 of the 37 comparisons agree with the paper as printed.

**S.: section without equation numbers. Expansions at p = 1.3, 𝒥₂ = 0.7; at p = 0.8, 𝒥₂ = 0.4 the verdicts are the same.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| S.3.1 | θ′² (magnon) | 0.6084954 | 0.6084954 | agrees |
| S.3.1 | C₁ (magnon) | 0.1197 | 0.1197 | agrees |
| S.3.1 | θ′² (spike) | 0.082764331 | 0.082764331 | agrees |
| S.3.1 | C₁ (spike) | −0.24864 | −0.24864 | agrees |
| S.3.1 | z₊² (magnon) | 0.89705685 | 0.89705685 | agrees |
| S.3.1 | z₋² (magnon) | 0.060681242 | 0.060681242 | agrees |
| 3.2 | C (magnon) | 1.6352774 | 1.6352774 | agrees |
| S.3.1 | f₁′, by Cξ (magnon) | 1.5100637 | 0.58223267 | differs |
| S.3.1 | f₂′, by Cξ (magnon) | −0.13823933 | −0.13823933 | agrees |
| S.3.1 | z₊² (spike) | 0.55043828 | 0.55043828 | agrees |
| S.3.1 | z₋² (spike) | 0.071942671 | 0.071942671 | agrees |
| 3.2 | C (spike) | −0.74722702 | −0.74722702 | agrees |
| S.3.1 | f₁′, by Cξ (spike) | −0.58274899 | 0.88513661 | differs |
| S.3.1 | f₂′, by Cξ (spike) | 0.94120888 | 0.94120888 | agrees |
| 3.5 | magnon: E | 11.294248 | 5.6471241 | differs |
| 3.5 | magnon: J₁ | 3.5965236 | 3.5965236 | agrees |
| 3.5 | magnon: J₂ | 0.89038169 | 0.89038169 | agrees |
| 3.7 | magnon: p | 2.4402951 | 2.4402951 | agrees |
| S.3.3.2 | spike: E | 6.8458977 | 6.8458977 | agrees |
| S.3.3.2 | spike: J₁ | 1.4468926 | 1.4468926 | agrees |
| S.3.3.2 | spike: J₂ | −0.73112681 | −0.73112681 | agrees |
| S.3.3.2 | spike: Δφ, = −∫f₁′dξ | 5.4699121 | 5.4699121 | agrees |
| S.3.2 | z₊² at infinite size (magnon) | 0.89285714 | 0.89285714 | agrees |
| S.3.2 | z₊² at infinite size (spike) | 0.53497024 | 0.53497024 | agrees |
| App.A | magnon, κ/2 = ω: first constraint, left/right | 1 | 1 | agrees |
| App.A | magnon, κ/2 = ω: second constraint | 1 | 1 | agrees |
| App.A | spike, κ = 2C: first constraint, left/right | 0.25 | 1 | differs |
| App.A | spike, κ = 2C: second constraint | 0.25 | 1 | differs |
| App.A | spike: β = -2 ω C/κ^2 | −3 | −3 | agrees |
| 3.9 | spike: E − Δφ, leading term, p=1.3 | 1.3 | 1.3 | agrees |
| 3.9 | spike: E − Δφ, coefficient of ε, p=1.3 | 0.13921265 | 0.13921265 | agrees |
| 3.8 | magnon: E − J₁, leading term, p=1.3 | 1.398214 | 1.398214 | agrees |
| 3.8 | magnon: E − J₁, coefficient of ε, p=1.3 | −0.095936311 | −0.095936311 | agrees |

The angle of the single spike is compared up to its sign: the printed form is minus the integral of the derivative of the phase over increasing ξ. This is a choice of direction.

## 5. Corrections

**Formulas that differ from the reference, and what replaces them.**

| place | printed | correct |
|---|---|---|
| ℰ of the magnon, before (3.5) | 2κ(1 − β²/α²) … | κ(1 − β²/α²) … |
| f₁ in Section 3.1, before (3.3) | 2(κ/2)²/ω₁² in front of Π | (κ/2)²/ω₁² |
| (A.5), the spike | κ = 2C, β = −2ωC/κ² | κ/2 = 2C, β = −2ωC/(κ/2)²; the last form β = −ω/(2C) is right |

The definition (2.16) gives ℰ = (κ/2)∫dξ/α, and the integral is 2|1 − β²/α²| K/(ω₁ z₊ √(1 − ω₂²/ω₁²)), for the magnon as for the spike. The paper’s dispersion relation follows from the corrected form.

In (A.10) the left side should be the square of dζ/dξ, as for every Weierstrass function. We saw this in reading and did not check that part further.

## 6. What Lean 4 certifies

**The theorems of magnon_spikes.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| first_integral | The first integral is (1 − u²)(z₊² − χ)(χ − z₋²) |
| discriminant | The square root in the formula for z₊² and z₋² |
| phase | The form of the phase φ₁, with the factor and the argument of Π |
| spike_angle | The angle in the dispersion relation as a function of 𝒥₁ and 𝒥₂ is p |

**What is assumed.** The elliptic integrals and the expansions in ε are checked numerically and not in Lean.

## 7. Limitations

- Agreement with the integrals shows that a formula follows from the metric and the ansatz. It does not test the dual gauge theory.
- The numerical comparison is made at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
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
sh comparison/bozhilov/run.sh 0807.3134 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_0807.3134_strings_CP3/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary 0807.3134: 37 comparisons; printed form agrees in 32,
         differs in 5; of 6 corrected forms 6 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript 0807.3134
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
| spike of the appendix | ω = 6/5, C = 1/5: spiky/0 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(3.5) magnon: E 11.29424814 5.647124071 DIFFERS
       corrected 5.647124071 agrees (3.4e-47)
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

The program is in the folder comparison/bozhilov [26]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

## 9. Conclusion

The dispersion relations of dyonic giant magnons and single spikes on R × CP³, with their leading finite-size corrections, are confirmed.

## References

[1] C. Ahn, P. Bozhilov, R. C. Rashkov. Neumann-Rosochatius integrable system for strings on AdS₄ × CP³. JHEP 0809, 017 (2008). <https://arxiv.org/abs/0807.3134>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] D. M. Hofman, J. Maldacena. Giant Magnons. J. Phys. A39, 13095 (2006). <https://arxiv.org/abs/hep-th/0604135>

[6] H.-Y. Chen, N. Dorey, K. Okamura. Dyonic Giant Magnons. JHEP 0609, 024 (2006). <https://arxiv.org/abs/hep-th/0605155>

[7] O. Aharony, O. Bergman, D. L. Jafferis, J. Maldacena. N=6 superconformal Chern-Simons-matter theories, M2-branes and their gravity duals. JHEP 0810, 091 (2008). <https://arxiv.org/abs/0806.1218>

[8] G. Arutyunov, S. Frolov. Superstrings on AdS₄ × CP³ as a Coset Sigma-model. JHEP 0809, 129 (2008). <https://arxiv.org/abs/0806.4940>

[9] J. A. Minahan, K. Zarembo. The Bethe ansatz for superconformal Chern-Simons. JHEP 0809, 040 (2008). <https://arxiv.org/abs/0806.3951>

[10] N. Gromov, P. Vieira. The all loop AdS₄/CFT₃ Bethe ansatz. JHEP 0901, 016 (2009). <https://arxiv.org/abs/0807.0777>

[11] C. Ahn, R. I. Nepomechie. N=6 super Chern-Simons theory S-matrix and all-loop Bethe ansatz equations. JHEP 0809, 010 (2008). <https://arxiv.org/abs/0807.1924>

[12] G. Grignani, T. Harmark, M. Orselli. The SU(2) x SU(2) sector in the string dual of N=6 superconformal Chern-Simons theory. Nucl. Phys. B810, 115 (2009). <https://arxiv.org/abs/0806.4959>

[13] G. Grignani, T. Harmark, M. Orselli, G. W. Semenoff. Finite size Giant Magnons in the string dual of N=6 superconformal Chern-Simons theory. JHEP 0812, 008 (2008). <https://arxiv.org/abs/0807.0205>

[14] I. Shenderovich. Giant magnons in AdS₄/CFT₃: dispersion, quantization and finite--size corrections (2008). <https://arxiv.org/abs/0807.2861>

[15] T. Lukowski, O. O. Sax. Finite size giant magnons in the SU(2) x SU(2) sector of AdS₄ × CP³. JHEP 0812, 073 (2008). <https://arxiv.org/abs/0810.1246>

[16] G. Arutyunov, S. Frolov, J. Russo, A. A. Tseytlin. Spinning strings in AdS₅ × S⁵ and integrable systems. Nucl. Phys. B671, 3 (2003). <https://arxiv.org/abs/hep-th/0307191>

[17] G. Arutyunov, J. Russo, A. A. Tseytlin. Spinning strings in AdS₅ × S⁵: new integrable system relations. Phys. Rev. D69, 086009 (2004). <https://arxiv.org/abs/hep-th/0311004>

[18] M. Kruczenski, J. Russo, A. A. Tseytlin. Spiky strings and giant magnons on S⁵. JHEP 0610, 002 (2006). <https://arxiv.org/abs/hep-th/0607044>

[19] Y. Hatsuda, R. Suzuki. Finite-Size Effects for Dyonic Giant Magnons. Nucl. Phys. B800, 349 (2008). <https://arxiv.org/abs/0801.0747>

[20] C. Ahn, P. Bozhilov. Finite-size Effects for Single Spike. JHEP 0807, 105 (2008). <https://arxiv.org/abs/0806.1085>

[21] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[22] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[23] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[24] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[25] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[26] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

