# Finite-size effects for the single spike, recalculated and checked with Lean 4: the formulas of arXiv:0806.1085

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the finite-size giant magnons and single spikes on R × S² and R × S³ published by Ahn and Bozhilov [1]. The reference values are computed in PQCF at more than 390 bits from integrals and from the exact solution at small ε. The main result, the leading finite-size correction to the relation between the energy and the angle of a single spike with one or two angular momenta, agrees with the paper. So do all charges, all expansion coefficients and the map to the complex sine-Gordon system. Corrections are needed for the phases of the finite-size solutions: a factor 2, the sign convention of the elliptic integral of the third kind, and a prefactor. One square is missing in the energy of the magnon.

**Keywords:** AdS/CFT, giant magnons, strings, finite-size corrections, PQCF, Rust, Lean 4, reproduction, single spikes, complex sine-Gordon

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], classical strings with large charges describe operators of the dual field theory at strong coupling. Giant magnons [5], with one or two angular momenta [6], are dual to excitations of a spin chain. Single spikes [7] [8] wind around the equator infinitely many times, with one spike [9]. They are related to the large-winding sector [10] and have been studied beyond the classical level in [11]. The finite-size correction for giant magnons was found in [12] and studied further in [13] [14] [15]; the one with two angular momenta is in [16].

The paper [1] uses the reduction to the Neumann-Rosochatius system [17] [18] [19] to calculate the correction for the single spike. It also gives the map from all these solutions to the complex sine-Gordon system [20].

## 2. What is compared

- **Compared**: the map to the complex sine-Gordon system, (3.9) to (3.14) and (A.1), also for C₂ ≠ 0; the solutions and charges for one angular momentum in Section 4.1, their form in v and ε, the expansions and both dispersion relations; the same for two angular momenta in Section 4.2; the dispersion relation of the dyonic magnon quoted there; the infinite solutions in Appendix A; all expansions in Appendix B.
- **Not checked**: the identification with the solutions of three other papers at the end of Appendix A, and the length of the spike in Section 4.1.2.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s closed forms. The energy, the angular momenta and the angles are integrals over χ, the square of the cosine of the non-isometric angle, of the densities that follow from the metric and the first integrals. They are computed by tanh-sinh quadrature [21] at more than 390 bits, to a relative accuracy of about 1e-45.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [22]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The system.** With χ = cos²θ and C₂ = 0, the coordinate χ moves between z₋² and z₊². The energy, the angular momenta and the angle are integrals over χ of densities that follow from the action. They are divided into those with |β| &lt; α, giant magnons, and those with |β| > α, single spikes. For phases that contain incomplete elliptic integrals, the derivative with respect to Cξ is compared, which is an algebraic function.

**The expansions.** The conditions on the charges and angles are solved for the parameters of the solution at six values of ε between 2⁻⁵⁰ and 2⁻⁹⁰. A linear system gives the coefficients of ε and ε log ε. Its accuracy is better than 1e-15.

**Lean 4** [23] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [24] and were checked with lean-check [25].

## 4. Results

126 of the 136 comparisons agree with the paper as printed. The table leaves out the expansion coefficients of Appendix B, which all agree.

**S.: section without equation numbers. X = sin²(φ/2). Expansions at p = 1.3, 𝒥₂ = 0.7; at p = 0.8, 𝒥₂ = 0.4 the verdicts are the same.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 3.9 | √(-G)/R^2, θ: cos²θ = 3/10 | 0.31964835 | 0.31964835 | agrees |
| A.1 | 4M^2/(alpha^2 - β²) check, C₂ ≠ 0 (magnon si | 4.802014e−119 | 0 | agrees |
| A.1 | Cφ, C₂ ≠ 0 (magnon side) | 32.308136 | 32.308136 | agrees |
| A.1 | A²/β², C₂ ≠ 0 (magnon side) | 18.505287 | 18.505287 | agrees |
| A.1 | C²χ, C₂ ≠ 0 (magnon side) | 0.0097817317 | 0.0097817317 | agrees |
| A.1 | 4M^2/(alpha^2 - β²) check, C₂ ≠ 0 (spike sid | 1.2779553e−118 | 0 | agrees |
| A.1 | Cφ, C₂ ≠ 0 (spike side) | −16.161575 | −16.161575 | agrees |
| A.1 | A²/β², C₂ ≠ 0 (spike side) | −9.4437249 | −9.4437249 | agrees |
| A.1 | C²χ, C₂ ≠ 0 (spike side) | 0.04062303 | 0.04062303 | agrees |
| 3.10 | infinite magnon: Cφ | 28.241191 | 28.241191 | agrees |
| 3.10 | infinite magnon: A² | 0.67378819 | 0.67378819 | agrees |
| 3.12 | infinite spike: Cφ | −16.024635 | −16.024635 | agrees |
| 3.12 | infinite spike: A² | −11.675493 | −11.675493 | agrees |
| 3.12 | infinite spike: C²χ | 0.029278347 | 0.029278347 | agrees |
| 4.11 | X, sn² = 3/10 (magnon) | 0.26981101 | 0.26981101 | agrees |
| S.4.2 | D (magnon) | 0.38521616 | 0.38521616 | agrees |
| S.4.2 | n (magnon) | −0.99861805 | 0.99861805 | differs |
| 4.11 | X, sn² = 3/10 (spike) | 0.092056238 | 0.092056238 | agrees |
| S.4.2 | D (spike) | 0.053542244 | 0.053542244 | agrees |
| S.4.2 | n (spike) | 2.3977325 | −2.3977325 | differs |
| A.2 | θ′², cos²θ = 3/10 | 0.77883863 | 0.77883863 | agrees |
| 4.1 | cos(θmin)² | 0.05 | 0.05 | agrees |
| 4.1 | C | 1.8014975 | 1.8014975 | agrees |
| 4.1 | m | 0.94532531 | 0.94532531 | agrees |
| 4.2 | cos(θmax)² | 0.9145 | 0.9145 | agrees |
| S.4.1.1 | magnon: df₁/dξ, sn² = 2/5 | −0.046751526 | 0.018684313 | differs |
| 4.4 | magnon: X, sn² = 2/5 | 0.016646963 | 0.016646963 | agrees |
| S.4.1.1 | magnon: E | 5.3151828 | 5.3151828 | agrees |
| S.4.1.1 | magnon: J | 3.4433747 | 3.4433747 | agrees |
| S.4.1.1 | magnon: E − J | 1.8542253 | 1.8718081 | differs |
| S.4.1.1 | magnon: p | 2.4949786 | 2.4949786 | agrees |
| S.4.1.1 | magnon: E by v, ε | 5.3151828 | 5.3151828 | agrees |
| S.4.1.1 | magnon: J by v, ε | 3.4433747 | 3.4433747 | agrees |
| S.4.1.1 | magnon: E − J by v, ε | 1.8718081 | 1.8718081 | agrees |
| S.4.1.1 | magnon: p by v, ε | 2.4949786 | 2.4949786 | agrees |
| 4.5 | spike: cos(θmax)² | 0.63 | 0.63 | agrees |
| 4.5 | spike: C | 0.87222571 | 0.87222571 | agrees |
| 4.5 | spike: m | 0.91619048 | 0.91619048 | agrees |
| S.4.1.2 | spike: df₁/dξ over C, sn² = 3/10 | 1.773307 | −0.64264259 | differs |
| S.4.1.2 | spike: E, one spin | 6.3637093 | 6.3637093 | agrees |
| S.4.1.2 | spike: J, one spin | 1.3781661 | 1.3781661 | agrees |
| S.4.1.2 | spike: Δφ, = −∫f₁′dξ | 4.8370134 | 4.8370134 | agrees |
| S.4.1.2 | spike: E by v, ε | 6.3637093 | 6.3637093 | agrees |
| S.4.1.2 | spike: J by v, ε | 1.3781661 | 1.3781661 | agrees |
| S.4.1.2 | spike: Δφ by v, ε | 4.8370134 | 4.8370134 | agrees |
| S.4.1.2 | spike: E − Δφ by v, ε | 1.5266958 | 1.5266958 | agrees |
| App.A.2 | infinite magnon, one spin: df₁/dξ, tanh = 3/5 | −0.78817734 | 0.78817734 | differs |
| App.A.3 | infinite magnon: sin²θ₀ | 0.10714286 | 0.10714286 | agrees |
| App.A.3 | infinite magnon: C | 1.631445 | 1.631445 | agrees |
| App.A.2 | infinite spike, one spin: C | 0.8578294 | 0.8578294 | agrees |
| App.A.2 | infinite spike, one spin: df₁/dξ, tanh = 3/5 | −0.6323185 | −0.6323185 | agrees |
| App.A.3 | infinite spike: df₁/dξ, tanh = 3/5 | −0.71384806 | −0.71384806 | agrees |
| 3.14 | infinite spike: C | 0.73665317 | 0.73665317 | agrees |
| 3.14 | infinite spike, M = κ: X, tanh = 3/5 | 0.52804103 | 0.52804103 | agrees |
| 3.14 | infinite spike, M = κ: (dχ/dξ)² | 0.6174053 | 0.6174053 | agrees |
| S.4.2 | z₊² (magnon) | 0.89705685 | 0.89705685 | agrees |
| S.4.2 | z₋² (magnon) | 0.060681242 | 0.060681242 | agrees |
| 4.9 | C (magnon) | 1.6352774 | 1.6352774 | agrees |
| S.4.2 | f₁′, by Cξ (magnon) | 1.1644653 | 0.58223267 | differs |
| S.4.2 | f₂′, by Cξ (magnon) | −0.27647866 | −0.13823933 | differs |
| S.4.2 | z₊² (spike) | 0.55043828 | 0.55043828 | agrees |
| S.4.2 | z₋² (spike) | 0.071942671 | 0.071942671 | agrees |
| 4.9 | C (spike) | −0.74722702 | −0.74722702 | agrees |
| S.4.2 | f₁′, by Cξ (spike) | 1.7702732 | 0.88513661 | differs |
| S.4.2 | f₂′, by Cξ (spike) | 1.8824178 | 0.94120888 | differs |
| S.4.2 | spike: E | 6.8458977 | 6.8458977 | agrees |
| S.4.2 | spike: J₁ | 1.4468926 | 1.4468926 | agrees |
| S.4.2 | spike: J₂ | −0.73112681 | −0.73112681 | agrees |
| S.4.2 | spike: Δφ, = −∫f₁′dξ | 5.4699121 | 5.4699121 | agrees |
| 4.20 | spike: E − Δφ, leading term, p=1.3 | 1.3 | 1.3 | agrees |
| 4.20 | spike: E − Δφ, coefficient of ε, p=1.3 | 0.13921265 | 0.13921265 | agrees |
| 4.14 | spike: v₀, p=1.3 | 1.4510945 | 1.4510945 | agrees |
| 4.14 | spike: u₀, p=1.3 | 0.25063909 | 0.25063909 | agrees |
| 4.15 | spike: v₁, p=1.3 | 0.075523306 | 0.075523306 | agrees |
| 4.15 | spike: v₂, p=1.3 | 0.044029462 | 0.044029462 | agrees |
| 4.15 | spike: u₁, p=1.3 | −0.36321805 | −0.36321805 | agrees |
| 4.15 | spike: u₂, p=1.3 | 0.13100322 | 0.13100322 | agrees |
| 4.16 | spike: ε/ε(Δφ), p=1.3 | 1 | 1 | agrees |
| 4.17 | spike: E − Δφ by J₁, J₂: leading, p=1.3 | 1.3 | 1.3 | agrees |
| 4.17 | spike: E − Δφ by J₁, J₂: ε term, p=1.3 | 0.13921265 | 0.13921265 | agrees |
| S.4.1.1 | magnon: v₀, p=1.3 | 0.7960838 | 0.7960838 | agrees |
| S.4.1.1 | magnon: v₁, p=1.3 | −0.12920672 | −0.12920672 | agrees |
| S.4.1.1 | magnon: v₂, p=1.3 | 0.072891539 | 0.072891539 | agrees |
| S.4.1.1 | magnon: ε/ε(J), p=1.3 | 1 | 1 | agrees |
| S.4.1.1 | magnon: E − J, coefficient of ε, p=1.3 | −0.11082494 | −0.11082494 | agrees |
| S.4.1.2 | spike: J(v₀), p=1.3 | 1.2103728 | 1.2103728 | agrees |
| S.4.1.2 | spike: v₁, p=1.3 | 0.45463754 | 0.45463754 | agrees |
| S.4.1.2 | spike: v₂, p=1.3 | −0.18148552 | −0.18148552 | agrees |
| S.4.1.2 | spike: ε/ε(Δφ), p=1.3 | 1 | 1 | agrees |
| 4.7 | spike: E − Δφ by J, leading, p=1.3 | 1.3 | 1.3 | agrees |
| 4.7 | spike: E − Δφ by J, ε term, p=1.3 | 0.13921265 | 0.13921265 | agrees |
| 4.7 | spike: E − Δφ by p, ε term, p=1.3 | 0.13921265 | 0.13921265 | agrees |
| S.4.2 | magnon: E − J₁, leading term, p=1.3 | 1.398214 | 1.398214 | agrees |
| S.4.2 | magnon: E − J₁, coefficient of ε, p=1.3 | −0.095936311 | −0.095936311 | agrees |

The angle of the single spike is compared up to its sign: the printed form is minus the integral of the derivative of the phase over increasing ξ. This is a choice of direction.

## 5. The single spike

With two angular momenta, E and Δφ in the units of the paper and 𝒥₁² = 𝒥₂² + 4 sin²(p/2),

ℰ − Δφ = p + 8 sin²(p/2) tan(p/2) exp(−tan(p/2)(Δφ + p)/(tan²(p/2) + 𝒥₂²/sin²p)).

This is (4.20) of the paper. The coefficient of ε agrees with the exact solution to more than 15 digits at both sets of parameters.

## 6. Corrections

**Formulas that differ from the reference, and what replaces them.**

| place | printed | correct |
|---|---|---|
| f₁, f₂ in Section 4.2, and in (4.10) | the factor 2β/α in front | β/α |
| f₁ in Section 4.1.1, and in (4.3) | {ξ + √(α² − β²)/ω₁² Π(…, −m/κ²)} | {ξ − (1/C) Π(…, m ω₁²/κ²)} |
| ℰ − 𝒥 in Section 4.1.1 | α²ω₁ in the first square root | α²ω₁² |
| f₁ in Section 4.1.2, and in (4.6) | Π(…, β²/α² − 1) | Π(…, 1 − β²/α²) |
| n in Section 4.2, after (4.12) | n | −n |
| f₁ of the infinite magnon, Appendix A.2 | arctan(…) | −arctan(…) |

With the convention of the paper’s complete integrals, Π(n|m) has 1/(1 − n sin²) in the integrand.

Three of the formulas agree with the opposite convention, 1/(1 + n sin²): the paper uses both. The prefactor of Π in Section 4.1.1 is right at κ = ω₁ = 1. The sign of the infinite magnon’s phase can also be changed by β → −β in the arctan. Neither the charges nor the dispersion relations are affected by any of these.

## 7. What Lean 4 certifies

**The theorems of magnon_spikes.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| first_integral | The first integral is (1 − u²)(z₊² − χ)(χ − z₋²) |
| discriminant | The square root in the formula for z₊² and z₋² |
| phase | The form of the phase φ₁, with the factor and the argument of Π |
| phase_one_spin | The same for one angular momentum, with n = m ω₁²/κ² |
| sine_gordon_map | The map to the complex sine-Gordon system for C₂ = 0: with the printed Cφ, A² and C²χ, every solution satisfies the first integral of that system |
| spike_angle | The angle in the dispersion relation as a function of 𝒥₁ and 𝒥₂ is p |
| spike_exponent | The exponents of the two forms of the correction are equal |

**What is assumed.** The elliptic integrals and the expansions in ε are checked numerically and not in Lean.

## 8. Limitations

- Agreement with the integrals shows that a formula follows from the metric and the ansatz. It does not test the dual gauge theory.
- The numerical comparison is made at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
- The differences, where there are any, have not been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 9. How to reproduce the results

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
sh comparison/bozhilov/run.sh 0806.1085 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_0806.1085_single_spike/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary 0806.1085: 136 comparisons; printed form agrees in 126,
         differs in 10; of 10 corrected forms 10 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript 0806.1085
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
| sine-Gordon map | M = 17/10: mass/0; C₂ = α/10: maps_csg/3 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(4.20) spike: E - angle, coefficient of eps, p=1.3
       0.1392126532 0.1392126532 agrees (6.1e-16)
S.4.1.1 magnon: E - J 1.854225312 1.871808123 DIFFERS
       corrected 1.871808123 agrees (2.5e-46)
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

## 10. Conclusion

The leading finite-size corrections for single spikes, and the map to the complex sine-Gordon system, are confirmed. The phases of the finite-size solutions need the corrections above.

## References

[1] C. Ahn, P. Bozhilov. Finite-size Effects for Single Spike. JHEP 0807, 105 (2008). <https://arxiv.org/abs/0806.1085>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] D. M. Hofman, J. Maldacena. Giant Magnons. J. Phys. A39, 13095 (2006). <https://arxiv.org/abs/hep-th/0604135>

[6] H.-Y. Chen, N. Dorey, K. Okamura. Dyonic Giant Magnons. JHEP 0609, 024 (2006). <https://arxiv.org/abs/hep-th/0605155>

[7] R. Ishizeki, M. Kruczenski. Single spike solutions for strings on S² and S³. Phys. Rev. D76, 126006 (2007). <https://arxiv.org/abs/0705.2429>

[8] A. E. Mosaffa, B. Safarzadeh. Dual Spikes; New Spiky String Solutions. JHEP 0708, 017 (2007). <https://arxiv.org/abs/0705.3131>

[9] M. Kruczenski. Spiky strings and single trace operators in gauge theories. JHEP 0508, 014 (2005). <https://arxiv.org/abs/hep-th/0410226>

[10] H. Hayashi, K. Okamura, R. Suzuki, B. Vicedo. Large Winding Sector of AdS/CFT. JHEP 0711, 033 (2007). <https://arxiv.org/abs/0709.4033>

[11] M. C. Abbott, I. Aniceto. Vibrating giant spikes and the large-winding sector. JHEP 0806, 088 (2008). <https://arxiv.org/abs/0803.4222>

[12] G. Arutyunov, S. Frolov, M. Zamaklar. Finite-size Effects from Giant Magnons. Nucl. Phys. B778, 1 (2007). <https://arxiv.org/abs/hep-th/0606126>

[13] D. Astolfi, V. Forini, G. Grignani, G. W. Semenoff. Gauge invariant finite size spectrum of the giant magnon. Phys. Lett. B651, 329 (2007). <https://arxiv.org/abs/hep-th/0702043>

[14] J. A. Minahan, O. O. Sax. Finite size effects for giant magnons on physical strings. Nucl. Phys. B801, 97 (2008). <https://arxiv.org/abs/0801.2064>

[15] B. Ramadanovic, G. W. Semenoff. Finite Size Giant Magnon (2008). <https://arxiv.org/abs/0803.4028>

[16] Y. Hatsuda, R. Suzuki. Finite-Size Effects for Dyonic Giant Magnons. Nucl. Phys. B800, 349 (2008). <https://arxiv.org/abs/0801.0747>

[17] G. Arutyunov, S. Frolov, J. Russo, A. A. Tseytlin. Spinning strings in AdS₅ × S⁵ and integrable systems. Nucl. Phys. B671, 3 (2003). <https://arxiv.org/abs/hep-th/0307191>

[18] G. Arutyunov, J. Russo, A. A. Tseytlin. Spinning strings in AdS₅ × S⁵: new integrable system relations. Phys. Rev. D69, 086009 (2004). <https://arxiv.org/abs/hep-th/0311004>

[19] M. Kruczenski, J. Russo, A. A. Tseytlin. Spiky strings and giant magnons on S⁵. JHEP 0610, 002 (2006). <https://arxiv.org/abs/hep-th/0607044>

[20] K. Okamura, R. Suzuki. A Perspective on Classical Strings from Complex Sine-Gordon Solitons. Phys. Rev. D75, 046001 (2007). <https://arxiv.org/abs/hep-th/0609026>

[21] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[22] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[23] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[24] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[25] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[26] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

