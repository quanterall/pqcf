# Finite-size effects of membranes on AdS₄ × S⁷, recalculated and checked with Lean 4: the formulas of arXiv:0807.0566

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the finite-size membranes on R × S⁷ published by Ahn and Bozhilov [1], which behave like giant magnons and single spikes. The reference values are computed in PQCF at more than 390 bits from integrals and from the exact solution at small ε. The dispersion relations with their leading finite-size corrections agree with the paper, and so do the map to the complex sine-Gordon system and all results for the spike. For the magnon, the four coefficients v₁, v₂, u₁ and u₂ of the expansion of the parameters are wrong; we give the correct ones. They do not change the dispersion relation. The phases have a factor 2 too much, and two signs are wrong.

**Keywords:** AdS/CFT, giant magnons, strings, finite-size corrections, PQCF, Rust, Lean 4, reproduction, single spikes, complex sine-Gordon, membranes

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], classical strings with large charges describe operators of the dual field theory at strong coupling. Giant magnons [5], with one or two angular momenta [6], are dual to excitations of a spin chain. Membranes on AdS₄ × S⁷ have configurations with the same dispersion relations [7] [8] [9]. Some of them reduce to the Neumann-Rosochatius system [10], which was used before for strings [11] [12] [13].

The paper [1] finds such membranes with finite size, their images in the complex sine-Gordon system [14], and the leading corrections to the dispersion relations. It follows the authors’ work on strings [15]. For strings the correction for the magnon with two angular momenta was found in [16], and for one in [17].

## 2. What is compared

- **Compared**: the map to the complex sine-Gordon system, (4.10) to (4.12), also for C₂ ≠ 0; the effective tension (4.17); the infinite solutions in Section 4.1; the finite-size solution (5.2) with z₊ and z₋, its phases, and (5.4); the charges and angles; all expansion coefficients in Section 5 and in Appendix A; the dispersion relations (5.11), (5.12) and (5.13).
- **Not checked**: the reduction of the membrane action in Sections 2 and 3, and the string solution at r₀ = 0 in Section 4.1.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s closed forms. The energy, the angular momenta and the angles are integrals over χ, the square of the cosine of the non-isometric angle, of the densities that follow from the metric and the first integrals. They are computed by tanh-sinh quadrature [18] at more than 390 bits, to a relative accuracy of about 1e-45.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [19]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The system.** With χ = cos²θ and C₂ = 0, the coordinate χ moves between z₋² and z₊². The energy, the angular momenta and the angle are integrals over χ of densities that follow from the action. They are divided into those with |β| &lt; α, giant magnons, and those with |β| > α, single spikes. For phases that contain incomplete elliptic integrals, the derivative with respect to Cξ is compared, which is an algebraic function.

**The expansions.** The conditions on the charges and angles are solved for the parameters of the solution at six values of ε between 2⁻⁵⁰ and 2⁻⁹⁰. A linear system gives the coefficients of ε and ε log ε. Its accuracy is better than 1e-15.

**Lean 4** [20] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [21] and were checked with lean-check [22].

## 4. Results

98 of the 114 comparisons agree with the paper as printed.

**S.: section without equation numbers. X = sin²(φ/2). Expansions at p = 1.3, 𝒥₂ = 0.7; at p = 0.8, 𝒥₂ = 0.4 the verdicts are the same. K₁₁ and the other K are the coefficients in (5.9), at v = 3/10 (magnon) and 19/10 (spike), u = 3/10. lt is the effective coupling (4.17), kt = κ/(2√(1 − r₀²)).**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 4.10 | 4M^2/(alpha^2 - β²) check, C₂ ≠ 0 (magnon si | 4.802014e−119 | 0 | agrees |
| 4.10 | Cφ, C₂ ≠ 0 (magnon side) | 32.308136 | 32.308136 | agrees |
| 4.10 | A²/β², C₂ ≠ 0 (magnon side) | 18.505287 | 18.505287 | agrees |
| 4.10 | C²χ, C₂ ≠ 0 (magnon side) | 0.0097817317 | 0.0097817317 | agrees |
| 4.10 | 4M^2/(alpha^2 - β²) check, C₂ ≠ 0 (spike sid | 1.2779553e−118 | 0 | agrees |
| 4.10 | Cφ, C₂ ≠ 0 (spike side) | −16.161575 | −16.161575 | agrees |
| 4.10 | A²/β², C₂ ≠ 0 (spike side) | −9.4437249 | −9.4437249 | agrees |
| 4.10 | C²χ, C₂ ≠ 0 (spike side) | 0.04062303 | 0.04062303 | agrees |
| 4.11 | infinite magnon: Cφ | 28.241191 | 28.241191 | agrees |
| 4.11 | infinite magnon: A² | 0.67378819 | 0.67378819 | agrees |
| 4.12 | infinite spike: Cφ | −16.024635 | −16.024635 | agrees |
| 4.12 | infinite spike: A² | −11.675493 | −11.675493 | agrees |
| 4.12 | infinite spike: C²χ | 0.029278347 | 0.029278347 | agrees |
| 5.4 | X, sn² = 3/10 (magnon) | 0.26981101 | 0.26981101 | agrees |
| S.5 | D (magnon) | 0.38521616 | 0.38521616 | agrees |
| S.5 | n (magnon) | −0.99861805 | 0.99861805 | differs |
| 5.4 | X, sn² = 3/10 (spike) | 0.092056238 | 0.092056238 | agrees |
| S.5 | D (spike) | 0.053542244 | 0.053542244 | agrees |
| S.5 | n (spike) | 2.3977325 | −2.3977325 | differs |
| S.5 | z₊² (magnon) | 0.89705685 | 0.89705685 | agrees |
| S.5 | z₋² (magnon) | 0.060681242 | 0.060681242 | agrees |
| 5.2 | C (magnon) | 1.6352774 | 1.6352774 | agrees |
| S.5 | μ₁′, by Cξ (magnon) | 1.1644653 | 0.58223267 | differs |
| S.5 | μ₂′, by Cξ (magnon) | −0.27647866 | −0.13823933 | differs |
| S.5 | z₊² (spike) | 0.55043828 | 0.55043828 | agrees |
| S.5 | z₋² (spike) | 0.071942671 | 0.071942671 | agrees |
| 5.2 | C (spike) | −0.74722702 | −0.74722702 | agrees |
| S.5 | μ₁′, by Cξ (spike) | 1.7702732 | 0.88513661 | differs |
| S.5 | μ₂′, by Cξ (spike) | 1.8824178 | 0.94120888 | differs |
| 5.6 | magnon: E | 5.6471241 | 5.6471241 | agrees |
| 5.6 | magnon: J₁ | 3.5965236 | 3.5965236 | agrees |
| 5.6 | magnon: J₂ | 0.89038169 | 0.89038169 | agrees |
| 5.8 | magnon: p | 2.4402951 | 2.4402951 | agrees |
| S.5.2 | spike: E | 6.8458977 | 6.8458977 | agrees |
| S.5.2 | spike: J₁ | 1.4468926 | 1.4468926 | agrees |
| S.5.2 | spike: J₂ | −0.73112681 | −0.73112681 | agrees |
| S.5.2 | spike: Δφ, = −∫f₁′dξ | 5.4699121 | 5.4699121 | agrees |
| S.4.1 | infinite magnon: sin²θ₀ | 0.10714286 | 0.10714286 | agrees |
| S.4.1 | infinite magnon: D₀ | 1.631445 | 1.631445 | agrees |
| S.4.1 | infinite spike: sin²θ₁ | 0.46502976 | 0.46502976 | agrees |
| S.4.1 | infinite spike: D₁ | −0.73665317 | −0.73665317 | agrees |
| 4.17 | energy: 2π √((1-r₀²)/lt) E/kt against 1/A | 0.57977737 | 0.57977737 | agrees |
| 4.17 | momenta: 2π/√(lt) J/2 against 1/A | 0.57977737 | 0.57977737 | agrees |
| App.A | K(1 − ε) | 22.18071 | 22.18071 | agrees |
| App.A | E(1 − ε), terms of order ε | 10.840355 | 10.840355 | agrees |
| App.A | Π(n, 1 − ε), n=3/10 | 31.205419 | 31.205419 | agrees |
| App.A | magnon: K_e at ε = 0 | 1.1651356 | 1.1651356 | agrees |
| App.A | magnon: K_e, coefficient of ε | −0.36581966 | −0.36581966 | agrees |
| App.A | magnon: K₁₁ at ε = 0 | −1.11575 | 1.11575 | differs |
| App.A | magnon: K₁₁, coefficient of ε | −0.024434399 | 0.024434399 | differs |
| App.A | magnon: K₁₂ at ε = 0 | 1.0442623 | 1.0442623 | agrees |
| App.A | magnon: K₁₂, coefficient of ε | 0.014591965 | 0.014591965 | agrees |
| App.A | magnon: K₂ at ε = 0 | 0.61112142 | 0.61112142 | agrees |
| App.A | magnon: K₂, coefficient of ε | 0.013383271 | 0.013383271 | agrees |
| App.A | magnon: Kφ₁ at ε = 0 | 0.38411064 | 0.38411064 | agrees |
| App.A | magnon: Kφ₁, coefficient of ε | −0.0084118421 | −0.0084118421 | agrees |
| App.A | magnon: Kφ₂ at ε = 0 | 7.7777778 | 7.7777778 | agrees |
| App.A | magnon: Kφ₂, coefficient of ε | −2.2344322 | −2.2344322 | agrees |
| App.A | magnon: Kφ₃ at ε = 0 | −6.7777778 | −6.7777778 | agrees |
| App.A | magnon: Kφ₃, coefficient of ε | 4.4688645 | 4.4688645 | agrees |
| App.A | spike: K_e at ε = 0 | 2.1121317 | 2.1121317 | agrees |
| App.A | spike: K_e, coefficient of ε | −0.44444938 | −0.44444938 | agrees |
| App.A | spike: K₁₁ at ε = 0 | 0.92911159 | 0.92911159 | agrees |
| App.A | spike: K₁₁, coefficient of ε | 0.0312734 | 0.0312734 | agrees |
| App.A | spike: K₁₂ at ε = 0 | 0 | 0 | agrees |
| App.A | spike: K₁₂, coefficient of ε | 0.58505747 | 0.58505747 | agrees |
| App.A | spike: K₂ at ε = 0 | −0.50889538 | −0.50889538 | agrees |
| App.A | spike: K₂, coefficient of ε | −0.017129147 | −0.017129147 | agrees |
| App.A | spike: Kφ₁ at ε = 0 | −2.9213775 | −2.9213775 | agrees |
| App.A | spike: Kφ₁, coefficient of ε | 0.098332008 | 0.098332008 | agrees |
| App.A | spike: Kφ₂ at ε = 0 | 0.7 | 0.7 | agrees |
| App.A | spike: Kφ₂, coefficient of ε | −0.17551724 | −0.17551724 | agrees |
| App.A | spike: Kφ₃ at ε = 0 | −1.527 | −1.527 | agrees |
| App.A | spike: Kφ₃, coefficient of ε | 1.2672345 | 1.2672345 | agrees |
| 5.13 | spike: E − Δφ, leading term, p=1.3 | 1.3 | 1.3 | agrees |
| 5.13 | spike: E − Δφ, coefficient of ε, p=1.3 | 0.13921265 | 0.13921265 | agrees |
| S.5.2 | spike: v₀, p=1.3 | 1.4510945 | 1.4510945 | agrees |
| S.5.2 | spike: u₀, p=1.3 | 0.25063909 | 0.25063909 | agrees |
| S.5.2 | spike: v₁, p=1.3 | 0.075523306 | 0.075523306 | agrees |
| S.5.2 | spike: v₂, p=1.3 | 0.044029462 | 0.044029462 | agrees |
| S.5.2 | spike: u₁, p=1.3 | −0.36321805 | −0.36321805 | agrees |
| S.5.2 | spike: u₂, p=1.3 | 0.13100322 | 0.13100322 | agrees |
| S.5.2 | spike: ε/ε(Δφ), p=1.3 | 1 | 1 | agrees |
| 5.12 | spike: E − Δφ by J₁, J₂: leading, p=1.3 | 1.3 | 1.3 | agrees |
| 5.12 | spike: E − Δφ by J₁, J₂: ε term, p=1.3 | 0.13921265 | 0.13921265 | agrees |
| 5.11 | magnon: E − J₁, leading term, p=1.3 | 1.398214 | 1.398214 | agrees |
| 5.11 | magnon: E − J₁, coefficient of ε, p=1.3 | −0.095936311 | −0.095936311 | agrees |
| S.5.1 | magnon: v₀, p=1.3 | 0.68913499 | 0.68913499 | agrees |
| S.5.1 | magnon: u₀, p=1.3 | 0.25063909 | 0.25063909 | agrees |
| S.5.1 | magnon: v₁, p=1.3 | 0.11600964 | 0.042039373 | differs |
| S.5.1 | magnon: v₂, p=1.3 | −0.04480166 | −0.041560423 | differs |
| S.5.1 | magnon: u₁, p=1.3 | −0.11026096 | −0.23346199 | differs |
| S.5.1 | magnon: u₂, p=1.3 | 0.091210349 | 0.096608785 | differs |
| S.5.1 | magnon: ε/ε(J₁), p=1.3 | 1 | 1 | agrees |

The angle of the single spike is compared up to its sign: the printed form is minus the integral of the derivative of the phase over increasing ξ. This is a choice of direction.

## 5. The coefficients of the magnon

The parameters u = ω₂²/ω₁² and v = −β/Ã are expanded at fixed p and 𝒥₂. With U = u₀, V = v₀² the correct coefficients are

u₂ = U (1 + V)(1 − U − V)/(2(1 − V)),

u₁ = U (1 − U − V)/2 − u₂ log 16,

v₂ = v₀ ((1 − V)² − U (1 − V)(4 + V) + U² (3 + V))/(4 (1 − U)(1 − V)),

v₁ = v₀ ((1 − V)² − U (1 − V)(6 − V) + U² (5 − V))/(4 (1 − U)(1 − V)) − v₂ log 16.

The integers were found from linear systems for the exact solution at 12 pairs (p, 𝒥₂) and tested at two others, to 30 digits. An independent calculation with mpmath gave the same numbers. For 𝒥₂ = 0, thus U = 0, v₁ and v₂ are those of [15], while the printed ones have the opposite sign there.

The printed ε(𝒥₁) and dispersion relation (5.11) are right. They can therefore not have been derived with the printed coefficients.

## 6. Other corrections

**Formulas that differ from the reference, and what replaces them.**

| place | printed | correct |
|---|---|---|
| μ₁, μ₂ after (5.2), and in (5.3) | the factor 2β/Ã in front | β/Ã |
| n after (5.5) | n | −n |
| K₁₁ for the magnon, Appendix A | both terms with a minus sign | both with a plus sign |

With the convention of the paper’s complete integrals, Π(n|m) has 1/(1 − n sin²) in the integrand.

## 7. What Lean 4 certifies

**The theorems of magnon_spikes.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| first_integral | The first integral is (1 − u²)(z₊² − χ)(χ − z₋²) |
| discriminant | The square root in the formula for z₊² and z₋² |
| phase | The form of the phase φ₁, with the factor and the argument of Π |
| sine_gordon_map | The map to the complex sine-Gordon system for C₂ = 0: with the printed Cφ, A² and C²χ, every solution satisfies the first integral of that system |
| spike_angle | The angle in the dispersion relation as a function of 𝒥₁ and 𝒥₂ is p |
| spike_exponent | The exponents of the two forms of the correction are equal |
| u2_differs | The printed u₂ is not the corrected one |
| j2_fixed | The corrected u₂ and v₂ keep 𝒥₂ fixed at the order ε log ε |

**What is assumed.** The elliptic integrals and the expansions in ε are checked numerically and not in Lean.

## 8. Limitations

- Agreement with the integrals shows that a formula follows from the metric and the ansatz. It does not test the dual gauge theory.
- The numerical comparison is made at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
- The coefficients v₁ and u₁ were found numerically and have no analytic derivation here.
- The reduction of the membrane to the one-dimensional system is taken from the paper.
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
sh comparison/bozhilov/run.sh 0807.0566 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_0807.0566_membranes_S7/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary 0807.0566: 114 comparisons; printed form agrees in 98,
         differs in 16; of 16 corrected forms 16 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript 0807.0566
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
| sine-Gordon map | M = 17/10: mass/0; C₂ = Ã/10: maps_csg/3 |
| tension | r₀ = 3/5, γ = 2 and others: tension/1 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
S.5.1 magnon: u_2, p=1.3 0.09121034943 0.09660878506 DIFFERS
       corrected 0.09660878506 agrees (5.0e-38)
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

## 10. Conclusion

The dispersion relations and the map to the complex sine-Gordon system are confirmed. The expansion of the magnon’s parameters is replaced by the one above.

## References

[1] C. Ahn, P. Bozhilov. Finite-size effects of Membranes on AdS₄ × S⁷. JHEP 0808, 054 (2008). <https://arxiv.org/abs/0807.0566>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] D. M. Hofman, J. Maldacena. Giant Magnons. J. Phys. A39, 13095 (2006). <https://arxiv.org/abs/hep-th/0604135>

[6] H.-Y. Chen, N. Dorey, K. Okamura. Dyonic Giant Magnons. JHEP 0609, 024 (2006). <https://arxiv.org/abs/hep-th/0605155>

[7] P. Bozhilov, R. C. Rashkov. Magnon-Like Dispersion Relation from M-Theory. Nucl. Phys. B768, 193 (2007). <https://arxiv.org/abs/hep-th/0607116>

[8] P. Bozhilov. A note on two-spin magnon-like energy-charge relations from M-theory viewpoint (2006). <https://arxiv.org/abs/hep-th/0612175>

[9] P. Bozhilov, R. C. Rashkov. On the multi-spin magnon and spike solutions from membranes. Nucl. Phys. B794, 429 (2008). <https://arxiv.org/abs/0708.0325>

[10] P. Bozhilov. Neumann and Neumann-Rosochatius integrable systems from membranes on AdS₄ × S⁷. JHEP 0708, 073 (2007). <https://arxiv.org/abs/0704.3082>

[11] G. Arutyunov, S. Frolov, J. Russo, A. A. Tseytlin. Spinning strings in AdS₅ × S⁵ and integrable systems. Nucl. Phys. B671, 3 (2003). <https://arxiv.org/abs/hep-th/0307191>

[12] G. Arutyunov, J. Russo, A. A. Tseytlin. Spinning strings in AdS₅ × S⁵: new integrable system relations. Phys. Rev. D69, 086009 (2004). <https://arxiv.org/abs/hep-th/0311004>

[13] M. Kruczenski, J. Russo, A. A. Tseytlin. Spiky strings and giant magnons on S⁵. JHEP 0610, 002 (2006). <https://arxiv.org/abs/hep-th/0607044>

[14] K. Okamura, R. Suzuki. A Perspective on Classical Strings from Complex Sine-Gordon Solitons. Phys. Rev. D75, 046001 (2007). <https://arxiv.org/abs/hep-th/0609026>

[15] C. Ahn, P. Bozhilov. Finite-size Effects for Single Spike. JHEP 0807, 105 (2008). <https://arxiv.org/abs/0806.1085>

[16] Y. Hatsuda, R. Suzuki. Finite-Size Effects for Dyonic Giant Magnons. Nucl. Phys. B800, 349 (2008). <https://arxiv.org/abs/0801.0747>

[17] G. Arutyunov, S. Frolov, M. Zamaklar. Finite-size Effects from Giant Magnons. Nucl. Phys. B778, 1 (2007). <https://arxiv.org/abs/hep-th/0606126>

[18] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[19] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[20] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[21] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[22] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[23] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

