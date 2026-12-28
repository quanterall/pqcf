# Multi-spin magnons and single spikes from membranes, recalculated and checked with Lean 4: the formulas of arXiv:0708.0325

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the membranes on AdS₄ × S⁷ that behave like single spikes and giant magnons, published by Bozhilov and Rashkov [1]. The reference values are computed in PQCF at more than 390 bits from the membrane action, its constraints and integrals. The equations of motion, the charges and the dispersion relations in Section 3 agree with the paper. In the review of strings, a square root has to be removed from the turning point, a factor from one form of E − Tμ₁, and 1/sin γ must be 1/cos γ. In the summary of Section 4, two of the formulas for the spike differ from those of Section 3 by a factor √(1 − a²); Section 3 is right.

**Keywords:** AdS/CFT, membranes, M-theory, strings, PQCF, Rust, Lean 4, reproduction, giant magnons, single spikes

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], classical solutions with large charges describe operators of the dual field theory at strong coupling [5] [6]. Giant magnons [7] have a counterpart that winds infinitely many times around the equator, the single spike [8] [9]. For it, the difference of the energy and the winding is finite, and so are the angular momenta. Spiky strings were found first in AdS [10].

Membranes with the dispersion relation of giant magnons are in [11] [12], and the reduction of membranes to the Neumann-Rosochatius system in [13]. The paper [1] combines them, with the method of [14], to find membranes that behave like single spikes. The corrections for finite size came later [15].

## 2. What is compared

- **Compared**: for strings, (2.3), (2.4), (2.7), the equation for u, the turning point, all forms of E − Tμ₁, J₁ and J₂, (2.24) and (2.25); for membranes, (3.14) to (3.16), the equations (3.18) to (3.22) with their turning points, the charges and (3.23), the dispersion relations (3.24), (3.25) and the one of the magnon, and the summary in Section 4.
- **Not checked**: the periodicity conditions and the general embedding in Section 3.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s reduced formulas. The action and the constraints of the membrane, gauge fixed as in the paper, are evaluated from the metric of the background and the ansatz: G₀₀, G₀₁, G₀₂ and the determinant of the 2 × 2 block, with the derivatives of all coordinates given as numbers. The equations for ψ′² are compared with the solution of the two constraints. E and the angular extension diverge; their finite difference is computed as one integral, by tanh-sinh quadrature [16], to a relative accuracy of about 1e-45.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [17]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**Lean 4** [18] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [19] and were checked with lean-check [20].

## 4. Results

28 of the 33 comparisons agree with the paper as printed.

**S.: section without equation numbers. The densities over u are at u = 4/5. μ₁ and ĝ₂ in this table are the angular extensions.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 2.3 | string: Lagrangian | 0.42637065 | 0.42637065 | agrees |
| 2.4 | string: dμₐ/dξ | 0.11111111 | 0.11111111 | agrees |
| 2.7 | string: Hamiltonian, from the constraints | 1.4798285 | 1.4798285 | agrees |
| S.2 | string: u′² of the spike | 0.0062222222 | 0.0062222222 | agrees |
| S.2 | string: turning point ū | 0.28867513 | 0.33333333 | differs |
| S.2 | string: E − T μ₁, by arccos | 1.3788808 | 2.3882915 | differs |
| 2.24 | string: E − T μ₁ | 2.3882915 | 2.3882915 | agrees |
| S.2 | string: J₁ | 2.3570226 | 2.3570226 | agrees |
| S.2 | string: J₂ | −1.1785113 | −1.1785113 | agrees |
| S.2 | string: J₁ by γ | 4.0824829 | 2.3570226 | differs |
| S.2 | string: J₂ by γ | −1.1785113 | −1.1785113 | agrees |
| 2.25 | string: J₁ by J₂ | 2.3570226 | 2.3570226 | agrees |
| 3.14 | membrane: Lagrangian | −70.674726 | −70.674726 | agrees |
| S.3 | membrane: A² | 1.327104 | 1.327104 | agrees |
| S.3 | membrane: Neumann-Rosochatius Lagrangian | −10.21796 | −10.21796 | agrees |
| 3.15 | membrane: H | 10.383013 | 10.383013 | agrees |
| 3.16 | membrane: sum of ωₐCₐ, over the second term | 0 | 0 | agrees |
| 3.18 | ψ′², two spins | 5.0083593 | 5.0083593 | agrees |
| 3.19 | ψ′², one spin | 4.964066 | 4.964066 | agrees |
| 3.20 | ψ′² with C₁ = 0 | 4.9442421 | 4.9442421 | agrees |
| 3.21 | ψ′², magnon | 0.32255358 | 0.32255358 | agrees |
| 3.22 | ψ′², single spike | 0.050223061 | 0.050223061 | agrees |
| S.3 | E, density over ξ | 98.683711 | 98.683711 | agrees |
| 3.23 | E, density over u, spike | 268.35684 | 268.35684 | agrees |
| 3.23 | J₁, density over u, spike | −27.444881 | −27.444881 | agrees |
| 3.23 | J₂, density over u, magnon | 220.25511 | 220.25511 | agrees |
| S.3 | magnon: E − J₂/(2 √(1 - a²)) | 61.488551 | 61.488551 | agrees |
| 3.24 | spike: J₂ by J₁ | 78.388976 | 78.388976 | agrees |
| 3.25 | spike: E − T ĝ₂ | 52.613681 | 52.613681 | agrees |
| S.4 | magnon: √(1 - a²) E − J₂/2 | 49.190841 | 49.190841 | agrees |
| S.4 | spike: J₂/2 | 39.194488 | 39.194488 | agrees |
| S.4 | spike: E − T ĝ₂ by λ | 42.090945 | 52.613681 | differs |
| S.4 | T by λ | 24.127432 | 30.159289 | differs |

## 5. Corrections

In Section 4 of the paper, T and λ carry a tilde, ψ and θ a bar, and g₂ a hat. The PDF of this report omits these marks.

**Formulas that differ from the reference, and what replaces them.**

| place | printed | correct |
|---|---|---|
| ū in Section 2 | C₁²/√(Δω²) | C₁²/Δω² |
| E − Tμ₁ before (2.24) | (2C₁T/√(Δω²)) arccos √ū | 2T arccos √ū |
| J₁ by γ, before (2.24) | 2T sin θ̄/sin γ | 2T sin θ̄/cos γ |
| E − T̃ĝ₂ in Section 4 | √(λ̃) ψ̄/π | √(λ̃) ψ̄/(π√(1 − a²)) |
| T̃ in Section 4 | √(λ̃)/(2π) | √(λ̃)/(2π√(1 − a²)) |

The first correction agrees with the paper’s own sin θ₀ = C₁/√(Δω²) and ū = sin²θ₀. The printed second formula is √ū times the right one. The third follows from sin γ = ω₂/ω₁; J₂ is printed correctly, and only with 1/cos γ do the two satisfy (2.25).

The last two concern the summary. With λ̃ as defined there, for the magnon, √(λ̃) contains 1 − a², while T̃ in (3.25) contains √(1 − a²). The simplest correction is to write √(1 − a²)(E − T̃ĝ₂) = √(λ̃) ψ̄/π, in analogy with the first relation of the summary, in which the paper does multiply E by √(1 − a²).

## 6. What Lean 4 certifies

**The theorems of membranes.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| hamiltonian | The constraints give the Hamiltonian of the Neumann-Rosochatius system |
| second_constraint | The constraints give the relation of ω₁C₁ and ω₂C₂ |
| spike_turning_point | The equation for u′ holds with ū = C₁²/Δω² |
| spike_charges | J₁ and J₂ with the corrected 1/cos γ satisfy (2.25) |

**What is assumed.** The integrals for the charges are checked numerically and not in Lean.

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
ls comparison/bozhilov/membranes.erl examples/lean/certificates/membranes.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 0708.0325 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_0708.0325_membrane_spikes/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary 0708.0325: 33 comparisons; printed form agrees in 28,
         differs in 5; of 5 corrected forms 5 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript 0708.0325
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| string | ω₁ = 1, ω₂ = 1/2, C₁ = 1/2, β = −2, T = 5/4: spike_string/1 in membranes.erl |
| membrane | l = 2/3, R = 5/4, λ⁰ = 2/3, T₂ = 3/10, a = 3/5, b = 7/5, α = 4/5, γ = 9/7: mp/0 |
| magnon, spike | ω₁ = 1/2, ω₂ = 3/2, β = 3/10 and −19/10: spike_membrane/1 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
S.2 string: turning point u-bar 0.2886751346 0.3333333333 DIFFERS
       corrected 0.3333333333 agrees (1.0e-99)
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  membranes.lean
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

The dispersion relations of the membranes, for magnons and for single spikes, are confirmed in the form of Section 3.

## References

[1] P. Bozhilov, R. C. Rashkov. On the multi-spin magnon and spike solutions from membranes. Nucl. Phys. B794, 429 (2008). <https://arxiv.org/abs/0708.0325>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. A semi-classical limit of the gauge/string correspondence. Nucl. Phys. B636, 99 (2002). <https://arxiv.org/abs/hep-th/0204051>

[6] S. Frolov, A. A. Tseytlin. Semiclassical quantization of rotating superstring in AdS₅ × S⁵. JHEP 0206, 007 (2002). <https://arxiv.org/abs/hep-th/0204226>

[7] D. M. Hofman, J. Maldacena. Giant Magnons. J. Phys. A39, 13095 (2006). <https://arxiv.org/abs/hep-th/0604135>

[8] R. Ishizeki, M. Kruczenski. Single spike solutions for strings on S² and S³. Phys. Rev. D76, 126006 (2007). <https://arxiv.org/abs/0705.2429>

[9] A. E. Mosaffa, B. Safarzadeh. Dual Spikes; New Spiky String Solutions. JHEP 0708, 017 (2007). <https://arxiv.org/abs/0705.3131>

[10] M. Kruczenski. Spiky strings and single trace operators in gauge theories. JHEP 0508, 014 (2005). <https://arxiv.org/abs/hep-th/0410226>

[11] P. Bozhilov, R. C. Rashkov. Magnon-Like Dispersion Relation from M-Theory. Nucl. Phys. B768, 193 (2007). <https://arxiv.org/abs/hep-th/0607116>

[12] P. Bozhilov. A note on two-spin magnon-like energy-charge relations from M-theory viewpoint (2006). <https://arxiv.org/abs/hep-th/0612175>

[13] P. Bozhilov. Neumann and Neumann-Rosochatius integrable systems from membranes on AdS₄ × S⁷. JHEP 0708, 073 (2007). <https://arxiv.org/abs/0704.3082>

[14] M. Kruczenski, J. Russo, A. A. Tseytlin. Spiky strings and giant magnons on S⁵. JHEP 0610, 002 (2006). <https://arxiv.org/abs/hep-th/0607044>

[15] C. Ahn, P. Bozhilov. Finite-size effects of Membranes on AdS₄ × S⁷. JHEP 0808, 054 (2008). <https://arxiv.org/abs/0807.0566>

[16] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[17] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[18] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[19] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[20] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[21] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

