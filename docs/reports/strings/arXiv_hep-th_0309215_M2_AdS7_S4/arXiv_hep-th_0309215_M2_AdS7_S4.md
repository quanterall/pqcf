# M2-brane solutions on AdS₇ × S⁴, recalculated and checked with Lean 4: the formulas of hep-th/0309215

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the M2-brane solutions on AdS₇ × S⁴ and the general formulas behind them, published by Bozhilov [1]. The reference values are computed in PQCF from the membrane action, its momenta and its Euler-Lagrange equations. Of 103 formulas compared, 98 agree with the paper, among them the solutions in general gauges, except for a sign in (3.24), and all formulas of the appendix that we compared. In addition, three relations need the factor 1/(2π)² with the energy. The solutions in linear gauges have a problem of principle: their energy, treated as constant, changes as the membrane moves. The central steps are also proved in Lean 4.

**Keywords:** M-theory, membranes, AdS/CFT, exact solutions, elliptic functions, PQCF, Rust, Lean 4, reproduction

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], classical solutions with large charges describe operators of the dual field theory at strong coupling [5] [6]. On AdS₇ × S⁴, rotating membranes were found in [7], rotating and boosted ones in [8], and pulsating ones in [9]. Membranes on G₂ manifolds are in [10].

The paper [1] looks for more solutions with the method of [11]. The shape depends on the time only. In linear gauges, the coordinates xμ on which no field depends are linear in τ, δ and σ. In general gauges, they also contain functions Yμ(τ). The case of a dependence on σ is in [12].

## 2. What is compared

- **Compared**: the review of the boosted and the pulsating membrane, as far as used later; in Section 3.1, actions, momenta, potentials and first integrals of the three embeddings; in Section 3.2, the momenta, the conditions on the windings, the potentials, and every integrand of the solutions; in the appendix, Lagrangians, constraints, momenta, potentials, the effective metric and the equations of motion for a generic background.
- **Not checked numerically**: the first integrals (A.25) and (A.26) in general. Lean shows for one coordinate Yα that they solve the constraint. For the examples, they are compared.
- **Not checked**: the integrals E and s quoted from [7], and the equivalence of the actions.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s reduced formulas. The gauge-fixed action (3.1) is evaluated on three tangent vectors. The constraints are its derivatives by the multipliers, and the momenta its derivatives by the velocities. In general gauges, the velocities are eliminated by solving the linear equations for the momenta. This gives the effective metric and potentials.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [13]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The generic background.** It has five coordinates. No field depends on three of them. The components of the metric and of the 3-form are polynomials in the other two, with rational coefficients. There is no symmetry that could hide a wrong index or sign. The index sums of the paper are written out by the file einstein.py. The equations of motion are the Euler-Lagrange equations of the action, taken by difference quotients with the step 2⁻⁶⁰.

**Lean 4** [14] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [15] and were checked with lean-check [16].

## 4. Results

98 of the 103 comparisons agree with the paper as printed. Of the other five, four have a corrected form, and these agree. The fifth is the constancy of the energy in linear gauges, treated in the next section.

**S.: section without equation numbers. The rows for (3.21) and those of the appendix are for the generic background. In the row on the energy of the pulsating membrane, the printed claim is E = const, that is a ratio of 1.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| S.2 | E by S and J of the boosted membrane, integrands | 3.219718 | 3.219718 | agrees |
| 2.6 | pulsating membrane: action with T₂ = 1/((2π)²lp³) | −28.177403 | −28.177403 | agrees |
| S.3.1 | pulsating membrane: G₀₀ | −2.9157801 | −2.9157801 | agrees |
| S.3.1 | pulsating membrane: G₁₁ | 2.317907 | 2.317907 | agrees |
| S.3.1 | pulsating membrane: G₂₂ | 0.90543241 | 0.90543241 | agrees |
| S.3.1 | pulsating membrane: Nambu-Goto action | −29.297758 | −29.297758 | agrees |
| 3.8 | pulsating membrane: action | −44.513067 | −44.513067 | agrees |
| S.3.1 | pulsating membrane: P₀ | −2.7378555 | −2.7378555 | agrees |
| S.3.1 | pulsating membrane: P₂ | −0.30731395 | −0.30731395 | agrees |
| S.3.1 | pulsating membrane: P₃ | 0.12804748 | 0.12804748 | agrees |
| 3.9 | pulsating membrane: (dρ/dτ)², E of the same time | 1.6241935 | 1.6241935 | agrees |
| S.3.1 | pulsating membrane: E(ρ = 11/10)/E(ρ = 4/5) | 1 | 1.556384 | differs |
| 3.12 | ψ₁(τ): action | −39.777413 | −39.777413 | agrees |
| 3.13 | ψ₁(τ): Nambu-Goto action | −8.1679747 | −8.1679747 | agrees |
| S.3.1 | ψ₁(τ): E | 108.0862 | 108.0862 | agrees |
| S.3.1 | ψ₁(τ): action for Δ = 0 | −39.35359 | −39.35359 | agrees |
| 3.15 | ψ₁(τ): the first integrals solve the constraint | −3.4933466 | −3.4933466 | agrees |
| S.3.1 | ψ₁(τ): the constant of (3.15) for this D₂ | 0.140625 | 0.140625 | agrees |
| S.3.1 | α(τ): E by the momenta | 53.419981 | 53.419981 | agrees |
| S.3.1 | α(τ): Λ₁⁵ | 287.31928 | 0.5 | differs |
| S.3.1 | α(τ): Λ₂⁵ | −238.61607 | 0.4 | differs |
| S.3.1 | α(τ): P₀ | −29.728821 | −0.80280068 | differs |
| S.3.1 | α(τ): U on the constraints | 1.4291383 | 1.4291383 | agrees |
| 3.18 | α(τ): the first integrals solve the constraint | 0.5023229 | 0.5023229 | agrees |
| S.3.1 | α(τ): dτ/dρ | 2.5499247 | 2.5499247 | agrees |
| S.3.1 | α(τ): dτ/dα | 1.6453945 | 1.6453945 | agrees |
| 3.21 | P₀ | −3.9156059 | −3.9156059 | agrees |
| 3.21 | P₃ | −1.1709088 | −1.1709088 | agrees |
| 3.22 | E | 162.84988 | 162.84988 | agrees |
| S.3.2 | first ansatz: Λ₁·p with Λ₁³ | 0 | 0 | agrees |
| S.3.2 | first ansatz: Λ₂·p with Λ₂³ | 0 | 0 | agrees |
| S.3.2 | E = p₂Δ₂₃/Δ₀₃ | 9.5 | 9.5 | agrees |
| S.3.2 | E = −p₃Δ₂₃/Δ₀₂ | 9.5 | 9.5 | agrees |
| S.3.2 | first ansatz: W(ρ) | 0.0060756605 | 0.0060756605 | agrees |
| S.3.2 | first ansatz: dτ/dρ | 9.6219814 | 9.6219814 | agrees |
| S.3.2 | first ansatz: integrand of X⁰ | 0.84570299 | 0.84570299 | agrees |
| S.3.2 | first ansatz: integrand of X² | 0.50471942 | 0.50471942 | agrees |
| S.3.2 | first ansatz: integrand of X³ | −0.56528575 | −0.56528575 | agrees |
| S.3.2 | second ansatz: Λ₁·p with Λ₁⁵ | 0 | 0 | agrees |
| S.3.2 | second ansatz: Λ₂·p with Λ₂⁵ | 0 | 0 | agrees |
| S.3.2 | second ansatz: Uᴬ(ρ, α) | 0.017564041 | 0.017564041 | agrees |
| S.3.2 | α fixed: dτ/dρ | 10.77928 | 10.77928 | agrees |
| S.3.2 | α fixed: integrand of X⁰ | 0.94742118 | 0.94742118 | agrees |
| S.3.2 | α fixed: integrand of X² | 0.5654253 | 0.5654253 | agrees |
| S.3.2 | α fixed: integrand of X³ | −0.63327633 | −0.63327633 | agrees |
| S.3.2 | α fixed: integrand of X⁵ | 1.1214677 | 1.1214677 | agrees |
| S.3.2 | ρ fixed: dτ/dα | 5.3896398 | 5.3896398 | agrees |
| S.3.2 | ρ fixed: integrand of X⁰ | 0.47371059 | 0.47371059 | agrees |
| S.3.2 | ρ fixed: integrand of X² | 0.28271265 | 0.28271265 | agrees |
| S.3.2 | ρ fixed: integrand of X³ | −0.31663817 | −0.31663817 | agrees |
| S.3.2 | ρ fixed: integrand of X⁵ | 0.56073384 | 0.56073384 | agrees |
| S.3.2 | both vary: -4 D₄(ρ) | 0.10582546 | 0.10582546 | agrees |
| 3.24 | both vary: F₁(ρ) | 0.12620243 | 0.10582546 | differs |
| 3.25 | both vary: F₄(α) | 0.002814775 | 0.002814775 | agrees |
| S.3.2 | both vary: dτ/dρ | 6.2734845 | 6.2734845 | agrees |
| S.3.2 | both vary: dτ/dα | 9.6166118 | 9.6166118 | agrees |
| S.3.2 | both vary: integrand of X⁰ | 0.55139418 | 0.55139418 | agrees |
| S.3.2 | both vary: integrand of X² | 0.32907457 | 0.32907457 | agrees |
| S.3.2 | both vary: integrand of X³ | −0.36856352 | −0.36856352 | agrees |
| S.3.2 | both vary: integrand of X⁵ | 1.0005046 | 1.0005046 | agrees |
| A.1 | linear gauges: Lagrangian | −53.700743 | −53.700743 | agrees |
| A.2 | linear gauges: constraint of λ⁰ | 2.0201033 | 2.0201033 | agrees |
| A.3 | linear gauges: constraint of λ¹ | 0.51630713 | 0.51630713 | agrees |
| A.3 | linear gauges: constraint of λ² | 4.0982562 | 4.0982562 | agrees |
| S.A.1 | linear gauges: 4λ⁰ E/V | 7.6437598 | 7.6437598 | agrees |
| A.4 | linear gauges: -2λ⁰ E/V on the constraints | −9.1211082 | −9.1211082 | agrees |
| A.5 | linear gauges: 2λ⁰ P, component 0 | −3.7390128 | −3.7390128 | agrees |
| A.5 | linear gauges: 2λ⁰ P, component 3 | 1.1895848 | 1.1895848 | agrees |
| A.5 | linear gauges: 2λ⁰ P, component 4 | 1.5202006 | 1.5202006 | agrees |
| A.5 | linear gauges: 2λ⁰ P, component 1 | 2.7906136 | 2.7906136 | agrees |
| A.5 | linear gauges: 2λ⁰ P, component 2 | −0.58421548 | −0.58421548 | agrees |
| A.6 | Λ₁·P on the constraints | 0 | 0 | agrees |
| A.6 | Λ₂·P on the constraints | 0 | 0 | agrees |
| A.8 | linear gauges: Uᴸ on the constraints | 1.4632081 | 1.4632081 | agrees |
| S.A.1 | linear gauges: Aᴸ₁ | 1.2927451 | 1.2927451 | agrees |
| S.A.1 | linear gauges: Aᴸ₂ | 0.4036368 | 0.4036368 | agrees |
| A.9 | linear gauges: equation of motion, a = 1 | 4.032035 | 4.032035 | agrees |
| A.9 | linear gauges: equation of motion, a = 2 | 0.81073606 | 0.81073606 | agrees |
| S.A.2 | general gauges: Lagrangian | −53.700743 | −53.700743 | agrees |
| A.10 | general gauges: constraint of λ⁰ | 2.0201033 | 2.0201033 | agrees |
| A.11 | general gauges: constraint of λ¹ | 0.51630713 | 0.51630713 | agrees |
| A.11 | general gauges: constraint of λ² | 4.0982562 | 4.0982562 | agrees |
| A.12 | general gauges: 2λ⁰ P₀ | −3.7390128 | −3.7390128 | agrees |
| A.12 | general gauges: 2λ⁰ P₃ | 1.1895848 | 1.1895848 | agrees |
| A.12 | general gauges: 2λ⁰ P₄ | 1.5202006 | 1.5202006 | agrees |
| S.A.2 | general gauges: U(in) | −3.4059159 | −3.4059159 | agrees |
| S.A.2 | general gauges: A(in)₀ | 1.3218438 | 1.3218438 | agrees |
| S.A.2 | general gauges: A(in)₁ | 0.82643337 | 0.82643337 | agrees |
| A.16 | dY⁰/dτ by the momenta | 1.2 | 1.2 | agrees |
| A.16 | dY³/dτ by the momenta | 0.66666667 | 0.66666667 | agrees |
| A.16 | dY⁴/dτ by the momenta | 0.14285714 | 0.14285714 | agrees |
| S.A.2 | effective metric h₁₁ | 2.6105105 | 2.6105105 | agrees |
| S.A.2 | effective metric h₁₂ | 0.22703024 | 0.22703024 | agrees |
| S.A.2 | effective metric h₂₂ | 1.9515267 | 1.9515267 | agrees |
| S.A.2 | Uᴬ | −0.5987642 | −0.5987642 | agrees |
| S.A.2 | Uᴬ on the constraints | 1.4213391 | 1.4213391 | agrees |
| S.A.2 | Aᴬ₁ | 1.3540389 | 1.3540389 | agrees |
| S.A.2 | Aᴬ₂ | 0.39472448 | 0.39472448 | agrees |
| S.A.2 | general gauges: equation of motion, a = 1 | 3.9573642 | 3.9573642 | agrees |
| S.A.2 | general gauges: equation of motion, a = 2 | 0.81639778 | 0.81639778 | agrees |
| A.20 | integrand of X⁰(X¹) | 1.6841318 | 1.6841318 | agrees |
| A.20 | integrand of X³(X¹) | 0.55680129 | 0.55680129 | agrees |
| A.20 | integrand of X⁴(X¹) | 0.53098763 | 0.53098763 | agrees |

## 5. The energy in linear gauges

In the linear gauges of Section 3.1, λ⁰ is constant and t = τ. The paper finds

E = −V P₀ = ((4π lp R)²/(2λ⁰)) cosh²ρ

and treats E as a constant in (3.9), because P₀ is conserved. But then cosh²ρ is constant too, and the membrane does not move. The conservation of P₀ is the equation of motion of t. It is not contained in the equation of motion of ρ and the constraint, which (3.9) solves. Between ρ = 4/5 and ρ = 11/10, the printed E changes by the factor 1.556.

The same holds for the other two embeddings of Section 3.1. The momentum of a coordinate xμ is g(μμ)(Λ₀ − λⁱΛᵢ)/(2λ⁰). It can only be constant with a changing g(μμ) if Λ₀ = λⁱΛᵢ for this μ. If this holds for all μ, all momenta and the energy are zero.

There are two ways out. Either λ⁰ is allowed to depend on τ, as the action of Nambu-Goto does implicitly for t = τ. Or t is a function of τ, which is the general gauge of Section 3.2. There, the momenta are constant by construction. All formulas of that section that we compared are right, except for one sign. A membrane that pulsates as in (2.4) is contained in the first ansatz of Section 3.2, with p₂ = p₃ = 0 and Λ₁⁰ = Λ₂⁰ = 0.

With E understood as the energy at the same time, the formulas of Section 3.1 satisfy the constraint, and the table compares them in this sense.

## 6. The other corrections

**The sign in (3.24).** From F₁ = −4D₄ with the printed D₄, which is right, the first line of (3.24) is

F₁ = ((2λ⁰)²/(2π)⁴) (E²/cosh²ρ − 2(p₂² + p₃²)/sinh²ρ) + …

The paper has a plus sign in the bracket. The repulsion from ρ = 0 by the momenta p₂ and p₃ would become an attraction.

**The energy with three momenta.** The paper defines E = −(2π)²Λ₀·P. In the formulas for Λ₁⁵, Λ₂⁵ and P₀ that follow, E must therefore be replaced by E/(2π)².

## 7. What Lean 4 certifies

**The theorems of m2_branes.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| linear_gauge | A momentum that is constant while the metric changes is zero |
| first_integrals | The first integrals for two coordinates solve the constraint |
| radial_integral | F₁ = −4D₄, with the corrected sign |
| charges_from_windings | The two relations of E with p₂ and p₃ |

**What is assumed.** The form of the action and the reduced equations of motion are checked numerically and not in Lean.

## 8. Limitations

- Agreement with the integrals shows that a formula follows from the metric and the ansatz. It does not test the dual gauge theory.
- The numerical comparison is made at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
- The differences, where there are any, have not been discussed with the author.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 9. How to reproduce the results

### What you need

A Linux machine, x86_64 or aarch64, with git and Docker. The numbers need about 3 GB of disk and 4 GB of memory. The Lean certificates need about 12 GB more disk and 8 GB of memory. No Mathematica, Maple or Python is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
git clone https://github.com/quanterall/erlang-lean4.git
cd pqcf
ls comparison/bozhilov/m2_branes.erl examples/lean/certificates/m2_branes.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0309215 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_hep-th_0309215_M2_AdS7_S4/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary hep-th/0309215: 103 comparisons; printed form agrees in 98,
         differs in 5; of 4 corrected forms 4 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript hep-th/0309215
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| generic background | gmn/1, bmn/1 at x¹, x² = 3/7, 5/9; windings gp/0; velocities v0/0, w0/0 |
| multipliers | λ⁰, λ¹, λ² = 2/3, 3/10, −1/5; T₂ = 3/8: pr0/0 |
| AdS₇ × S⁴, linear | lp R = 5/7, T₂ = 3/10, λ⁰ = 2/3; ρ, ψ₁, α = 4/5, 7/10, 2/5: examples/1, four/3 |
| general gauges | E, p₂, p₃, p₅ = 19/2, 5/4, −7/5, 4/3; T₂ = 1/50: gauges/3 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(3.24) both vary: F_1(rho) 0.1262024253 0.1058254649 DIFFERS
       corrected 0.1058254649 agrees
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  m2_branes.lean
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

The program is in the folder comparison/bozhilov [17]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

## 10. Conclusion

The general formulas and the solutions in general gauges are right, except for one sign. The solutions in linear gauges solve the constraint but not the equation of motion of the time coordinate. They should be replaced by those in general gauges.

## References

[1] P. Bozhilov. M2-brane Solutions in AdS₇ × S⁴. JHEP 0310 (2003) 032. <https://arxiv.org/abs/hep-th/0309215>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. A semi-classical limit of the gauge/string correspondence. Nucl. Phys. B636, 99 (2002). <https://arxiv.org/abs/hep-th/0204051>

[6] S. Frolov, A. A. Tseytlin. Semiclassical quantization of rotating superstring in AdS₅ × S⁵. JHEP 0206, 007 (2002). <https://arxiv.org/abs/hep-th/0204226>

[7] E. Sezgin, P. Sundell. Massless Higher Spins and Holography. Nucl. Phys. B644, 303 (2002). <https://arxiv.org/abs/hep-th/0205131>

[8] M. Alishahiha, M. Ghasemkhani. Orbiting Membranes in M-theory on AdS₇ × S⁴ Background. JHEP 0208 (2002) 046. <https://arxiv.org/abs/hep-th/0206237>

[9] M. Alishahiha, A. E. Mosaffa. Circular Semiclassical String solutions on Confining AdS/CFT Backgrounds. JHEP 0210 (2002) 060. <https://arxiv.org/abs/hep-th/0210122>

[10] S. A. Hartnoll, C. Nunez. Rotating membranes on G₂ manifolds, logarithmic anomalous dimensions and N=1 duality. JHEP 0302, 049 (2003). <https://arxiv.org/abs/hep-th/0210218>

[11] P. Bozhilov. Probe Branes Dynamics: Exact Solutions in General Backgrounds. Nucl.Phys. B656 (2003) 199-225. <https://arxiv.org/abs/hep-th/0211181>

[12] P. Bozhilov. Membrane solutions in M-theory. JHEP 0508 (2005) 087. <https://arxiv.org/abs/hep-th/0507149>

[13] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[14] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[15] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[16] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[17] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

