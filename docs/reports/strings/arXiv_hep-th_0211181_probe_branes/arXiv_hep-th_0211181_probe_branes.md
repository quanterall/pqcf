# Probe branes in general backgrounds, recalculated and checked with Lean 4: the formulas of hep-th/0211181

Quanterall · 2026-12-28  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the dynamics of probe p-branes and Dp-branes in general backgrounds, published by Bozhilov [1]. The reference values are computed in PQCF from one Lagrangian for the membrane and the D2-brane, in a background without any special form. Of 116 formulas compared, 112 agree with the paper, among them all results for p-branes and the explicit solutions. The other four agree after a correction. The main one concerns the D-brane action without a square root: it must contain det(G(ij) + F(ij)) and not det G(ij), and the two differ when the total field along the brane is not zero. One term in the linear gauge has the wrong sign, in the energy and in the potential. The solutions with one varying coordinate need a further condition. The central steps are also proved in Lean 4.

**Keywords:** probe branes, D-branes, Dirac-Born-Infeld action, exact solutions, effective potential, first integrals, PQCF, Rust, Lean 4, reproduction

## 1. Introduction

A probe brane moves in a given background and does not change it. Such branes are used to study black holes [2] [3], short distances [4], singular spacetimes [5] and the cosmological constant [6]. The action of a D-brane also has solutions that describe strings ending on it [7] or tubes [8].

The paper [1] looks for solutions that exist in every background with some isometries. It uses actions without a square root, for p-branes and for Dp-branes. Actions of this kind for D-branes were introduced in [9] [10] [11]. If the fields depend on τ only, the brane moves like a particle in an effective potential and an effective gauge field. The paper derives them in static gauge, in linear gauges and for a more general ansatz, and gives the solutions. It continues work on null branes [12], on strings [13] and on probe branes in static gauge [14].

## 2. What is compared

- **Compared**: the actions of Section 2 with their momenta, constraints and equations of motion; in Section 3, for p-branes and Dp-branes in all three gauges, the reduced Lagrangian, the constraints, the energy, the momenta, the effective potential and gauge field, and the equations of motion; the effective metric h(ab); the solutions (3.53) to (3.55); the equation for a diagonal metric and the first integrals (3.62) and (3.64); the solution for zero tension in the last section.
- **Not compared**: the generalised Polyakov action for D-branes, which the paper only quotes.
- **Signs**: we take the upper sign of ±. In 𝒰 for the D-brane in the whole spacetime, one tension is printed as that of the p-brane. We read it as that of the D-brane.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s reduced formulas. The membrane (p = 2) and the D2-brane have one Lagrangian here, a function of three tangent vectors and the multipliers. The momenta, the energy and the constraints are its derivatives, and the equations of motion its Euler-Lagrange equations.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [15]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The generic background.** It has five coordinates, and three of them are isometries. All components of the metric, of the 2-form b and of the 3-form are nonzero polynomials in the other two, with rational coefficients. The constant field F has three nonzero components. The index sums of the paper are written out by the file einstein.py.

**The multipliers.** They are arbitrary numbers in most rows, so that a formula is tested as an identity, and not only on solutions. For the comparison with the actions of Nambu-Goto and Dirac-Born-Infeld, we solve the constraints for them.

**Lean 4** [16] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [17] and were checked with lean-check [18].

## 4. Results

112 of the 116 comparisons agree with the paper as printed. The other four have a corrected form that agrees.

**S.: section without equation numbers. For zeros, the printed side is the claim. The potentials are compared for arbitrary multipliers and velocities. Static, linear and general stand for the three gauges of Section 3.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 2.2 | metric γ(mn) by the Polyakov Lagrangian, 01 | −1.1967762 | −1.1967762 | agrees |
| 2.2 | the same at γ(mn) = G(mn) | 0 | 0 | agrees |
| S.2.1 | Polyakov Lagrangian at γ(mn) = G(mn) | −17.159261 | −17.159261 | agrees |
| 2.8 | Lagrangian without the multipliers | −18.121082 | −18.121082 | agrees |
| 2.9 | G G⁰⁰ = det G(ij) | 83.23804 | 83.23804 | agrees |
| 2.9 | the determinant G | −2093.7972 | −2093.7972 | agrees |
| S.2.1 | momentum P₀ of the Nambu-Goto Lagrangian | −7.7093873 | −7.7093873 | agrees |
| S.2.1 | constraint C₀ on these momenta | 0 | 0 | agrees |
| S.2.1 | constraint C₁ on these momenta | 0 | 0 | agrees |
| S.2.1 | canonical Hamiltonian | 0 | 0 | agrees |
| 2.4 | momentum P₀ with the multipliers | −7.9845683 | −7.9845683 | agrees |
| 2.5 | Lagrangian, first form, by the Hamiltonian | −15.777691 | −15.777691 | agrees |
| 2.5 | Lagrangian, second form | −15.777691 | −15.777691 | agrees |
| 2.5 | p-brane Lagrangian, multipliers eliminated: Nambu-Goto | −20.120927 | −20.120927 | agrees |
| 2.6 | constraint of λ⁰ | −7.1008179 | −7.1008179 | agrees |
| 2.7 | constraint of λ¹ | −2.7405983 | −2.7405983 | agrees |
| 2.10 | equation of motion of X¹ | −1.0280022 | −1.0280022 | agrees |
| S.4 | F(λ(i)τ + ξ(i)): equations, constraints, T = 0 | 0 | 0 | agrees |
| 2.12 | D-brane Lagrangian, multipliers eliminated, F₁₂ = 0 | −14.587661 | −14.587661 | agrees |
| 2.12 | the same, F₁₂ ≠ 0: Dirac-Born-Infeld | −14.458376 | −14.846902 | differs |
| 3.18 | static gauge potential on a Dirac-Born-Infeld motion | 1.5911656 | 1.4632081 | differs |
| 2.13 | constraint of λ⁰ | −14.139272 | −14.139272 | agrees |
| 2.14 | constraint of λ¹ | −1.2508185 | −1.2508185 | agrees |
| 2.15 | constraint of κ¹ | 0.44251656 | 0.44251656 | agrees |
| 2.16 | constraint of λ⁰ with that of κ inserted | −1.7327589 | −1.7327589 | agrees |
| 2.17 | equation of motion of X¹ | 0.4384875 | 0.4384875 | agrees |
| 3.7 | p-brane, static: reduced Lagrangian | −3.0757175 | −3.0757175 | agrees |
| 3.8 | p-brane, static: constraint of λ⁰ | −0.62985225 | −0.62985225 | agrees |
| 3.9 | p-brane, static: constraint of λ¹ | −0.11864773 | −0.11864773 | agrees |
| S.3.1 | p-brane, static: conserved energy | 6.6498833 | 6.6498833 | agrees |
| 3.10 | p-brane, static: energy by the momentum of τ | −4.3257659 | −4.3257659 | agrees |
| 3.11 | p-brane, static: momentum P₁ | 1.9897619 | 1.9897619 | agrees |
| 3.12 | p-brane, static: effective potential | 3.4648567 | 3.4648567 | agrees |
| 3.13 | p-brane, static: effective gauge field 𝒜₁ | 0.49189342 | 0.49189342 | agrees |
| 3.13 | p-brane, static: effective gauge field 𝒜₂ | 0.44808736 | 0.44808736 | agrees |
| 3.13 | p-brane, static: equation of motion of X¹ | 2.5475945 | 2.5475945 | agrees |
| 3.13 | p-brane, static: equation of motion of X² | 0.16986308 | 0.16986308 | agrees |
| S.3.1 | D-brane, static: reduced Lagrangian | −2.5129737 | −2.5129737 | agrees |
| 3.14 | D-brane, static: constraint of λ⁰ | 0.92511842 | 0.92511842 | agrees |
| 3.15 | D-brane, static: constraint of λ¹ | 0.28368463 | 0.28368463 | agrees |
| 3.15 | D-brane, static: constraint of κ¹ | 0.045964079 | 0.045964079 | agrees |
| S.3.1 | D-brane, static: conserved energy | 7.8434275 | 7.8434275 | agrees |
| 3.16 | D-brane, static: energy by the momentum of τ | −3.9680265 | −3.9680265 | agrees |
| 3.17 | D-brane, static: momentum P₁ | 1.8380329 | 1.8380329 | agrees |
| S.3.1 | D-brane, static: momentum along Λ₀ by the energy | −2.0083815 | −2.0083815 | agrees |
| S.3.1 | D-brane, static: momentum along Λ₁ by F(ij) | −0.26239067 | −0.26239067 | agrees |
| 3.18 | D-brane, static: effective potential | 1.5558336 | 1.5558336 | agrees |
| 3.19 | D-brane, static: effective gauge field 𝒜₁ | 0.3401644 | 0.3401644 | agrees |
| 3.19 | D-brane, static: effective gauge field 𝒜₂ | −0.29674682 | −0.29674682 | agrees |
| 3.19 | D-brane, static: equation of motion of X¹ | 2.7892525 | 2.7892525 | agrees |
| 3.19 | D-brane, static: equation of motion of X² | 0.5345766 | 0.5345766 | agrees |
| 3.20 | p-brane, linear: reduced Lagrangian | −24.594566 | −24.594566 | agrees |
| 3.21 | p-brane, linear: constraint of λ⁰ | 10.799947 | 10.799947 | agrees |
| 3.22 | p-brane, linear: constraint of λ¹ | −0.73604547 | −0.73604547 | agrees |
| S.3.2 | p-brane, linear: conserved energy | 31.655403 | 31.655403 | agrees |
| 3.23 | p-brane, linear: energy by the momentum of τ | −13.514861 | −13.514861 | agrees |
| 3.24 | p-brane, linear: momentum P₁ | 0.78598185 | 0.78598185 | agrees |
| S.3.2 | p-brane, linear: effective potential | −3.1624731 | −3.1624731 | agrees |
| S.3.2 | p-brane, linear: effective gauge field 𝒜₁ | −0.71188663 | −0.71188663 | agrees |
| S.3.2 | p-brane, linear: effective gauge field 𝒜₂ | −0.37986812 | −0.37986812 | agrees |
| S.3.2 | p-brane, linear: equation of motion of X¹ | 2.8935829 | 2.8935829 | agrees |
| S.3.2 | p-brane, linear: equation of motion of X² | 5.1802198 | 5.1802198 | agrees |
| S.3.2 | D-brane, linear: reduced Lagrangian | −22.553933 | −22.553933 | agrees |
| 3.25 | D-brane, linear: constraint of λ⁰ | 15.206543 | 15.206543 | agrees |
| 3.26 | D-brane, linear: constraint of λ¹ | 0.1169473 | 0.1169473 | agrees |
| 3.26 | D-brane, linear: constraint of κ¹ | −1.2456463 | −1.2456463 | agrees |
| S.3.2 | D-brane, linear: conserved energy | 37.223467 | 38.873626 | differs |
| 3.27 | D-brane, linear: energy by the momentum of τ | −14.545357 | −14.545357 | agrees |
| 3.28 | D-brane, linear: momentum P₁ | 0.4580343 | 0.4580343 | agrees |
| S.3.2 | D-brane, linear: momentum along Λ₀ by the energy | −7.6748089 | −7.6748089 | agrees |
| S.3.2 | D-brane, linear: momentum along Λ₁ by F(ij) | −0.26239067 | −0.26239067 | agrees |
| S.3.2 | D-brane, linear: effective potential | −6.6695436 | −8.3197026 | differs |
| S.3.2 | D-brane, linear: effective gauge field 𝒜₁ | −1.0398342 | −1.0398342 | agrees |
| S.3.2 | D-brane, linear: effective gauge field 𝒜₂ | 0.1993356 | 0.1993356 | agrees |
| S.3.2 | D-brane, linear: equation of motion of X¹ | 4.1525162 | 4.1525162 | agrees |
| S.3.2 | D-brane, linear: equation of motion of X² | 5.0870535 | 5.0870535 | agrees |
| S.3.3 | p-brane, general: reduced Lagrangian | −43.343044 | −43.343044 | agrees |
| 3.29 | p-brane, general: constraint of λ⁰ | −9.5558617 | −9.5558617 | agrees |
| 3.30 | p-brane, general: constraint of λ¹ | 1.154317 | 1.154317 | agrees |
| S.3.3 | p-brane, general: momentum P₁ | 1.0299544 | 1.0299544 | agrees |
| 3.33 | p-brane, general: potential 𝒰(in), up to a constant | −30.192195 | −30.192195 | agrees |
| 3.33 | p-brane, general: gauge field 𝒜₁(in) | −0.71188663 | −0.71188663 | agrees |
| 3.34 | p-brane, general: equation of motion of Y¹ | 0.23001927 | 0.23001927 | agrees |
| 3.34 | p-brane, general: equation of motion of Y² | 6.3712128 | 6.3712128 | agrees |
| S.3.3 | D-brane, general: reduced Lagrangian | −36.576012 | −36.576012 | agrees |
| 3.39 | D-brane, general: constraint of λ⁰ | −5.1492658 | −5.1492658 | agrees |
| 3.40 | D-brane, general: constraint of λ¹ | 2.0073098 | 2.0073098 | agrees |
| 3.41 | D-brane, general: constraint of κ¹ | −2.606703 | −2.606703 | agrees |
| 3.42 | D-brane, general: conserved momentum P₃ | 3.6811706 | 3.6811706 | agrees |
| S.3.3 | D-brane, general: momentum along Λ₁ by F(ij) | −0.26239067 | −0.26239067 | agrees |
| 3.43 | D-brane, general: potential 𝒰(in), up to a constant | −36.541302 | −36.541302 | agrees |
| 3.43 | D-brane, general: gauge field 𝒜₁(in) | −1.0398342 | −1.0398342 | agrees |
| 3.44 | D-brane, general: equation of motion of Y¹ | 2.3878631 | 2.3878631 | agrees |
| 3.44 | D-brane, general: equation of motion of Y² | 6.0052065 | 6.0052065 | agrees |
| 3.35 | p-brane, velocity of Y³ by the momenta | 0.5 | 0.5 | agrees |
| S.3.3 | effective metric h₁₁ | 2.6105105 | 2.6105105 | agrees |
| S.3.3 | effective metric h₁₂ | 0.22703024 | 0.22703024 | agrees |
| S.3.3 | effective metric h₂₂ | 1.9515267 | 1.9515267 | agrees |
| 3.38 | p-brane, effective potential 𝒰 at fixed momenta | 10.977201 | 10.977201 | agrees |
| 3.38 | p-brane, effective gauge field 𝒜₁ at fixed momenta | −0.40662031 | −0.40662031 | agrees |
| 3.38 | p-brane, effective gauge field 𝒜₂ at fixed momenta | −0.26319466 | −0.26319466 | agrees |
| 3.37 | p-brane, equation of motion of Y¹ with h(ab) | 0.35109253 | 0.35109253 | agrees |
| 3.37 | p-brane, equation of motion of Y² with h(ab) | 6.2917976 | 6.2917976 | agrees |
| 3.54 | p-brane, solution X³ as a function of X¹ | −0.7093527 | −0.7093527 | agrees |
| 3.45 | D-brane, velocity of Y³ by the momenta | 0.5 | 0.5 | agrees |
| 3.47 | D-brane, effective potential 𝒰 at fixed momenta | 6.5706049 | 6.5706049 | agrees |
| 3.47 | D-brane, effective gauge field 𝒜₁ at fixed momenta | −0.73456786 | −0.73456786 | agrees |
| 3.47 | D-brane, effective gauge field 𝒜₂ at fixed momenta | 0.31600907 | 0.31600907 | agrees |
| 3.46 | D-brane, equation of motion of Y¹ with h(ab) | 2.5110673 | 2.5110673 | agrees |
| 3.46 | D-brane, equation of motion of Y² with h(ab) | 5.8948921 | 5.8948921 | agrees |
| 3.55 | D-brane, solution X³ as a function of X¹ | −0.7093527 | −0.7093527 | agrees |
| S.3.4 | constraint of κ¹ by the momenta | 2.606703 | 2.606703 | agrees |
| 3.53 | τ as a function of one coordinate | 1.1212238 | 1.1212238 | agrees |
| 3.56 | equation of motion for a diagonal metric | 0 | 0 | agrees |
| 3.62 | first integrals on the effective constraint | −3.32298 | −3.32298 | agrees |
| 3.64 | first integral of Y(r) | 2.8261727 | 2.8261727 | agrees |

## 5. The corrections

**The determinant in the D-brane action.** The paper replaces the Dirac-Born-Infeld action by one without a square root. It contains the multipliers λ⁰, λ(i), κ(i) and the term

(2λ⁰T)² det G(ij), printed in (2.12).

We solve the constraints for the multipliers and insert them. The result agrees with the Dirac-Born-Infeld Lagrangian if the total field F(ij) = b(ij) + 2πα′F°(ij) along the brane vanishes. Otherwise it does not. The right term is

(2λ⁰T)² det(G(ij) + F(ij)).

With it, both Lagrangians agree. For p = 2, this adds (2λ⁰T F₁₂)².

The reason holds for every p. The constraints of λ and κ can be written with the matrix M(ij) = G(ij) + F(ij):

G(0j) + F(0j) = (λ(i) + κ(i)) M(ij), G(0j) − F(0j) = (λ(i) − κ(i)) M(ji).

Then det(G(mn) + F(mn)) is det M times the bracket that also stands in the constraint of λ⁰. So the determinant of M appears, and not that of G(ij). For a D-string (p = 1), F(ij) is zero and nothing changes.

**What this changes.** Apart from the sign discussed below, every later formula for D-branes follows correctly from the printed action. To describe a brane with the Dirac-Born-Infeld action, det(G(ij)) must be replaced by det(G(ij) + F(ij)) in all of them, from (2.13) on. The table shows this for the potential in static gauge. We take a motion, compute the multipliers and the energy from the Dirac-Born-Infeld Lagrangian, and compare g(ab)V(a)V(b), where V is the velocity, with the potential. The gauge fields 𝒜 and the constraints of λ(i) and κ(i) stay the same.

**The sign of one term in the linear gauge.** In the reduced Lagrangian for the D-brane, the paper has the term

−2κ(i)Λ(i)(μ) (Λ₀(ν) − λ(j)Λ(j)(ν)) b(μν),

and this is right. The conserved energy must contain the same term with a plus sign, and the potential 𝒰 with a minus sign. Both are printed with the opposite sign. The same potential is right in the earlier paper [14], where the indices of b are in the other order. The potential for the general ansatz (3.43) also has the right sign. So this is probably a misprint, but it changes the motion: the term depends on the coordinates X(a).

## 6. One condition

**Coordinates that are kept fixed.** The solutions (3.53) to (3.55) have one varying coordinate X(a), and all others are constant. The paper calls this an exact solution without further conditions. But the equations of motion of the constant coordinates must hold too. They require, for every b ≠ a,

∂(b)(𝒢(aa) 𝒰) = 2 𝒢(aa) (∂(a)𝒜(b) − ∂(b)𝒜(a)) V,

where V is the velocity of X(a). If the background depends on X(a) only, this reduces to a condition on 𝒜(b). If it depends on other coordinates, their constant values are not free. Lean proves this condition.

## 7. What Lean 4 certifies

**The theorems of probe_branes.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| lapse_eliminated | λ⁰ eliminated: the Lagrangian becomes −T√(−AG) |
| born_infeld_determinant | λ, κ eliminated: det(G + F) has the factor det(G(ij) + F(ij)) |
| printed_determinant | The printed term with det G(ij) is right only for F₁₂ = 0 |
| kappa_inserted | The constraint of κ inserted into that of λ⁰ |
| energy_by_momentum | The energy as the momentum of τ, on the constraints |
| linear_gauge_sign | The term with κ and b in the energy has a fixed sign |
| effective_metric | A cyclic coordinate eliminated: h = m − c²/g |
| diagonal_equation | The equation of motion for a diagonal metric |
| fixed_coordinate | The condition under which a coordinate stays constant |
| first_integral_r | The first integral of Y(r) from the others and the constraint |

**What is assumed.** The index sums in the generic background, and the general ansatz with its three isometries, are checked numerically and not in Lean.

## 8. Limitations

- Agreement shows that a formula follows from the action of the brane. We do not ask if the background fields solve the equations of supergravity.
- We calculate for p = 2 only. The argument for the determinant holds for all p.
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
ls comparison/bozhilov/probe_branes.erl examples/lean/certificates/probe_branes.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0211181 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_hep-th_0211181_probe_branes/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which a few seconds are the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary hep-th/0211181: 116 comparisons; printed form agrees in 112,
         differs in 4; of 4 corrected forms 4 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript hep-th/0211181
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| generic background | gmn/1, bmn/1 in m2_branes.erl, bmn/1 in strings_b.erl; x¹, x² = 3/7, 5/9 |
| multipliers | λ⁰, λ¹, λ² = 2/3, 3/10, −2/5; κ¹, κ² = 1/4, 5/7: par/1 |
| constants | T = 3/8; e(aΦ) = 7/5; F₀₁, F₀₂, F₁₂ = 2/9, −1/3, 4/7; πα′ = 3/5: par/1, pal/0 |
| velocities, accelerations | vd/1, acc/1 |
| vectors Λ₀, Λ₁, Λ₂ | lam/1 |
| fields of Section 2 | polynomials at τ, ξ¹, ξ² = 1/2, 1/3, 1/4: xf/1, q0/0 |
| diagonal metric | three coordinates: dgg/1, dgu/1, dga/1 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(2.12) the same, F_12 not zero: Dirac-Born-Infeld
       -14.45837619 -14.84690160 DIFFERS
       corrected -14.84690160 agrees
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  probe_branes.lean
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

The program is in the folder comparison/bozhilov [19]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

## 10. Conclusion

The results for p-branes are right in all three gauges, including the effective metric and the explicit solutions. The D-brane action needs the determinant of G(ij) + F(ij) in place of that of G(ij), unless the total field along the brane vanishes. With this replacement, and one sign in the linear gauge, the results for D-branes hold as well. Solutions with constant coordinates need one more condition.

## References

[1] P. Bozhilov. Probe Branes Dynamics: Exact Solutions in General Backgrounds. Nucl.Phys. B656 (2003) 199-225. <https://arxiv.org/abs/hep-th/0211181>

[2] M. Douglas, J. Polchinski, A. Strominger. Probing Five-Dimensional Black Holes with D-Branes. JHEP 9712, 003 (1997). <https://arxiv.org/abs/hep-th/9703031>

[3] J. M. Maldacena. Probing Near Extremal Black Holes with D-branes. Phys.Rev. D57 (1998) 3736-3741. <https://arxiv.org/abs/hep-th/9705053>

[4] M. R. Douglas, D. Kabat, P. Pouliot, S. H. Shenker. D-branes and Short Distances in String Theory. Nucl. Phys. B485, 85 (1997). <https://arxiv.org/abs/hep-th/9608024>

[5] P. Berglund, T. Hubsch, D. Minic. On Relativistic Brane Probes in Singular Spacetimes. JHEP 0101, 041 (2001). <https://arxiv.org/abs/hep-th/0012180>

[6] E. Flanagan, R. J. Hill, N. Jones, S. H. H. Tye, I. Wasserman. Probe Brane Dynamics and the Cosmological Constant. Phys.Lett. B515 (2001) 161-169. <https://arxiv.org/abs/hep-th/0105293>

[7] C. G. Callan, J. M. Maldacena. Brane Dynamics From the Born-Infeld Action. Nucl.Phys. B513 (1998) 198-212. <https://arxiv.org/abs/hep-th/9708147>

[8] R. Emparan, D. Mateos, P. Townsend. Supergravity Supertubes. JHEP 0107 (2001) 011. <https://arxiv.org/abs/hep-th/0106012>

[9] M. Abou Zeid, C. M. Hull. Intrinsic Geometry of D-Branes. Phys.Lett. B404 (1997) 264-270. <https://arxiv.org/abs/hep-th/9704021>

[10] U. Lindström, R. von Unge. A Picture of D-branes at Strong Coupling. Phys.Lett. B403 (1997) 233-238. <https://arxiv.org/abs/hep-th/9704051>

[11] H. Gustafsson, U. Lindstrom. A Picture of D-branes at Strong Coupling II. Spinning Partons. Phys.Lett. B440 (1998) 43-49. <https://arxiv.org/abs/hep-th/9807064>

[12] P. Bozhilov. Null Branes in Curved Backgrounds. Phys.Rev. D60 (1999) 125011. <https://arxiv.org/abs/hep-th/9904208>

[13] P. Bozhilov. Exact String Solutions in Nontrivial Backgrounds. Phys.Rev. D65 (2002) 026004. <https://arxiv.org/abs/hep-th/0103154>

[14] P. Bozhilov. Probe Branes Dynamics in Nonconstant Background Fields (2002). <https://arxiv.org/abs/hep-th/0206253>

[15] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[16] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[17] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[18] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[19] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

