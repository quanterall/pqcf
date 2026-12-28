# The open string ending on a D-brane in external fields, recalculated and checked with Lean 4: the formulas of hep-th/0312093

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the solutions for an open string on a D-brane in external fields, and the constraint algebra that contains the condition for them, published by Bozhilov [1]. The reference values are computed in PQCF from the Lagrangian of the string and by a Legendre transform, in a background without further symmetry. Of 131 formulas compared, 116 agree with the paper, among them the solutions, their example and all Poisson brackets. Fourteen others have corrected forms that agree. Most of them have one reason: the effective 2-form field that the new constraint produces is not antisymmetric, as the paper assumes. We give the Lagrangian and the equations of motion that hold in general. The printed ones are right for a constant 2-form, and to first order in the new multipliers. The central steps are also proved in Lean 4.

**Keywords:** string theory, D-branes, open strings, 2-form field, constraints, Poisson brackets, effective background, PQCF, Rust, Lean 4, reproduction

## 1. Introduction

An open string that ends on a D-brane in a constant 2-form field B has noncommuting end points [2] [3] [4] [5]. The brane becomes a noncommutative space. For fields that are not constant, the question is harder [6] [7] [8] [9] [10]. Related questions are the action of the tachyon [11], the mesons of theories with flavour [12], and a general treatment of the open string in a generic background [13].

The paper [1] is the second part of [14]. It has the same solutions, now for a general constant worldsheet metric, and an example that satisfies all equations and boundary conditions. The condition for solutions that move in both directions is again added to the constraints. New is the Lagrangian that follows from these constraints. It has the form of the old one, with new background fields. Solutions that move in one direction are also treated in [15], and solutions that use isometries in [16] [17].

## 2. What is compared

- **Compared**: the equations of motion and constraints; the solutions in the variables u and v; the condition (11), and both examples for it; the momenta, the boundary conditions, their solution (17), and the example (18) with its solution; the constraints (20) to (22), and all brackets; the Hamiltonian equations, momenta, constraints, Lagrangian and equations of motion, without and with the new constraint.
- **Not compared**: the interpretation of (39) by the second variation of the action, which the paper leaves for later.
- **Signs**: we take the upper sign of ± where the two cases do not differ.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s reduced formulas. The Lagrangian of the string is evaluated on two tangent vectors. The momenta and the boundary terms are its derivatives by them, and the equations of motion its Euler-Lagrange equations. The constraints I₀ and I₁ come from the variation of λ⁰ and λ¹. The Lagrangian with the new constraint is the Legendre transform of the Hamiltonian λ⁰I₀ + λ¹I₁ + λ(L)I(L).

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [18]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The generic background.** It has five coordinates, and three of them are isometries. All components of the metric and of the 2-form are nonzero polynomials in the other two, with rational coefficients. The index sums of the paper are written out by the file einstein.py.

**The brackets.** Let A and B be functions of X, P and X′ = ∂₁X. The bracket of ∫εA and ∫ηB has a part with εη′ and a part with εη. Both are computed from the derivatives of A and B on a path X(σ), P(σ). For {f(σ₁) + f(σ₂)}∂δ, they must be 2f and f′.

**Two cases for the last part.** The formulas (33) to (39) are compared in the generic background, and again with the metric kept but B constant, so that H = 0. For the corrected equations of motion, the derivatives of the new fields are computed by differences.

**Lean 4** [19] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [20] and were checked with lean-check [21].

## 4. Results

116 of the 131 comparisons agree with the paper as printed. Of the other 15, 14 have a corrected form that agrees. The last one shows that the new field A is not antisymmetric.

**S.: section without equation numbers. Coordinates 0, 3, 4 are along the brane, and 1, 2 across. L, M are the free index. For zeros, the printed side is the claim; where a row is about several equations, it is the sum of their squares.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 3 | equation of motion, L = 0 | −2.5881945 | −2.5881945 | agrees |
| 3 | equation of motion, L = 1 | 1.5978466 | 1.5978466 | agrees |
| 4 | constraint, k = l = 0, by varying γ₀₀ | −17.656251 | −17.656251 | agrees |
| 4 | constraint, k = l = 1, by varying γ₁₁ | −8.8079247 | −8.8079247 | agrees |
| 8 | square of the gradient of u₊ | 0 | 0 | agrees |
| 8 | equation of motion for F(u₊) | 0 | 0 | agrees |
| 8 | square of the gradient of u₋ | 0 | 0 | agrees |
| 8 | equation of motion for F(u₋) | 0 | 0 | agrees |
| 9 | square of the gradient of v₊ | 0 | 0 | agrees |
| 9 | equation of motion for F(v₊) | 0 | 0 | agrees |
| 9 | square of the gradient of v₋ | 0 | 0 | agrees |
| 9 | equation of motion for F(v₋) | 0 | 0 | agrees |
| 11 | equation of motion for F₊(u₊) + F₋(u₋), L = 0 | 0.39064171 | 0.39064171 | agrees |
| 11 | equation of motion for F₊(u₊) + F₋(u₋), L = 1 | −0.6831526 | −0.6831526 | agrees |
| 11 | equation of motion for F₊(v₊) + F₋(v₋), L = 0 | 0.47832403 | 0.47832403 | agrees |
| 11 | equation of motion for F₊(v₊) + F₋(v₋), L = 1 | 0.11429506 | 0.11429506 | agrees |
| S.2 | first example, equation 1 | −0.42208428 | −0.42208428 | agrees |
| S.2 | first example, equation 2 | 0.1766167 | 0.1766167 | agrees |
| S.2 | first example, equation 3 | −0.33278219 | −0.33278219 | agrees |
| S.2 | first example, equation 4 | 1.436749 | 1.436749 | agrees |
| S.2 | first example, equation 5 | 0.38793651 | 0.38793651 | agrees |
| 12 | first example, the equations on solution 1 | 0 | 0 | agrees |
| 13 | first example, the equations on solution 2 | 0 | 0 | agrees |
| 14 | first example, solution 3, second and last expression | −1.5131173 | −1.5131173 | agrees |
| 14 | first example, solution 3, third and last expression | −1.5131173 | −1.5131173 | agrees |
| 14 | first example, the equations on solution 3 | 0 | 0 | agrees |
| S.2 | second example, the equations on solution 1 | 0 | 0 | agrees |
| S.2 | second example, the equations on solution 2 | 0 | 0 | agrees |
| S.2 | second example, the equations on solution 3 | 0 | 0 | agrees |
| S.2 | second example, the equations on solution 4 | 0 | 0 | agrees |
| S.2 | (∂₀ + ∂₁)X⁰ for the first of these solutions | 1.3495018 | 1.3495018 | agrees |
| S.2 | (∂₀ − ∂₁)X⁰ for the first of these solutions | −0.94210504 | 0.94210504 | differs |
| S.2 | (∂₀ + ∂₁)X¹ for the first of these solutions | 0.64759252 | 0.64759252 | agrees |
| S.2 | (∂₀ − ∂₁)X¹ for the first of these solutions | −0.45209289 | 0.45209289 | differs |
| 5 | momentum P₀ | −2.1440575 | −2.1440575 | agrees |
| 5 | momentum P₁ | 0.94540588 | 0.94540588 | agrees |
| 6 | boundary term of the action for X⁰, ∂₀X(a) = 0 | −2.8072396 | −2.6504527 | differs |
| 6 | boundary term of the action for X³, ∂₀X(a) = 0 | −1.0594201 | −1.1507841 | differs |
| 20 | I₀ by varying λ⁰ | −2.3555246 | −2.3555246 | agrees |
| 21 | I₁ by varying λ¹, first form | −2.0445507 | −2.0445507 | agrees |
| 21 | I₁ by varying λ¹, second form | −2.0445507 | −2.0445507 | agrees |
| 22 | I(L) by the equation of motion, L = 0 | 0.11317542 | 0.11317542 | agrees |
| 22 | I(L) by the equation of motion, L = 1 | −0.2149218 | −0.2149218 | agrees |
| S.3 | I by K, S and R | −0.035903796 | −0.035903796 | agrees |
| S.3 | I by M and N | −0.035903796 | −0.035903796 | agrees |
| S.3 | M⁰ = ∂I/∂P | 0.046526861 | 0.046526861 | agrees |
| S.3 | M¹ = ∂I/∂P | 0.030323281 | 0.030323281 | agrees |
| S.3 | N₀ = ∂I/∂X′ | 0.090838049 | 0.090838049 | agrees |
| S.3 | N₁ = ∂I/∂X′ | −0.053389953 | −0.053389953 | agrees |
| S.3 | bracket of M⁰(J₁) and M¹(J₂): derivative of δ | −0.0030697533 | −0.0030697533 | agrees |
| S.3 | bracket of N₀(J₁) and N₁(J₂): derivative of δ | 0.010884579 | 0.010884579 | agrees |
| S.3 | bracket of M⁰(J₁) and N₁(J₂): derivative of δ | −0.007810299 | −0.007810299 | agrees |
| S.3 | bracket of M¹(J₁) and M²(J₂): derivative of δ | 0.0026114237 | 0.0026114237 | agrees |
| S.3 | bracket of N₁(J₁) and N₂(J₂): derivative of δ | 0.00076570317 | 0.00076570317 | agrees |
| S.3 | bracket of M¹(J₁) and N₂(J₂): derivative of δ | 0.0029274476 | 0.0029274476 | agrees |
| S.3 | bracket of M⁰ and P₁, derivative of δ | −0.00036893657 | −0.00036893657 | agrees |
| S.3 | bracket of M⁰ and P₁, δ | 0.0041351474 | 0.0041351474 | agrees |
| S.3 | bracket of N₀ and P₁, derivative of δ | 0.012646703 | 0.012646703 | agrees |
| S.3 | bracket of N₀ and P₁, δ | 0.034789677 | 0.034789677 | agrees |
| S.3 | bracket of M⁰ and X′¹, derivative of δ | 0.0074486728 | 0.0074486728 | agrees |
| S.3 | bracket of M⁰ and X′¹, δ | 0.0015768977 | 0.0015768977 | agrees |
| S.3 | bracket of N₀ and X′¹, derivative of δ | 0.010361789 | 0.010361789 | agrees |
| S.3 | bracket of N₀ and X′¹, δ | 0.01110608 | 0.01110608 | agrees |
| S.3 | M⁰ for I₀ | −0.12539513 | −0.12539513 | agrees |
| S.3 | M¹ for I₀ | 0.40977585 | 0.40977585 | agrees |
| S.3 | N₀ for I₀ | −0.37762326 | −0.37762326 | agrees |
| S.3 | N₁ for I₀ | 0.30162499 | 0.30162499 | agrees |
| 24 | bracket of I₀ and I₀, derivative of δ | 0.89508929 | 0.89508929 | agrees |
| 24 | bracket of I₀ and I₀, δ | 0.16906728 | 0.16906728 | agrees |
| 24 | bracket of I₁ and I₁, derivative of δ | 1.5912698 | 1.5912698 | agrees |
| 24 | bracket of I₁ and I₁, δ | 0.30056406 | 0.30056406 | agrees |
| 24 | bracket of I₀ and I₁, derivative of δ | 1.5746533 | 1.5746533 | agrees |
| 24 | bracket of I₀ and I₁, δ | −1.0021813 | −1.0021813 | agrees |
| 23 | the part with δ is antisymmetric in J₁, J₂ | −0.00045884644 | −0.00045884644 | agrees |
| S.3 | bracket of I₁ and I(L), L = 1, derivative of δ | −0.071807591 | −0.071807591 | agrees |
| S.3 | bracket of I₁ and I(L), L = 1, δ | 0.23071867 | 0.23071867 | agrees |
| 17 | boundary condition for g(μa) = 0, M = 0, σ = 0 | 0 | 0 | agrees |
| 17 | boundary condition for g(μa) = 0, M = 3, σ = 0 | 0 | 0 | agrees |
| 17 | boundary condition for g(μa) = 0, M = 0, σ = π | 0 | 0 | agrees |
| 17 | boundary condition for g(μa) = 0, M = 3, σ = π | 0 | 0 | agrees |
| 17 | boundary condition for g(μa) ≠ 0, M = 0 | 0.058492989 | 0 | differs |
| 17 | boundary condition for g(μa) ≠ 0, M = 3 | 0.071257529 | 0 | differs |
| 17 | X(a) − q(a) at σ = π, a = 1 | 0 | 0 | agrees |
| 17 | wave equation for X⁰ and X¹ | 0 | 0 | agrees |
| 16 | the part linear in τ and σ | 0.11047619 | 0.11047619 | agrees |
| 16 | the oscillators with number k, real part | −0.037386668 | −0.037386668 | agrees |
| 17 | the number Σ by Σ₊ − Σ₋ | 2 | 2 | agrees |
| 18 | the first condition of the example on the background | −0.44444444 | −0.44444444 | agrees |
| 19 | a ∂₀X⁰ on the last solution | −0.12747986 | −0.12747986 | agrees |
| 19 | a ∂₁X⁰ on the last solution | −0.6310327 | −0.6310327 | agrees |
| S.2 | the five equations on the last solution | 0 | 0 | agrees |
| S.2 | its boundary conditions at σ = π | 0 | 0 | agrees |
| S.3 | Hamiltonian equation of motion, M = 0 | −0.083596755 | −0.083596755 | agrees |
| S.3 | Hamiltonian equation of motion, M = 1 | 0.2731839 | 0.2731839 | agrees |
| 25 | momentum P₀ | −4.1031811 | −4.1031811 | agrees |
| 25 | momentum P₁ | 1.6471842 | 1.6471842 | agrees |
| 26 | I₀ at these momenta | −2.3555246 | −2.3555246 | agrees |
| 27 | I₁ at these momenta | −2.0445507 | −2.0445507 | agrees |
| 28 | Lagrangian | −1.6550641 | −1.6550641 | agrees |
| 29 | Euler-Lagrange equation, L = 0 | −2.1627797 | −2.1627797 | agrees |
| 29 | Euler-Lagrange equation, L = 1 | 0.46502147 | 0.46502147 | agrees |
| S.3 | the coefficient of σ in v₊ by λ | 1.25 | 1.25 | agrees |
| S.3 | the coefficient of σ in v₋ by λ | −5 | −5 | agrees |
| S.3 | Hamiltonian equation with λ(L), M = 0 | −0.070749527 | −0.070749527 | agrees |
| S.3 | Hamiltonian equation with λ(L), M = 1 | 0.29233565 | 0.29233565 | agrees |
| 31 | inverse of the matrix M, indices 0, 0 | −0.21781783 | −0.21781783 | agrees |
| 31 | inverse of the matrix M, indices 0, 1 | 0.0080704292 | 0.0080704292 | agrees |
| 31 | inverse of the matrix M, indices 1, 2 | −0.035704143 | −0.035704143 | agrees |
| 32 | momentum P₀ | −4.0121894 | −4.0121894 | agrees |
| 32 | momentum P₁ | 1.6309534 | 1.6309534 | agrees |
| 33 | the field A, indices 0, 3 | 0.37329811 | 0.37329811 | agrees |
| 33 | the field A, indices 3, 0 | −0.37377882 | −0.37377882 | agrees |
| 33 | the field A, indices 1, 2 | 0.14035419 | 0.14035419 | agrees |
| 33 | A₀₃ + A₃₀, for an antisymmetric field zero | 0 | −0.00048071577 | differs |
| 34 | I₀ at these momenta | −2.1869703 | −2.18881 | differs |
| 35 | I₁ at these momenta | −2.0158762 | −2.0138368 | differs |
| 36 | I(L) at these momenta, L = 1 | −0.47597433 | −0.47394984 | differs |
| 37 | Lagrangian | −1.5639574 | −1.565574 | differs |
| 38 | Euler-Lagrange equation, L = 0 | −2.1464772 | −2.1460591 | differs |
| 38 | Euler-Lagrange equation, L = 1 | 0.38950152 | 0.38916037 | differs |
| 39 | the same for X₊ + X₋, L = 0 | −0.23653746 | −0.25732303 | differs |
| 39 | the same for X₊ + X₋, L = 1 | 0.36220521 | 0.37379882 | differs |
| 37 | Δ, indices 0, 1, by the Lagrangian, constant B | 0.19294126 | 0.19294126 | agrees |
| 34 | I₀ at these momenta, constant B | −2.2631289 | −2.2631289 | agrees |
| 35 | I₁ at these momenta, constant B | −2.0158762 | −2.0158762 | agrees |
| 36 | I(L) at these momenta, L = 1, constant B | −0.22325315 | −0.22325315 | agrees |
| 37 | Lagrangian, constant B | −1.61511 | −1.61511 | agrees |
| 38 | Euler-Lagrange equation, L = 0, constant B | −1.9241321 | −1.9241321 | agrees |
| 38 | Euler-Lagrange equation, L = 1, constant B | 0.09985106 | 0.09985106 | agrees |
| 39 | the same for X₊ + X₋, L = 0, constant B | 0.3558535 | 0.3558535 | agrees |
| 39 | the same for X₊ + X₋, L = 1, constant B | −0.39896439 | −0.39896439 | agrees |

## 5. The effective fields

The paper combines the new constraint with the old ones. The momenta (32) then have the old form, with a new metric M and a new 2-form A = B′ + C, where

C = M g⁻¹ λ(L)H(L)/(2λ⁰).

These formulas are right. But the paper calls A antisymmetric, and uses this in (34) to (38). In general, it is not. Let U = λ(L)Γ(L), which is symmetric, and W = λ(L)H(L). Then C is antisymmetric only for U g⁻¹ W = W g⁻¹ U. Lean shows what this means in two dimensions: W vanishes, or U is a multiple of the metric.

With D = ∂₀X − λ¹∂₁X and X′ = ∂₁X, the formulas that hold in general are:

- **I₀**, (34): the mixed term has D in place of ∂₀X, and the last term is T²(g(X′, X′) + g⁻¹(CX′, CX′)).
- **I₁**, (35): there is one more term, T A(X′, X′).
- **I(L)**, (36): the mixed term has D in place of ∂₀X, and in the last term, the factor (A − B′) on the left is replaced by its negative transpose.
- **L**, (37): the term with A has D in place of ∂₀X, and Δ = 2g − g M⁻¹ g − C* M⁻¹ C, where C* is the transpose of C.
- **The equations of motion**, (38) and (39): H is formed from the antisymmetric part of A. The symmetric part S of A gives the new terms 4λ⁰T (S ∂₁D + Γ(S)(D, X′)).

So the new Lagrangian does not quite have the old form. It has a third symmetric field S, which couples D to ∂₁X. S is of second order in λ(L). To first order, the printed I₀, I₁, Lagrangian and equations of motion are right, but not I(L), which is the derivative of the Lagrangian by λ(L). All of them are exact for H = 0, as the last rows of the table show.

## 6. The other corrections

**The second example.** The coordinates X⁰, X¹ and r vary, and the solution is ∂₀X⁰ = f ∂₁r, ∂₁X⁰ = f ∂₀r, or the same with −f. The paper concludes that (∂₀ ± ∂₁)X⁰ = f (∂₀ ± ∂₁)r. With the lower sign, the right side must be −f (∂₀ − ∂₁)r. The same holds for X¹ with h. With the same sign for both, the equation of motion of X⁰ would not hold.

**The boundary condition (6).** The sum over ν in the first term covers only the coordinates along the brane. But ∂₁X(a) is not zero at the ends. For a metric with components g(μa), the term √(−γ) γ¹¹ g(μa) ∂₁X(a) is missing. It vanishes for g(μa) = 0.

**The solution (17).** For the same reason, it satisfies the boundary conditions only for g(μa) = 0. In the general case, g⁻¹B′ must be replaced by n⁻¹B′, where n is the part g(μν) of the metric along the brane. The sine then also has the term −n⁻¹(μν) g(νa) b(a). The fields of a D-brane usually have g(μa) = 0, and then nothing changes.

## 7. A condition on the examples

The paper looks for solutions of the form F₊ + F₋, each part with its own variable. So every coordinate satisfies the wave equation. For ∂₀X⁰ = f(r) ∂₁r and ∂₁X⁰ = f(r) ∂₀r, this has a consequence. The mixed derivative of X⁰ can be computed in two ways, and they agree only for

f′(r) (∂₀r + ∂₁r)(∂₀r − ∂₁r) = 0.

If r is not chiral, f must be constant. Lean proves this. The paper calculates f and h from the metric as functions of r, and does not state that they have to be constant. In the first example, the background (18) has exactly this property, because a is a constant there. The solutions exist, but in fewer backgrounds than the text suggests.

## 8. What Lean 4 certifies

**The theorems of open_strings.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| null_direction | u and v are null directions of the worldsheet metric |
| second_example | f² and h² solve the constraint and the equation of motion of r |
| chiral_signs | The two chiral derivatives of X⁰ have opposite signs |
| constant_slope | f must be constant if r is a non-chiral solution |
| chiral_open_string | A chiral open string has constant ends, for two dimensions |
| extra_constraint | I(L) is the condition for non-chiral solutions, for two dimensions |
| bracket_zero | The 2-form cancels in the bracket of I₀ with itself |
| lambda_speeds | v₊ and v₋ in the parametrisation by λ⁰ and λ¹ |
| effective_field | When the effective field is antisymmetric, for two dimensions |

**What is assumed.** The Legendre transform, the equations of motion and the brackets with I(L) are checked numerically and not in Lean.

## 9. Limitations

- Agreement shows that a formula follows from the action of the string. We do not ask if the background fields solve the equations of supergravity.
- The numerical comparison is made at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
- The differences, where there are any, have not been discussed with the author.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 10. How to reproduce the results

### What you need

A Linux machine, x86_64 or aarch64, with git and Docker. The numbers need about 3 GB of disk and 4 GB of memory. The Lean certificates need about 12 GB more disk and 8 GB of memory. No Mathematica, Maple or Python is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
git clone https://github.com/quanterall/erlang-lean4.git
cd pqcf
ls comparison/bozhilov/open_strings.erl examples/lean/certificates/open_strings.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0312093 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_hep-th_0312093_open_string_dbrane/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which a few seconds are the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary hep-th/0312093: 131 comparisons; printed form agrees in 116,
         differs in 15; of 14 corrected forms 14 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript hep-th/0312093
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| generic background | gmn/1 in m2_branes.erl, bmn/1 in strings_b.erl, at x¹, x² = 3/7, 5/9 |
| worldsheet metric | γ⁰⁰, γ⁰¹, γ¹¹ = −3/2, 2/5, 7/6; for the modes −42/25, 2/5, 1/2, so that Σ = 2; T = 3/8 |
| multipliers | λ⁰, λ¹ = 2/3, 3/10; λ(L) = (1/5, −1/7, 1/9, 1/6, −1/8): lp/0, ll/0 |
| mode | number k = 2; amplitudes az/0, ak/0, bk/0; τ = 3/7: modes/2 |
| phase space | P = (2/5, −3/4, 1/6, 5/9, 2/7), X′ = (1/4, −3/7, 2/5, 1/8, 5/6): pp/0, x1/0 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(37) Lagrangian -1.563957358 -1.565574049 DIFFERS
       corrected -1.565574049 agrees
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  open_strings.lean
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

## 11. Conclusion

The solutions, the example for the open string, the constraints and all brackets are right, up to one sign and a condition on the metric. The idea of the last part also works: the new constraint deforms the background fields. But the new 2-form has a symmetric part, and the formulas after (33) need the changes given here, unless H vanishes or λ(L) is small.

## References

[1] P. Bozhilov. On the Open String Ending on D-brane (2003). <https://arxiv.org/abs/hep-th/0312093>

[2] F. Ardalan, H. Arfaei, M. M. Sheikh-Jabbari. Noncommutative Geometry From Strings and Branes. JHEP 9902, 016 (1999). <https://arxiv.org/abs/hep-th/9810072>

[3] C.-S. Chu, P.-M. Ho. Noncommutative Open String and D-brane. Nucl.Phys. B550 (1999) 151-168. <https://arxiv.org/abs/hep-th/9812219>

[4] V. Schomerus. D-branes and Deformation Quantization. JHEP 9906 (1999) 030. <https://arxiv.org/abs/hep-th/9903205>

[5] N. Seiberg, E. Witten. String Theory and Noncommutative Geometry. JHEP 9909, 032 (1999). <https://arxiv.org/abs/hep-th/9908142>

[6] C.-S. Chu, P.-M. Ho, Y.-C. Kao. Worldvolume Uncertainty Relations for D-Branes. Phys. Rev. D 60, 126003 (1999). <https://arxiv.org/abs/hep-th/9904133>

[7] P.-M. Ho, Y.-T. Yeh. Noncommutative D-Brane in Non-Constant NS-NS B Field Background. Phys.Rev.Lett. 85 (2000) 5523-5526. <https://arxiv.org/abs/hep-th/0005159>

[8] L. Cornalba, R. Schiappa. Nonassociative Star Product Deformations for D-brane Worldvolumes in Curved Backgrounds. Commun.Math.Phys. 225 (2002) 33-66. <https://arxiv.org/abs/hep-th/0101219>

[9] M. Herbst, A. Kling, M. Kreuzer. Star Products from Open Strings in Curved Backgrounds. JHEP 0109 (2001) 014. <https://arxiv.org/abs/hep-th/0106159>

[10] K. Hayasaka, R. Nakayama. An Associative and Noncommutative Product for the Low Energy Effective Theory of a D-Brane in Curved Backgrounds and Bi-Local Fields. Nucl.Phys. B624 (2002) 307-326. <https://arxiv.org/abs/hep-th/0109125>

[11] M. Herbst, A. Kling, M. Kreuzer. Non-commutative tachyon action and D-brane geometry. JHEP 0208, 010 (2002). <https://arxiv.org/abs/hep-th/0203077>

[12] M. Kruczenski, D. Mateos, R. C. Myers, D. J. Winters. Meson Spectroscopy in AdS/CFT with Flavour. JHEP 0307, 049 (2003). <https://arxiv.org/abs/hep-th/0304032>

[13] L. Zhao, W. He. On open string in generic background (2003). <https://arxiv.org/abs/hep-th/0306203>

[14] P. Bozhilov. Exact String Solutions and the Open String - D-Brane System in Non-Constant Background Fields I (2001). <https://arxiv.org/abs/hep-th/0111103>

[15] P. Bozhilov. Null Branes in Curved Backgrounds. Phys.Rev. D60 (1999) 125011. <https://arxiv.org/abs/hep-th/9904208>

[16] P. Bozhilov. Exact String Solutions in Nontrivial Backgrounds. Phys.Rev. D65 (2002) 026004. <https://arxiv.org/abs/hep-th/0103154>

[17] P. Bozhilov. String Solutions in General Backgrounds (2005). <https://arxiv.org/abs/hep-th/0503026>

[18] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[19] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[20] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[21] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[22] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

