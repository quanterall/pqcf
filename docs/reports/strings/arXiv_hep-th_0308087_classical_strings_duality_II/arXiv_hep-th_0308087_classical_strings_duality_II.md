# Classical string solutions and the string/field theory duality II, recalculated and checked with Lean 4: the formulas of hep-th/0308087

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the exact string solutions that depend on σ, in backgrounds with isometries and a 2-form field, and their four examples, published by Aleksandrova and Bozhilov [1]. The reference values are computed in PQCF from the Polyakov Lagrangian, in a background without further symmetry and in the metrics of the examples. Of 161 formulas compared, 153 agree with the paper: the general solutions, the strings in AdS₅ and AdS₃, and the integrals of the new solutions. Six others, all for the string in the AdS₅ black hole, have corrected forms that agree. The last two concern the string in AdS₅ × S⁵: its constants of the motion are constant only if some parameters vanish, and then three of the nine R-charges are zero. The central steps are also proved in Lean 4.

**Keywords:** AdS/CFT, string theory, spinning strings, AdS black hole, R-charges, 2-form field, tensionless strings, PQCF, Rust, Lean 4, reproduction

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], classical solutions with large charges describe operators of the dual field theory at strong coupling [5] [6]. Classical strings were first compared with operators of the dual field theory for a few special motions: rotating strings [7], strings in AdS black holes [8], and strings in AdS₃ with a 2-form field [9]. Later, multi-spin strings were related to integrable systems [10] [11].

The paper [1] is the second part of [12]. The string is again linear in the coordinates on which the background does not depend, now up to functions of σ. The other coordinates depend on σ only. The paper derives the particle-like equations, solves them, and compares the solutions with two known ones. Then it gives two new solutions: a string that moves in all directions of the AdS₅ black hole, and a string in AdS₅ × S⁵ with two spins and several R-charges [13]. The tensionless limit [14] is taken throughout. The general part is repeated in [15].

## 2. What is compared

- **Compared**: the equations of motion and constraints; for both ansatzes the Lagrangian, induced fields, constraints, equations of motion, momenta, effective potentials and gauge fields, reduced equations and solutions; the same in the parametrisation by λ⁰ and λ¹, with T = 0; the equations (A.1) and (A.5); all four examples; and the 15 charges of the last one.
- **Not checked numerically**: the first integrals (A.11) and (A.13) for more than one coordinate, in their general form. They are tested in the last two examples.
- **Signs**: we take the upper sign of ±, except for the charges, where both are compared. The momentum of ∂₁X, a script P in the paper, is written Π here. Integrals over σ are compared by their integrands.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s reduced formulas. The Lagrangian (2.1) is evaluated on two tangent vectors. The constraints are its derivatives by the worldsheet metric, the momenta its derivatives by the velocities, and the equations of motion its Euler-Lagrange equations. In the examples, the same is done with their metrics. The derivatives by σ follow from the constants Π and the constraint. The charges are computed from the six embedding coordinates.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [16]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The generic background.** It has five coordinates, and three of them are isometries. All components of the metric and of the 2-form are nonzero polynomials in the other two, with rational coefficients. The index sums of the paper are written out by the file einstein.py.

**Lean 4** [17] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [18] and were checked with lean-check [19].

## 4. Results

153 of the 161 comparisons agree with the paper as printed. Of the other eight, six have a corrected form that agrees. The last two are constants of the motion that are not constant.

**S.: section without equation numbers; S.A: Appendix A. In Sections 2 and 3, coordinates 0, 3, 4 are the isometries, and 1, 2 the others. L, μ and a are the free index. For zeros, the printed side is the claim.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 2.2 | equation of motion, L = 0 | −2.5881945 | −2.5881945 | agrees |
| 2.2 | equation of motion, L = 1 | 1.5978466 | 1.5978466 | agrees |
| 2.3 | constraint, k = l = 0, by varying γ₀₀ | −17.656251 | −17.656251 | agrees |
| 2.3 | constraint, k = l = 1, by varying γ₁₁ | −8.8079247 | −8.8079247 | agrees |
| 2.11 | Lagrangian, Z = 0 | −4.163608 | −4.163608 | agrees |
| 2.12 | G₀₀, Z = 0 | −12.974065 | −12.974065 | agrees |
| 2.12 | G₀₁, Z = 0 | 2.0584321 | 2.0584321 | agrees |
| 2.12 | G₁₁, Z = 0 | 11.489021 | 11.489021 | agrees |
| S.2 | B₀₁, Z = 0 | 1.3829404 | 1.3829404 | agrees |
| 2.13 | first constraint | −6.0572396 | −6.0572396 | agrees |
| 2.14 | second constraint | −2.7881218 | −2.7881218 | agrees |
| 2.15 | equation of motion, L = 0 | −0.56094722 | −0.56094722 | agrees |
| 2.15 | equation of motion, L = 1 | 1.2854748 | 1.2854748 | agrees |
| S.2 | momentum P₁ on the ansatz | −0.43627156 | −0.43627156 | agrees |
| 2.16 | momentum P₀ | −2.9881299 | −2.9881299 | agrees |
| 2.16 | momentum P₃ | 0.34088121 | 0.34088121 | agrees |
| 2.18 | momentum density Π₀ of ∂₁X | 0.73305266 | 0.73305266 | agrees |
| 2.18 | momentum density Π₁ of ∂₁X | −0.81533183 | −0.81533183 | agrees |
| 2.20 | constant of the motion, μ = 0 | −2.7015971 | −2.7015971 | agrees |
| 2.20 | constant of the motion, μ = 3 | 4.8378668 | 4.8378668 | agrees |
| 2.25 | effective gauge field, a = 1 | 1.0776995 | 1.0776995 | agrees |
| 2.25 | effective gauge field, a = 2 | −1.4222187 | −1.4222187 | agrees |
| 2.24 | reduced equation of motion, a = 1 | 1.1018356 | 1.1018356 | agrees |
| 2.24 | reduced equation of motion, a = 2 | −0.52584528 | −0.52584528 | agrees |
| 2.21 | Λ₀·Π on the constraint | 0 | 0 | agrees |
| 2.23 | effective potential: g(Z′, Z′) | 1.4632081 | 1.4632081 | agrees |
| S.2 | dσ/dXᵃ for one coordinate | 1.6666667 | 1.6666667 | agrees |
| S.2 | Lagrangian by λ | −5.4991601 | −5.4991601 | agrees |
| S.2 | first constraint by λ, Z = 0 | −69.598884 | −69.598884 | agrees |
| S.2 | second constraint by λ, Z = 0 | −22.267939 | −22.267939 | agrees |
| S.2 | equation of motion by λ, σ, L = 0 | −0.46460034 | −0.46460034 | agrees |
| S.2 | equation of motion by λ, σ, L = 1 | 2.1965825 | 2.1965825 | agrees |
| S.2 | momentum P₀ by λ | −5.7500882 | −5.7500882 | agrees |
| S.2 | momentum P₃ by λ | 0.56230336 | 0.56230336 | agrees |
| S.2 | constant Π₀ by λ | 1.7222502 | 1.7222502 | agrees |
| S.2 | constant Π₃ by λ | −0.70036935 | −0.70036935 | agrees |
| S.2 | effective potential by λ, Z = 0 | 1.4632081 | 1.4632081 | agrees |
| S.2 | effective gauge field by λ, σ, a = 1 | 1.8840262 | 1.8840262 | agrees |
| S.2 | effective gauge field by λ, σ, a = 2 | −3.192183 | −3.192183 | agrees |
| S.3 | Lagrangian, Z ≠ 0 | −4.3076785 | −4.3076785 | agrees |
| 3.1 | G₀₀, Z ≠ 0 | −12.974065 | −12.974065 | agrees |
| 3.1 | G₀₁, Z ≠ 0 | 1.2213821 | 1.2213821 | agrees |
| 3.1 | G₁₁, Z ≠ 0 | 12.844313 | 12.844313 | agrees |
| S.3 | B₀₁, Z ≠ 0 | 1.328534 | 1.328534 | agrees |
| 3.2 | first constraint | −4.476065 | −4.476065 | agrees |
| 3.3 | second constraint | −3.7646801 | −3.7646801 | agrees |
| 3.4 | equation of motion, L = 0 | −2.0537167 | −2.0537167 | agrees |
| 3.4 | equation of motion, L = 1 | 0.44300617 | 0.44300617 | agrees |
| 3.5 | momentum P₀ | 10.714812 | 10.714812 | agrees |
| 3.5 | momentum P₁ | 1.6159795 | 1.6159795 | agrees |
| 3.6 | momentum Π₀ | −3.6776664 | −3.6776664 | agrees |
| 3.6 | momentum Π₁ | 2.9809764 | 2.9809764 | agrees |
| 3.7 | derivative dZ⁰/dσ by the constants | 0.2 | 0.2 | agrees |
| 3.7 | derivative dZ³/dσ by the constants | 0.25 | 0.25 | agrees |
| 3.8 | reduced equation of motion, a = 1 | 0.31877224 | 0.31877224 | agrees |
| 3.8 | reduced equation of motion, a = 2 | −0.42362072 | −0.42362072 | agrees |
| S.3 | effective gauge field A(g), a = 1 | 1.1185479 | 1.1185479 | agrees |
| S.3 | effective gauge field A(g), a = 2 | −1.4562885 | −1.4562885 | agrees |
| 3.13 | momentum P₀ by the constants | −2.9073622 | −2.9073622 | agrees |
| 3.13 | momentum P₃ by the constants | 0.23505908 | 0.23505908 | agrees |
| 3.9 | constraint: h(Z′, Z′) | 1.4213391 | 1.4213391 | agrees |
| 3.10 | dσ/dXᵃ for one coordinate | 1.6666667 | 1.6666667 | agrees |
| 3.11 | dX⁰/dXᵃ at fixed τ | 0.57142857 | 0.57142857 | agrees |
| 3.11 | dX³/dXᵃ at fixed τ | 5.7495197 | 5.7495197 | agrees |
| 3.12 | dX⁰/dσ | 0.34285714 | 0.34285714 | agrees |
| 3.12 | dX³/dσ | 3.4497118 | 3.4497118 | agrees |
| S.3 | effective potential U(g) by λ | 1.4213391 | 1.4213391 | agrees |
| S.3 | effective gauge field A(g) by λ, a = 1 | 1.5496652 | 1.5496652 | agrees |
| S.3 | effective gauge field A(g) by λ, a = 2 | −2.2242664 | −2.2242664 | agrees |
| S.3 | dX⁰/dXᵃ for T = 0 | 1.9297002 | 1.9297002 | agrees |
| S.3 | dX³/dXᵃ for T = 0 | 8.3216628 | 8.3216628 | agrees |
| A.5 | equation of motion for a diagonal metric | 3.988843 | 3.988843 | agrees |
| A.1 | equation of motion for one coordinate | 1.6553968 | 1.6553968 | agrees |
| S.4 | spinning string: P₀ | −1.1263994 | −1.1263994 | agrees |
| S.4 | spinning string: P₂ | 0.36081771 | 0.36081771 | agrees |
| 4.3 | spinning string: density of E | 1.1263994 | 1.1263994 | agrees |
| 4.4 | spinning string: density of S | 0.36081771 | 0.36081771 | agrees |
| 4.5 | spinning string: (dρ/dσ)² | 1.5098848 | 1.5098848 | agrees |
| 4.6 | spinning string: dσ/dρ | 0.8138195 | 0.8138195 | agrees |
| S.4 | spinning string, T = 0: density of E | 1.9867817 | 1.9867817 | agrees |
| S.4 | spinning string, T = 0: density of S | 1.0607044 | 1.0607044 | agrees |
| S.4 | spinning string, T = 0: dσ/dρ | 0.34489628 | 0.34489628 | agrees |
| 4.9 | AdS₃: Lagrangian | −0.2444882 | −0.2444882 | agrees |
| 4.10 | AdS₃: density of E | 0.87903775 | 0.87903775 | agrees |
| 4.11 | AdS₃: density of S | 0.35682836 | 0.35682836 | agrees |
| S.4 | AdS₃: Π₀ | 0.013616559 | 0.013616559 | agrees |
| S.4 | AdS₃: Π₂ | 0.16006116 | 0.16006116 | agrees |
| 4.12 | AdS₃: dt/dσ | −0.90902387 | −0.90902387 | agrees |
| 4.12 | AdS₃: dφ/dσ | −1.8547398 | −1.8547398 | agrees |
| 4.13 | AdS₃: second constraint with c₁k₁ = c₂k₂ | 0 | 0 | agrees |
| 4.14 | AdS₃: (dr/dσ)² | 0.47360204 | 0.47360204 | agrees |
| S.4 | AdS₃: dσ/dr, the integrand | 1.4530924 | 1.4530924 | agrees |
| S.4 | AdS₃: dσ/dr, by the arcsine | 1.4530924 | 1.4530924 | agrees |
| 4.15 | AdS₃: r²(σ) at σ(r) | 0.36 | 0.36 | agrees |
| S.4 | AdS₃: dt/dr at fixed τ | −1.3208956 | −1.3208956 | agrees |
| S.4 | AdS₃: dφ/dr at fixed τ | −2.6951082 | −2.6951082 | agrees |
| S.4 | AdS₃: P₀ by the constants | −1.4657887 | −1.4657887 | agrees |
| S.4 | AdS₃: P₂ by the constants | 0.68655462 | 0.68655462 | agrees |
| 4.16 | AdS₃: E/(2π), at one σ | 1.4657887 | 1.4657887 | agrees |
| 4.17 | AdS₃: S/(2π), at one σ | 0.68655462 | 0.68655462 | agrees |
| S.4 | AdS₃, T = 0: dσ/dr, the integrand | 0.13415598 | 0.13415598 | agrees |
| S.4 | AdS₃, T = 0: dσ/dr, by the root | 0.13415598 | 0.13415598 | agrees |
| S.4 | AdS₃, T = 0: r²(σ) at σ(r) | 0.36 | 0.36 | agrees |
| S.4 | AdS₃, T = 0: dt/dr at fixed τ | −0.7219287 | −0.7219287 | agrees |
| S.4 | AdS₃, T = 0: dφ/dr at fixed τ | 0.64869662 | 0.64869662 | agrees |
| S.4 | AdS₃, T = 0: dt/dσ | −5.3812636 | −5.3812636 | agrees |
| S.4 | AdS₃, T = 0: dφ/dσ | 4.8353909 | 4.8353909 | agrees |
| S.4 | black hole: density of E | 4.8423113 | 4.8423113 | agrees |
| 4.21 | black hole: density of S₁ | 0.62579153 | 0.62579153 | agrees |
| S.4 | black hole: density of S₂ | −1.4835182 | −1.4835182 | agrees |
| S.4 | black hole: E by the constants, at one σ | 6.2662331 | 5.361261 | differs |
| S.4 | black hole: S₁ by the constants, at one σ | 0.74337089 | 0.65350158 | differs |
| S.4 | black hole: S₂ by the constants, at one σ | −1.7125225 | −1.4556315 | differs |
| S.4 | black hole: E by S₁ and S₂, at one σ | 5.6976275 | 5.361261 | differs |
| 4.22 | black hole: second constraint with this Λ₀(4) | 0 | 0 | agrees |
| S.4 | black hole: (g₂₂ dθ/dσ)² for any D₂ | 18.630366 | 18.630366 | agrees |
| 4.23 | black hole: (g₁₁ dr/dσ)² for any D₂ | 0.25210084 | 0.25210084 | agrees |
| S.4 | black hole: Λ₀(4) for the separation | 1.1428571 | −0.68571429 | differs |
| 4.24 | black hole: equation of motion of r with this D₂ | 0.057528209 | 0.057528209 | agrees |
| 4.25 | black hole: (g₂₂ dθ/dσ)² | 0.24499217 | 0.24499217 | agrees |
| 4.25 | black hole: equation of motion of θ | −0.14511367 | −0.14511367 | agrees |
| S.4 | black hole: dσ/dr | 0.19858763 | 0.19858763 | agrees |
| 4.26 | black hole: orbit, by r | 0.08826117 | 0.08826117 | agrees |
| 4.26 | black hole: orbit, by θ | 2.0203374 | 2.0203374 | agrees |
| S.4 | black hole: dt/dσ | −0.5823398 | −0.5823398 | agrees |
| S.4 | black hole: dφ₁/dσ | −0.012747335 | −0.012747335 | agrees |
| S.4 | black hole: dφ₂/dσ | −0.84270923 | −0.21577045 | differs |
| 4.29 | AdS₅ x S⁵: density of -E | −2.395119 | −2.395119 | agrees |
| 4.29 | AdS₅ x S⁵: density of S₁ | 0.033961819 | 0.033961819 | agrees |
| 4.29 | AdS₅ x S⁵: density of S₂ | 0.065237393 | 0.065237393 | agrees |
| 4.29 | AdS₅ x S⁵: density of J₁ | 0.024009404 | 0.024009404 | agrees |
| 4.29 | AdS₅ x S⁵: density of J₂ | 0.079824199 | 0.079824199 | agrees |
| 4.29 | AdS₅ x S⁵: J₃ | 0.17981183 | 0.17981183 | agrees |
| 4.31 | AdS₅ x S⁵: (g₄₄ dψ/dσ)² | 3.1540509 | 3.1540509 | agrees |
| S.4 | AdS₅ x S⁵: dσ/dρ | 0.29254292 | 0.29254292 | agrees |
| S.4 | AdS₅ x S⁵: dσ/dψ | 0.43990174 | 0.43990174 | agrees |
| S.4 | AdS₅ x S⁵: dΠ₀/dρ on the solution | 0 | 0.68094092 | differs |
| S.4 | AdS₅ x S⁵: dΠ₅/dψ on the solution | 0 | 0.058153229 | differs |
| S.4 | charge J(12) | 0.0406306 | 0.0406306 | agrees |
| S.4 | charge J(34) | 0.056535618 | 0.056535618 | agrees |
| S.4 | charge J(56) | −0.30679616 | −0.30679616 | agrees |
| S.4 | charge J(13), upper sign | 0.099787366 | 0.099787366 | agrees |
| S.4 | charge J(24), upper sign | 0.099787366 | 0.099787366 | agrees |
| S.4 | charge J(13), lower sign | 0.0069673085 | 0.0069673085 | agrees |
| S.4 | charge J(24), lower sign | 0.0069673085 | 0.0069673085 | agrees |
| S.4 | charge J(14), upper sign | 0.03131995 | 0.03131995 | agrees |
| S.4 | charge J(23), upper sign | 0.03131995 | 0.03131995 | agrees |
| S.4 | charge J(14), lower sign | −0.10435475 | −0.10435475 | agrees |
| S.4 | charge J(23), lower sign | −0.10435475 | −0.10435475 | agrees |
| S.4 | charge J(15) | −0.12881357 | −0.12881357 | agrees |
| S.4 | charge J(26) | −0.12881357 | −0.12881357 | agrees |
| S.4 | charge J(16) | 0.068288419 | 0.068288419 | agrees |
| S.4 | charge J(25) | 0.068288419 | 0.068288419 | agrees |
| S.4 | charge J(35), upper sign | −0.1068038 | −0.1068038 | agrees |
| S.4 | charge J(35), lower sign | −0.13702081 | −0.13702081 | agrees |
| S.4 | charge J(46), upper sign | −0.1068038 | −0.1068038 | agrees |
| S.4 | charge J(46), lower sign | −0.13702081 | −0.13702081 | agrees |
| S.4 | charge J(36), upper sign | −0.10548874 | −0.10548874 | agrees |
| S.4 | charge J(36), lower sign | 0.061320652 | 0.061320652 | agrees |
| S.4 | charge J(45), upper sign | −0.10548874 | −0.10548874 | agrees |
| S.4 | charge J(45), lower sign | 0.061320652 | 0.061320652 | agrees |

## 5. The corrections for the black hole

**The energy and the spins by the constants Π.** By (3.13), the second term also has the factor 1/γ¹¹:

E = −2πγ⁰¹Π₀/γ¹¹ + TΛ₀(0)/(γ¹¹√(−γ)) ∫(1 + r²/R² − M/r²)dσ,

and likewise in S₁ and S₂. In the relation between E, S₁ and S₂, the last term has the same factor. In conformal gauge, γ¹¹ = 1, and nothing changes.

**The parameter of the separation.** With the chosen Λ₀(3), the condition (4.22) gives

Λ₀(4) = −(Π₀/Π₄) (1 − Π₃/(Π₃ ± Π₄)) Λ₀(0).

The paper has 1 in place of the second Π₃. The corrected value is Λ₀(4) = ±Λ₀(3), which is what makes the variables separate. The function D₂(r) and the integral (4.25) of the paper are right with it. The same factor has to be corrected in φ₂(τ, σ).

## 6. The constants of the motion in the last example

The last example uses the ansatz without functions Z in the isometric coordinates. The constants of the motion are then

Π(μ) = −T√(−γ) g(μμ) (γ⁰¹Λ₀(μ) + γ¹¹Λ₁(μ)).

Here g(μμ) depends on ρ or ψ for all these coordinates except φ₃. So Π(μ) is constant on a string that moves in both only if the bracket is zero. The paper keeps the brackets free, and divides by Π₃ to solve (2.21). If the brackets vanish, the integrals (4.30) and (4.31) are right.

This matters for the charges. In conformal gauge, the bracket is Λ₁(μ). So Λ₁ is zero for φ₁ and φ₂. The condition (2.21) is then Λ₀(7)Π₇ = 0. For ω not zero, Λ₁ is zero for φ₃ too. All three windings are therefore zero, while the paper needs them to be all different.

The formulas for the charges are right, for both signs. But J(13), J(15) and J(35) vanish without windings, because their integrands are sines of the differences or sums of the windings. At most six of the nine charges remain: J(12), J(34), J(56), J(14), J(16) and J(36).

A way out is in the paper: with the general ansatz (1.4), the isometric coordinates adjust themselves, and the constants Π are free.

## 7. A remark on the tensionless limit

For the spinning string, the second constraint is γ⁰¹G₀₀ = 0. So λ¹ is zero unless G₀₀ is. The printed limit for T = 0 has λ¹ as a factor. It follows from the first constraint, as printed, but it is a solution only for λ¹ = 0.

## 8. What Lean 4 certifies

**The theorems of duality_strings.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| ads3_potential | The constraint as a product of two factors, (4.14) |
| ads3_tensionless | r²(σ) and σ(r) are inverse to each other, for T = 0 |
| hole_parameters | Λ₀(4) = Λ₀(3), and the factor in Λ₀(4) |
| hole_energy | P by Π, with the second term divided by γ¹¹ |
| varying_component | A constant L g(σ) with a varying g is zero |
| rotating_charge | The integrand of J(13) is the sine of the difference of the windings |

**What is assumed.** The Euler-Lagrange equations, the effective potentials with several isometries and the integrals are checked numerically and not in Lean.

## 9. Limitations

- Agreement with the integrals shows that a formula follows from the metric and the ansatz. It does not test the dual gauge theory.
- The numerical comparison is made at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
- The differences, where there are any, have not been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 10. How to reproduce the results

### What you need

A Linux machine, x86_64 or aarch64, with git and Docker. The numbers need about 3 GB of disk and 4 GB of memory. The Lean certificates need about 12 GB more disk and 8 GB of memory. No Mathematica, Maple or Python is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
git clone https://github.com/quanterall/erlang-lean4.git
cd pqcf
ls comparison/bozhilov/duality.erl examples/lean/certificates/duality_strings.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0308087 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_hep-th_0308087_classical_strings_duality_II/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which a few seconds are the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary hep-th/0308087: 161 comparisons; printed form agrees in 153,
         differs in 8; of 6 corrected forms 6 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript hep-th/0308087
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| generic background | gmn/1 in m2_branes.erl, bmn/1 in strings_b.erl, at x¹, x² = 3/7, 5/9 |
| worldsheet metric | γ⁰⁰, γ⁰¹, γ¹¹ = −3/2, 2/5, 7/6; T = 3/8 (T = 1 for the black hole) |
| spinning string | ρ = 1/2, e = 4/3, ω = 3/2 (5/2 for T = 0): spin/1 |
| AdS₃ | r = 3/5, R = 5/4, c₁, k₁, k₂ = 1, 5/4, 3/4: ads3/1 |
| black hole | r, θ, M = 3/2, 1, 1/3; Π = (1/5, 1/3, 1/4): hp/0, bm/0 |
| AdS₅ × S⁵ | ρ, ψ = 1/2, 4/5; Λ₀, Λ₁: spins/1; angles of the charges: charges/1 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
S.4 black hole: Lambda_0^4 for the separation 1.142857143 -0.6857142857 DIFFERS
       corrected -0.6857142857 agrees
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  duality_strings.lean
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

The program is in the folder comparison/bozhilov [20]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

## 11. Conclusion

The general method is right, and so are the two comparisons with known solutions, including the string in AdS₃ and its tensionless limit. The new solution for the black hole is right after two small corrections. The last example needs vanishing combinations of its parameters, and then has fewer independent charges than stated.

## References

[1] D. Aleksandrova, P. Bozhilov. On the Classical String Solutions and String/Field Theory Duality II. Int.J.Mod.Phys. A19 (2004) 4475-4502. <https://arxiv.org/abs/hep-th/0308087>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. A semi-classical limit of the gauge/string correspondence. Nucl. Phys. B636, 99 (2002). <https://arxiv.org/abs/hep-th/0204051>

[6] S. Frolov, A. A. Tseytlin. Semiclassical quantization of rotating superstring in AdS₅ × S⁵. JHEP 0206, 007 (2002). <https://arxiv.org/abs/hep-th/0204226>

[7] J. G. Russo. Anomalous dimensions in gauge theories from rotating strings in AdS₅× S⁵. JHEP 0206 (2002) 038. <https://arxiv.org/abs/hep-th/0205244>

[8] A. Armoni, J. L. F. Barbon, A. C. Petkou. Orbiting strings in AdS black holes and N=4 SYM at finite temperature. JHEP 0206 (2002) 058. <https://arxiv.org/abs/hep-th/0205280>

[9] A. Loewy, Y. Oz. Large Spin Strings in AdS₃. Phys. Lett. B557, 253 (2003). <https://arxiv.org/abs/hep-th/0212147>

[10] S. Frolov, A. A. Tseytlin. Multi-spin string solutions in AdS₅ × S⁵. Nucl. Phys. B668, 77 (2003). <https://arxiv.org/abs/hep-th/0304255>

[11] G. Arutyunov, S. Frolov, J. Russo, A. A. Tseytlin. Spinning strings in AdS₅ × S⁵ and integrable systems. Nucl. Phys. B671, 3 (2003). <https://arxiv.org/abs/hep-th/0307191>

[12] D. Aleksandrova, P. Bozhilov. On the Classical String Solutions and String/Field Theory Duality. JHEP 0308 (2003) 018. <https://arxiv.org/abs/hep-th/0307113>

[13] A. Khan, A. L. Larsen. Spinning Pulsating String Solitons in AdS₅ × S⁵. Phys.Rev. D69 (2004) 026001. <https://arxiv.org/abs/hep-th/0310019>

[14] J. Isberg, U. Lindström, B. Sundborg, G. Theodoridis. Classical and Quantized Tensionless Strings. Nucl.Phys. B411 (1994) 122-156. <https://arxiv.org/abs/hep-th/9307108>

[15] P. Bozhilov. String Solutions in General Backgrounds (2005). <https://arxiv.org/abs/hep-th/0503026>

[16] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[17] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[18] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[19] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[20] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

