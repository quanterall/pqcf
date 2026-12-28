# Exact string and D-string solutions in nontrivial backgrounds, recalculated and checked with Lean 4: the formulas of hep-th/0103154

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the exact solutions for strings and D-strings in backgrounds with Killing vectors and a B field, with their examples, published by Bozhilov [1]. The reference values are computed in PQCF from the gauge-fixed Lagrangians, in a background without further symmetry, and from the metrics of the examples. Of 134 comparisons, 118 agree with the paper, among them the general solutions with and without B field and for the D-string. Eleven others have corrected forms that agree. They concern a constraint, a term for two isometries, and details of the examples: signs, a power, and the B field of a fundamental string, which as printed does not solve the field equations. Coordinates that the examples keep fixed must solve their own equations of motion: angles must be π/2, and a D-string in AdS₅ cannot stay at a fixed radius while it moves in θ. The central steps are also proved in Lean 4.

**Keywords:** string theory, D-strings, curved backgrounds, Kalb-Ramond field, exact solutions, null strings, PQCF, Rust, Lean 4, reproduction

## 1. Introduction

The equations of motion of a string in a curved background can be solved exactly only in special cases. Some solutions hold in every background [2]. Others use the symmetries of cosmological and black hole backgrounds [3] [4] [5] or of AdS₃ with torsion [6] [7]. Tensionless strings are a good approximation in strong gravitational fields [8].

The paper [1] extends an earlier one of the same author [9]. That one reduced the string to a particle whenever the background has a Killing vector. Here, a B field and D-strings are added. For D-strings, the paper uses the action of Abou Zeid and Hull [10]. The examples are strings in cosmological backgrounds [11], in the field of a fundamental string, and D-strings in AdS₅ and in a black string metric [12].

## 2. What is compared

- **Compared**: the action, equations of motion, constraints, ansatzes, first integrals and solutions without B field, with B field and for the D-string; the Einstein frame; the induced metric; and all examples: the Kasner metric with its limits, the series for general exponents, the field of a fundamental string with the series of Jacobi polynomials, AdS₅ and the black string.
- **Not checked numerically**: the first integrals (19), the generalised Kasner constraints, and the last remark on the Ramond-Ramond field.
- **Signs**: we take the upper sign of ±. In the asymptotic formulas, the paper changes the branch, and we compare the size of each term.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s reduced formulas. The gauge-fixed Lagrangian is evaluated on two tangent vectors. The constraints are its derivatives by the multipliers, the momenta its derivatives by the velocities, and the equations of motion its Euler-Lagrange equations. For the D-string, the matrix in the action is built from (30), and the value on the constraints is compared with the Dirac-Born-Infeld form. In the examples, the velocities follow from the first integrals and the constraint, by linear algebra with the full metric.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [13]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The generic background.** It has five coordinates, and three of them are isometries. All components of the metric and of the 2-form are nonzero polynomials in the other two, with rational coefficients. The index sums of the paper are written out by the file einstein.py.

**The limits.** For the Kasner metric, the integrals from zero to t are computed at t = 2⁻⁴⁰ and t = 2⁹⁰, with T = 0 or T = 2⁶⁰. The series are summed up to the 32nd term.

**Lean 4** [14] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [15] and were checked with lean-check [16].

## 4. Results

118 of the 134 comparisons agree with the paper as printed. Of the other 16, 11 have a corrected form, and these agree. The other five are a momentum that is not conserved, and four equations of motion of coordinates that are kept fixed.

**S.: section without equation numbers. In Sections 2 to 5, coordinates 0, 3, 4 are the isometries, and 1, 2 the others. For zeros, the printed side is the claim.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| S.2 | Lagrangian, by the inverse metric γᵐⁿ | 1.9145446 | 1.9145446 | agrees |
| S.2 | equation of motion of X⁰, varying λᵐ | 0.18193986 | 0.18193986 | agrees |
| S.2 | equation of motion of X¹, varying λᵐ | 0.015823768 | 0.015823768 | agrees |
| 3 | constraint of λ⁰ | 6.4650578 | 6.4650578 | agrees |
| 4 | constraint of λ¹ | −3.7404243 | −3.7404243 | agrees |
| 5 | equation of motion of X⁰ | 0.43237165 | 0.43237165 | agrees |
| 5 | equation of motion of X¹ | −0.066461661 | −0.066461661 | agrees |
| S.2 | F(w₊): equation of motion of X¹ | 0 | 0 | agrees |
| S.2 | first constraint for the ansatz (6) | −6.610451 | −9.6898795 | differs |
| S.2 | second constraint for the ansatz (6) | −6.1588569 | −6.1588569 | agrees |
| 8 | the condition on the constraint surface | 0 | 0 | agrees |
| S.2 | reduced Lagrangian L(τ) on (8) | 0.89181593 | 0.89181593 | agrees |
| S.2 | d/dτ of the momentum p₀ of L(τ), times 2 λ⁰ | 0 | −0.056527103 | differs |
| S.2 | first constraint for the ansatz (9) | −3.2875028 | −3.2875028 | agrees |
| S.2 | second constraint for the ansatz (9) | 1.0276484 | 1.0276484 | agrees |
| 10 | first constraint on (10), by g(z′, z′) | −3.4500915 | −3.4500915 | agrees |
| 10 | second constraint on (10), by g(z′, z′) | 3.0441984 | 3.0441984 | agrees |
| 10 | the condition on the constraint surface | 0 | 0 | agrees |
| S.2 | reduced Lagrangian L(σ) on (10) | −0.9946299 | −0.9946299 | agrees |
| 11 | equation of motion on the ansatz, K = 0 | −1.0112432 | −1.0112432 | agrees |
| 11 | equation of motion on the ansatz, K = 1 | 1.8513634 | 1.8513634 | agrees |
| 12 | 2 λ⁰ times the momentum p₀ | −7.0577198 | −7.0577198 | agrees |
| 12 | 2 λ⁰ times the momentum p₃ | 1.8118958 | 1.8118958 | agrees |
| 12 | 2 λ⁰ times the momentum p₄ | 0.21299656 | 0.21299656 | agrees |
| S.3 | C·A, times -1: the condition (8) | 0 | 0 | agrees |
| 13 | equation of motion, a = 1 | 4.3956759 | 4.3956759 | agrees |
| 13 | equation of motion, a = 2 | 0.68406978 | 0.68406978 | agrees |
| 14 | constraint by h(ab) and V | 1.0822897 | 1.0822897 | agrees |
| S.3 | h₁₁ for two isometries | 2.6821608 | 2.6821608 | agrees |
| S.3 | h₁₂ for two isometries | 0.24174728 | 0.2384119 | differs |
| 16 | equation of motion for diagonal h(ab), a = 1 | 5.3031287 | 5.3031287 | agrees |
| 20 | dX⁰/dXᴬ, λ¹τ + σ fixed | −0.23391764 | −0.23391764 | agrees |
| 20 | dX³/dXᴬ, λ¹τ + σ fixed | −0.36854685 | −0.36854685 | agrees |
| 20 | dX⁴/dXᴬ, λ¹τ + σ fixed | −0.90196043 | −0.90196043 | agrees |
| 20 | dτ/dXᴬ | 2.7747971 | 2.7747971 | agrees |
| 20 | the constraint on this solution | 0 | 0 | agrees |
| S.4 | induced metric G₀₀ on the solution | 0.34207351 | 0.34207351 | agrees |
| S.4 | induced metric G₀₁ on the solution | −0.64138783 | −0.64138783 | agrees |
| S.4 | induced metric G₁₁ | −2.1379594 | −2.1379594 | agrees |
| 22 | equation of motion, with B, L = 0 | −2.1627797 | −2.1627797 | agrees |
| 22 | equation of motion, with B, L = 1 | 0.46502147 | 0.46502147 | agrees |
| 23 | equation of motion on the ansatz, with B, K = 0 | −0.81612309 | −0.81612309 | agrees |
| 23 | equation of motion on the ansatz, with B, K = 1 | 1.345659 | 1.345659 | agrees |
| 24 | 2 λ⁰ times the momentum p₀, with B | −7.0277645 | −7.0277645 | agrees |
| 24 | 2 λ⁰ times the momentum p₃, with B | 1.5959364 | 1.5959364 | agrees |
| 25 | reduced equation of motion, with B, a = 1 | 4.4346599 | 4.4346599 | agrees |
| 25 | reduced equation of motion, with B, a = 2 | 0.79088135 | 0.79088135 | agrees |
| 26 | constraint by h(ab) and V, with B | 0.96698401 | 0.96698401 | agrees |
| 27 | dX⁰/dXᴬ, λ¹τ + σ fixed, with B | −0.1515486 | −0.1515486 | agrees |
| 27 | dX³/dXᴬ, λ¹τ + σ fixed, with B | −0.11178803 | −0.11178803 | agrees |
| 27 | dX⁴/dXᴬ, λ¹τ + σ fixed, with B | −0.60137573 | −0.60137573 | agrees |
| 27 | dτ/dXᴬ, with B | 2.3969834 | 2.3969834 | agrees |
| 27 | the constraint on this solution, with B | 0 | 0 | agrees |
| S.4 | V(B) by the Einstein frame metric | −0.45435509 | −0.45435509 | agrees |
| S.4 | dX⁰/dXᴬ by the Einstein frame metric | −0.1515486 | −0.1515486 | agrees |
| S.4 | dτ/dXᴬ by the Einstein frame metric | 2.3969834 | 2.3969834 | agrees |
| S.5 | D-string Lagrangian from (29), (30) | 1.9710999 | 1.9710999 | agrees |
| S.5 | first constraint of the D-string | 6.6350085 | 6.6350085 | agrees |
| S.5 | second constraint of the D-string | −3.7404243 | −3.7404243 | agrees |
| S.5 | third constraint of the D-string | 1.7138159 | 1.7138159 | agrees |
| S.5 | Lagrangian on the constraints and the DBI form | −1.1733307 | −1.1733307 | agrees |
| S.5 | F{(λ¹ + A)τ + σ}: equation of motion of X¹ | 0 | 0 | agrees |
| 31 | equation of motion, D-string, L = 0 | −2.0643245 | −2.0643245 | agrees |
| 31 | equation of motion, D-string, L = 1 | 0.38553696 | 0.38553696 | agrees |
| S.5 | equation of motion on the ansatz, D-string, K = 0 | −0.90701102 | −0.90701102 | agrees |
| S.5 | equation of motion on the ansatz, D-string, K = 1 | 1.5807659 | 1.5807659 | agrees |
| S.5 | 2 λ⁰ times the momentum p₀, D-string | −7.2601839 | −7.2601839 | agrees |
| S.5 | 2 λ⁰ times the momentum p₃, D-string | 1.672117 | 1.672117 | agrees |
| S.5 | reduced equation of motion, D-string, a = 1 | 4.4296044 | 4.4296044 | agrees |
| S.5 | reduced equation of motion, D-string, a = 2 | 0.74700744 | 0.74700744 | agrees |
| S.5 | constraint by h(ab) and V, D-string | 0.8814919 | 0.8814919 | agrees |
| 33 | dX⁰/dXᴬ, λ¹τ + σ fixed, D-string | −0.15832639 | −0.15832639 | agrees |
| 33 | dX³/dXᴬ, λ¹τ + σ fixed, D-string | −0.21458437 | −0.21458437 | agrees |
| 33 | dX⁴/dXᴬ, λ¹τ + σ fixed, D-string | −0.65604667 | −0.65604667 | agrees |
| 33 | dτ/dXᴬ, D-string | 2.1990105 | 2.1990105 | agrees |
| 33 | the constraint on this solution, D-string | 0 | 0 | agrees |
| 33 | F₀₁/(g_s T_D) on the solution | −0.78180583 | −0.78180583 | agrees |
| S.6 | integrand of I³ | 0.80434016 | 0.80434016 | agrees |
| S.6 | I⁰ for T = 0 | −5.3040446 | 1.8582047 | differs |
| S.6 | I¹ for T = 0 | 2.795975 | 1.2194562 | differs |
| S.6 | I³ for T = 0 | −5.5138233 | 2.6627138 | differs |
| S.6 | I⁰ for large T, at T = 2⁴⁰ | 1.2084446e−12 | 1.2084446e−12 | agrees |
| S.6 | I¹ for large T, at T = 2⁴⁰ | 8.9202821e−13 | 8.9202821e−13 | agrees |
| S.6 | I³ for large T, at T = 2⁴⁰ | 1.6497556e−12 | 1.6497556e−12 | agrees |
| S.6 | T = 0, t → 0: τ − τ₀ | 5.1225343e−21 | 5.1225343e−21 | agrees |
| S.6 | T = 0, t → 0: the term of X¹ with A₁ | 0.00017439709 | 0.00017439709 | agrees |
| S.6 | T = 0, t → ∞: τ − τ₀ | 1.9215358e18 | 1.9215358e18 | agrees |
| S.6 | T = 0, t → ∞: the last term of X³ | 9.96921e35 | 9.96921e35 | agrees |
| S.6 | T = 0, τ → τ₀: t | 1.1156801e−12 | 9.094947e−13 | differs |
| S.6 | T = 0, τ → τ₀: the term of X¹ with A₁ | 0.00017439709 | 0.00017439709 | agrees |
| S.6 | T = 0, τ → ∞: t | 1.23794e27 | 1.23794e27 | agrees |
| S.6 | T = 0, τ → ∞: the last term of X³ | 9.96921e35 | 9.96921e35 | agrees |
| S.6 | T large, t → 0: τ − τ₀ | 4.9133945e−35 | 4.9133945e−35 | agrees |
| S.6 | T large, t → ∞: τ − τ₀ | 2.5145709e−9 | 2.5145709e−9 | agrees |
| S.6 | T large, t → ∞: the last term of X³ | 8.6973088e8 | 8.6973088e8 | agrees |
| S.6 | T large, τ → τ₀: t | 9.094947e−13 | 9.094947e−13 | agrees |
| S.6 | T large, τ → ∞: t | 1.23794e27 | 1.23794e27 | agrees |
| S.6 | T large, τ → ∞: the last term of X³ | 8.6973088e8 | 8.6973088e8 | agrees |
| S.6 | T = 0, q₁ > q₂: I⁰(1) - I⁰(4/5) | −0.21933003 | 0.21933003 | differs |
| S.6 | T = 0, q₁ > q₂: I¹(1) - I¹(4/5) | −0.26858726 | 0.26858726 | differs |
| S.6 | T = 0, q₁ &lt; q₂: I⁰(1) - I⁰(4/5) | 0.21933003 | 0.21933003 | agrees |
| S.6 | T = 0, q₁ &lt; q₂: I¹(1) - I¹(4/5) | 0.23428563 | 0.23428563 | agrees |
| S.6 | field of a string: flux of H at 2r over that at r | 0.9558399 | 1 | differs |
| S.6 | W(u), from (dr/dτ)² | 6.877411 | 6.877411 | agrees |
| S.6 | integrand of I⁰(r) | −1.2106431 | −1.2106431 | agrees |
| S.6 | integrand of I¹(r) | 0.43809964 | 0.43809964 | agrees |
| S.6 | integrand of I³(r) | 0.47664772 | 0.47664772 | agrees |
| S.6 | integrand of τ(r) | 0.42142176 | 0.42142176 | agrees |
| S.6 | J⁰(5), r₀ = 3 | 0.7431919 | 0.7431919 | agrees |
| S.6 | J²(5), r₀ = 3 | 0.049641952 | 0.049641952 | agrees |
| S.6 | J⁶(5), r₀ = 3 | 0.00028362315 | 0.00028362315 | agrees |
| S.6 | limit T → 0 of τ(r) − τ₀ | 0.7431919 | 0.82135407 | differs |
| S.6 | AdS₅: g₀₀V_D, from (dr/dτ)² | 5.8528978 | 5.8528978 | agrees |
| S.6 | AdS₅: integrand of X⁰(r) | −0.44641449 | −0.44641449 | agrees |
| S.6 | AdS₅: integrand of X²(r) | −0.35880794 | −0.35880794 | agrees |
| S.6 | AdS₅: integrand of τ(r) | 0.41334675 | 0.41334675 | agrees |
| S.6 | AdS₅: F₀₁(r) | 0.011492963 | 0.011492963 | agrees |
| S.6 | AdS₅: −V_D for θ, from (dθ/dτ)² | 2.3114902 | 2.3114902 | agrees |
| S.6 | AdS₅: integrand of X⁰(θ) | 1.136574 | −1.136574 | differs |
| S.6 | AdS₅: integrand of X²(θ) | −0.72571436 | −0.72571436 | agrees |
| S.6 | AdS₅: integrand of τ(θ) | 1.0523833 | 1.0523833 | agrees |
| S.6 | AdS₅: F₀₁(θ) | 0.015964978 | 0.015964978 | agrees |
| S.6 | black string: W(u), from (dr/dτ)² | 0.68229688 | 0.68229688 | agrees |
| S.6 | black string: integrand of I⁰ | 2.2422018 | 2.2422018 | agrees |
| S.6 | black string: integrand of I⁹ | −0.19187963 | −0.19187963 | agrees |
| S.6 | black string: integrand of I² | 0.21017973 | 0.21017973 | agrees |
| S.6 | black string: integrand of I⁵ | 0.40354508 | 0.40354508 | agrees |
| S.6 | black string: integrand of τ | 1.2106352 | 1.2106352 | agrees |
| S.6 | string field: equation of the angle y at y = 1 | 0 | 0.54783604 | differs |
| S.6 | string field: equation of the angle y at π/2 | 0 | 0 | agrees |
| S.6 | AdS₅, r varies: equation of the angle x³ at 1 | 0 | 0.52659086 | differs |
| S.6 | AdS₅, r varies: equation of the angle x³ at π/2 | 0 | 0 | agrees |
| S.6 | AdS₅, θ varies: equation of r at r₀, θ = 1 | 0 | 1.024678 | differs |
| S.6 | AdS₅, θ varies: equation of r at r₀, θ = π/2 | 0 | 0.94994475 | differs |

## 5. The corrections in the general part

These three are also in the earlier paper [9]. They do not change the solutions (20), (27) and (33), which are right.

**The first constraint for the ansatz (6).** The factor of the bracket is ±4λ⁰T and not ±2λ⁰T.

**Two isometries.** In h(ab), the mixed term must be g(aq) g(qs) g(sb) + g(as) g(qs) g(qb) instead of 2 g(aq) g(qs) g(sb).

**The reduced Lagrangian.** The constraint (8) is inserted into the Lagrangian before the variation. Its momenta are then not the conserved ones. The conserved momenta are those of (12), and the paper uses these.

## 6. The corrections in the examples

**The Kasner metric for T = 0.** In Iᴹ, the first term in the bracket must have a minus sign, as in the earlier paper.

**The early time.** With Q = A₁² + A₂², the paper finds τ − τ₀ = 3t^(5/3)/(5√Q), which is right. The inverse is

t = (5√Q (τ − τ₀)/3)^(3/5).

The paper has the factor 5/3 outside the power 3/5. Lean proves the inverse.

**General exponents, q₁ > q₂.** The sum has the sign + and not −, as in the second formula, for q₁ &lt; q₂.

**The field of a fundamental string.** The paper prints B₀₁ = −exp{−2(φ − 3φ₀/4)}. In this field, the flux of H through the sphere S⁷ depends on the radius, so it does not solve the field equations. With +2 in the exponent, the flux is constant. This is the usual solution. The integrals of the paper are right for the printed B₀₁. For the field of a string, exp(−φ₀/2)(1 + k/u⁶) in the brackets of I and W must be replaced by exp(φ₀/2)/(1 + k/u⁶). The tensionless limit does not contain B₀₁ and stays as it is.

**The tensionless limit in this field.** The limit of I(r) is exp(φ₀/2)J⁰ and not J⁰. The three functions J, with their Jacobi polynomials, are right.

**The D-string in AdS₅.** In X⁰(θ), the sign of the integral must be reversed: the upper sign is plus. Here the metric component g₀₀ &lt; 0 stands in the denominator. In X⁰(r), it is written out, and the sign is right.

## 7. Coordinates that are kept fixed

In the examples, one coordinate varies, and other coordinates without a symmetry are constant. The paper takes their values as free. But their equations of motion must hold too. For a constant coordinate y, the derivative by y of

g(μν)(DX^μ DX^ν − A² C^μ C^ν)

must vanish, where DX is ∂₀X − λ¹∂₁X with all coordinates included, and A = 2λ⁰T for a string. We added this check later than the others.

**Angles.** In the field of a fundamental string, for the black string, and in AdS₅ with varying r, the fixed angles enter only by the factor s or c, a product of sines. The derivative is proportional to sin y cos y. So each of these angles must be π/2, and s² = c² = 1. The only exception is a string without motion and extension along the angle that remains. The solutions as functions of r then hold.

**The D-string at fixed r.** The last example in AdS₅ keeps r = r₀ and ψ = ψ₀, and θ varies. With h = 1 + r₀²/R², the equation of motion of r requires

2B₀²/(r₀h²) + A²C₀²(2/r₀ + 4r₀/R²) − 4A²C₂² r₀ sin²ψ₀ sin²θ = 0.

The first two terms are positive and do not depend on θ, but the third does. The equation cannot hold while θ changes, so this example satisfies the constraints but is not a solution. The same is true if ψ varies instead of θ. Lean proves this in thesis.lean, in the theorems ads5_force, ads5_radius and fixed_angle.

The Kasner examples depend on time only, and there is no such condition.

## 8. A remark on large T

For T → ∞ and t → 0, the paper has a term with Γ(0) in X¹ and X². It stands for a logarithm that diverges at t = 0. In the full integral, the terms with A₁ and A₂ cut it off, because they dominate the potential for small t at every finite T. The two limits cannot be exchanged, and we do not compare this term.

## 9. What Lean 4 certifies

**The theorems of bfield_strings.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| induced_metric | G₀₀ and G₀₁ on a solution of both constraints |
| dstring_determinant | The matrix (30) with its antisymmetric part has the determinant −(2λ⁰T)² |
| ads5_potential | g₀₀V_D in AdS₅ as a polynomial in r |
| black_string | g₀₀g₉₉ − g₀₉² = −1/g₁₁ for α = γ = 0 |
| string_flux | The flux of H is constant for B₀₁ = −1/(1 + k/r⁶) |
| early_time | t(τ) at early times, with 5/3 under the power 3/5 |

**What is assumed.** The Euler-Lagrange equations, the series and the integrals are checked numerically and not in Lean.

## 10. Limitations

- Agreement with the integrals shows that a formula follows from the metric and the ansatz. It does not test the dual gauge theory.
- The numerical comparison is made at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
- The differences, where there are any, have not been discussed with the author.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 11. How to reproduce the results

### What you need

A Linux machine, x86_64 or aarch64, with git and Docker. The numbers need about 3 GB of disk and 4 GB of memory. The Lean certificates need about 12 GB more disk and 8 GB of memory. No Mathematica, Maple or Python is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
git clone https://github.com/quanterall/erlang-lean4.git
cd pqcf
ls comparison/bozhilov/strings_d.erl examples/lean/certificates/bfield_strings.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0103154 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_hep-th_0103154_strings_D_strings/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which a few seconds are the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary hep-th/0103154: 134 comparisons; printed form agrees in 118,
         differs in 12; of 11 corrected forms 11 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript hep-th/0103154
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| generic background | gmn/1 in m2_branes.erl, bmn/1 in strings_b.erl, at x¹, x² = 3/7, 5/9 |
| multipliers | λ⁰, λ¹, λ² = 2/3, 3/10, 1/4; T = 3/8: pr/0 |
| ansatz | C = (4/5, −1/3, 3/7), velocities and accelerations: cp/0, v0/0, w0/0 in probe_strings.erl |
| Kasner | A = (3/5, 4/5, 9/10), C = (1/2, 2/3, 7/8): ka/0; general exponents 12/13, 4/13, −3/13: series/1 |
| fundamental string | φ₀, k, s = 1/5, 2/3, 4/7: fs/0, fc/0; r = 7/4; series from 3 to 5 |
| AdS₅, black string | r = 2, R = 3/2, θ = 1; cosh χ = 5/3, r₀ = 1: ads5/1, hole/1 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
S.6 AdS5: integrand of X^0(theta) 1.136573990 -1.136573990 DIFFERS
       corrected -1.136573990 agrees
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  bfield_strings.lean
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

## 12. Conclusion

The general solutions for strings and D-strings are right, and so are most of the examples. Before the examples are used, five details have to be changed: two signs for the Kasner metrics, a power, the B field of the fundamental string with its limit, and a sign for the D-string in AdS₅. The fixed angles must be π/2, and the D-string that moves in θ at a fixed radius of AdS₅ is not a solution.

## References

[1] P. Bozhilov. Exact String Solutions in Nontrivial Backgrounds. Phys.Rev. D65 (2002) 026004. <https://arxiv.org/abs/hep-th/0103154>

[2] O. A. Mattos, V. O. Rivelles. Non-Perturbative Solutions of String Theory in Gravitational Backgrounds. Phys.Rev.Lett. 70 (1993) 1583-1586. <https://arxiv.org/abs/hep-th/9210116>

[3] H. J. de Vega, I. L. Egusquiza. Strings in Cosmological and Black Hole Backgrounds: Ring Solutions. Phys.Rev. D49 (1994) 763-778. <https://arxiv.org/abs/hep-th/9309016>

[4] H. J. de Vega, A. L. Larsen, N. Sánchez. Infinitely Many Strings in De Sitter Spacetime: Expanding and Oscillating Elliptic Function Solutions. Nucl.Phys. B427 (1994) 643-668. <https://arxiv.org/abs/hep-th/9312115>

[5] A. L. Larsen, N. Sanchez. Strings Propagating in the 2+1 Dimensional Black Hole Anti de Sitter Spacetime. Phys.Rev. D50 (1994) 7493-7518. <https://arxiv.org/abs/hep-th/9405026>

[6] H. J. de Vega, A. L. Larsen, N. Sánchez. Quantum String Dynamics in the conformal invariant SL(2,R) WZWN Background: Anti-de Sitter Space with Torsion. Phys.Rev. D58 (1998) 026001. <https://arxiv.org/abs/hep-th/9803038>

[7] A. L. Larsen, N. Sánchez. From the WZWN Model to the Liouville Equation: Exact String Dynamics in Conformally Invariant AdS Background. Phys.Rev. D58 (1998) 126002. <https://arxiv.org/abs/hep-th/9805173>

[8] H. J. de Vega, I. Giannakis, A. Nicolaidis. String Quantization in Curved Spacetimes: Null String Approach. Mod.Phys.Lett. A10 (1995) 2479-2484. <https://arxiv.org/abs/hep-th/9412081>

[9] P. Bozhilov. Exact String Solutions in Curved Backgrounds (2000). <https://arxiv.org/abs/hep-th/0008006>

[10] M. Abou Zeid, C. M. Hull. Intrinsic Geometry of D-Branes. Phys.Lett. B404 (1997) 264-270. <https://arxiv.org/abs/hep-th/9704021>

[11] J. E. Lidsey, D. Wands, E. J. Copeland. Superstring Cosmology. Phys. Rept. 337, 343 (2000). <https://arxiv.org/abs/hep-th/9909061>

[12] G. Horowitz, J. Maldacena, A. Strominger. Nonextremal Black Hole Microstates and U-duality. Phys. Lett. B383, 151 (1996). <https://arxiv.org/abs/hep-th/9603109>

[13] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[14] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[15] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[16] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[17] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

