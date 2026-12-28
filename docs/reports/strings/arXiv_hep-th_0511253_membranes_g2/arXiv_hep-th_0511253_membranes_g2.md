# Rotating membranes on a G₂ manifold, recalculated and checked with Lean 4: the formulas of hep-th/0511253

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the exact rotating membranes on a manifold of G₂ holonomy and their energy-charge relations, published by Bozhilov [1]. The reference values are computed in PQCF from the metric, the constraints and integrals over the radius. Of 181 comparisons, 152 agree with the paper. This includes the exact solutions, apart from two misprints, all exact momenta and the relations (4.11), (4.19), (4.27) and (4.48). Two results change in kind. In (4.34) the term next to the leading one is positive, not negative. In (4.40) to (4.43) the difference E − K grows as ln K and is not constant. The fifth and sixth membrane satisfy the constraints but not the equations of motion of the constant angles θ and θ*. The central steps are also proved in Lean 4.

**Keywords:** M-theory, G2 holonomy, membranes, type IIA strings, D2-branes, Lauricella functions, PQCF, Rust, Lean 4, reproduction

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], classical solutions with large charges describe operators of the dual field theory at strong coupling [5] [6]. Manifolds of G₂ holonomy lead from M-theory to N = 1 gauge theory in four dimensions [7] [8] [9]. One such metric is known in closed form [10]. It is a lift of D6-branes wrapped on the deformed conifold. Rotating membranes on such manifolds were studied in [11], where E ~ K^{1/2}, E ~ K^{2/3}, E − K ~ K^{1/3} and E − K ~ ln K were found.

The paper [1] uses the explicit metric and the method of [12] to get eight types of exact solutions. Related membranes are in [13], [14], [15] and [16]. The string and D2-brane versions [17] have a report of their own.

## 2. What is compared

- **Compared**: the metric functions; for each of the eight embeddings, the kinetic term, the potential, the turning points, σ(r), the normalization, the momenta in both printed forms, the limits, the energy-charge relations and the limit of σ(r); the limits of small and large charges in Section 5; the rules of Appendix A; the equations of motion of all coordinates.
- **Compared in part**: the sixth embedding, for which the paper prints only the limit.
- **Not checked**: the relations quoted for other backgrounds in Section 5, and rules 1, 4 and 5 of Appendix A, which follow at once from the definition.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s reduced formulas. The metric is evaluated from its seven vielbeins on the tangent vectors of the embedding. This gives the induced metric, its determinant and the constraints as numbers. σ(r), the normalization and the momenta are integrals over r of the first integral of the motion.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [18]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The functions.** The solutions are Lauricella functions of up to seven variables. PQCF evaluates them by the integral of Euler with t = sin²p, which has no singular end for the parameters of the paper:

F = 2Γ(c)/(Γ(a)Γ(c−a)) ∫ sin^{2a−1}p · cos^{2c−2a−1}p · ∏(1 − z_i sin²p)^{−b_i} dp, 0 &lt; p &lt; π/2.

It agrees with the defining series to 45 digits. The function is lauricella/4 in bz.erl.

**The limits.** The semiclassical limit is r₁ → ∞. It is taken at r₁ − 3l = 2⁴⁰, or 2³⁰ where a small next term is compared, with the exact integrals. What is dropped is of relative order l/r₁, about 1e-12, or smaller.

**Lean 4** [19] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [20] and were checked with lean-check [21].

## 4. Results

152 of the 181 comparisons agree with the paper as printed. For 26 of the other 29, a corrected form is given, and all 26 agree. The last three are the ratio in (4.40), which the next line of the table corrects, and the equations of motion of the fifth and sixth membrane.

**S.: section without equation numbers. θ* and ψ* stand for the θ and ψ with a tilde of the paper. Forms 1 and 2 are the two printed forms of the same quantity.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 2.3 | A(r), B(r): product | 0.44408875 | 0.44408875 | agrees |
| 2.1 | A′, equations of G₂ holonomy | 0.22534695 | 0.22534695 | agrees |
| 2.1 | B′, the same equations | 0.26646936 | 0.26646936 | agrees |
| 2.1 | D′, the same equations | 0.24019223 | 0.24019223 | agrees |
| 2.1 | (r₀C)′, the same equations | 0.080898669 | 0.080898669 | agrees |
| 2.5 | coefficient of (g⁶)² | 0.23076923 | 0.1025641 | differs |
| S.2 | coefficient of (g⁶)² at infinity | 0.44444444 | 0.19753086 | differs |
| S.4.1 | K(rr), from det G(ij) | −0.9512183 | −0.9512183 | agrees |
| S.4.1 | V, from G₀₀ and det G(ij) | 1.1287564 | 1.1287564 | agrees |
| S.4.1 | θ = θ*: r₁ | 3.8 | 3.8 | agrees |
| S.4.1 | θ = θ*: r₂ | −2.4666667 | −2.4666667 | agrees |
| 4.6 | u₀² from the constraint | 0.9648 | 0.9648 | agrees |
| 4.9 | E, with (cmom), both periods 2π | 27.272111 | 54.544221 | differs |
| 4.7 | θ = θ*: σ(r) | 1.1434809 | 1.1434809 | agrees |
| 4.8 | period, F(D,5) with an argument 1 | 5.5266168 | 5.5266168 | agrees |
| 4.8 | period, first form | 5.5266168 | 5.5266168 | agrees |
| 4.8 | period, second form | 5.5266168 | 5.5266168 | agrees |
| 4.10 | P(θ), first form | 7.9999814 | 7.9999814 | agrees |
| 4.10 | P(θ), second form | 7.9999814 | 7.9999814 | agrees |
| S.4.1 | general case: r₁ | 3.8 | 3.8 | agrees |
| S.4.1 | general case: r₂ | −4.6 | −4.6 | agrees |
| 4.15 | σ(r) | 0.86638128 | 0.86638128 | agrees |
| 4.16 | normalization, first form | 0.67866221 | 0.67866221 | agrees |
| 4.16 | normalization, second form | 0.67866221 | 0.67866221 | agrees |
| 4.17 | (P(θ) + P(θ*))/2, first form | 3.1234543 | 3.1234543 | agrees |
| 4.17 | (P(θ) + P(θ*))/2, second form | 3.1234543 | 3.1234543 | agrees |
| 4.18 | (P(θ) - P(θ*))/2, first form | 18.731561 | 18.731561 | agrees |
| 4.18 | (P(θ) - P(θ*))/2, second form | 18.731561 | 18.731561 | agrees |
| S.4.1 | limit: Λ₀⁺, θ = θ* | 0.6 | 0.6 | agrees |
| S.4.1 | limit: P(θ), θ = θ* | 1.0280006e24 | 1.0280006e24 | agrees |
| 4.11 | energy-charge relation: ratio of the terms | 1 | 1 | agrees |
| 4.12 | E²(P(θ)) | 5.5029468e25 | 5.5029468e25 | agrees |
| 4.13 | E²(P(θ)), Λ₁ × Λ₂ | 9.3244376e25 | 9.3244376e25 | agrees |
| 4.14 | E²(P, P(θ)) | 3.6686312e26 | 3.6686312e26 | agrees |
| S.4.1 | limit: √((Λ₀⁺)² + (Λ₀⁻)²) | 1.3416408 | 1.3416408 | agrees |
| S.4.1 | limit: (P(θ) + P(θ*))/2 | 4.8002651e23 | 4.8002651e23 | agrees |
| S.4.1 | limit: (P(θ) - P(θ*))/2 | 9.6005301e23 | 9.6005301e23 | agrees |
| 4.19 | energy-charge relation: ratio of the terms | 1 | 1 | agrees |
| S.4.1 | E²(P(θ), P(θ*)) | 5.5029468e25 | 5.5029468e25 | agrees |
| S.4.1 | E²(P(θ), P(θ*)), Λ₁ × Λ₂ | 9.3244376e25 | 9.3244376e25 | agrees |
| 4.20 | E²(P, P(θ), P(θ*)) | 1.173962e26 | 1.173962e26 | agrees |
| 4.21 | limit of σ(r), first form | 3.4040431e−12 | 3.4040431e−12 | agrees |
| 4.21 | limit of σ(r), second form | 3.4040431e−12 | 3.4040431e−12 | agrees |
| S.4.2 | K(rr), from det G(ij) | −0.92444444 | −0.92444444 | agrees |
| S.4.2 | V, from G₀₀ | 0.246875 | 0.246875 | agrees |
| S.4.2 | r₁ | 3.8 | 3.8 | agrees |
| 4.23 | r₂ | −2.4666667 | −2.4666667 | agrees |
| 4.24 | σ(r) | 1.8668821 | 1.8668821 | agrees |
| 4.25 | normalization, first form | 1.8291493 | 1.8291493 | agrees |
| 4.25 | normalization, second form | 1.8291493 | 1.8291493 | agrees |
| 4.26 | P(θ), first form | 9.5290945 | 9.5290945 | agrees |
| 4.26 | P(θ), second form | 9.5290945 | 9.5290945 | agrees |
| S.4.2 | limit: (Λ₀⁺)² | 0.36 | 0.36 | agrees |
| S.4.2 | limit: P(θ) | 3.2624163e35 | 3.2624163e35 | agrees |
| 4.27 | E²(P, P(θ)) | 3.2486691e49 | 3.2486691e49 | agrees |
| 4.28 | limit of σ(r), first form | 1.2804755e−23 | 1.2804755e−23 | agrees |
| 4.28 | limit of σ(r), second form | 1.2804755e−23 | 1.2804755e−23 | agrees |
| S.4.3 | K(rr), from det G(ij) | −0.41942387 | −0.41942387 | agrees |
| S.4.3 | V, from G₀₀ | 0.025191147 | 0.025191147 | agrees |
| S.4.3 | r₁ | 3.8 | 3.8 | agrees |
| 4.31 | σ(r) | 3.1756091 | 3.1756091 | agrees |
| 4.32 | normalization, first form | 4.3526722 | 4.3526722 | agrees |
| 4.32 | normalization, second form | 4.3526722 | 4.3526722 | agrees |
| 4.33 | P₊, first form | 7.0982141 | 7.0982141 | agrees |
| 4.33 | P₊, second form | 7.0982141 | 7.0982141 | agrees |
| S.4.3 | limit: Λ₀⁺(…) to 3/2 | 3.2494723e−27 | 3.2494723e−27 | agrees |
| S.4.3 | limit: P₊ | 1.5908826e26 | 2.2498478e26 | differs |
| 4.34 | E² − P², leading term | 5.1250877e53 | 2.5625439e53 | differs |
| 4.34 | next term, over P₊ to 4/3 | −9.1677237 | 17.325912 | differs |
| S.4.3 | E(P₊), P = 0 | 7.1589718e26 | 5.0621575e26 | differs |
| 4.35 | limit of σ(r), first form | 2.1649974e−26 | 3.0617686e−26 | differs |
| 4.35 | limit of σ(r), second form | 2.1649974e−26 | 3.0617686e−26 | differs |
| S.4.4 | ψ = ψ*: r₁ | 3.8 | 3.8 | agrees |
| 4.37 | ψ = ψ*: σ(r) | 5.2601682 | 5.2601682 | agrees |
| 4.38 | normalization, first form | 5.3916287 | 5.3916287 | agrees |
| 4.38 | normalization, second form | 5.3916287 | 5.3916287 | agrees |
| 4.39 | P₊, first form | 8.175009 | 8.175009 | agrees |
| 4.39 | P₊, second form | 8.175009 | 8.175009 | agrees |
| S.4.4 | limit: πΛ₀⁺(…) | 5.8131141e−18 | 5.8131141e−18 | agrees |
| S.4.4 | limit: P₊ | 1.0850584e18 | 1.0850584e18 | agrees |
| 4.40 | energy-charge relation: ratio of the terms | 5.9143507e34 | 1 | differs |
| 4.40 | E²(P₊) with P² and Λ₁ × Λ₂ subtracted | 2.3841374e37 | 5.9603436e36 | differs |
| 4.41 | E²(P₊) | 2.7587218e37 | 6.8968045e36 | differs |
| 4.41 | term next to P₊², over P₊ | 72.891048 | 764.90272 | differs |
| S.4.4 | E(P₊) | 5.2523536e18 | 2.6261768e18 | differs |
| 4.42 | E²(P₊), Λ₁ × Λ₂ | 6.9604954e37 | 4.891454e37 | differs |
| 4.43 | E²(P, P₊) | 4.4074892e37 | 2.3384478e37 | differs |
| S.4.4 | limit of σ(r), first form | 1.1150601e−17 | 1.1150601e−17 | agrees |
| S.4.4 | limit of σ(r), second form | 1.1150601e−17 | 1.1150601e−17 | agrees |
| S.4.4 | K(rr), from det G(ij) | −0.98780445 | −0.98780445 | agrees |
| S.4.4 | V, from G₀₀ and det G(ij) | 1.8382467 | 1.8382467 | agrees |
| S.4.4 | r₁ | 3.8 | 3.8 | agrees |
| S.4.4 | r₂ | 0.57578974 | 0.57578974 | agrees |
| S.4.4 | r₃ | −3.8 | −3.8 | agrees |
| S.4.4 | r₄ | −0.57578974 | −0.57578974 | agrees |
| 4.44 | σ(r) | 0.88130861 | 0.88130861 | agrees |
| 4.45 | normalization, first form | 0.68940016 | 0.68940016 | agrees |
| 4.45 | normalization, second form | 0.58903965 | 0.68940016 | differs |
| 4.46 | P₊, first form | 0.9459789 | 0.9459789 | agrees |
| 4.46 | P₊, second form | 0.9459789 | 0.9459789 | agrees |
| 4.47 | P₋, first form | 19.740235 | 19.740235 | agrees |
| 4.47 | P₋, second form | 19.740235 | 19.740235 | agrees |
| S.4.4 | limit: Λ₀⁻ | 1.2 | 1.2 | agrees |
| S.4.4 | limit: P₊, Λ₀⁻ ≠ 0 | 1.1204592e12 | 1.1204592e12 | agrees |
| S.4.4 | limit: P₋ | 1.2473573e24 | 1.2473573e24 | agrees |
| 4.48 | energy-charge relation: ratio of the terms | 1 | 1 | agrees |
| 4.49 | E²(P₊, P₋) | 6.2578091e25 | 6.2578091e25 | agrees |
| S.4.4 | E(P₊, P₋) | 7.9106315e12 | 7.9106315e12 | agrees |
| S.4.4 | E − (3/2l) P₊ | 2.1877118e17 | 2.1877118e17 | agrees |
| 4.50 | E²(P₊, P₋), Λ₁ × Λ₂ | 1.00793e26 | 1.00793e26 | agrees |
| 4.51 | E²(P, P₊, P₋) | 1.210469e26 | 1.210469e26 | agrees |
| S.4.4 | limit of σ(r), first form | 3.2511281e−12 | 3.4040431e−12 | differs |
| S.4.4 | limit of σ(r), second form | 3.2511281e−12 | 3.4040431e−12 | differs |
| S.4.4 | limit of σ(r), first form, if r₂ = 0 | 3.2511281e−12 | 3.2511281e−12 | agrees |
| S.5 | E(l)(P(θ)), large charges | 7.4181849e12 | 7.4181849e12 | agrees |
| S.5 | E(s)(P(θ)), small charges | 1.1848181e−8 | 1.1848181e−8 | agrees |
| S.5 | E(l)/E(s) at the same charge | 0.93060486 | 0.93060486 | agrees |
| S.B.1 | K(rr), from det G(ij) | −0.41395062 | −0.41395062 | agrees |
| S.B.1 | V, from G₀₀ | 0.246875 | 0.246875 | agrees |
| S.B.1 | cubic polynomial at the zero w₁ of K(rr) | 0.054847036 | 0 | differs |
| S.B.1 | σ(r) | 1.2475061 | 1.2475061 | agrees |
| S.B.1 | normalization, first form | 1.2230976 | 1.2230976 | agrees |
| S.B.1 | normalization, second form | 1.2230976 | 1.2230976 | agrees |
| S.B.1 | P₊, first form | 6.3734668 | 6.3734668 | agrees |
| S.B.1 | P₊, second form | 6.3734668 | 6.3734668 | agrees |
| S.B.1 | limit: E²(P, P₊) | 1.4438529e49 | 1.4438529e49 | agrees |
| S.B.1 | limit of σ(r), first form | 1.2833836e−23 | 1.2833836e−23 | agrees |
| S.B.1 | limit of σ(r), second form | 1.2833836e−23 | 1.2833836e−23 | agrees |
| S.B.2 | embedding 6, limit: E²(P, P₋) | 5.5712694e48 | 5.5712694e48 | agrees |
| S.B.3 | K(rr), from det G(ij) | −0.55169753 | −0.55169753 | agrees |
| S.B.3 | V, from G₀₀ | 0.1371518 | 0.1371518 | agrees |
| S.B.3 | r₁ | 3.8 | 3.8 | agrees |
| S.B.3 | K(rr)C² at w₊ | 0 | 0 | agrees |
| S.B.3 | K(rr)C² at w₋ | 0 | 0 | agrees |
| S.B.3 | σ(r) | 1.4670157 | 1.4670157 | agrees |
| S.B.3 | normalization, first form | 2.1815899 | 2.1815899 | agrees |
| S.B.3 | normalization, second form | 2.1815899 | 2.1815899 | agrees |
| S.B.3 | P(ψ), first form | 16.876976 | 16.876976 | agrees |
| S.B.3 | P(ψ), second form | 16.876976 | 16.876976 | agrees |
| S.B.3 | limit: E² − P², leading term | 4.3543226e53 | 4.3543226e53 | agrees |
| S.B.3 | limit: next term, over P(ψ) to 4/3 | −2.734962 | 8.2048859 | differs |
| S.B.3 | limit of σ(r), first form | 2.5241487e−26 | 2.5241487e−26 | agrees |
| S.B.3 | limit of σ(r), second form | 2.5241487e−26 | 2.5241487e−26 | agrees |
| S.B.4 | K(rr), from det G(ij) | −0.0030864198 | −0.0030864198 | agrees |
| S.B.4 | V, from G₀₀ | 1.734375 | 1.734375 | agrees |
| S.B.4 | r₊ | 3.8 | 3.8 | agrees |
| S.B.4 | r₋ | −4.6 | −4.6 | agrees |
| S.B.4 | case 1: r₁ | 3.8 | 3.8 | agrees |
| S.B.4 | case 2: r₁ | 3.8 | 3.8 | agrees |
| S.B.4 | case 3: r₁ | 3.8 | 3.8 | agrees |
| S.B.4 | case 3: r₂ | −4.6 | −4.6 | agrees |
| S.B.4 | σ(r) | 0.029607188 | 0.029607188 | agrees |
| S.B.4 | σ(r₁) = π, first form | 0.11045757 | 0.11045757 | agrees |
| S.B.4 | σ(r₁) = π, second form | 0.11045757 | 0.11045757 | agrees |
| S.B.4 | σ(r₁) = π, arcsin form | 0.11045757 | 0.11045757 | agrees |
| S.B.4 | P₊, first form | 0.19673526 | 0.19673526 | agrees |
| S.B.4 | P₊, second form | 0.19673526 | 0.19673526 | agrees |
| S.B.4 | P₋, first form | 1.0833398 | 1.0833398 | agrees |
| S.B.4 | P₋, second form | 1.0833398 | 1.0833398 | agrees |
| S.B.4 | limit: normalization (= 1) | 1 | 1 | agrees |
| S.B.4 | limit: P₊ | 5.6729316e22 | 4.0113684e22 | differs |
| S.B.4 | limit: P₋ | 1.1345863e23 | 8.0227368e22 | differs |
| S.B.4 | limit: E²(P, P₊, P₋) | 1.0351438e24 | 1.1287072e24 | differs |
| S.B.4 | limit of σ(r), form with F, over σ | 8.4715116e22 | 1 | differs |
| S.B.4 | limit of σ(r), arcsin form, over σ | 8.4715116e22 | 1 | differs |
| S.B.4 | limit of r(σ) - 3l, over Δr | 1.2144139e−23 | 1 | differs |
| S.A | F(D,3): the series against Euler's integral | 1.0837211 | 1.0837211 | agrees |
| S.A | rule 2, n = 3 | 1.2105609 | 1.2105609 | agrees |
| S.A | rule 3, n = 3, b = 1/2 | 1.6889727 | 1.6889727 | agrees |
| S.A | rule 6, n = 3 | 1.1749615 | 1.1749615 | agrees |
| S.A | rule 7, n = 2 | 1.1921335 | 1.1921335 | agrees |
| S.A | rule 8, n = 2 | 0.69301434 | 0.69301434 | agrees |
| S.A | rule 9 | 1.0162675 | 1.0162675 | agrees |
| S.4 | motion: membrane 1 | 0 | 0 | agrees |
| S.4 | motion: membrane 2 | 0 | 0 | agrees |
| S.4 | motion: membrane 3 | 0 | 0 | agrees |
| S.4 | motion: membrane 4 | 0 | 0 | agrees |
| S.4 | motion: membrane 5 | 0 | 5.9303778 | differs |
| S.4 | motion: membrane 6 | 0 | 34.653409 | differs |
| S.4 | motion: membrane 7 | 0 | 0 | agrees |
| S.4 | motion: membrane 8 | 0 | 0 | agrees |

## 5. The third and seventh membranes: the next term is positive

The limit of P₊ before (4.34) has the factor 2^{5/2}/9. It must be 8/9. With it, and with the mean of C² taken into account, (4.34) becomes

E² = P² + (3/2l)² P₊² + 3 (3π²T₂l₁₁³Λ₁⁻)^{2/3} P₊^{4/3}.

The printed form has 9/(2l²) in place of 9/(4l²), and a next term −(6π²T₂l₁₁³Λ₁⁻)^{2/3} P₊^{4/3}. The sign changes for this reason. With ε = 8l²/r₁² the potential gives E² − P² ∝ 1 − ε, but the momentum contains the mean of C², which is 1 − 2ε and not 1. So E² − P² = (3P₊/2l)² (1 − ε)/(1 − 2ε)², which is 1 + 3ε to first order. The relation is still of the type E − K ~ K^{1/3}, with a positive coefficient. The limit (4.35) of σ(r) contains P₊ and must be multiplied by √2.

The seventh membrane has the same structure. Its leading term is right, and the factor −3/4 of the next term must be +9/4.

## 6. The fourth membrane: a logarithm

For Λ₀⁻ = 0 the limits of the normalization and of P₊ are right, but (4.40) does not follow from them. The coefficient (3/l)² must be (3/2l)², as in (4.48), and the next term has a logarithm. In (4.41) the right side becomes

(3/2l)² P₊² {1 + ε (ln(128/(9ε)) − 1)}, ε = 2^{7/2} π T₂ l₁₁³ l² |Λ₁| / (3P₊).

The same bracket replaces the two terms in (4.42) and (4.43). In (4.40), the length |Λ₁| in ε is replaced by the square root of M₁₁ = Λ₁² − (Λ₁·P)²/E². The logarithm comes from the mean of 1 − C² = 8l²/(r² − l²) over the motion.

Hence E − (3/2l)P₊ grows as ln P₊ and is not constant. This is the fourth type of relation in [11], which the paper does not list among those it reproduces. For Λ₀⁻ ≠ 0, (4.48) to (4.51) are right.

## 7. The fifth and sixth membrane: two equations of motion fail

The paper solves the constraints and the equation of r. The angles that are kept constant have equations of motion too. We computed the equations of all coordinates on each of the eight solutions, in PQCF and directly from the metric. The rows “motion” of the table give the length of the vector of these equations, which must be 0. For six membranes it is.

The fifth and the sixth membrane are kept at θ = θ* = π/2 and are wound on ψ = ψ* and on φ₋ or φ₊. The metric contains the term

(2l/3)² C² (dψ + dψ* + cos θ dφ + cos θ* dφ*)².

At θ = π/2, cos θ is 0, but its derivative is not. A membrane that is wound on both ψ and φ therefore feels a force along θ, proportional to C² Λ₁ψ Λ₁⁻ (Λ₁ψ Λ₁⁺ for the sixth), which nothing else balances. So these two embeddings satisfy the constraints, but they are not solutions. Their formulas, among them the energy-charge relations in B.1 and B.2, are right only as integrals. The eighth membrane is wound on ψ alone and the seventh on φ₊ and φ₋ alone; both are solutions. Lean proves the force in wound_theta.

## 8. The other corrections

**The remaining differences between the printed formulas and the recalculation.**

| place | printed | corrected |
|---|---|---|
| (2.5) | r₀C² (g⁶)² | r₀²C² (g⁶)², from (2.2) and the equations of G₂ holonomy; at infinity r₀² |
| (4.9) | E = π²l₁₁²Λ₀⁰/λ⁰ | twice this, from (3.14) with both periods 2π |
| (4.45), form 2 | Δr in the prefactors | Δr₁ |
| S.4.4, limit of σ(r) for Λ₀⁻ ≠ 0 | F with b = (−1, 1, −1, 1/2) | F with b = (−1/2, −1/2, 1/2) and arguments without 3l, times 3/(2√2) |
| S.B.1, cubic | Λ₁ψ | Λ₁ψ/Λ₁⁻ |
| S.B.4, limit of P₊, P₋ | 2^{5/2} | 4 |
| S.B.4, E² | (128/3)^{1/2} | (256/3)^{1/2} |
| S.B.4, limit of σ(r) | see below | 2 arcsin(Δr/Δr₁) |
| S.B.4, limit of r(σ) | see below | 3l + Δr₁ sin(σ/2) |

**(4.9).** All momenta of the paper have the same factor: they are half of (3.14) if δ and σ both run from 0 to 2π. The momenta agree among themselves, and we compare them in the unit of the paper. With both periods equal to 2π, T₂ must be replaced by 2T₂ in every energy-charge relation.

**The limit of σ(r) for Λ₀⁻ ≠ 0.** The printed form holds if r₂ = 0. For fixed Λ₀⁺ and r₁ → ∞, however, r₂ → l. The table has a line for both cases.

**The eighth membrane.** The printed prefactor of σ(r) is the inverse of what it should be. With Δr₁ = 27^{1/4} (P₊² + P₋²)^{1/4} (π²T₂l₁₁³lΛ₁ψ)^{−1/2}, the corrected forms in the table hold.

## 9. What Lean 4 certifies

**The theorems of g2_branes.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| d_equation | The equation of G₂ holonomy for D, squared |
| circle_size | The equation for the circle fixes its size: the coefficient is r₀²C² |
| turning_points | The potential of a brane rotating in two angles factorises with r₁ and r₂ |
| fifth_cubic | The cubic of the fifth membrane, with the ratio of the windings |
| next_term_positive | The next term of (4.34) and of its analogue in B.3 is positive |
| eighth_relation | The factor 256/3 follows from the limits |
| wound_theta | The force along θ on the fifth and sixth membrane is not zero |

**What is assumed.** The limits themselves are checked numerically and not in Lean. The mean 1 − 2ε enters next_term_positive as an assumption, and the limits of E and P enter eighth_relation in the same way.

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
ls comparison/bozhilov/g2_branes.erl examples/lean/certificates/g2_branes.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0511253 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_hep-th_0511253_membranes_g2/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary hep-th/0511253: 181 comparisons; printed form agrees in 152,
         differs in 29; of 26 corrected forms 26 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript hep-th/0511253
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| background | l = 2/3, T₂ = 3/10, l₁₁ = 5/4, λ⁰ = 2/3: base/0 in g2_branes.erl |
| exact formulas | r₁ − 3l = 9/5, r − 3l = 4/5; Λ₀⁺, Λ₀⁻ = 3/5, 6/5; the windings and flat vectors in base/0 |
| limits | r₁ − 3l = 2⁴⁰ or 2³⁰: big/3; λ⁰ from the normalization |
| small charges | r₁ − 3l = 2⁻⁶⁰: small/1 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(4.34) next term, over P_+^(4/3)
       -9.167723737 17.32591217 DIFFERS
       corrected 17.32591217 agrees
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  g2_branes.lean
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

## 12. Conclusion

The exact solutions of the paper are right, apart from two misprints. Among the energy-charge relations, those of the third, the fourth with Λ₀⁻ = 0, the seventh and the eighth membrane need corrections. With them, the solutions show all four types of behaviour known from [11], including the logarithm.

## References

[1] P. Bozhilov. Exact rotating membrane solutions on a G₂ manifold and their semiclassical limits. JHEP 0603, 001 (2006). <https://arxiv.org/abs/hep-th/0511253>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. A semi-classical limit of the gauge/string correspondence. Nucl. Phys. B636, 99 (2002). <https://arxiv.org/abs/hep-th/0204051>

[6] S. Frolov, A. A. Tseytlin. Semiclassical quantization of rotating superstring in AdS₅ × S⁵. JHEP 0206, 007 (2002). <https://arxiv.org/abs/hep-th/0204226>

[7] B. S. Acharya. On Realising N=1 Super Yang-Mills in M theory (2000). <https://arxiv.org/abs/hep-th/0011089>

[8] M. Atiyah, J. Maldacena, C. Vafa. An M-theory Flop as a Large N Duality. J. Math. Phys. 42, 3209 (2001). <https://arxiv.org/abs/hep-th/0011256>

[9] M. Atiyah, E. Witten. M-Theory Dynamics On A Manifold Of G₂ Holonomy. Adv. Theor. Math. Phys. 6, 1 (2003). <https://arxiv.org/abs/hep-th/0107177>

[10] A. Brandhuber, J. Gomis, S. S. Gubser, S. Gukov. Gauge Theory at Large N and New G₂ Holonomy Metrics. Nucl.Phys. B611 (2001) 179-204. <https://arxiv.org/abs/hep-th/0106034>

[11] S. A. Hartnoll, C. Nunez. Rotating membranes on G₂ manifolds, logarithmic anomalous dimensions and N=1 duality. JHEP 0302, 049 (2003). <https://arxiv.org/abs/hep-th/0210218>

[12] P. Bozhilov. Membrane solutions in M-theory. JHEP 0508 (2005) 087. <https://arxiv.org/abs/hep-th/0507149>

[13] P. Bozhilov. M2-brane Solutions in AdS₇ × S⁴. JHEP 0310 (2003) 032. <https://arxiv.org/abs/hep-th/0309215>

[14] M. Alishahiha, M. Ghasemkhani. Orbiting Membranes in M-theory on AdS₇ × S⁴ Background. JHEP 0208 (2002) 046. <https://arxiv.org/abs/hep-th/0206237>

[15] J. Hoppe, S. Theisen. Spinning membranes on AdS(p) × S(q) (2004). <https://arxiv.org/abs/hep-th/0405170>

[16] J. Brugues, J. Rojo, J. G. Russo. Non-perturbative states in type II superstring theory from classical spinning membranes. Nucl. Phys. B710, 117 (2005). <https://arxiv.org/abs/hep-th/0408174>

[17] P. Bozhilov. Rotating strings and D2-branes in type IIA reduction of M-theory on G₂ manifold and their semiclassical limits. JHEP 0608, 029 (2006). <https://arxiv.org/abs/hep-th/0605157>

[18] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[19] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[20] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[21] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[22] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

