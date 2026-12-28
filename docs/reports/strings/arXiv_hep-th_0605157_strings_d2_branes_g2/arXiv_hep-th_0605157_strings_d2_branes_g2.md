# Rotating strings and D2-branes from a G₂ manifold, recalculated and checked with Lean 4: the formulas of hep-th/0605157

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the rotating strings and D2-branes in the type IIA reduction of M-theory on a G₂ manifold, published by Bozhilov [1]. The reference values are computed in PQCF from the ten-dimensional metric, the constraints and integrals over the radius. Of 128 comparisons, 101 agree with the paper, among them all leading energy-charge relations of the strings and those of the D2-branes wound on the angles. The limit of the energy of the first D2-brane has the factor 2/3 in place of 2√3. As a result, 2³/3⁵ must be 2³·3 in (5.8), (5.22) and their analogue. The angles that the paper keeps constant are not free: their own equations of motion allow only special values, mostly multiples of π/2. The central steps are also proved in Lean 4.

**Keywords:** M-theory, G2 holonomy, membranes, type IIA strings, D2-branes, Lauricella functions, PQCF, Rust, Lean 4, reproduction

## 1. Introduction

In the AdS/CFT correspondence [2] [3] [4], classical solutions with large charges describe operators of the dual field theory at strong coupling [5] [6]. Manifolds of G₂ holonomy lead from M-theory to N = 1 gauge theory in four dimensions [7] [8] [9]. One such metric is known in closed form [10]. It is a lift of D6-branes wrapped on the deformed conifold. Its reduction to ten dimensions describes a D6-brane wrapped on a three-sphere.

The paper [1] asks if strings and D2-branes in ten dimensions repeat the energy-charge relations of membranes on the G₂ manifold [11] [12]. The method is that of [13], [14] and [15]. Rotating and pulsating strings in other type IIA backgrounds are in [16] and [17].

## 2. What is compared

- **Compared**: the three background metrics; for three strings and six D2-branes, the kinetic term, the potential and its parameters, the solution, the energy, the momenta and their building blocks, and the limits with the energy-charge relations; the next term (4.31); the equations of motion of all coordinates, for several values of the constant angles.
- **Not checked**: the relations quoted from other papers in Section 6. The appendix on the functions is that of [12], and our report on that paper checks its rules.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s reduced formulas. The metric is evaluated from the one-forms g¹ to g⁵ on the tangent vectors of the embedding. This gives the induced metric, its determinant and the constraints as numbers. The solutions and the momenta are integrals over r of the first integral of the motion.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [18]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The functions.** The solutions are Lauricella functions of up to seven variables. PQCF evaluates them by the integral of Euler with t = sin²p, which has no singular end for the parameters of the paper:

F = 2Γ(c)/(Γ(a)Γ(c−a)) ∫ sin^{2a−1}p · cos^{2c−2a−1}p · ∏(1 − z_i sin²p)^{−b_i} dp, 0 &lt; p &lt; π/2.

It agrees with the defining series to 45 digits. The function is lauricella/4 in bz.erl.

**The limits.** The semiclassical limit is r₁ → ∞. It is taken at r₁ − 3l = 2⁴⁰, or 2³⁰ where a small next term is compared, with the exact integrals. What is dropped is of relative order l/r₁, about 1e-12, or smaller.

**Lean 4** [19] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [20] and were checked with lean-check [21].

## 4. Results

101 of the 128 comparisons agree with the paper as printed. The corrected forms of 14 others agree. The last 13 are equations of motion that do not hold for general values of the constant angles.

**S.: section without equation numbers. The bar, tilde, check and hat of the paper are written out. Q = (2P(θ₁)² + 3P(ψ₁)²)^{1/2}.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| 4.1 | ds² on a tangent vector, background 1 | 0.38623784 | 0.38623784 | agrees |
| 4.2 | ds² on a tangent vector, background 2 | 0.34918355 | 0.34918355 | agrees |
| 4.3 | ds² on a tangent vector, background 3 | 0.078440829 | 0.078440829 | agrees |
| S.4 | string 1: potential U, from G₀₀ | 0.83358738 | 0.83358738 | agrees |
| 4.5 | Λ₊² | 2.9013728 | 2.9013728 | agrees |
| 4.5 | Λ₋² | 0.69862725 | 0.69862725 | agrees |
| 4.6 | r₁ | 3.8 | 3.8 | agrees |
| 4.6 | r₂ | −2.9841683 | −2.9841683 | agrees |
| 4.7 | ξ¹(r) | 1.2215889 | 1.2215889 | agrees |
| 4.8 | E/Λ₀⁰ | 3.2931473 | 3.2931473 | agrees |
| 4.10 | I(A) | 3.644784 | 3.644784 | agrees |
| 4.11 | I(B) | 1.320879 | 1.320879 | agrees |
| 4.9 | P(θ₁) | 0.8464931 | 0.8464931 | agrees |
| 4.9 | P(θ₂) | 4.8923432 | 4.8923432 | agrees |
| 4.14 | string 2: potential U, from G₀₀ | 0.82555626 | 0.82555626 | agrees |
| 4.15 | Λ₊² with a bar | 2.4755514 | 2.4755514 | agrees |
| 4.15 | Λ₋² with a bar | 0.74629554 | 0.74629554 | agrees |
| 4.15 | Λ(D)² | 0.18907652 | 0.18907652 | agrees |
| 4.16 | ξ¹(r) | 1.2260035 | 1.2260035 | agrees |
| 4.17 | E/Λ₀⁰ | 3.3113881 | 3.3113881 | agrees |
| 4.19 | J(A) | 3.6662257 | 3.6662257 | agrees |
| 4.20 | J(B) | 1.3289931 | 1.3289931 | agrees |
| 4.21 | J(D) | 2.0109062 | 3.8207218 | differs |
| 4.18 | P(θ) | 1.3131007 | 1.3131007 | agrees |
| 4.18 | P(φ) | 4.9671891 | 4.9671891 | agrees |
| 4.24 | string 3: potential U, from G₀₀ | 1.0937558 | 1.0937558 | agrees |
| 4.25 | Λ₊² with a tilde | 2.1725615 | 2.1725615 | agrees |
| 4.25 | Λ₋² with a tilde | 0.69979726 | 0.69979726 | agrees |
| 4.25 | Λ(D)² with a tilde | 0.7273588 | 0.7273588 | agrees |
| 4.26 | P(φ₁) | 4.5879386 | 4.5879386 | agrees |
| 4.27 | P(φ₂) | 6.2148589 | 6.2148589 | agrees |
| S.4 | string 1, limit: E/Λ₀⁰ | 4.779781 | 4.779781 | agrees |
| S.4 | string 1, limit: I(A) = I(B) | 2.4076669e23 | 2.4076669e23 | agrees |
| 4.12 | string 1: E²(P, P(θ₁), P(θ₂)) | 1.8781253e25 | 1.8781253e25 | agrees |
| 4.22 | string 2: E²(P, P(θ), P(φ)) | 1.9162075e25 | 1.9162075e25 | agrees |
| 4.28 | string 3: E²(P, P(φ₁), P(φ₂)) | 1.8119732e25 | 1.8119732e25 | agrees |
| 4.29 | string 3, θ₁ = θ₂ = 0: E²(P, P(φ)) | 1.7032019e25 | 1.7032019e25 | agrees |
| 4.30 | string 2, θ₂ = 0: E²(P, P(θ₁), P(ψ₁)) | 2.2597764e25 | 2.2597764e25 | agrees |
| 4.31 | next term of (4.30), over √Q | −2.6074485e−12 | −20.076517 | differs |
| 5.2 | M | 1.3213576 | 1.3213576 | agrees |
| S.5 | D2-brane 1: K(rr), from det G(ij) | −0.2822113 | −0.2822113 | agrees |
| S.5 | D2-brane 1: V, from G₀₀ | 2.5036159 | 2.5036159 | agrees |
| 5.3 | ξ²(r) | 0.29100545 | 0.29100545 | agrees |
| 5.4 | E/Λ₀⁰ | 6.4324496 | 6.4324496 | agrees |
| 5.4 | E, with (cmom), both periods 2π | 11.829329 | 23.658658 | differs |
| 5.6 | I(A1) | 6.3679867 | 6.3679867 | agrees |
| 5.7 | I(B1) | 2.115505 | 2.115505 | agrees |
| 5.5 | P(θ₁) | 1.1871222 | 1.1871222 | agrees |
| 5.5 | P(θ₂) | 8.2287037 | 8.2287037 | agrees |
| S.5 | D2-brane 2: K(rr), from det G(ij) | −0.42656477 | −0.42656477 | agrees |
| S.5 | D2-brane 2: V, from G₀₀ | 0.96613396 | 0.96613396 | agrees |
| S.5 | D2-brane 2: Λ₁₊² | 2.258998 | 2.258998 | agrees |
| S.5 | D2-brane 2: Λ₁₋² | 0.301002 | 0.301002 | agrees |
| S.5 | D2-brane 2: Λ₊² (check) | 1.2706864 | 1.2706864 | agrees |
| S.5 | D2-brane 2: Λ₋² (check) | 0.16931363 | 0.16931363 | agrees |
| S.5 | D2-brane 2: K(rr) at the zero v₊ | 0.7710871 | 0 | differs |
| 5.10 | ξ²(r) | 0.25322632 | 0.48702349 | differs |
| 5.11 | E/Λ₀⁰ | 8.6063086 | 13.461797 | differs |
| S.5 | D2-brane 2: I(A2) | 9.7124661 | 14.381533 | differs |
| S.5 | D2-brane 2: I(B2) | 3.5780805 | 5.0895568 | differs |
| S.5 | D2-brane 2: P(θ) | 7.4185166 | 7.4185166 | agrees |
| S.5 | D2-brane 3: K(rr), from det G(ij) | −0.282432 | −0.282432 | agrees |
| S.5 | D2-brane 3: V, from G₀₀ | 2.4794951 | 2.4794951 | agrees |
| S.5 | D2-brane 3: J(D1) | 6.6484183 | 6.6484183 | agrees |
| S.5 | D2-brane 3: P(θ) | 2.03952 | 2.03952 | agrees |
| S.5 | D2-brane 3: P(φ) | 8.4042694 | 8.4042694 | agrees |
| S.5 | D2-brane 5: K(rr), from det G(ij) | −0.28529018 | −0.28529018 | agrees |
| S.5 | D2-brane 5: V, from G₀₀ | 3.2850119 | 3.2850119 | agrees |
| 5.20 | P(φ₁) | 8.080124 | 8.080124 | agrees |
| 5.21 | P(φ₂) | 10.765106 | 10.765106 | agrees |
| S.5 | D2-brane 4: K(rr), from det G(ij) | −0.14823178 | −0.14823178 | agrees |
| S.5 | D2-brane 4: V, from G₀₀ | 2.1853656 | 2.1853656 | agrees |
| S.5 | D2-brane 4: r₁ | 3.6371311 | 3.8 | differs |
| 5.16 | ξ²(r) | 0.18171913 | 0.18171913 | agrees |
| 5.17 | E/Λ₀⁰ | 5.3490441 | 5.3490441 | agrees |
| S.5 | D2-brane 4: J(A2) | 6.9803214 | 6.9803214 | agrees |
| S.5 | D2-brane 4: J(B2) | 2.5039698 | 2.5039698 | agrees |
| S.5 | D2-brane 4: J(D2) | 7.273802 | 7.273802 | agrees |
| S.5 | D2-brane 4: P(φ) | 9.1940471 | 9.1940471 | agrees |
| S.5 | D2-brane 6: K(rr), from det G(ij) | −0.085610021 | −0.085610021 | agrees |
| S.5 | D2-brane 6: V, from G₀₀ | 5.6737723 | 5.6737723 | agrees |
| S.5 | D2-brane 6: Λ₁₊² | 1.1624798 | 1.1624798 | agrees |
| S.5 | D2-brane 6: Λ₁₋² | 0.15489556 | 0.15489556 | agrees |
| S.5 | D2-brane 6: Λ₊² (hat) | 2.6155796 | 2.6155796 | agrees |
| S.5 | D2-brane 6: Λ₋² (hat) | 0.348515 | 0.348515 | agrees |
| S.5 | D2-brane 6: Λ(D)² (hat) | 2.7959054 | 2.7959054 | agrees |
| S.5 | D2-brane 6: K(rr) at u₊ | 0 | 0 | agrees |
| S.5 | D2-brane 6: ξ²(r) | 0.074393101 | 0.074393101 | agrees |
| 5.24 | E/Λ₀⁰ | 2.5638916 | 2.5638916 | agrees |
| S.5 | D2-brane 6: K(A2) | 2.902024 | 2.902024 | agrees |
| S.5 | D2-brane 6: K(B2) | 1.0713982 | 1.0713982 | agrees |
| S.5 | D2-brane 6: K(D2) | 3.0287839 | 3.0287839 | agrees |
| S.5 | D2-brane 6: P(φ) | 6.8466944 | 6.8466944 | agrees |
| S.5 | D2-brane 1, limit: E/Λ₀⁰ | 1.122129 | 5.8307532 | differs |
| S.5 | D2-brane 1, limit: I(A1) = I(B1) | 2.9370617e23 | 2.9370617e23 | agrees |
| 5.8 | ratio of the terms | 729 | 1 | differs |
| S.5 | E²(P, P(θ₁), P(θ₂)), Λ₁·P = 0 | 8.7088152e24 | 2.2600177e25 | differs |
| 5.12 | D2-brane 2: E²(P, P(θ)) | 4.6158218e48 | 4.6158218e48 | agrees |
| S.5 | D2-brane 3: ratio of the sides | 729 | 1 | differs |
| 5.18 | D2-brane 4: E²(P, P(φ)) | 1.4710462e48 | 1.4710462e48 | agrees |
| 5.22 | D2-brane 5: ratio of the sides | 729 | 1 | differs |
| S.5 | D2-brane 6, limit: r₁ | 1.0995116e12 | 1.0995116e12 | agrees |
| 5.25 | D2-brane 6: E²(P, P(φ)) | 9.5852727e47 | 9.5852727e47 | agrees |
| S.4 | motion: string (θ₁, θ₂): ψ₁ = 7/10 | 0 | 0.11974832 | differs |
| S.4 | motion: string (θ₁, θ₂): ψ₁ = 0 | 0 | 0 | agrees |
| S.4 | motion: string (θ₁, φ₂): ψ₁ = 7/10, θ₂ = 6/5 | 0 | 0.1550253 | differs |
| S.4 | motion: string (θ₁, φ₂): ψ₁ = 0, θ₂ = π/2 | 0 | 0.18588176 | differs |
| S.4 | motion: string (θ₁, φ₂): ψ₁ = θ₂ = π/2 | 0 | 0 | agrees |
| S.4 | motion: string (φ₁, φ₂): ψ₁ = 0, θ = 4/5, 6/5 | 0 | 0.11018788 | differs |
| S.4 | motion: string (φ₁, φ₂): ψ₁ = 0, θ = π/2 | 0 | 0 | agrees |
| S.4 | motion: string (φ₁, φ₂): ψ₁ = 7/10, θ → 0 | 0 | 0 | agrees |
| S.4 | motion: string (θ₁, ψ₁ + φ₂): θ₂ → 0 | 0 | 0.52115778 | differs |
| S.5 | motion: D2-brane (θ₁, θ₂): ψ₁ = 7/10 | 0 | 0.40929192 | differs |
| S.5 | motion: D2-brane (θ₁, θ₂): ψ₁ = 0 | 0 | 0 | agrees |
| S.5 | motion: D2-brane (θ₁, φ₂): ψ₁ = 7/10, θ₂ = 6/5 | 0 | 0.52986633 | differs |
| S.5 | motion: D2-brane (θ₁, φ₂): ψ₁ = 0, θ₂ = π/2 | 0 | 0.63533171 | differs |
| S.5 | motion: D2-brane (θ₁, φ₂): ψ₁ = θ₂ = π/2 | 0 | 0 | agrees |
| S.5 | motion: D2-brane (φ₁, φ₂): ψ₁ = 0, θ = 4/5, 6/5 | 0 | 0.37661496 | differs |
| S.5 | motion: D2-brane (φ₁, φ₂): ψ₁ = 0, θ = π/2 | 0 | 0 | agrees |
| S.5 | motion: D2-brane (φ₁, φ₂): ψ₁ = 7/10, θ → 0 | 0 | 0 | agrees |
| S.5 | motion: D2-brane 2: ψ₁ = 7/10 | 0 | 29.579341 | differs |
| S.5 | motion: D2-brane 2: ψ₁ = 0 | 0 | 0 | agrees |
| S.5 | motion: D2-brane 4: ψ₁ = 0, θ₂ = 6/5 | 0 | 0.15738332 | differs |
| S.5 | motion: D2-brane 4: ψ₁ = 0, θ₂ = π/2 | 0 | 0 | agrees |
| S.5 | motion: D2-brane 4: ψ₁ = 0, θ₂ → 0 | 0 | 0 | agrees |
| S.5 | motion: D2-brane 6: ψ₁ = 0, θ = 6/5 | 0 | 84.17181 | differs |
| S.5 | motion: D2-brane 6: ψ₁ = 7/10, θ = π/2 | 0 | 82.450134 | differs |
| S.5 | motion: D2-brane 6: ψ₁ = 0, θ = π/2 | 0 | 0 | agrees |

## 5. The first, third and fifth D2-branes

The limit of the energy given after (5.7) is

E/Λ₀⁰ = 2√3 π²T(D2) (M/(Λ₊² + Λ₋²))^{1/2}, not (2/3) π²T(D2) (…)^{1/2}.

The limit of the integrals I(A1) and I(B1) is right. The relation (5.8) then has the factor 2³·3 = 24 in place of 2³/3⁵, and so have the relation of the third D2-brane and (5.22), in Section 5 and again in Section 6. For Λ₁·P = 0 this gives

E² = P² + 2√6 π²T(D2) |Λ₁| (P(θ₁)² + P(θ₂)²)^{1/2}.

This is the relation of the membrane that the paper quotes next to (4.12), with T(D2) for T(M2)l₁₁³. So the statement of the paper, that this D2-brane repeats the behaviour of the membrane, holds with the same numerical factor.

## 6. The other corrections

**The remaining differences between the printed formulas and the recalculation.**

| place | printed | corrected |
|---|---|---|
| (4.21) | (1 + Δr₁/3l) | (1 + Δr₁/3l)² |
| (4.31), next term | a constant, −(1/2)(πT)²(3r₀)³ P(θ₁)²/Q² | −36 T r₀ (3r₀)^{1/2} (πT(3r₀)^{1/2}/6)^{1/2} Q^{1/2} |
| (5.4) | π/λ⁰ from (3.37) | twice this, from (3.28) with both periods 2π |
| S.5, polynomial of v₊, v₋ | linear term −2l | +2l, so that v₊ → −v₋ and v₋ → −v₊ |
| S.5, r₁ of the fourth D2-brane | 2v₀² | 2v₀² + Λ²l² |

**(4.31).** The energy is an integral that starts at 3l and not at 0. This gives a relative correction −12l/(πr₁), of order Q^{−1/2}. The next term is therefore proportional to Q^{1/2} and dominates every constant.

**(5.4).** The momenta (3.28) of a D2-brane contain an integral over both coordinates ξ¹ and ξ². The way from 3l to r₁ and back needs a factor 2, which the string formula (3.17) has and (3.37) has not. The momenta agree among themselves, and we compare them in the unit of the paper. With both periods 2π, T(D2) must be replaced by 2T(D2) in the energy-charge relations. The same holds for the membranes in [12], so the comparison between them is not affected.

**The polynomial.** The sign matters for (5.10), (5.11) and the integrals I(A2) and I(B2), all of which contain v₊ and v₋. The relation (5.12) is not affected, because v₊ and v₋ stay finite in the limit. For the sixth D2-brane, u₊ and u₋ are right.

**The quoted membrane relations.** Section 6 repeats two relations of [12], (4.34) and (4.40) there, that need corrections. Our report on that paper gives them.

## 7. The constant angles

The paper keeps some angles at constant values, ψ₁⁰, θ₁⁰, θ₂⁰, and treats these as free. But every coordinate has an equation of motion, also a constant one. We computed the equations of all coordinates on each solution, in PQCF and without assumptions about the angles. The rows “motion” of the table give the length of the vector of these equations, which must be 0. Most values of the angles are not allowed:

**The angles for which the equations of motion hold.**

| rotation | allowed | brane |
|---|---|---|
| θ₁ and θ₂ | ψ₁⁰ = 0 or π | string 1, D2-branes 1 and 2 |
| θ₁ and φ₂ | θ₂⁰ = π/2 and ψ₁⁰ = ±π/2 | string 2, D2-brane 3 |
| φ₂, wound on θ₁ | θ₂⁰ = π/2, or 0 or π | D2-brane 4 (ψ₁⁰ = 0 in the paper) |
| φ₁ and φ₂ | θ₁⁰ = θ₂⁰ = π/2 with ψ₁⁰ = 0 or π, or both angles at 0 or π | string 3, D2-brane 5 |
| φ₁ and φ₂, wound | θ⁰ = π/2 and ψ₁⁰ = 0 or π | D2-brane 6 |

**Why.** Three terms are responsible. The metric contains A² − B² = lr/3 times cos ψ₁ and sin ψ₁. The sizes of the circles, A² + B² = (r² − 3l²)/6 and D² = r²/9, depend on r in different ways, so that a force on θ₂ cannot cancel for all r. And if θ₁ moves, the momentum of the fixed angle φ₁ changes with θ₁, unless cos θ₂⁰ = 0 and cos ψ₁⁰ = 0.

**What follows.** The energy-charge relations (4.22), (4.28) and their analogues for the D2-branes depend on θ₁⁰ and θ₂⁰. They are right as integrals, but they belong to solutions only for the angles in the table. At θ₁⁰ = θ₂⁰ = π/2 they have the form of the relation for θ₁ and θ₂. The relation (4.30) with its next term (4.31), for θ₂⁰ = 0 with a moving θ₁, does not belong to a solution. The relation (4.29), for both angles at 0, does.

## 8. What Lean 4 certifies

**The theorems of g2_branes.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| turning_points | The potential of a brane rotating in two angles factorises with r₁ and r₂ |
| second_quadratic | The quadratic of the second D2-brane, with the corrected sign |
| fourth_turning_point | The corrected r₁ of the fourth D2-brane |
| first_d2_relation | The factor 2³·3 in (5.8) follows from the limits |
| two_momenta | The quadratic form of the two momenta in (4.28) and (5.22) |
| theta_phi_angle | Rotation in θ₁ and φ₂: cos θ₂ = 0 or sin θ₂ = 0 |
| fixed_phi | The momentum of φ₁ is constant only for cos θ₂ = 0 and cos ψ₁ sin θ₂ = 0 |
| phi_phi_angles | Rotation in φ₁ and φ₂: both angles are π/2, or both are at a pole |

**What is assumed.** The limits themselves are checked numerically and not in Lean. The limits of E and of the momenta enter first_d2_relation as assumptions.

## 9. Limitations

- Agreement with the integrals shows that a formula follows from the metric and the ansatz. It does not test the dual gauge theory.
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
ls comparison/bozhilov/g2_branes.erl examples/lean/certificates/g2_branes.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0605157 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_hep-th_0605157_strings_d2_branes_g2/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: under a minute here, of which about a second is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary hep-th/0605157: 128 comparisons; printed form agrees in 101,
         differs in 14; of 14 corrected forms 14 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript hep-th/0605157
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| background | l = 2/3, r₀ = 4/9, T = 5/4, T(D2) = 3/10, λ⁰ = 2/3: base2/0 in g2_branes.erl |
| exact formulas | r₁ − 3l = 9/5, r − 3l = 4/5; ψ₁, θ₁, θ₂ = 7/10, 4/5, 6/5; the velocities 3/5 and 6/5, the winding 4/5 |
| limits | r₁ − 3l = 2⁴⁰: far/3 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(5.8) ratio of the terms 729.0000000 1.000000000 DIFFERS
       corrected 1.000000000 agrees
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

## 11. Conclusion

The solutions are right, except for two misprints and one sign. Strings repeat the type E ~ K^{1/2} of the membranes, and D2-branes repeat E ~ K^{1/2} and E ~ K^{2/3}, as the paper says. With the corrected factor, the first type also has the coefficient of the membrane.

## References

[1] P. Bozhilov. Rotating strings and D2-branes in type IIA reduction of M-theory on G₂ manifold and their semiclassical limits. JHEP 0608, 029 (2006). <https://arxiv.org/abs/hep-th/0605157>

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

[12] P. Bozhilov. Exact rotating membrane solutions on a G₂ manifold and their semiclassical limits. JHEP 0603, 001 (2006). <https://arxiv.org/abs/hep-th/0511253>

[13] P. Bozhilov. Probe Branes Dynamics: Exact Solutions in General Backgrounds. Nucl.Phys. B656 (2003) 199-225. <https://arxiv.org/abs/hep-th/0211181>

[14] D. Aleksandrova, P. Bozhilov. On the Classical String Solutions and String/Field Theory Duality II. Int.J.Mod.Phys. A19 (2004) 4475-4502. <https://arxiv.org/abs/hep-th/0308087>

[15] P. Bozhilov. Membrane solutions in M-theory. JHEP 0508 (2005) 087. <https://arxiv.org/abs/hep-th/0507149>

[16] Z. W. Chong, H. Lu, C. N. Pope. Rotating Strings in Massive Type IIA Supergravity (2004). <https://arxiv.org/abs/hep-th/0402202>

[17] N. Bobev, H. Dimov, R. C. Rashkov. Pulsating strings in warped AdS₆ × S⁴ geometry (2004). <https://arxiv.org/abs/hep-th/0410262>

[18] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[19] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[20] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[21] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[22] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

