# BR3: Lie algebras by Cartan matrix, and anomaly polynomials

Part BR3 of the plan for brane theory and M-theory.

## Lie algebras (`pq_liealg`)

Every simple type, A_n, B_n, C_n, D_n, E₆, E₇, E₈, F₄, G₂, from its Cartan matrix (Bourbaki's numbering), exactly:

- **Roots** by height: β + α_i is a root exactly when the α_i-string through β continues (p = q − ⟨β, α_i^∨⟩ > 0).
- **Root lengths** from the symmetry of (α_i, α_j) = A_ij d_j, the longest roots of length² 2.
- **Weyl's dimension formula**, ∏ over positive roots of (Λ + ρ, α^∨)/(ρ, α^∨), in exact rationals.
- **Weights of minuscule representations** as the Weyl orbit of the highest weight (the vector of so(2n), the 27 of
  E₆, the 56 of E₇), checked against the dimension formula; the adjoint's weights are the roots and rank zeros.
- **Power sums** Σ_μ (μ·x)^k over a representation's weights: tr_R F^k on the Cartan subalgebra, polynomials in the
  rank variables, so trace identities are polynomial identities.

Checked against the published tables (McKay and Patera; Slansky, Phys. Rep. 79 (1981) 1): the dimensions of all ten
algebras tested, the fundamental representations of E₆ (27, 78, 351, 2925, 351, 27), E₇ (133, 912, 8645, 365750,
27664, 1539, 56), E₈ (3875, 147250, 6696000, 6899079264, 146325270, 2450240, 30380, 248), F₄ (52, 1274, 273, 26),
G₂ (7, 14), so(10) (10, 45, 120, 16, 16), sp(6) and so(7). The trace identities of anomaly cancellation hold
exactly as polynomials:

- E₈: Tr F⁴ = (Tr F²)²/100 and Tr F⁶ = (Tr F²)³/7200 (240 roots, 8 variables);
- SO(32): Tr F² = 30 tr F², Tr F⁴ = 24 tr F⁴ + 3 (tr F²)², Tr F⁶ = 15 tr F² tr F⁴ (the tr F⁶ term, with the factor
  n − 32 for SO(n), is absent; 16 variables).

## The ten-dimensional anomaly polynomial (`pq_anomaly`)

N = 1 supergravity with super-Yang-Mills of gauge group G (dimension n), from characteristic classes (Alvarez-Gaumé
and Witten; Green and Schwarz):
I₁₂ = [Â(R) (Σᵢ 2 cosh yᵢ − 2 + Σ_μ e^(μ·x))]₁₂: the gravitino (the tangent bundle's Chern character minus its
ghost), the dilatino of opposite chirality, and the gaugino in the adjoint. Written in the power sums r_k = Σ yᵢ^(2k)
of the curvature's Chern roots and T_k = Tr_adj F^(2k), with log((z/2)/sinh(z/2)) from the Bernoulli numbers, I₁₂ is a
polynomial in n, r₁, r₂, r₃, T₁, T₂, T₃, and `pq_sym_factor` factors it over the rationals:

| input | result |
| --- | --- |
| any G | the pure gravitational term (tr R⁶) has coefficient 31/11340 − n/181440: zero exactly for n = 496 |
| a generic G with n = 496 (T₃ free) | irreducible: no Green-Schwarz cancellation |
| SO(32), the relations above (T in tr F², tr F⁴) | (2r₁ − tr F²) × an octic: Y₄ = tr R² − (1/30) Tr F² |
| E₈ × E₈ (T_k = a_k + b_k with the E₈ relations) | (60r₁ − Tr F²) × an octic: the same Y₄ |
| E₈ × E₈ with Tr F⁶ = (Tr F²)³/3600 instead | irreducible |

So PQCF reproduces, from the root systems and the characteristic classes alone, why the gauge group of the type I
and heterotic strings must be SO(32) or E₈ × E₈ (of the non-abelian ones).

## Next

The M5-brane's anomaly (the free tensor multiplet's I₈ from Â, the spinor bundle of the normal SO(5) and the
self-dual form's L-genus; the N³ term by inflow), six-dimensional anomaly cancellation (gauge, gravitational, mixed),
branching rules and tensor products by Freudenthal's multiplicities, and a comparison with LiE in a pinned image.
