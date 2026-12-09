# BR2: spinors and supersymmetry, exactly

Part BR2 of the plan for brane theory and M-theory: which supersymmetries a background preserves, decided exactly.

## Clifford algebras without matrices (`pq_clifford`)

An element is a sum of antisymmetrised products Γ^(a₁..a_k) of frame gamma matrices with exact coefficients
(`pq_radfun`, so functions of the coordinates). With an orthonormal frame, Γ^(a₁..a_k) for distinct indices is the
plain product, and two such blades multiply exactly:
Γ^A Γ^B = (−1)^#{(a,b) ∈ A×B : a > b} ∏_(c ∈ A∩B) η^cc Γ^(A Δ B).
This works in any dimension and signature with no 2^⌊D/2⌋-dimensional matrices: in eleven dimensions a product of
32 × 32 matrices becomes a few set operations.

- **Odd dimensions.** An irreducible representation identifies the top blade Γ^(1..D) with a multiple of the identity;
  in eleven-dimensional Lorentzian signature it squares to 1 and is identified with 1 (a choice of orientation). Then
  the trace on spinors is 2^⌊D/2⌋ times the scalar part, and the rank of a projector is its trace.
- **Checked** against explicit 4 × 4 matrices in five dimensions (Pauli tensor products, signature (−,+,+,+,+)):
  every product of two of the 32 blades, 1,024 products, equals the matrix product.

## Frames and the supercovariant derivative (`pq_spinors`)

For a diagonal metric, e^a_μ = sqrt|g_μμ| δ^a_μ; the spin connection is ω_μ^a_b = e^a_ν (∂_μ E_b^ν + Γ^ν_μλ E_b^λ)
and ∇_μ = ∂_μ + ½ Σ_(a<b) ω_(μab) Γ^ab. Checked: [∇_μ, ∇_ν] = ¼ R_(μνab) Γ^ab holds exactly on S⁴ and on the full
M5-brane metric (eleven dimensions, with radicals), with the Riemann tensor of `pq_geometry`.

The gravitino variation of eleven-dimensional supergravity, in the conventions of `pq_sugra` (Cremmer, Julia,
Scherk), D_μ = ∇_μ + (1/288)(Γ_μ^(νρστ) − 8 δ_μ^ν Γ^(ρστ)) G_(νρστ), is computed as
∇_μ + (1/288)([Γ_μ Ĝ]₅ − 8 Γ^(ρστ) G_(μρστ)) with Ĝ = G_(abcd) Γ^abcd and [.]₅ the grade-5 part.

- **`killing/5`:** a spinor ε = f(x) P η, P a product of commuting projectors (1 ± Γ^I)/2 and η constant, or parallel
  for a reference metric in the same coordinates (`parallel_in`: flat space in spherical coordinates, where a
  Cartesian-constant spinor is not constant). D_μ ε = f X_μ P η, so ε is Killing for every η exactly when X_μ P = 0
  in the algebra, and the number of supersymmetries is the rank of P.
- **`integrability/4`:** the curvature [D_μ, D_ν] of the supercovariant connection; identically zero means the
  maximal 32 (locally).

## Results

| background | result |
| --- | --- |
| AdS₄ × S⁷ (G₄ = (6/L) vol), AdS₇ × S⁴ (G₄ = (3/L) vol) | [D_μ, D_ν] = 0: 32 supersymmetries; with the AdS₄ flux changed, not zero |
| M2-brane | ε = H^(−1/6) η, Γ^(t y₁ y₂) η = −η: Killing, 16; the other sign fails in every direction, H^(−1/4) fails in r |
| M5-brane | ε = H^(−1/12) η, Γ^(t y₁..y₅) η = −η: Killing, 16; the other sign fails |

The signs of the projectors are those of this orientation (top blade = 1) and of the fluxes as written; the flux
normalisation 1/288 is fixed by the Einstein equations of `pq_sugra`, and the maximal supersymmetry of AdS × S
confirms that the two agree. (References: Stelle, [hep-th/9803116](https://arxiv.org/abs/hep-th/9803116); Freund
and Rubin (1980); Duff and Stelle (1991); Güven (1992).)

## Type IIB (part 2)

Type IIB spinors are complex Weyl, so the connection is a complex pair of Clifford elements {Re, Im} (`pq_spinors`
multiplies them as complex numbers; i commutes with everything). The gravitino variation with the five-form is
D_μ = ∇_μ + c i F̸ Γ_μ, F̸ = F_(abcde) Γ^abcde. Its coefficient depends on the normalisation of F₅, so it is fixed by a
calibration and then tested independently:

- **Calibration.** AdS₅ × S⁵ (F₅ = (4/L)(vol(AdS₅) − vol(S⁵)) in pq_sugra's normalisation R_MN = (1/96) F F) has a
  flat supercovariant connection on spinors of negative chirality exactly for |c| = 1/1920 = 1/(16·5!), the standard
  value; c = ±1/960 and ±1/480 fail, and so does positive chirality. The sign of c is a complex conjugation.
- **Test.** The D3-brane, with that c: ε = H^(−1/8) η, (1 + i s Γ^(t x₁ x₂ x₃)) η projected with one sign s, is
  Killing: 16 supersymmetries (twice the complex rank of the projector: complex Weyl spinors). The other sign fails
  everywhere; H^(−1/4) fails in r.

## Intersecting branes (part 2)

An M2-brane inside an M5-brane, sharing a string: M2 along t, x₁, x₂; M5 along t, x₁, x₃..x₆; harmonic functions
H₂ = 1 + k₂/r², H₅ = 1 + k₅/r² in the four overall transverse directions; the metric by the harmonic function rule
(Papadopoulos and Townsend, [hep-th/9603087](https://arxiv.org/abs/hep-th/9603087); Tseytlin,
[hep-th/9604035](https://arxiv.org/abs/hep-th/9604035)), G₄ = d(H₂⁻¹) ∧ dt ∧ dx₁ ∧ dx₂ + dx₂ ∧ *₄dH₅.

- It solves the eleven-dimensional equations exactly, with k₂ and k₅ independent.
- With both projectors and ε = H₂^(−1/6) H₅^(−1/12) η, it preserves 8 supersymmetries (1/4), for exactly one choice
  of the projectors' signs for each sign of the M5 flux; flipping the flux flips the M5 projector.

## Next

Fierz identities (the cubic identity behind the brane scan, in three, four, six and ten dimensions, needs spinor
indices, so explicit representations with charge conjugation), Lie superalgebras (the M-theory algebra with central
charges), frames for non-diagonal metrics (the Kaluza-Klein monopole, rotating branes), and IIA's spinors. These come
after BR3 and BR4, which do not depend on them.
