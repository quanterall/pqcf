# BR4: modular forms, lattice theta series and multiple zeta values

Part BR4 of the plan for brane theory and M-theory: the special functions and numbers of string partition functions
and amplitudes. Part 1 is the exact, integer side: modular forms and the theta series of lattices.

## What `pq_modular` computes

q-series as exact coefficient lists modulo q^N:

- **Eisenstein series** E_k = 1 − (2k/B_k) Σ σ_(k−1)(n) qⁿ, with the Bernoulli numbers B_k exactly (B₁₂ = −691/2730).
- **The discriminant** Δ = q ∏(1 − qⁿ)²⁴ (Euler products) and Ramanujan's τ(n); **the j-invariant** E₄³/Δ.
- **Jacobi's theta functions** θ₂, θ₃, θ₄, and the theta series of D₁₆⁺ (the Spin(32)/Z₂ lattice) from them.
- **The theta series of any even lattice** from its Gram matrix: the number of vectors of each norm, by Fincke-Pohst
  enumeration on the exact Cholesky form. With `pq_liealg`'s Cartan matrices as Gram matrices, root lattices come
  free.

## Checks

| check | result |
| --- | --- |
| τ(1..10) | 1, −24, 252, −1472, 4830, −6048, −16744, 84480, −113643, −115920 (OEIS A000594) |
| j | q⁻¹ + 744 + 196884 q + 21493760 q² + 864299970 q³ + 20245856256 q⁴ + 333202640600 q⁵ (A000521) |
| Δ = (E₄³ − E₆²)/1728; E₄² = E₈; E₄E₆ = E₁₀ | exact to q¹¹ (one-dimensional spaces of forms) |
| the E₈ lattice (Gram = the E₈ Cartan matrix) | 1, 240, 2160, 6720, 17520, 30240: equal to E₄ |
| E₈ ⊕ E₈ and D₁₆⁺ | different lattices, the same theta series E₄² = 1 + 480 q + 61920 q² + ..: the heterotic strings' isospectral pair (Milnor; Gross, Harvey, Martinec and Rohm) |
| the D₁₆ root lattice | 480 roots; 2¹⁵ fewer vectors of norm 4 than D₁₆⁺ (its spinor class) |

All integers, so each is a candidate for a Lean certificate (`pq_lean`).

## Multiple zeta values (part 2, `pq_mzv`)

ζ(s₁, .., s_k) = Σ_(n₁ > .. > n_k ≥ 1) n₁^(−s₁) .. n_k^(−s_k) at arbitrary precision, by the Hölder convolution of
Borwein, Bradley, Broadhurst and Lisoněk ([math/9910045](https://arxiv.org/abs/math/9910045)): the iterated integral
of the MZV's word, split at t = 1/2 (t = 1 − u in the upper part swaps dt/t and dt/(1 − t) and reverses the word),
is a sum of products of multiple polylogarithms at 1/2, whose nested sums converge like 2⁻ⁿ. About 100 digits of a
weight-8 value take a few tens of milliseconds.

| check | result (about 100 digits) |
| --- | --- |
| ζ(2) = π²/6; ζ(3), ζ(5), ζ(7) against Borwein's algorithm (`pq_mp:zeta/2`) | agree |
| ζ(2,1) = ζ(3) (Euler), ζ(3,1) = π⁴/360, ζ(2,1,1) = ζ(4) (duality), ζ(2,2,2) = π⁶/7!, ζ(3,1) + ζ(2,2) = ζ(4) (sum theorem) | agree |
| PSLQ on ζ(4,2), ζ(3)², π⁶ | ζ(4,2) = ζ(3)² − 4π⁶/2835, confirmed at 200 digits |
| PSLQ on ζ(6,2), ζ(5,3), ζ(3)ζ(5), π⁸ | ζ(6,2) = 2ζ(3)ζ(5) − (2/5)ζ(5,3) − 7π⁸/27000, confirmed at 200 digits |
| PSLQ on ζ(5,3), ζ(3)ζ(5), π⁸ | no relation with coefficients below 10⁹: ζ(5,3), the first depth-two MZV not reducible to single zeta values (Broadhurst and Kreimer, [hep-th/9609128](https://arxiv.org/abs/hep-th/9609128); the MZV data mine, [0907.2557](https://arxiv.org/abs/0907.2557)) |

## Next

The Airy function at arbitrary precision (the ABJM partition function), elliptic genera, multiple polylogarithms at
general arguments, and the alpha' expansion of string amplitudes beyond four points (where ζ(5,3) first appears).
