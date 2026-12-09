# BR5: brane actions and probes

Part BR5 of the plan for brane theory and M-theory: branes as probes of a background, their actions derived from the
background rather than written by hand.

## What `pq_branes` computes

- **The pullback** h_ab = g_mn(X) ∂_a X^m ∂_b X^n of a background metric to a worldvolume, for an embedding given as
  expressions in the worldvolume coordinates and profile fields. A field's derivatives are jet variables (z and z'),
  and ∂_a includes the chain rule through them, along each worldvolume direction the fields depend on.
- **The Nambu-Goto / DBI density** sqrt|det h|, exactly (`pq_radfun`). For a Lorentzian worldvolume |det h| = −det h;
  the sign of a radicand is fixed at a physical point given by name (`pq_radfun:set_point/1`).
- **Equations for profiles:** the Euler-Lagrange expression ∂L/∂f − D_x ∂L/∂f' with D_x = ∂_x + f' ∂_f + f'' ∂_f', the
  first integral f' ∂L/∂f' − L, and the second-order expansion about a background solution (the fluctuations).

## Checks

| setup | result |
| --- | --- |
| The Maldacena-Rey Wilson loop: a string in AdS₅ ending at distance L | the Lagrangian sqrt(1 + z'²)/z² and the first integral −1/(z² sqrt(1 + z'²)) exactly; with the quadrature (`pq_quad`, the substitution z² = sin θ, and 1 − cos θ = 2 sin²(θ/2) against cancellation), E L/√λ = −4π²/Γ(1/4)⁴ = −0.22847329052223181268748331127384166830588386500742.. to 60 digits ([hep-th/9803002](https://arxiv.org/abs/hep-th/9803002), [hep-th/9803001](https://arxiv.org/abs/hep-th/9803001)) |
| The D7-brane probe in AdS₅ × S⁵, embedding w(ρ) | the flat embedding w = m solves its equation exactly for every m; a bent one does not ([hep-th/0205236](https://arxiv.org/abs/hep-th/0205236)) |
| Its fluctuations | the quadratic Lagrangian, derived: ρ³ δ'² − L⁴ ρ³/(ρ² + m²)² δ̇² (times the S³ density), no mass term; with `pq_ode:eigenvalues_sl/3`, M² = 8, 24, 48, 80 (m = L = 1) to 30 digits: 4(n + 1)(n + 2), the meson spectrum of [hep-th/0304032](https://arxiv.org/abs/hep-th/0304032) |

## Next

The Wess-Zumino term and worldvolume gauge fields (DBI with F), the D8-brane of Sakai-Sugimoto derived from the brane
(PQCF's holographic results so far start from its five-dimensional action), Ryu-Takayanagi surfaces and holographic
Wilson loops at finite temperature, and partial differential equations for embeddings of more than one variable.
