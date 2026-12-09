# BR7: the worldsheet and matrix models (the research part, first items)

Part BR7 of the plan for brane theory and M-theory was marked research. These are its first items with an exact,
checkable core.

## Central charges and critical dimensions (`pq_worldsheet`)

For free systems the Virasoro generators are normal-ordered bilinears in the modes; the c-number in [L_m, L_−m]
comes only from double contractions, so it is a finite exact sum. With normal ordering against the SL(2)-invariant
vacuum it is (c/12)(m³ − m); c is read off at m = 2 and m = 3, which must agree (and m = 4 is checked too):

| system | c (computed) | formula (Polchinski I, 2.7 and 10.4) |
| --- | --- | --- |
| a free boson | 1 | 1 |
| bc ghosts, weight 2 | −26 | −3(2λ − 1)² + 1 |
| bc, weight 1 | −2 | |
| bc, weight 1/2 (a complex fermion, two Majorana) | 1 | |
| βγ ghosts, weight 3/2 | 11 | 3(2λ − 1)² − 1 |
| βγ, weight 1/2 | −1 | |

From these, D c_matter + c_ghosts = 0 gives the critical dimensions: **26** for the bosonic string (D bosons, bc of
weight 2) and **10** for the superstring (D bosons and D Majorana fermions, bc and βγ of weights 2 and 3/2).

## The Gaussian matrix model

⟨tr M²ᵏ⟩ for an N × N Hermitian matrix is a polynomial in N whose coefficient of N^(k+1−2g) counts the ways to glue a
2k-gon into a surface of genus g (’t Hooft's genus expansion). Computed twice:

- by the Harer-Zagier recursion (k + 1) C_k = (4k − 2) N C_(k−1) + (k − 1)(2k − 1)(2k − 3) C_(k−2) (Harer and Zagier,
  Invent. Math. 85 (1986) 457);
- by enumerating the (2k − 1)!! Wick pairings and counting each one's faces (the cycles of γ∘σ).

They agree for k = 1 .. 6 (up to 10,395 pairings), genus by genus; the planar terms are the Catalan numbers 1, 2, 5,
14, 42, 132, 429, 1430.

## Not done in BR7

Localisation (the ABJM partition function and its Airy function), G₂ holonomy (Bryant-Salamon metrics need frames
for non-diagonal metrics, BR2's open item), interacting worldsheet CFTs (minimal models, characters, modular
invariance), and Monte Carlo for BFSS / BMN. They stay on the plan.
