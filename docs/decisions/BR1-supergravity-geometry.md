# BR1: supergravity backgrounds, exactly

Part BR1 of the plan for brane theory and M-theory: what PQCF needs before any brane background can be written
down, and how it is checked.

## The problem

Brane solutions are not rational in their coordinates. The M2-brane is
ds² = H^(-2/3) dx² + H^(1/3) (dr² + r² dΩ₇²) with H = 1 + k/r⁶; a sphere's volume in x = cos θ has sqrt(1 - x²).
`pq_geometry` held components as rational functions (`pq_sym_ratfun`), so none of these could be entered.

## The normal form (`pq_radfun`)

An element of Q(x)(p₁^(1/q₁), ...) is a finite sum Σ_K R_K ∏ p^(f), where the p are irreducible polynomials over Q
(through `pq_sym_factor`), every exponent f in (0, 1), and the R_K rational functions in `pq_sym_ratfun`'s normal
form. Integer parts of exponents are carried into R.

- **Canonical.** For distinct irreducible p, the products ∏ p^(f) with exponents in [0, 1) are linearly independent
  over Q(x): a non-trivial one is not a rational function, since each p occurs in a rational function to an integer
  power (Kummer theory). So an element is zero exactly when every R_K is zero, and equality is a comparison of terms.
- **Closed under the curvature's operations.** Sums and products stay in the form. The derivative of R ∏ p^(f) is
  (R' + R Σ f p'/p) ∏ p^(f), with the same key. Inverses of single-key elements are exact. Dividing by a sum of
  different radicals is refused (it would need the norm over the extension), and `pq_geometry` chooses single-key
  pivots, which suffices for diagonal metrics, for blocks such as the off-diagonal test case, and for every
  background of BR1.
- **Real radicals.** An irreducible p and -p are the same factor up to a constant; the form takes the sign that is
  positive at a reference point (`pq_radfun:set_point/2`, `pq_geometry:curvature/3`'s `point`), else the one with a
  positive constant term (1 - x for a sphere), else a positive leading coefficient. A radical of a negative
  constant is refused, not made complex.

## Forms and equations

`pq_forms` stores a p-form by its sorted index sets, components in `pq_radfun`. The Hodge star uses
ε_(1..n) = +sqrt|g| in the coordinates' order; `sqrt|det g|` needs det g to be a single radical monomial (true for
the backgrounds here). `pq_sugra` writes the residual of each field equation:

| theory | equations | reference |
| --- | --- | --- |
| eleven-dimensional supergravity | R_MN − (1/12)(G_MPQR G_N^PQR − (1/12) g_MN G²) = 0; d*G + (s/2) G∧G = 0; dG = 0 | Cremmer, Julia, Scherk (1978); Stelle, [hep-th/9803116](https://arxiv.org/abs/hep-th/9803116) |
| type IIB, metric and five-form | R_MN − (1/96) F_MPQRS F_N^PQRS = 0; F = *F; dF = 0 | Schwarz (1983); Polchinski, String Theory II |

The sign s of the Chern-Simons term depends on the orientation convention (option `cs_sign`); none of the BR1
backgrounds has G∧G ≠ 0.

## The checks

- **Against SymPy 1.14** (`test/oracle/gt_radical_geometry.py`, `test/fixtures/gt_radical_geometry.json`): every
  Ricci component and the scalar of four metrics with square and cube roots, one not diagonal, evaluated at a
  rational point to 30 digits.
- **Known solutions** (`test/pq_sugra_tests.erl`), each with every residual exactly zero:
  - eleven dimensions: the M2-brane, the M5-brane, AdS₄ × S⁷ (radii L/2 and L, G₄ = (6/L) vol(AdS₄)), AdS₇ × S⁴
    (2L and L, G₄ = (3/L) vol(S⁴));
  - type IIB: AdS₅ × S⁵ (radius L, F₅ = (4/L)(vol(AdS₅) − vol(S⁵)) in this orientation) and the D3-brane.
- **Changed ones fail:** the M2-brane with the D3-brane's exponents, the M5-brane's flux 2k instead of 3k,
  AdS₄ × S⁷'s flux 1/2 instead of 3/8 (all eleven Einstein components), the opposite orientation of F₅ (Einstein
  holds, self-duality fails), the D3-brane's electric flux 3k instead of 4k.
- **Spheres:** Ricci = (n − 1)/R² g for S², S⁴, S⁵, S⁷ in the rational coordinates.

Each eleven-dimensional check takes 0.1-0.8 s.

## Ten dimensions with the dilaton

`check(dilatonic, ...)` is the system I = ∫ sqrt(-g) (R − ½(∂φ)² − Σ 1/(2 n!) e^(aφ) F_n²) in any dimension, Einstein
frame (Stelle, eqs. (2.1)-(2.4)), without Chern-Simons terms: the single-charge branes. The dilaton enters as e^φ,
which is algebraic for branes (e^φ = H^((3-p)/4)), with ∂φ = ∂(e^φ)/e^φ; □φ is computed as
(1/sqrt|g|) ∂_M(sqrt|g| g^MN ∂_N φ). In ten dimensions a = (5 − n)/2 for a Ramond-Ramond F_n and a = −1 for H₃.

- **Solutions:** the D0- to D6-branes (electric F_(p+2), harmonic H = 1 + k/r^(7−p) in 9 − p dimensions), the
  fundamental string (H₃ electric) and the NS5-brane (H₃ magnetic on S³). Every residual is exactly zero.
- **Failures:** the D3-brane with a = 1 (its dilaton equation), the D4-brane with its flux halved (Einstein).
- **Agreement:** with a = 0 and no dilaton in eleven dimensions, the system gives the same verdict as `eleven` on
  the M2-brane.

## From M-theory

`kk_reduce/4` reduces an eleven-dimensional background on a circle without a Kaluza-Klein vector:
e^φ = g_zz^(3/4), g_E = g_zz^(1/8) g; G₄ with a leg on the circle becomes H₃ (a = −1), without one F₄ (a = 1/2).
The wrapped M2-brane reduces to the fundamental string, and the M2-brane smeared along the circle (H = 1 + k/r⁵) to the
D2-brane, equal component by component to the D2-brane written directly. Both solve the ten-dimensional equations.

## Next

Frames and the spin connection (the start of BR2, Killing spinors), the Kaluza-Klein vector (the D0-brane from a
wave in eleven dimensions), T-duality (Buscher's rules), and Chern-Simons terms for intersecting branes.
