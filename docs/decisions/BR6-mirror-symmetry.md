# BR6: mirror symmetry for the quintic, exactly

Part BR6 of the plan for brane theory and M-theory: Calabi-Yau compactification's enumerative content, computed in
exact rational arithmetic.

## What `pq_mirror` computes

For the quintic threefold and its mirror (Candelas, de la Ossa, Green and Parkes, Nucl. Phys. B 359 (1991) 21;
Morrison, [alg-geom/9202004](https://arxiv.org/abs/alg-geom/9202004)), as power series with rational coefficients:

- **The periods** by Frobenius's method: ϖ₀ = Σ (5n)!/(n!)⁵ zⁿ and ϖ₁ = ϖ₀ log z + Σ bₙ zⁿ, bₙ = (5n)!/(n!)⁵ · 5(H₅ₙ − Hₙ),
  the derivative of the coefficients in ε at ε = 0.
- **The Picard-Fuchs operator** θ⁴ − 5z(5θ+1)(5θ+2)(5θ+3)(5θ+4) applied to both, coefficient by coefficient (for ϖ₁
  through θ(log z f) = log z θf + f).
- **The mirror map** q = z exp(Σ bₙ zⁿ / ϖ₀) and its inverse z(q) by Lagrange inversion.
- **The Yukawa coupling** Y_ttt = 5 / (ϖ₀² (1 − 5⁵ z)) (q dz/(z dq))³ as a series in q, and the instanton numbers from
  Y = 5 + Σ n_d d³ q^d / (1 − q^d).

## Checks

| check | result |
| --- | --- |
| Picard-Fuchs on ϖ₀ and ϖ₁ | zero to order 12, exactly; with a wrong logarithmic part (without the factor 5), not zero |
| the mirror map | q = z + 770 z² + 1014275 z³ + 1703916750 z⁴ + ..; inverting twice gives it back |
| the classical term | Y = 5 + ..: the triple intersection number of the quintic |
| the instanton numbers | 2875, 609250, 317206375, 242467530000, 229305888887625, 248249742118022000, 295091050570845659250: Candelas et al. (n₁ .. n₅) and OEIS A076912; n₁ = 2875 lines (Schubert), n₂ = 609250 conics (Katz), n₃ = 317206375 (Ellingsrud and Strømme) |

Every step is over the rationals, and every n_d comes out an integer: a strong check by itself. The seven numbers take
about 10 ms.

## Next

Other one-parameter models (the sextic in P⁴(1,1,1,1,2), the octic, the bicubic), Gopakumar-Vafa invariants at
higher genus (the holomorphic anomaly), two-parameter models, and toric data (Batyrev's construction, reflexive
polytopes, PALP for the check).
