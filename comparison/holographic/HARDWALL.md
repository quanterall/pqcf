# The hard-wall model: vector, axial and pion observables

Produced by `hardwall.erl` (decision record SY2, phase 3), PQCF 0314ba2. The model is Erlich, Katz, Son and Stephanov, [hep-ph/0501128](https://arxiv.org/abs/hep-ph/0501128),
with its two parameter sets (Table II) and g5^2 = 12 pi^2/N_c = 4 pi^2. Every value is computed by PQCF in
arbitrary precision, in units of 1/z_m, then converted to MeV.

## Method

- **rho:** m_rho = j_(0,1)/z_m. F_rho^2 = psi''(0)^2/g5^2 for the mode normalised by int dz psi^2/z = 1.
  The norm `int phi^2` comes from `pq_ode:frobenius_solution/4` and equals the closed form 2 J_1(j)^2/j^2.
- **a_1:** the axial equation (eq. 16) in Schrödinger form, -phi'' + [3/(4u^2) + g5^2 (m_q z_m +
  sigma z_m^3 u^2)^2] phi = (m z_m)^2 phi, with psi'(z_m) = 0. Its first eigenvalue comes from
  `pq_ode:eigenvalues/3`, and F_a1 is found like F_rho.
- **f_pi:** eq. 20 in the chiral limit m_q = 0. A(0, z) combines the Frobenius solutions of both exponents,
  with A(0) = 1 and A'(z_m) = 0. Then f_pi^2 = -(1/g5^2) A'(z)/z at z -> 0.
- **m_pi:** the Gell-Mann-Oakes-Renner relation m_pi^2 f_pi^2 = 2 m_q sigma, as in the paper.

## Results

| model | observable (MeV) | PQCF | paper |
| --- | --- | --- | --- |
| A | m_rho | `7.7675866e2` | 775.8* |
| A | m_a1 | `1.3582432e3` | 1363 |
| A | f_pi (chiral limit) | `9.0903337e1` | 92.4* |
| A | m_pi (GOR) | `1.3921132e2` | 139.6* |
| A | F_rho^(1/2) | `3.2981203e2` | 329 |
| A | F_a1^(1/2) | `4.8583344e2` | 486 |
| B | m_rho | `8.3206964e2` | 832 |
| B | m_a1 | `1.2195034e3` | 1220 |
| B | f_pi (chiral limit) | `8.2254552e1` | 84.0 |
| B | m_pi (GOR) | `1.4094350e2` | 141 |
| B | F_rho^(1/2) | `3.5329710e2` | 353 |
| B | F_a1^(1/2) | `4.4095291e2` | 440 |

## Comparison with the paper

- **Agreement:** m_rho, F_rho, F_a1 and m_pi agree with Table II to the paper's rounding, and so does model B's m_a1.
- **f_pi** is given here without the quark mass. With it, eq. 20 grows with the logarithm of the cutoff, and the
  paper's 92.4 and 84.0 MeV belong to a cutoff of 10^-10 per MeV; the pion's own equations give 91.98 and 83.49 MeV
  ([results/mesons_hard.md](results/mesons_hard.md)). An independent floating-point solution
  ([scipy_hardwall.py](scipy_hardwall.py), SciPy DOP853, in the oracle image) gives the values above to 1e-9.
- **Model A's m_a1** is 0.35% below the paper's 1363 MeV. The same independent SciPy solution gives 1358.2432
  (A) and 1219.5034 MeV (B), equal to PQCF's to 2e-8. A new fit of the parameters gives 1358.0 MeV
  ([results/mesons_fit.md](results/mesons_fit.md)), so their rounding is not the reason; this is open.
- **Corrected on 15 November 2026:** f_pi was published as 90.903245 and 82.254526 MeV, 1e-6 low: PQCF's
  Frobenius series stopped early when its terms have gaps (fixed in 2c971f2). The SciPy check found it.
- **g_(rho pi pi)** (eq. 22) and the pion's mass from its own equations: `mesons.escript hard`.

Time: 7.6 s for both models.
