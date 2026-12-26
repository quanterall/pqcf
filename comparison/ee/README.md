# Polarised e⁺e⁻ and e⁻e⁻ cross sections at lowest order against SANC

PQCF's `pq_ee_born` against the Born columns of seven papers of the SANC group. The one-loop columns of the same tables are
not computed here.

- *One-loop electroweak radiative corrections to polarized Bhabha scattering*,
  [arXiv:1801.00125](https://arxiv.org/abs/1801.00125)
- *One-loop electroweak radiative corrections to polarized e⁺e⁻ → ZH*, [arXiv:1812.10965](https://arxiv.org/abs/1812.10965)
- *One-loop electroweak radiative corrections to lepton pair production in polarized electron-positron collisions*,
  [arXiv:2005.04748](https://arxiv.org/abs/2005.04748)
- *One-loop electroweak radiative corrections to polarized e⁺e⁻ → γZ process*,
  [arXiv:2111.11490](https://arxiv.org/abs/2111.11490)
- *One-loop electroweak radiative corrections to polarized Møller scattering*,
  [arXiv:2203.10538](https://arxiv.org/abs/2203.10538)
- *One-loop radiative corrections to photon-pair production in polarized positron-electron annihilation*,
  [arXiv:2211.11467](https://arxiv.org/abs/2211.11467)
- *One-loop electroweak radiative corrections to polarized e⁺e⁻ → ZZ process*,
  [arXiv:2401.13402](https://arxiv.org/abs/2401.13402)

## Result

138 published SANC numbers, 250 GeV to 3 TeV (photon pairs from 1 GeV), several beam polarisations each. The errors are the
printed ones, one or two units of the last digit in most cases, so a difference of one to two errors is rounding.

| paper | process | numbers | within the error | within 2 errors | largest relative difference |
| --- | --- | --- | --- | --- | --- |
| 1801.00125 | e⁺e⁻ → e⁺e⁻ | 12 | 10 | 12 | 8.2e-6 |
| 1812.10965 | e⁺e⁻ → ZH | 12 | 12 | 12 | 3.7e-4 |
| 2005.04748 | e⁺e⁻ → μ⁺μ⁻, α(0) | 15 | 14 | 15 | 3.1e-5 |
| 2005.04748 | e⁺e⁻ → μ⁺μ⁻, G_μ | 15 | 15 | 15 | 2.8e-5 |
| 2111.11490 | e⁺e⁻ → γZ | 21 | 21 | 21 | 1.2e-4 |
| 2203.10538 | e⁻e⁻ → e⁻e⁻ | 18 | 18 | 18 | 4.2e-4 |
| 2203.10538 | μ⁺μ⁺ → μ⁺μ⁺, with the table's signs | 9 | 9 | 9 | 1.9e-5 |
| 2211.11467 | e⁺e⁻ → γγ, \|cos θ\| < 0.9 | 9 | 8 | 9 | 1.6e-5 |
| 2211.11467 | the same, 20° to 160° | 4 | 1 | 2 | 2.3e-4 |
| 2211.11467 | the same, 45° to 135° | 2 | 0 | 2 | 1.4e-4 |
| 2401.13402 | e⁺e⁻ → ZZ | 21 | 16 | 18 | one misprint, else 4.4e-5 |

135 of the 138 are within 2.5 errors. The other three:

- **e⁺e⁻ → ZZ, 1 TeV, P(e⁺) = 0, P(e⁻) = 0.8**: printed 0.94571(1) pb, PQCF 0.094574. A misprint of the decimal point; the
  column's ratio to the unpolarised one at 250 and 500 GeV gives the same.
- **e⁺e⁻ → γγ at 160 and 365 GeV**: 12.884(1) and 2.4758(2) pb; PQCF 12.8813 and 2.4752. The paper prints BabaYaga's
  values beside its own, 12.881 and 2.4752, and PQCF gives all six BabaYaga numbers to their last digit.

## What the numbers show about the inputs

- **Bhabha scattering was computed with M_Z = 91.1867 GeV**, not the 91.1876 printed in 1801.00125. With 91.1876 the table at
  1 TeV is off by up to 19 errors; with 91.1867, the value printed in 2005.04748, all twelve are within 2.
- **G_μ scheme**: all 15 values follow from G_μ = 1.16637·10⁻⁵ GeV⁻² (2005.04748 names no value) and
  α = √2 G_μ M_W² s_W² / π.
- **Cuts**: |cos θ| < 0.9 for Bhabha and Møller scattering, γγ and γZ, none for the others. 2211.11467 refers to other
  papers for the cuts of its comparison with BabaYaga; 45° to 135° at 1 and 10 GeV and 20° to 160° from 91 GeV on reproduce
  the numbers.
- **μ⁺μ⁺**: the table has the larger cross section for P = (-0.8, -0.8), the same as for e⁻e⁻. The left-handed coupling is
  the larger one, and it belongs to an antimuon of positive helicity; so if P is the μ⁺ helicity, as in the paper's
  definition, the columns (0.8, 0.8) and (-0.8, -0.8) are exchanged. The numbers agree when P is read as the polarisation
  of the corresponding μ⁻. In PQCF's `moller` the arguments are the electrons' helicities; for μ⁺μ⁺ change both signs.

## Reproduce

```sh
rebar3 compile
escript comparison/ee/born.escript          # the table and every number outside its error; "all" prints all of them
rebar3 eunit --module=pq_ee_born_tests
```

The published values with their inputs are in `born.config`.

## How it is checked

- **Closed forms**: the photon pair with a cut, ZZ (Brown and Mikaelian) and ZH up to 5 TeV; the muon pair and a heavy quark
  pair by photon exchange; Bhabha and Møller scattering by photon exchange at four angles.
- **Limits and symmetries**: γZ goes to γγ with the Z couplings far above M_Z; Møller scattering is symmetric in the angle;
  the left-right asymmetry of the boson pairs does not depend on energy or angle.
- **Lean 4**: [ee_born.lean](../../examples/lean/certificates/ee_born.lean) (the dependence on the polarisations, the
  couplings, the angular dependence, the antiderivative of the ZZ cross section). The numbers in the table are double
  precision: Lean certifies none of them.
