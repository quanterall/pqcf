# Polarised e⁺e⁻ and e⁻e⁻ cross sections against SANC

PQCF's `pq_ee_born` against the Born columns of seven papers of the SANC group, and `pq_ee_hard` against their cross sections
with a hard photon, and `pq_ee_qed` against the QED corrections for γγ, γZ and ZZ. `pq_ee_weak` has the weak corrections
for γγ, γZ, ZZ and ZH. The virtual corrections of the other processes are not computed here. A report on each paper, with the commands
to reproduce it: [docs/reports](../../docs/reports/README.md).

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

## Result at lowest order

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

## Hard photon radiation

One more photon above an energy ω: 1 GeV for ZH and Bhabha scattering, 10⁻⁴ √s/2 for the others. The papers print their own
values (S) with CalcHEP's (C) and WHIZARD's (W); PQCF's are Monte Carlo estimates with the standard error in brackets.

| process | √s, GeV | polarisation (e⁻, second beam) | S | C | W | PQCF |
| --- | --- | --- | --- | --- | --- | --- |
| ZHγ, fb | 250 | 0, 0 | 82.0(1) | | | 81.99 |
| | 500 | 0, 0 | 38.95(1) | | | 38.95 |
| | 1000 | 0, 0 | 11.67(1) | | | 11.67 |
| ZZγ, fb | 250 | -1, 1 | 2774.2(1) | 2774.1(1) | 2774.3(1) | 2774.25(10) |
| | 500 | -1, 1 | 1217.8(1) | 1217.6(1) | 1218.1(1) | 1217.7(3) |
| | 1000 | -1, 1 | 486.0(1) | 486.1(1) | 486.0(1) | 485.8(2) |
| γγZ, pb | 250 | -1, 1 | 110.09(1) | 110.09(1) | 110.07(2) | 110.083(15) |
| | 500 | -1, 1 | 26.89(1) | 26.88(1) | 26.90(1) | 26.890(6) |
| | 1000 | -1, 1 | 7.266(1) | 7.267(1) | 7.265(1) | 7.268(3) |
| | 250 | -1, -1 | 2.51(1) | 2.53(1) | 2.53(1) | 2.539(6) |
| | 500 | -1, -1 | 0.74(1) | 0.76(1) | 0.76(1) | 0.764(6) |
| | 1000 | -1, -1 | 0.202(1) | 0.206(1) | 0.206(1) | 0.211(5) |
| γγγ, pb | 250 | 0, 0 | 4.467(2) | 4.465(1) | 4.465(1) | 4.4656(4) |
| | 500 | 0, 0 | 1.177(1) | 1.177(1) | 1.180(1) | 1.17752(7) |
| | 1000 | 0, 0 | 0.3095(1) | 0.3096(1) | 0.3097(1) | 0.30966(2) |
| μ⁺μ⁻γ, fb | 250 | -1, 1 | 11263(1) | 11294(2) | 11261(2) | 11263(5) |
| | 250 | -1, -1 | 169.0(1) | 169.8(1) | 167.3(1) | 169.05(19) |
| | 500 | -1, 1 | 2899(1) | 2905(1) | 2900(1) | 2898.9(1.0) |
| | 500 | -1, -1 | 47.38(1) | 47.63(3) | 46.81(1) | 47.41(7) |
| | 1000 | -1, 1 | 778.8(1) | 780.3(2) | 778.8(1) | 778.7(2) |
| | 1000 | -1, -1 | 12.65(1) | 12.70(1) | 12.48(2) | 12.66(2) |
| e⁺e⁻γ, pb | 250 | 0, 0 | 48.65(1) | | 48.62(1) | 48.70(10) |
| | 250 | -0.8, 0.6 | 50.44(1) | | 50.40(1) | 50.50(11) |
| | 500 | 0, 0 | 15.12(1) | | 15.14(1) | 15.17(4) |
| | 500 | -0.8, 0.6 | 18.11(2) | | 18.07(1) | 18.11(4) |
| | 1000 | 0, 0 | 4.694(1) | | 4.693(1) | 4.700(10) |
| | 1000 | -0.8, 0.6 | 6.043(2) | | 6.041(1) | 6.050(14) |
| e⁻e⁻γ, pb | 250 | 0, 0 | 170.12(1) | 170.11(2) | 170.13(1) | 170.4(3) |
| | 250 | -1, -1 | 284.58(1) | 284.55(2) | 284.58(1) | 284.9(3) |
| | 250 | -1, 1 | 74.00(1) | 74.00(2) | 74.00(1) | 74.2(2) |
| | 250 | 1, 1 | 247.90(1) | 247.86(2) | 247.90(1) | 248.2(3) |

- **Equal helicities** need a helicity flip on the electron line and exist by the electron's mass alone. For muon pairs the
  three programs differ there by up to 1.5 %, and PQCF agrees with SANC.
- **A misprint in 1812.10965**: ZHγ at 250 GeV for P(e⁻) = -0.8 and unpolarised positrons is given as 47.6(1) fb. The cross
  section is linear in each polarisation, so it is the mean of the values for P(e⁺) = -0.6 and 0.6, 46.3 and 147.1: 96.7.
  PQCF: 96.7.
- **The polarisation's sign**: in the table of μ⁺μ⁻γ the columns are P(e⁻), P(e⁺) in this order, in that of γγZ P(e⁺), P(e⁻).

Points per copy, 8 copies: 40000 (ZHγ, ZZγ), 200000 (γγZ), 400000 (μ⁺μ⁻γ, e⁻e⁻γ), 500000 (e⁺e⁻γ); γγγ 4000000.

## QED corrections

The corrections of order α to the production of two neutral bosons, `pq_ee_qed`: the virtual photon, soft photons below ω and the
hard photons above. δ in per cent of the Born cross section; the papers' values have the error 0.01, PQCF's a common Monte
Carlo error from the hard photons, given in the second column. The polarisations are P(e⁻), P(e⁺).

| | | 0, 0 | 1, -1 | -1, 1 | -0.8, 0.3 | 0.8, -0.3 | -0.8, 0 | 0.8, 0 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| γZ, 250 GeV | SANC | 7.63 | 7.52 | 7.50 | 7.57 | 7.60 | 7.61 | 7.65 |
| | PQCF, ±0.007 | 7.639 | 7.513 | 7.513 | 7.577 | 7.609 | 7.620 | 7.666 |
| γZ, 500 GeV | SANC | 7.35 | 7.21 | 7.20 | 7.26 | 7.33 | 7.33 | 7.40 |
| | PQCF, ±0.006 | 7.358 | 7.202 | 7.202 | 7.282 | 7.322 | 7.335 | 7.393 |
| γZ, 1000 GeV | SANC | 7.56 | 7.38 | 7.39 | 7.51 | 7.52 | 7.55 | 7.58 |
| | PQCF, ±0.007 | 7.574 | 7.416 | 7.416 | 7.497 | 7.537 | 7.550 | 7.608 |
| ZZ, 250 GeV | SANC | -1.36 | -1.39 | -1.39 | -1.38 | -1.37 | -1.37 | -1.34 |
| | PQCF, ±0.004 | -1.361 | -1.388 | -1.388 | -1.376 | -1.362 | -1.368 | -1.348 |
| ZZ, 500 GeV | SANC | 9.49 | 9.32 | 9.32 | 9.40 | 9.49 | 9.46 | 9.58 |
| | PQCF, ±0.021 | 9.515 | 9.338 | 9.338 | 9.418 | 9.508 | 9.472 | 9.600 |
| ZZ, 1000 GeV | SANC | 15.90 | 15.58 | 15.59 | 15.73 | 15.89 | 15.82 | 16.06 |
| | PQCF, ±0.077 | 15.949 | 15.626 | 15.626 | 15.772 | 15.935 | 15.871 | 16.103 |

γZ: [arXiv:2111.11490](https://arxiv.org/abs/2111.11490), |cos θ| < 0.9 for the Z and at least one photon.
ZZ: [arXiv:2401.13402](https://arxiv.org/abs/2401.13402), no cut.

| | | 0, 0 | 0.8, 0.3 | -0.8, 0.3 |
| --- | --- | --- | --- | --- |
| γγ, 250 GeV | SANC | 6.42(4) | 6.48(1) | 6.32(2) |
| | PQCF, ±0.008 | 6.399 | 6.498 | 6.339 |
| γγ, 500 GeV | SANC | 6.67(2) | 6.72(2) | 6.62(2) |
| | PQCF, ±0.006 | 6.688 | 6.787 | 6.627 |
| γγ, 1000 GeV | SANC | 6.90(2) | 7.00(2) | 6.90(4) |
| | PQCF, ±0.006 | 6.976 | 7.075 | 6.916 |

γγ: [arXiv:2211.11467](https://arxiv.org/abs/2211.11467), at least two photons with |cos θ| < 0.9.

- **The virtual part is derived in PQCF**, not taken from the papers: [one_loop/interference.erl](one_loop/interference.erl) takes
  the traces in d dimensions with `pq_dirac`, reduces the integrals with `pq_ibp` and writes the coefficients to
  `src/pq_ee_qed_table.erl`. The poles in d - 4 cancel, and for γγ the known closed form comes out to 10⁻⁹.
- **ZZ agrees** within 1.1 combined errors for all 21 values. **γZ agrees** to 0.04: 18 of 21 values are within two combined errors; at
  1 TeV PQCF is 0.01 to 0.04 higher.
- **γγ is an open difference**: six of nine values agree within 1.4 combined errors, three (one at 500 GeV, two at 1 TeV) are 0.07 to 0.08
  higher in PQCF, 3.2 to 3.6 combined errors. At 1 TeV most of it may be the hard cross section γγγ: SANC's 0.3095(1) pb is below
  WHIZARD's 0.3097(1) and PQCF's 0.30966(2) by 0.06(4) % of the Born cross section. The virtual and soft part has no counterpart in the
  paper's tables to compare with.

Points per copy, 8 copies: 4000000 (γγ, γZ), 200000 (ZZ).

## Weak corrections

`pq_ee_weak`: e⁺e⁻ → γγ with a virtual Z or W, on-shell scheme with α(0), |cos θ| < 0.9, against
[arXiv:2211.11467](https://arxiv.org/abs/2211.11467). δ in per cent of the Born cross section, P(e⁻), P(e⁺).

| | | 0, 0 | 0.8, 0.3 | -0.8, 0.3 |
| --- | --- | --- | --- | --- |
| 250 GeV | SANC | -0.32(1) | -0.13(1) | -0.57(1) |
| | PQCF | -0.320 | -0.116 | -0.595 |
| 500 GeV | SANC | -2.01(1) | 0.24(1) | -5.05(1) |
| | PQCF | -2.014 | -0.752 | -3.716 |
| 1000 GeV | SANC | -5.14(1) | -2.39(1) | -8.85(1) |
| | PQCF | -5.144 | -1.964 | -9.433 |

- **Unpolarised beams agree** to the last printed digit.
- **The polarised values do not, and look inconsistent with the paper's own figure.** Two polarisations fix the corrections for a
  left- and a right-handed electron, and the third column is consistent with them. For the right-handed one the table gives
  -0.03, 1.41 and -0.96 % at the three energies. A right-handed electron does not couple to the W, so its correction is the
  virtual Z's part alone. The paper's plot of that part for unpolarised beams is a smooth curve, about -0.1 % at 500 GeV and
  -0.4 % at 1 TeV; PQCF has -0.12 and -0.39 %, and from it -0.01, -0.10 and -0.31 % for the right-handed electron. The
  difference from the table is equal and opposite for the two helicities, which is why it is not seen without polarisation. Its
  origin is not known.
- **Derived in PQCF**: [one_loop/weak.erl](one_loop/weak.erl) takes the traces and reduces the integrals, as for the QED part.
  The poles in d - 4 cancel for the Z and the W separately, and both parts vanish as s/M² at low energy, which tests the
  renormalisation without a published number.

### e⁺e⁻ → γZ

`pq_ee_weak_gz` with the on-shell renormalisation of `pq_ew`, against Table 2 of
[arXiv:2111.11490](https://arxiv.org/abs/2111.11490) with its input. |cos θ| < 0.9, δ in per cent of the Born cross section,
P(e⁻), P(e⁺); the printed error is 0.01.

| | | 0, 0 | 1, -1 | -1, 1 | -0.8, 0.3 | 0.8, -0.3 | -0.8, 0 | 0.8, 0 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 250 GeV | SANC | 2.01 | 11.68 | -4.12 | -3.55 | 10.31 | -3.08 | 9.32 |
| | PQCF | 2.006 | 11.677 | -4.123 | -3.546 | 10.314 | -3.084 | 9.320 |
| 500 GeV | SANC | -1.69 | 11.60 | -10.12 | -9.33 | 9.72 | -8.69 | 8.36 |
| | PQCF | -1.694 | 11.600 | -10.118 | -9.325 | 9.727 | -8.689 | 8.360 |
| 1000 GeV | SANC | -8.13 | 11.47 | -20.55 | -19.38 | 8.71 | -18.45 | 6.70 |
| | PQCF | -8.129 | 11.474 | -20.552 | -19.382 | 8.712 | -18.445 | 6.697 |

- **All 21 values agree** within the printed error, polarised beams included.
- **The Gμ scheme too**: the cross sections of the paper's Table 3 give -3.706, -7.406 and -13.838 % of the Born one in that
  scheme, PQCF has -3.707, -7.406 and -13.841 %. The difference from α(0) is 2 Δr with Δr = 2.856 %.
- **What is in it**: the Z and W between the electrons' lines and on the outer Z, derived with `pq_dirac` and `pq_ibp`
  ([one_loop/weak_gz.erl](one_loop/weak_gz.erl)); the self-energies of
  [arXiv:0709.1075](https://arxiv.org/abs/0709.1075) with all fermions; the fermion triangles e⁺e⁻ → γ*, Z* → γZ, which are 0.1 %
  at 250 and 500 GeV. The poles in d - 4 cancel for both helicities, for any masses of the W, top quark and Higgs boson.
- **Light quarks**: the result depends on their effective masses (0.062, 0.083 and 0.215 GeV here) through the running of α.

### e⁺e⁻ → ZZ

`pq_ee_weak_zz` against Table 2 of [arXiv:2401.13402](https://arxiv.org/abs/2401.13402) with its input, all angles, δ in per cent
of the Born cross section, P(e⁻), P(e⁺). The printed error is 0.01 or 0.02.

| | | 0, 0 | 1, -1 | -1, 1 | -0.8, 0.3 | 0.8, -0.3 | -0.8, 0 | 0.8, 0 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 250 GeV | SANC | 0.29 | 23.32 | -9.39 | -8.59 | 19.24 | -7.93 | 16.48 |
| | PQCF | 0.284 | 23.319 | -9.396 | -8.594 | 19.242 | -7.937 | 16.478 |
| 500 GeV | SANC | -2.25 | 23.17 | -12.94 | -12.05 | 18.67 | -11.33 | 15.62 |
| | PQCF | -2.255 | 23.170 | -12.940 | -12.054 | 18.670 | -11.329 | 15.619 |
| 1000 GeV | SANC | -4.72 | 23.13 | -16.43 | -15.46 | 18.21 | -14.67 | 14.87 |
| | PQCF | -4.732 | 23.138 | -16.443 | -15.472 | 18.205 | -14.678 | 14.861 |

- **Agreement to 0.013 or better**, polarised beams included. At 1 TeV PQCF is 0.01 lower for a left-handed electron, 1.2 to 1.3
  printed errors.
- **The Gμ scheme**: the cross sections of the paper's Table 3 give -5.82, -8.45 and -11.01 % of the Born one in that scheme, PQCF
  has -5.81, -8.45 and -11.01 %. The loops are taken with α(Gμ) here; in the γZ paper they are with α(0).
- **What is in it**: beside the diagrams of γZ, a box with the Higgs boson between two Z and fermion triangles with three Z, with
  one and three axial couplings ([one_loop/weak_zz.erl](one_loop/weak_zz.erl)). The triangles are at most 0.04 %.

### e⁺e⁻ → ZH

[arXiv:1812.10965](https://arxiv.org/abs/1812.10965) prints only the whole correction of order α, with photons above 1 GeV as the
hard part. PQCF's is the sum of `pq_ee_weak_zh`, the soft and virtual photons of `pq_ee_qed` and the hard ones of `pq_ee_hard`.
All angles, δ in per cent of the Born cross section, P(e⁻), P(e⁺); the printed error is 0.01.

| | | 0, 0 | -0.8, 0 | -0.8, -0.6 | -0.8, 0.6 |
| --- | --- | --- | --- | --- | --- |
| 250 GeV | SANC | -8.28 | -15.99 | -12.29 | -17.15 |
| | PQCF | -8.281 | -15.992 | -12.297 | -17.155 |
| | weak part | 2.473 | -5.237 | -1.552 | -6.397 |
| 500 GeV | SANC | 16.17 | 7.80 | 12.16 | 6.43 |
| | PQCF | 16.164 | 7.779 | 12.135 | 6.407 |
| | weak part | 1.958 | -6.395 | -2.402 | -7.653 |
| 1000 GeV | SANC | 20.97 | 11.31 | 16.84 | 9.57 |
| | PQCF | 20.808 | 11.140 | 16.695 | 9.390 |
| | weak part | -5.615 | -15.199 | -10.618 | -16.642 |

- **250 GeV agrees** within the printed error for all four polarisations.
- **500 GeV**: unpolarised beams agree; the polarised values are 0.02 to 0.03 lower in PQCF, two printed errors.
- **1 TeV**: PQCF is 0.15 to 0.18 lower, nearly the same for all polarisations. The group's later paper
  [arXiv:2001.10755](https://arxiv.org/abs/2001.10755) agrees with PQCF: its values give 20.80, 11.14, 16.69 and 9.39
  ([`comparison/sanc`](../sanc/README.md)), so the 2018 values are the ones in doubt. Both parts of PQCF's
  correction have a second check there. The hard photons, 96.79 % of the Born cross section, are 96.79 % also from a
  one-dimensional integral of the initial-state radiator over the Born cross section, and the weak part's energy dependence agrees
  with three other programs, as follows.
- **An older comparison of the weak part alone**: Table 1 of [arXiv:hep-ph/0506120](https://arxiv.org/abs/hep-ph/0506120), where
  SANC, Grace-Loop and Denner et al. agree to six digits, for mH = 100 GeV without polarisation:

  | √s, GeV | 500 | 1000 | 2000 |
  | --- | --- | --- | --- |
  | three programs | 4.1524 | -2.1656 | -11.5414 |
  | PQCF | 4.2160 | -2.1007 | -11.4745 |
  | difference | 0.064 | 0.065 | 0.067 |

  The energy dependence agrees to 0.003; a constant 0.065 remains. The table gives only the W masses of its input. The rest is
  taken here from [arXiv:0709.1075](https://arxiv.org/abs/0709.1075) (mZ = 91.177, mt = 140 GeV, its effective quark masses), with
  which `pq_ew:delta_r` gives those W masses to 3 MeV. A constant of this size is what a change of the up quark's effective mass by
  7 MeV makes, so it is probably the input, but this is not shown. The rows with mH = 300 and 800 GeV are not computed: the module
  takes mH < 2 mW.
- **What is in it**: the vertices γ*, Z* → ZH with every boson and ghost, enumerated by the program from the Feynman rules of
  arXiv:0709.1075, and with fermions; the electron's vertices; the boxes with two Z and two W
  ([one_loop/weak_zh.erl](one_loop/weak_zh.erl)). The poles in d - 4 cancel for both helicities, and the photon's vertex is
  transverse for s → 0.

## Reproduce

```sh
rebar3 compile
escript comparison/ee/born.escript          # the table and every number outside its error; "all" prints all of them
escript comparison/ee/hard.escript bhabha   # hard photons, one process at a time; a minute or so per energy
escript comparison/ee/qed.escript z_z      # QED corrections: gamma_gamma, gamma_z or z_z
escript comparison/ee/weak.escript         # weak corrections to gamma gamma, gamma Z, Z Z and Z H
rebar3 eunit --module=pq_ee_born_tests,pq_ee_hard_tests,pq_ee_qed_tests,pq_ee_weak_tests,pq_ee_weak_gz_tests,pq_ee_weak_zz_tests,pq_ee_weak_zh_tests
```

The published values with their inputs are in `born.config`.

## How it is checked

- **Closed forms**: the photon pair with a cut, ZZ (Brown and Mikaelian) and ZH up to 5 TeV; the muon pair and a heavy quark
  pair by photon exchange; Bhabha and Møller scattering by photon exchange at four angles.
- **Limits and symmetries**: γZ goes to γγ with the Z couplings far above M_Z; Møller scattering is symmetric in the angle;
  the left-right asymmetry of the boson pairs does not depend on energy or angle.
- **Hard photons**: the amplitudes vanish when a photon's polarisation is replaced by its momentum; the dependence on ω at small ω
  is the soft-photon factor times `pq_ee_born`; the equal-helicity cross section of ZHγ is the helicity-flip probability
  α x dx / 2π folded with `pq_ee_born`.
- **Weak**: the poles, the box with three W against direct integration and the decoupling at low energy are tests; the exact
  statements are in [ee_weak.lean](../../examples/lean/certificates/ee_weak.lean).
- **QED**: the poles, the γγ closed form, the triangle against its integral and the independence of ω are tests; the
  statements the evaluation relies on are in [ee_qed.lean](../../examples/lean/certificates/ee_qed.lean).
- **Lean 4**: [ee_hard.lean](../../examples/lean/certificates/ee_hard.lean) (the propagators and the variables of the phase
  space, the sampling densities) and [ee_born.lean](../../examples/lean/certificates/ee_born.lean) (the dependence on the polarisations, the
  couplings, the angular dependence, the antiderivative of the ZZ cross section). The numbers in the table are double
  precision: Lean certifies none of them.
