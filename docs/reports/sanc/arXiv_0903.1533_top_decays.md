# Electroweak corrections to the decays of the top quark recalculated: the tables of arXiv:0903.1533

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the complete one-loop electroweak corrections to t → b l ν and t → b u anti-d, and their approximations by the decays t → W b and W → f f', published in [1] for the SANC system. For the decay to leptons PQCF finds 6.997 %, the paper 6.993 %. For the decay to quarks PQCF finds 7.012 %, the paper 7.182 %. The difference equals a term with π² in the correction of the light pair, the same that is missing in the paper's QCD correction. An independent check supports PQCF: for a very narrow W the complete correction becomes the sum of those of the two decays, for leptons and for quarks. The separate decays agree. We explain why the cascade with a complex W mass does not tend to them for a small width, and show that most of the published dependence on the width follows from classical photon currents.

**Keywords:** top quark, electroweak corrections, W boson, narrow width, complex mass, pole approximation, SANC, PQCF, reproduction

## 1. Introduction

A top quark decays to a b quark and a W boson, which decays to a pair of light fermions. The paper [1] calculates the first-order electroweak corrections to the complete process in the SANC system [2, 3], and compares them with three approximations that treat the two decays one after the other. Such approximations are the usual building blocks of event generators. Electroweak corrections to the first decay alone are also known from other work [4]; the QCD corrections are larger [5].

The complete calculation has a difficulty: diagrams with a photon coupled to the W contain logarithms that diverge when the W is on its mass shell. The paper puts the W's width into these logarithms, as was done before for the production of single W bosons [6]. It uses special functions for the box diagrams [7], which were the subject of a separate report on [8].

## 2. What is compared

- **Compared**: the complete electroweak corrections without a width in the logarithms (table 2 of the paper) for a b quark of 1 GeV; the effect of the width in them (tables 1 and 4); the narrow width cascade (table 5); the limit of a small width in the cascade with a complex mass (table 6); and the lowest order of the pole approximation (table 7).
- **Not compared**: the one-loop column of table 7, whose split into weak and photon parts at a W off its shell the paper does not give in full; the rows of table 6 for a finite width, except for their limit; and the dependence of the correction on the b quark's mass, which is 0.004 % in the paper. PQCF works with a massless b quark.
- **QCD corrections** (table 3) are the subject of the report on [9]. The results are summarised below.

## 3. Method

**Diagrams**: the vertices, the boxes with a photon or a Z boson, the self-energies and the counterterms are calculated in the on-shell scheme [10], with the coupling α(0). Every diagram times the lowest order is one trace in d dimensions, reduced exactly to scalar integrals by integration by parts at rational kinematics. The scalar integrals are evaluated in closed form or as fast one-dimensional integrals, which were compared with a slower version of any precision. The b quark and the light fermions have small masses that regulate the photon's collinear logarithms. The photon has a small mass.

**Average**: the corrections are averaged over the W's mass and the angle of the light pair, with the weight of the lowest order, by Gaussian quadrature in variables that resolve the resonance.

**Hard photons**: the amplitudes with a real photon from all four fermions and from the W are evaluated numerically, with the complex W mass in every propagator so that the photon's current is conserved. The integral over the phase space is a quasi-Monte Carlo sum. This inner loop is written in Rust; an Erlang version of it gives the same digits.

**The two decays**: the same diagrams on the W's mass shell, and photon emission by Gaussian quadrature.

## 4. Results

### The two decays and their product

**The two decays with a W on its mass shell, and the narrow width cascade.**

|  | PQCF | published |
|---|---|---|
| Γ(t → W b), lowest order, MeV | 1480.03 | 1480.0 |
| correction, % | 4.495 | 4.495 |
| Γ(W → e ν), lowest order, MeV | 219.700 | 219.70 |
| correction, % | 2.538 | 2.538 |
| product over ΓW, lowest order, MeV | 151.875 | 151.87 |
| corrections multiplied, % | 7.147 | 7.155 |
| corrections added, % | 7.033 | 7.033 |
| correction of W → u anti-d, % | 2.492 | — |

Both decays agree in all digits. The printed 7.155 % for the multiplied corrections does not follow from the paper's own numbers: 1.04495 · 1.02538 − 1 is 7.147 %.

### The complete corrections

**Complete one-loop electroweak corrections, without a width in the logarithms.**

|  | PQCF | published, m_b = 1 GeV |
|---|---|---|
| Γ(t → b l ν), lowest order, MeV | 149.484 | 149.484(1) |
| with the correction, MeV | 159.94317(25) | 159.938(3) |
| correction, % | 6.99675(17) | 6.993(2) |
| Γ(t → b u anti-d), lowest order, MeV | 448.452 | 448.451(1) |
| with the correction, MeV | 479.89869(35) | 480.658(6) |
| correction, % | 7.012171(78) | 7.182(1) |
| correction of t → b u anti-d with 8π²/27 α/4π added, % | 7.181988(78) | 7.182(1) |

For leptons the two calculations differ by 0.004 %, about twice the paper's error. This is well below any practical need, but we do not know its origin. PQCF's quadrature over the diagrams contributes about 0.001 %.

For quarks the difference is 0.170 %, far above all errors. The table's last line shows that it is 8π²/27 · α/4π within them. This is π²/3 times the photon exchanged between u and anti-d:

```sh
4 * Q_u * |Q_d| * pi^2 / 3 = 4 * (2/3) * (1/3) * pi^2 / 3 = 8 pi^2 / 27
```

**The parts of PQCF's correction. Only the sum has a meaning; the first and third depend on the cut and on the regulating masses.**

|  | t → b l ν | t → b u anti-d |
|---|---|---|
| diagrams without Z boxes, photons below 10⁻⁵ M_W | −441.898 | −227.833 |
| boxes with a Z | −0.013 | −0.011 |
| photons above | 562.3985(29) | 348.5967(14) |

### The same constant in the QCD correction

In the paper's table 3 the QCD correction is −8.55 % for leptons and about −20 % for quarks. PQCF agrees for leptons and has −5.0 % for quarks. The difference is C_F αs/π · π²/3 = 14.9 %, the same term with a gluon in the place of the photon [9]. For the gluon the right value is certain: the correction of a massless pair must be αs/π.

The sign differs because u and anti-d have electric charges of the same sign and repel each other, while their colours attract. In both cases the correction with the term follows the known decay of a W to a pair. That SANC lacks the term is our inference from the numbers. It would arise if the logarithm of a negative argument, for a pair produced by a decaying W, were replaced by that for a positive one.

## 5. An independent check: a very narrow W

If the W is long-lived, photons can no longer connect its production and its decay: their contributions cancel in total widths [11, 12]. The complete correction must then be the sum of the corrections of the two decays. This tests boxes, vertices and photon emission together, and knows nothing about SANC.

The limit needs the width in the logarithms, because ln|s − M²| averaged over a resonance of width Γ differs from the average of ln|s − M² + iMΓ| by the constant ln 2, however small Γ is.

**Corrections in per cent for a W with a hundredth of its width.**

|  | complete | with the width in the logarithm | sum of the decays |
|---|---|---|---|
| leptons | 7.00138(34) | 7.03360(34) | 7.0327 |
| quarks | 7.01691(27) | 6.98693(27) | 6.9868 |

Both channels pass within 0.001 %. A decay to quarks with the published 7.182 % would miss the sum by the 0.17 % found above.

## 6. The width in the logarithms

The factor of ln|s − M²| can be obtained without diagrams. A photon exchanged or interfering between the two stages has a long wavelength next to the resonance, and only sees classical currents. The factor is the integral of their product over the photon's direction n:

```sh
C = (2 / pi) * integral over n of  w^2 J1(n).J2(n)
J1: current of t -> W b,   J2: current of W -> f f',   w: the photon's energy
```

At the four angles compared for leptons, PQCF's diagrams have the same factor within 0.2 %. This is the structure of the corrections called non-factorizable [13]. With a width Γ/N in the logarithm, the average over the Breit-Wigner distribution changes by C · ln(1 + 1/N) · α/4π.

**Change of the correction by a width Γ/N in the logarithms, in per cent. The published values are differences of rows of the paper's table 4, with errors of about 0.003 for leptons and 0.0015 for quarks.**

| N | t → b l ν | published | t → b u anti-d | published |
|---|---|---|---|---|
| 1 | +0.0322 | −0.044 | −0.0300 | −0.071 |
| 10 | +0.0044 | +0.004 | −0.0041 | −0.005 |
| 100 | +0.0005 | +0.001 | −0.0004 | 0.000 |
| 1000 | +0.0000 | 0.000 | −0.0000 | 0.000 |

For N = 10 and above the paper agrees with this simple rule, for both channels and including the different signs. For the real width, N = 1, it does not: the paper's corrections go down by 0.044 and 0.071 %, while the rule gives +0.032 and −0.030 %. A smooth dependence on the width would not jump in this way between N = 10 and N = 1. The paper prints the modified logarithms, but not how they enter all functions, so we cannot say where the change comes from. With the rule the corrections are 7.03 % for leptons and 6.98 % for quarks.

## 7. The cascade with a complex W mass

Here the W's width takes the place of the photon's mass as a regulator in each decay. The paper observes that the agreement with the complete calculation gets worse for a smaller width. The numbers show why.

**Corrections in per cent. PQCF: those of table 5 less α/π for each decay.**

|  | PQCF, ΓW → 0 | published, ΓW / 1000 | published, ΓW |
|---|---|---|---|
| t → W b | 4.263 | 4.26 | 4.29 |
| W → e ν | 2.305 | 2.31 | 2.43 |
| multiplied | 6.666 | 6.67 | 6.83 |

The published values do not tend to those with a stable W. Each is lower by α/π = 0.232 %. This is the same effect as for the width of the top quark in the report on [9]: the width cuts off soft photons differently in the virtual and in the real part. The difference is a constant that does not vanish with the width. It is contained in the "1" of the paper's formula for the derivative of the two-point function,

```sh
B0' = (1 / M^2) * [1 + ln((M~^2 - M^2) / M^2)],   M~^2 = M^2 - i M G
```

For the top quark the later paper omits the 1, and the limit is right there. PQCF did not calculate this cascade separately: its column in the table is the statement "lower by α/π", which the published numbers fulfil in all three rows. For real applications the complex-mass scheme [14], applied to all parts, avoids such mismatches.

## 8. The pole approximation

**Lowest order of the pole approximation, in MeV.**

| N | PQCF | published |
|---|---|---|
| 1 | 153.256 | 153.244(1) |
| 10 | 152.015 | 152.007(1) |
| 100 | 151.888 | 151.880(1) |
| 1000 | 151.876 | 151.868(1) |

PQCF is higher by 0.005 to 0.008 %. The paper uses a b quark of 1 GeV here, PQCF a massless one; this mass lowers t → W b by 0.012 %, so the difference has the sign and the size of such mass effects. The increase for N = 1, about 1 %, is no property of the decay: it comes from the factor M in the paper's formula, where the exact decay has the W's virtual mass. The complete lowest order is 149.484 MeV.

## 9. How the calculation is checked

- The ultraviolet poles cancel. The result does not depend on the photon's mass, on the cut between soft and hard photons, or on the regulating masses.
- The amplitude with a real photon vanishes when the photon's momentum takes the place of its polarisation, also with a width.
- The hard photons of the two decays were also calculated by Monte Carlo with separate programs in C.
- The scalar integrals agree with those of any precision to 11 digits or more, the box with a heavy boson and the b quark to 8.
- The logarithm at the resonance and the limit of a narrow W agree with calculations that use no box diagram, as shown above.
- The Rust and the Erlang version agree to 10⁻⁹ or better at the same points.
- Lean 4, a proof assistant [15], checks the algebra: the lowest order over the pair's angle, the interference of the second form factor, the charges, the propagator with a width, the steps to ln(1 + 1/N), and the constants of the comparison [16]. It does not certify the diagrams or the numbers in the tables.

## 10. Limitations

- This is a comparison of numbers. Agreement shows that two calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- The differences and questions raised here have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.
- The numbers in brackets are statistical errors of the photon loop, from eight shifted copies of the sampling lattice. The quadrature over the diagrams adds about 0.001 %.
- The results are for free quarks and total widths. Distributions were not compared; the paper has none.

## 11. How to reproduce the results

### What you need

A Linux machine with git, Erlang/OTP 27, rebar3 and Rust (cargo). Rust is required here: rebar3 compile builds PQCF's library with it, and the reduction of the diagrams uses this library. If cargo is missing, a warning is printed and the commands below stop with the error nif_not_loaded. No SANC program is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout 630493f
rebar3 compile
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**The input, from the paper.**

| quantity | value |
|---|---|
| fine structure constant α(0) | 1/137.03599911 |
| W boson | mass 80.403 GeV, width 2.141 GeV |
| Z boson | mass 91.1876 GeV |
| Higgs boson | mass 120 GeV |
| top quark | mass 174.2 GeV |
| other quarks, in self-energies only | b 4.7, c 1.5, s 0.215, u 0.062, d 0.083 GeV |
| leptons, in self-energies only | 0.51099892 MeV, 0.105658369 and 1.77699 GeV |

**Numerical parameters; the result does not depend on the first three.**

| quantity | value |
|---|---|
| mass of b, f and f' as regulators | 10⁻³ of the W mass |
| photon mass squared | 10⁻¹⁴ of the W mass squared |
| cut between soft and hard photons | 10⁻⁵ of the W mass (10⁻⁷ for the narrow W) |
| quadrature nodes | 5 on each side of the resonance, 4 in each tail, 6 in the angle |
| points of the photon loop | 10 million for each of 8 copies and 2 sets of variables |

### The commands

**All tables**

```sh
escript comparison/sanc/top_weak.escript
```

This takes about four minutes with Rust on 20 processors. The optional argument is the number of points in millions; the tables were made with the default, 10. The same command gives the same digits. The output is stored in comparison/sanc/results/top_weak.md.

### Another mass

The two decays, their sum and the factor of the logarithm, for a top quark of 172.5 GeV and a Higgs boson of 125 GeV. This takes seconds:

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  O = #{mt => 172.5, mh => 125.0},
  #{top := {T, A}, w := {W, B}, sum := S} = pq_top_weak:cascade(O),
  io:format("t -> W b:  ~.2f MeV, ~.3f %~n", [1000 * T, 100 * A]),
  io:format("W -> e nu: ~.2f MeV, ~.3f %~n", [1000 * W, 100 * B]),
  io:format("sum: ~.3f %, C = ~.2f~n", [100 * S, pq_top_weak:log_coefficient(O)]),
  halt().'
```

This prints:

```sh
t -> W b:  1430.17 MeV, 4.569 %
W -> e nu: 219.70 MeV, 2.622 %
sum: 7.191 %, C = 0.82
```

The complete correction for the same input is pq_top_weak:width(O), or width(O#{pair => quarks}) for quarks. Further options are mw, mz, gw, alpha, mass, cut, nodes and points; masses are in GeV, cut and mass in units of the W mass.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    top_weak.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [17].

## 12. Conclusion

The electroweak corrections of the paper are confirmed for t → W b, for W → e ν and for the complete decay to leptons. For the decay to quarks a correction of 7.012 % should replace 7.182 %. The authors can test this with their own programs: with a very narrow W, the complete correction must be the sum of the corrections of t → W b and W → u anti-d.

## References

[1] D. Bardin, S. Bondarenko, P. Christova, L. Kalinovskaya, V. Kolesnikov, W. von Schlippe. SANCnews: top decays in QCD and EW sectors. Phys. Part. Nucl. Lett. 7, 72 (2010). <https://arxiv.org/abs/0903.1533>

[2] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[3] A. Andonov, A. Arbuzov, D. Bardin and others. Standard SANC Modules. Comput. Phys. Commun. 181, 305 (2010). <https://arxiv.org/abs/0812.4207>

[4] H. S. Do, S. Groote, J. G. Körner, M. C. Mauser. Electroweak and finite width corrections to top quark decays into transverse and longitudinal W-bosons. Phys.Rev.D67:091501,2003 (2002). <https://arxiv.org/abs/hep-ph/0209185>

[5] A. Czarnecki, K. Melnikov. Two-loop QCD corrections to top quark width. Nucl. Phys. B 544, 520 (1999). <https://arxiv.org/abs/hep-ph/9806244>

[6] D. Wackeroth, W. Hollik. Electroweak Radiative Corrections to Resonant Charged Gauge Boson Production. Phys.Rev.D55:6788-6818,1997 (1996). <https://arxiv.org/abs/hep-ph/9606398>

[7] D. Bardin, L. Kalinovskaya, V. Kolesnikov, W. von Schlippe. J_AW,WA functions in Passarino-Veltman reduction. Phys. Atom. Nucl. 73, 2048 (2010). <https://arxiv.org/abs/0912.3893>

[8] D. Bardin, L. Kalinovskaya, E. Uglov, W. von Schlippe. J functions for the process ud→WA. arXiv preprint (2014). <https://arxiv.org/abs/1411.6845>

[9] D. Bardin, S. Bondarenko, P. Christova and others. Standard SANC modules for NLO QCD Radiative Corrections to Single-top Production. arXiv preprint (2011). <https://arxiv.org/abs/1110.3622>

[10] A. Denner. Techniques for the calculation of electroweak radiative corrections at the one-loop level and results for W-physics at LEP200. Fortschr. Phys. 41, 307 (1993). <https://arxiv.org/abs/0709.1075>

[11] V. S. Fadin, V. A. Khoze, A. D. Martin. How suppressed are the radiative interference effects in heavy unstable particle production? Phys.Lett. B320 (1994) 141-144 (1993). <https://arxiv.org/abs/hep-ph/9309234>

[12] K. Melnikov, O. Yakovlev. Final state interaction in the production of heavy unstable particles. Nucl.Phys. B471 (1996) 90-120 (1995). <https://arxiv.org/abs/hep-ph/9501358>

[13] A. Denner, S. Dittmaier, M. Roth. Non-factorizable photonic corrections to ee->WW->4fermions. Nucl.Phys.B519:39-84,1998 (1997). <https://arxiv.org/abs/hep-ph/9710521>

[14] A. Denner, S. Dittmaier. The complex-mass scheme for perturbative calculations with unstable particles. Nucl. Phys. B Proc. Suppl. 160, 22 (2006). <https://arxiv.org/abs/hep-ph/0605312>

[15] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[16] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[17] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

