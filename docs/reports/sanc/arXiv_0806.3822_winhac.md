# W production at the LHC with electroweak corrections: the results of SANC and WINHAC recalculated

Quanterall · 2026-12-29  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

The paper [1] compares two programs, SANC and WINHAC, for the production of a W boson that decays to a lepton and a neutrino, in proton-proton collisions at 14 TeV with the complete first-order electroweak correction. We calculate its two tables and twelve of its curves with a third program. The cross section at the lowest order agrees within the error of 0.02 pb out of 5419 pb, provided that the parton densities are interpolated as they were at the time; with the interpolation of the present LHAPDF library it is 2 pb larger. The complete correction is 3.749 per cent for muons and 1.968 per cent for electrons in the α(0) scheme; SANC has 3.741 and 1.952, WINHAC 3.745 and 1.966. The part with photons agrees with SANC within 0.002 percentage points. The remaining difference is in the purely weak part, where we find 5.737 per cent and the paper 5.722 to 5.729. We have not found the cause of this difference of 0.008 to 0.015 percentage points. One formula of the paper has a wrong charge in print: with it, the result would depend on the energy that separates soft from hard photons.

**Keywords:** W boson, Drell-Yan process, electroweak corrections, SANC, WINHAC, QED radiation, parton densities, PQCF, Lean 4, reproduction

## 1. Introduction

The decay of W bosons to a lepton and a neutrino is used to measure the mass of the W boson. The precision needed requires electroweak corrections, first of all photons from the lepton. WINHAC [2] is an event generator with several photons, which was compared before with the program HORACE [3]. SANC [4, 5, 6] calculates the complete first order. In the paper [1] the weak corrections of SANC are built into WINHAC, and both programs are compared for the same input.

Two programs that share a part of their code cannot test this part. The weak corrections in WINHAC are those of SANC. A calculation with separate loop diagrams is a test of both.

## 2. What is compared

- **Compared**: for p p → W⁺ → l⁺ν with electrons and muons, in the α(0) scheme and in the Gμ scheme: the cross section at the lowest order with cuts, the complete electroweak correction, and the purely weak correction. Also the curves of SANC in the Gμ scheme for both corrections, over the transverse mass, the transverse momentum pT of the lepton and its pseudorapidity, 540 values in twelve curves. Also the row of the table with densities in the MS-bar scheme, as a difference.
- **Not compared**: the curves at the lowest order, the curves in the α(0) scheme in detail (they differ from the others by a constant), the curves of WINHAC, and corrections beyond the first order.

## 3. Method

### The scheme of the paper

The incoming quarks radiate photons, too. This part depends on the quarks' masses and belongs to the parton densities. The paper subtracts it: the soft and virtual part with a formula, the hard photons by dividing the amplitude into a part before and a part after the W boson [7]. What remains has no quark masses. The purely weak correction is defined as the complete virtual and soft correction minus three formulas for photons from the quarks, from the lepton, and for the interference.

### The calculation

- **Loop diagrams**: the one-loop diagrams for u anti-d → l⁺ν of PQCF, reduced to basic integrals with exact fractions, as in our earlier comparisons with SANC. The paper's formulas are subtracted at each energy and angle. The result is tabulated at 36 energies and 7 angles; between the nodes near the resonance it is exact within 0.0004 percentage points.
- **Hard photons**: the complete amplitude with the lepton's mass, minus the square of the part in which the quarks radiate. For each photon the lowest order is subtracted at the same energy, and the rate of these photons is added from a one-dimensional integral. Large terms cancel before the integration.
- **Integration**: evenly distributed points with random shifts; the error comes from eight independent shifts. The loop is written in Rust. The lowest order is also calculated without random points.
- **Parton densities**: MRST2004QED [8] from the grid files of LHAPDF [9], at the scale MW, read by our own program.
- **MS-bar densities**: the photons of the quarks are added with a small quark mass, and the densities are changed by the usual collinear term at the scale MW. The mass drops out.

### Reading the figures

The figures are drawings with coordinates, and the points of SANC are markers. Their height was converted to per cent with the labels of the axis. One unit of the drawing is 0.0016 percentage points or less for the weak correction, and up to 0.05 for the complete one.

## 4. Results

### The lowest order

**Cross section at the lowest order with cuts, in pb.**

| interpolation of the grid | Gμ scheme | α(0) scheme |
|---|---|---|
| parabola through three nodes (LHAPDF 5) | 5419.18 | 5039.19 |
| mean of two differences (LHAPDF 6) | 5421.22 | 5041.08 |
| SANC | 5419.19 ± 0.02 | 5039.20 ± 0.02 |
| WINHAC | 5419.01 ± 0.12 | 5039.03 ± 0.11 |

Between the nodes of the grid the densities are interpolated with cubic polynomials. The older programs took the slope from a parabola through three nodes; LHAPDF 6 takes the mean of the differences to both neighbours. The first gives the paper's number, the second is 0.04 % larger. The paper does not say which program was used; the numbers show that it was the older method. The effect is small, but it is a hundred times larger than the error of the table.

### The corrections to the cross section

**Muons: corrections in per cent. The rows named photons are the difference of the two others.**

| scheme |  | PQCF | SANC | WINHAC |
|---|---|---|---|---|
| α(0) | all | 3.7490 ± 0.0007 | 3.741 ± 0.001 | 3.745 ± 0.002 |
| α(0) | weak | 5.7368 | 5.7286 | 5.7220 |
| α(0) | photons | −1.9878 ± 0.0007 | −1.9876 ± 0.0010 | −1.9770 ± 0.0020 |
| Gμ | all | −2.0907 ± 0.0007 | −2.098 ± 0.001 | −2.094 ± 0.002 |
| Gμ | weak | −0.1029 | −0.1109 | −0.1177 |
| Gμ | photons | −1.9878 ± 0.0007 | −1.9871 ± 0.0010 | −1.9763 ± 0.0020 |

**Electrons: corrections in per cent.**

| scheme |  | PQCF | SANC | WINHAC |
|---|---|---|---|---|
| α(0) | all | 1.9682 ± 0.0010 | 1.952 ± 0.001 | 1.966 ± 0.003 |
| α(0) | weak | 5.7368 | 5.7223 | 5.7220 |
| α(0) | photons | −3.7686 ± 0.0010 | −3.7703 ± 0.0010 | −3.7560 ± 0.0030 |
| Gμ | all | −3.8715 ± 0.0010 | −3.888 ± 0.001 | −3.874 ± 0.003 |
| Gμ | weak | −0.1029 | −0.1175 | −0.1177 |
| Gμ | photons | −3.7686 ± 0.0010 | −3.7705 ± 0.0010 | −3.7563 ± 0.0030 |

For muons the complete correction is 0.008 percentage points above SANC and 0.004 above WINHAC; for electrons 0.016 above SANC and 0.002 above WINHAC. The errors are 0.001 to 0.003. In parts of the cross section the largest of these differences is 0.00016.

The two parts show where the differences come from. The part with photons agrees with SANC: −1.9878 and −1.9876 for muons, −3.7686 and −3.7703 for electrons. WINHAC is about 0.01 higher here for both leptons, which the paper describes as an agreement within half a per mill of the cross section. The weak part, which is the subject of the next section, is higher in our calculation. So the good agreement of our totals with WINHAC is partly a coincidence: two differences of about 0.01 cancel.

### The purely weak correction

The paper has 5.7223 and 5.7286 per cent from SANC for electrons and muons, and 5.7220 from WINHAC for both. It explains the difference for muons by the mass of the muon, which SANC keeps and WINHAC neglects. We neglect it, too, so our number should be compared with 5.7220. It is 0.015 percentage points larger. The difference between the schemes is the same, 5.840. The number does not depend on our photon mass, on the energy that separates soft from hard photons or on the masses of the light quarks. A change of the Higgs boson's mass by 35 GeV or of the top quark's mass by 2 GeV moves it by less than 0.004. So the input does not explain the difference, and we leave it open. In parts of the cross section it is 0.00015.

### A misprint in the formula for the interference

The formula for the interference of photons from quarks and lepton contains, in front of the logarithm of the cut-off ε, the bracket 2 [Qd ln(s/−t) − Qd ln(s/−u) + 1]. The second charge must be Qu.

**Purely weak correction of the partons' process in the Gμ scheme, in per cent, with both charges and for two values of ε.**

| second logarithm with | cut ε | cos θ = −0.9 | cos θ = −0.3 | cos θ = 0.5 |
|---|---|---|---|---|
| Qu | 1e-5 | −0.0605 | −0.1104 | −0.1163 |
| Qu | 1e-6 | −0.0605 | −0.1104 | −0.1163 |
| Qd, as printed | 1e-5 | 0.1268 | 1.4627 | 4.9461 |
| Qd, as printed | 1e-6 | 0.1817 | 1.9235 | 6.4290 |

With Qu the result is the same for both values of ε, as the paper says it must be. With the printed Qd it changes, and it is much larger than the numbers in the paper's table. The numbers of the paper therefore come from the correct formula. That the logarithms cancel only with Qu is also proved with Lean 4.

### Distributions

**Muons: difference between our curves and those of SANC over all bins, in percentage points.**

| distribution | correction | bins | mean | mean without sign | mean error of PQCF |
|---|---|---|---|---|---|
| transverse mass | delta | 50 | 0.003 | 0.041 | 0.061 |
| transverse mass | weak | 50 | 0.004 | 0.019 | 0.000 |
| pT | delta | 60 | −0.000 | 0.041 | 0.058 |
| pT | weak | 60 | 0.004 | 0.018 | 0.000 |
| pseudorapidity | delta | 25 | 0.008 | 0.018 | 0.040 |
| pseudorapidity | weak | 25 | 0.008 | 0.008 | 0.000 |

**Electrons: difference between our curves and those of SANC over all bins, in percentage points.**

| distribution | correction | bins | mean | mean without sign | mean error of PQCF |
|---|---|---|---|---|---|
| transverse mass | delta | 50 | −0.001 | 0.105 | 0.117 |
| transverse mass | weak | 50 | 0.007 | 0.023 | 0.000 |
| pT | delta | 60 | 0.003 | 0.083 | 0.105 |
| pT | weak | 60 | 0.008 | 0.021 | 0.000 |
| pseudorapidity | delta | 25 | 0.016 | 0.040 | 0.048 |
| pseudorapidity | weak | 25 | 0.015 | 0.015 | 0.000 |

All six curves of the complete correction agree with those of SANC: the mean difference is between −0.001 and 0.016 percentage points, and the mean without sign is smaller than our mean error. The corrections themselves go from −20 to +5 per cent. In the weak correction the points of SANC scatter around our curve by about 0.02. Over the pseudorapidity, where its points are more precise, the shift of 0.015 for electrons and 0.008 for muons is the same as in the total.

**Muons, transverse mass near the W boson's mass: complete correction with our error, and weak correction, in per cent.**

| transverse mass, GeV | all | error | SANC | weak | SANC |
|---|---|---|---|---|---|
| 74.5 | −1.39 | 0.04 | −1.47 | −0.099 | −0.117 |
| 75.5 | −1.90 | 0.03 | −1.87 | −0.101 | −0.105 |
| 76.5 | −2.46 | 0.01 | −2.46 | −0.104 | −0.111 |
| 77.5 | −3.25 | 0.02 | −3.29 | −0.107 | −0.120 |
| 78.5 | −4.55 | 0.02 | −4.54 | −0.112 | −0.120 |
| 79.5 | −6.55 | 0.01 | −6.56 | −0.122 | −0.134 |
| 80.5 | −8.51 | 0.01 | −8.52 | −0.145 | −0.158 |
| 81.5 | −8.61 | 0.02 | −8.63 | −0.180 | −0.186 |
| 82.5 | −7.83 | 0.11 | −7.86 | −0.215 | −0.217 |
| 83.5 | −7.32 | 0.11 | −7.25 | −0.246 | −0.243 |
| 84.5 | −6.77 | 0.05 | −6.79 | −0.275 | −0.276 |
| 85.5 | −6.43 | 0.10 | −6.42 | −0.302 | −0.296 |
| 86.5 | −6.19 | 0.08 | −6.14 | −0.327 | −0.304 |
| 87.5 | −5.96 | 0.07 | −5.94 | −0.351 | −0.323 |
| 88.5 | −5.60 | 0.14 | −5.77 | −0.375 | −0.441 |
| 89.5 | −5.68 | 0.07 | −5.51 | −0.397 | −0.363 |

**Electrons, transverse momentum near half the W boson's mass.**

| pT, GeV | all | error | SANC | weak | SANC |
|---|---|---|---|---|---|
| 37.25 | −5.00 | 0.06 | −5.08 | −0.099 | −0.100 |
| 37.75 | −6.07 | 0.06 | −6.03 | −0.101 | −0.120 |
| 38.25 | −7.35 | 0.03 | −7.33 | −0.104 | −0.113 |
| 38.75 | −9.00 | 0.03 | −9.05 | −0.107 | −0.123 |
| 39.25 | −11.69 | 0.02 | −11.66 | −0.112 | −0.133 |
| 39.75 | −15.67 | 0.03 | −15.72 | −0.122 | −0.136 |
| 40.25 | −19.69 | 0.02 | −19.65 | −0.145 | −0.167 |
| 40.75 | −19.75 | 0.03 | −19.83 | −0.180 | −0.197 |
| 41.25 | −18.23 | 0.17 | −18.25 | −0.215 | −0.218 |
| 41.75 | −17.08 | 0.25 | −16.94 | −0.246 | −0.260 |
| 42.25 | −15.84 | 0.10 | −15.90 | −0.275 | −0.265 |
| 42.75 | −15.21 | 0.06 | −15.18 | −0.302 | −0.291 |
| 43.25 | −14.46 | 0.11 | −14.51 | −0.327 | −0.377 |
| 43.75 | −13.86 | 0.18 | −13.96 | −0.351 | −0.340 |
| 44.25 | −13.42 | 0.14 | −13.56 | −0.375 | −0.361 |
| 44.75 | −13.22 | 0.19 | −13.20 | −0.397 | −0.358 |

The complete correction is negative and large above the peak, because photons take energy from the lepton and there are few leptons to replace those that are lost. For electrons it reaches −20 %.

### Densities in the MS-bar scheme

**What the photons of the quarks add when their collinear part is absorbed in MS-bar densities, in percentage points.**

|  | electron | muon |
|---|---|---|
| PQCF | 0.0246 ± 0.0005 | 0.0246 ± 0.0005 |
| SANC | 0.035 ± 0.0014 | 0.037 ± 0.0014 |

The sign and the size are right, but our number is 0.010 to 0.012 percentage points smaller than those of SANC. The paper does not describe this row in detail; it refers to a workshop [10].

## 5. How the calculation is checked

- The lowest order from random points and from fixed nodes agree within the error.
- When the energy that separates soft from hard photons is lowered from 0.0001 to 0.00001, the complete correction for muons is 3.7525 ± 0.0018 per cent instead of 3.7490 ± 0.0007. The difference is 1.8 times the combined error, so no dependence is established; an effect of up to about 0.005 percentage points is not excluded.
- Without cuts the photons that the event loop adds have a mean of zero.
- The photons of the quarks with MS-bar densities do not depend on the quarks' mass: 0.07 and 0.7 GeV give the same within the error.
- The amplitude before and after its division between quarks and lepton is conserved: with the photon's momentum in place of its polarisation it vanishes. This is part of the tests of the Rust library.
- The table of the weak correction was compared with direct values at 21 points near the resonance.
- Lean 4, a proof assistant [11], checks seven statements: the division of the photon from the W boson, the soft photons' logarithm with the correct and with the printed charge, the lepton's angle at the lowest order, the cut on the transverse momentum, the slope of the parabola, and the difference for changed densities [12]. It does not certify the integration or the loop diagrams.

One error was found on the way. Our first table had too few nodes near the resonance and was wrong by up to 0.004 percentage points there; six nodes were added.

## 6. Limitations

- This is a comparison of numbers. Agreement shows that calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- The difference of about 0.015 percentage points in the weak correction and that of about 0.01 in the MS-bar row are not explained.
- The error of our numbers comes from only eight shifts and is itself uncertain by about a quarter.
- The interpolation of the densities is inferred from the result for the lowest order.
- WINHAC and SANC themselves were not run.
- The open points have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 7. How to reproduce the results

### What you need

A Linux machine with git, curl, Erlang/OTP 27, rebar3 and Rust (cargo); rebar3 compile builds the Rust library. No SANC or WINHAC program is needed. The parton densities are a file from the LHAPDF server; they are not part of our repository.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout b5c6fbc
rebar3 compile
curl -LO https://lhapdfsets.web.cern.ch/current/MRST2004qed_proton.tar.gz
tar xzf MRST2004qed_proton.tar.gz
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**Physical input, from the paper.**

| quantity | value |
|---|---|
| energy of the two protons | 14 000 GeV |
| W boson, mass and width | 80.37399 and 2.0836 GeV, fixed width |
| Z boson, mass | 91.1876 GeV |
| Higgs boson and top quark, mass | 115 and 174 GeV |
| Fermi constant | 1.16637e-5 / GeV² |
| coupling of the photon | 1/137.03599911 |
| quark mixing, ud and cs, us and cd | 0.975, 0.222 |
| quarks u, d, s, c, b, mass | 0.06983, 0.06984, 0.15, 1.2, 4.6 GeV |
| electron, muon, tau, mass | 0.51099892 MeV, 0.105658369, 1.77699 GeV |
| parton densities, scale | MRST2004QED, member 0, MW |
| cuts | pT of lepton and neutrino above 20 GeV, pseudorapidity of the lepton below 2.5 |

**Numerical parameters.**

| quantity | value |
|---|---|
| least energy of a hard photon | 0.0001 of half the partons' energy |
| points for each shift | 8 000 000, quarks' photons 4 000 000 |
| random shifts | 8, seed 1 |
| energy of the partons | 40 to 2000 GeV |
| mass of the quarks in the MS-bar part | 0.7 GeV |

### The commands

**All results**

```sh
escript comparison/sanc/winhac.escript \
    MRST2004qed_proton/MRST2004qed_proton_0000.dat
```

This takes about ten minutes on a computer with 20 cores. The random numbers have a fixed seed, so the digits are the same in every run. The output is stored in comparison/sanc/results/winhac.md.

**One part**

```sh
escript comparison/sanc/winhac.escript \
    MRST2004qed_proton/MRST2004qed_proton_0000.dat lowest
```

The parts are lowest, bracket, muon, electron and quarks. The first two take less than a minute.

### One result in one command

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  Grid = "MRST2004qed_proton/MRST2004qed_proton_0000.dat",
  #{gmu := G, alpha := A} = pq_dy_w:lowest(#{pdf => Grid, nodes => 3}),
  io:format("Gmu ~.2f pb, alpha(0) ~.2f pb~n", [G, A]),
  halt().'
```

This prints

```sh
Gmu 5419.18 pb, alpha(0) 5039.19 pb
```

The function pq_dy_w:run gives the corrections and distributions with the same options. The option ml is the lepton's mass in GeV, pt and eta are the cuts, points the number of points for each shift, and slopes, parabola or average, the interpolation of the densities.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    winhac.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [13].

## 8. Conclusion

The results of the paper are confirmed by a calculation that shares no code with SANC or WINHAC: the lowest order within 0.02 pb out of 5419 pb, the correction with photons from the lepton within 0.002 percentage points of SANC, and the complete correction within 0.016. A difference of about 0.015 percentage points in the purely weak correction remains open. It is far below the precision of measurements. Whoever repeats the calculation should use the charge of the up quark in the second logarithm of the interference formula, and should know that the interpolation of the parton densities changes the cross section by 0.04 %.

## References

[1] D. Bardin, S. Bondarenko, S. Jadach, L. Kalinovskaya, W. Placzek. Implementation of SANC EW corrections in WINHAC Monte Carlo generator. Acta Phys.Polon.B40:75-92,2009 (2008). <https://arxiv.org/abs/0806.3822>

[2] W. Placzek, S. Jadach. Multiphoton Radiation in Leptonic W-Boson Decays. Eur.Phys.J.C29:325-339,2003 (2003). <https://arxiv.org/abs/hep-ph/0302065>

[3] C. M. C. Calame, S. Jadach, G. Montagna, O. Nicrosini, W. Placzek. Comparisons of the Monte Carlo programs HORACE and WINHAC for single-W-boson production at hadron colliders. Acta Phys.Polon. B35 (2004) 1643-1674 (2004). <https://arxiv.org/abs/hep-ph/0402235>

[4] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[5] A. Arbuzov, D. Bardin, S. Bondarenko and others. One-loop corrections to the Drell-Yan process in SANC (I). The charged current case. Eur.Phys.J.C46:407-412,2006; Erratum-ibid.C50:505,2007; Erratum-ibid.C50:505-505,2007 (2005). <https://arxiv.org/abs/hep-ph/0506110>

[6] A. Arbuzov, D. Bardin, S. Bondarenko and others. One-loop corrections to the Drell–Yan process in SANC (II). The neutral current case. Eur.Phys.J.C54:451-460,2008 (2007). <https://arxiv.org/abs/0711.0625>

[7] D. Wackeroth, W. Hollik. Electroweak Radiative Corrections to Resonant Charged Gauge Boson Production. Phys.Rev.D55:6788-6818,1997 (1996). <https://arxiv.org/abs/hep-ph/9606398>

[8] A. D. Martin, R. G. Roberts, W. J. Stirling, R. S. Thorne. Parton distributions incorporating QED contributions. Eur.Phys.J.C39:155-161,2005 (2004). <https://arxiv.org/abs/hep-ph/0411040>

[9] A. Buckley, J. Ferrando, S. Lloyd and others. LHAPDF6: parton density access in the LHC precision era. (2014). <https://arxiv.org/abs/1412.7420>

[10] C. E. Gerber, P. Murat, T. M. P. Tait and others. Tevatron-for-LHC Report: Top and Electroweak Physics. (2007). <https://arxiv.org/abs/0705.3251>

[11] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[12] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[13] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

