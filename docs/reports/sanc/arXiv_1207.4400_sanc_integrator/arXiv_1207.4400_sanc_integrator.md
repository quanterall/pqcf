# SANC's integrator for the LHC, QCD and electroweak contributions: the paper of 2012 recalculated

Quanterall · 2026-12-29  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

The paper [1] presents the integrator MCSANC with first-order QCD and electroweak corrections for the production of Z and W bosons, of a Higgs boson with a Z or W boson, and of single top quarks at the LHC. We recalculate its tables and two figures with a separate program. All ten lowest-order cross sections agree within 0.1 %. Nine of the ten QCD corrections agree with the paper's cross sections; for Z production we find 1.31 %, as the program MCFM does, and not 1.49 %. The QCD correction for antitop quarks in the t channel is printed as −4.08 %, but the paper's own cross sections give −4.98 %, and we find −4.88 %. The seven values of the paper's table 4 that we calculated agree for both charges within 0.1 %. Electroweak corrections agree for Z production, for top quarks in the s channel and, within about 0.3 percentage points, for three curves over the mass of the muon pair. They differ for W production (−0.3 % instead of −1.2 and −1.5 %) and for the t channel (−1.2 % instead of +3.6 %). The electroweak corrections for Higgs production are not compared.

**Keywords:** Drell-Yan process, W boson, Z boson, Higgs boson, single top quark, QCD corrections, electroweak corrections, MCSANC, SANC, MCFM, LHC, parton densities, PQCF, Lean 4, reproduction

## 1. Introduction

Experiments at the LHC measure many processes in which a quark and an antiquark make a W or Z boson, real or virtual. Predictions with errors of about one per cent need the first order in the strong coupling, and also the first order of the electroweak theory.

The group of SANC [2, 3, 4] combined its formulas for both in one integrator. The paper [1] shows the first results for ten processes, and compares the QCD part with the program MCFM [5]. A second paper [6] describes the published program and repeats the tables; we treat its figures in a separate report. Here we recalculate the numbers with PQCF, a program with its own formulas and its own integration.

## 2. What is compared

- **Compared**: the lowest order and the QCD correction of all ten processes (tables 1 to 3); seven of the ten pieces of the corrections for a Higgs boson with a W boson (table 4); the electroweak corrections for Z, W and single top quarks; the electroweak correction and the part of photons from the muons as functions of the mass of the muon pair (figures 2 and 3).
- **Not compared**: the electroweak corrections for a Higgs boson with a Z or W boson, and three of the four electroweak pieces of table 4. PQCF has no loop diagrams for a quark, an antiquark, a Higgs boson and a W boson. Such corrections are known from [7].

## 3. Method

### QCD corrections

For Z, W, H Z and H W the gluons couple only to the incoming quarks. The correction is then the known one of the Drell-Yan process, an integral over the parton densities with fixed functions. The same is true for the part of the initial state in the s channel of single top quarks. The part of the final state, a top quark and an anti-b, is taken from our report on [8] and its companion for gluons, for quarks at 17 energies.

In the t channel gluons couple to two separate quark lines. The part with quarks uses events with a gluon at fixed energies. The part with a gluon in the initial state is new: a loop of events for g u → t b̄ d, g d̄ → t b̄ ū and g b → t d ū. The gluon makes a pair of quarks, and where these are parallel to it, the MS-bar subtraction is made. All parts are tables over the energy, folded with the densities. Calculations of this kind are known since [9, 10].

### Electroweak corrections

Z and W: the event loops of our report on [11]. Single top quarks: the corrections for quarks at 13 energies of our report on [8], folded with the densities. Photons parallel to an incoming quark are subtracted in the MS-bar scheme. The Fermi constant is the coupling, so that 2 Δr, 5.96 %, is subtracted from the correction with α(0).

### The figures

The curves are lines with coordinates in the figure files, one step for each of 25 bins from 66 to 116 GeV. The scale is taken from the tick marks of the axes. The paper does not state the cuts of these figures; we use those of the tables, at 7 TeV, and the densities at the mass of the Z boson.

## 4. Results

### Lowest order and QCD

**Cross sections in pb and QCD corrections in per cent of the lowest order. MCFM: the values that the paper gives for this program.**

| process | lowest order | paper | quarks | with a gluon | correction | paper | with correction | paper | MCFM |
|---|---|---|---|---|---|---|---|---|---|
| Z | 3339.4 | 3338(1) | 33.38 | −32.08 | 1.31 | 1.49(3) | 3383.0 | 3388(2) | 3382(1) |
| W+ | 10697.1 | 10696(1) | 29.63 | −14.98 | 14.65 | 14.66(1) | 12263.7 | 12263(4) | 12260(1) |
| W− | 7981.6 | 7981(1) | 30.19 | −16.83 | 13.36 | 13.35(3) | 9047.8 | 9045(4) | 9041(5) |
| H Z | 0.8294 | 0.8291(1) | 24.48 | −7.68 | 16.80 | 16.81(3) | 0.9687 | 0.9685(3) | 0.9686(1) |
| H W+ | 0.9281 | 0.9277(1) | 24.06 | −6.59 | 17.47 | 17.47(3) | 1.0902 | 1.0897(3) | 1.0901(2) |
| H W− | 0.5887 | 0.5883(1) | 24.81 | −8.08 | 16.73 | 16.72(5) | 0.6871 | 0.6866(3) | 0.6870(1) |

The lowest order for W production agrees only if the least mass of the lepton pair, 20 GeV, is not applied: we integrate from 2 GeV. With this cut it is 0.3 % smaller.

**Z production.** The papers' 3388(2) pb and 1.49(3) % are 0.2 percentage points higher than PQCF and MCFM, which agree with each other. The effect is small, because two large parts cancel here, +33.4 % and −32.1 %.

**Single top quarks in the s channel.**

| process | lowest order | paper | initial state | final state | correction | paper | with correction | paper | MCFM |
|---|---|---|---|---|---|---|---|---|---|
| top, s channel | 5.135 | 5.134(1) | 18.58 | 16.22 | 34.80 | 34.79(5) | 6.922 | 6.921(2) | 6.923(2) |
| antitop, s channel | 3.206 | 3.205(1) | 17.89 | 16.62 | 34.51 | 34.56(8) | 4.312 | 4.313(2) | 4.309(1) |

**Single top quarks in the t channel. Quarks: gluons in the final state; the other two parts have a gluon in the initial state.**

| process | lowest order | paper | quarks | gluon, top line | gluon, light line | correction | paper | with correction | paper | MCFM |
|---|---|---|---|---|---|---|---|---|---|---|
| top, t channel | 158.827 | 158.73(2) | 10.61 | −10.51 | −4.20 | −4.11 | −4.17(6) | 152.304 | 152.13(9) | 152.07(14) |
| antitop, t channel | 95.214 | 95.18(2) | 12.49 | −10.37 | −7.01 | −4.88 | −4.08(8) | 90.563 | 90.44(7) | 90.50(8) |

**A misprint.** The correction for antitop quarks in the t channel is given as −4.08(8) %. The cross sections in the same table, 95.18(2) and 90.44(7) pb, give −4.98 %, those of MCFM −5.01 %, and PQCF −4.88 %. The Lean 4 certificate contains the proof that the two cross sections with their errors allow only values between −5.1 and −4.8 %. The second paper repeats the number.

### The pieces of the correction

**Pieces of the first order for a Higgs and a W boson, for a quark mass of 0.066 GeV and gluons softer than 0.0001 of half the energy.**

| piece |  | H W+ | paper | H W− | paper |
|---|---|---|---|---|---|
| id0 | lowest order | 0.9281 | 0.9277 | 0.5887 | 0.5883 |
| id1 | QCD, subtraction, quarks | 0.6920 | 0.6916 | 0.4862 | 0.4860 |
| id3 | QCD, virtual and soft | −10.9262 | −10.9233 | −6.9159 | −6.9139 |
| id4 | QCD, hard gluon | 10.4576 | 10.4547 | 6.5757 | 6.5737 |
| id5 | QCD, subtraction, gluon | −0.9720 | −0.9717 | −0.6734 | −0.6733 |
| id6 | QCD, gluon and quark | 0.9108 | 0.9107 | 0.6259 | 0.6258 |
| photons | electroweak, subtraction | 0.0100 | 0.0100 | 0.0070 | 0.0070 |

Single pieces are more than ten times larger than the cross section and depend on the chosen quark mass and gluon energy. All agree within 0.1 %, which is also the difference of the lowest orders.

### Electroweak corrections

**Electroweak corrections for Z and W production.**

| process | lowest order, pb | weak | complete | paper |
|---|---|---|---|---|
| Z | 3339.3 ± 0.0 | 1.28 | 0.227 ± 0.003 | 0.22(1) |
| W+ | 10661.8 ± 0.1 | −0.08 | −0.272 ± 0.002 | −1.23(1) |
| W− | 7951.6 ± 0.0 | −0.08 | −0.257 ± 0.002 | −1.49(1) |

The Z boson agrees. **W production differs.** PQCF gives −0.27 % for W+ and −0.26 % for W−, the papers −1.23(1) % and −1.49(1) %. We calculated this correction in two ways: with events, and with the correction for quarks at 48 fixed energies, folded with the densities. The second way gives −0.27 % and −0.26 %. The lowest orders agree. The same event program agrees within 0.03 percentage points with the later paper on MCSANC [1, 11], which uses other cuts and densities. We found no choice of input that gives the numbers of the table. Without the subtraction of photons parallel to the quarks the result would be −1.08 % and −1.12 %, which does not fit either.

**Electroweak corrections for single top quarks.**

| process | with α(0) | with the Fermi constant | paper |
|---|---|---|---|
| top, s channel | 3.77 | −2.19 | −2.18(1) |
| antitop, s channel | 3.94 | −2.02 | −2.02(2) |
| top, t channel | 4.70 | −1.25 | 3.59(3) |
| antitop, t channel | 4.73 | −1.22 | 3.66(5) |

The s channel agrees within the errors. **The t channel differs.** PQCF gives −1.25 % and −1.22 %, the papers +3.59(3) % and +3.66(5) %. This is not new: in our report on SANC's paper about single top quarks [8] the corrections for quarks at fixed energies differ in this channel, and only there. If we take that paper's numbers at three energies, interpolate the difference and fold it with the densities, we get +3.96 % and +3.98 %, close to the values here. The cause is therefore in the calculation for quarks, not in the integration over the densities. In the earlier report we give the reasons why we think that PQCF's values are right: the box diagrams follow the known law for high energies, and an independent calculation [12] also finds that electroweak corrections lower this cross section.

### The curves

**Differences between PQCF and the paper.**

| curve | bins | mean difference | root of the mean square | largest | our error |
|---|---|---|---|---|---|
| 7 TeV, mass: complete electroweak | 25 | 0.10 | 0.32 | 0.73 | 0.15 |
| 7 TeV, mass: photons from the leptons | 25 | 0.04 | 0.08 | 0.16 | 0.03 |
| 7 TeV, mass: difference | 25 | 0.05 | 0.30 | 0.63 | 0.15 |

The correction changes from +92 % below the resonance to −19 % just above it, because photons take energy from the muons. The part of the photons from the muons is the largest, and it agrees to 0.1 percentage points. The rest, which is the subject of figure 3, is between −1.3 and +4.7 %. Here the root of the mean square of the difference is 0.3 percentage points and the largest difference 0.6. This is more than our statistical error in some bins, for example 0.4 at 87 GeV with an error of 0.03; we have not found the reason.

**The complete electroweak correction less the part of photons from the muons, over the mass of the pair. Every second bin.**

| GeV | PQCF | error | paper |
|---|---|---|---|
| 67.00 | 4.32 | 0.27 | 4.67 |
| 71.00 | 3.67 | 0.11 | 3.82 |
| 75.00 | 3.12 | 0.19 | 2.88 |
| 79.00 | 1.87 | 0.15 | 1.81 |
| 83.00 | 1.09 | 0.08 | 0.86 |
| 87.00 | 0.50 | 0.03 | 0.10 |
| 91.00 | −0.24 | 0.00 | −0.44 |
| 95.00 | −0.86 | 0.02 | −0.84 |
| 99.00 | −0.90 | 0.12 | −1.12 |
| 103.00 | −1.53 | 0.14 | −1.24 |
| 107.00 | −1.62 | 0.20 | −1.29 |
| 111.00 | −1.63 | 0.32 | −1.34 |
| 115.00 | −0.56 | 0.26 | −1.19 |

## 5. How the calculation is checked

- The inclusive QCD corrections come from integrals over known formulas. For Z production, events with gluons give the same result: the test in our repository compares both, and at 14 TeV three runs with independent starts of the random numbers give 1.307, 1.304 and 1.298 %, each with an error of 0.01, against 1.31 %.
- In the process with a gluon that splits into quarks, the small mass of these quarks drops out after the subtraction. This and the conservation of the gluon's current are tests in our repository.
- The dependence on the quark mass of this process is the known logarithm, which a test in the Rust library compares with an integral.
- For the t channel, the masses of the light quarks and the least energy of a gluon were changed by factors of 3 to 5; the results did not change within the errors.
- The lowest orders of single top quarks agree among three modules that were written separately.
- Lean 4, a proof assistant [13], checks seven statements, among them the integral of the matrix element in the s channel, the integral of the splitting function, the sum of the pieces of table 4 of [1] and the range that the cross sections allow for the antitop correction [14]. It does not certify the numerical integration.

## 6. Limitations

- This is a comparison of numbers. Agreement shows that calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- The electroweak corrections for a Higgs boson with a Z or W boson are not calculated here.
- We do not know the reason for the differences in the electroweak corrections for W production and for the t channel. Our statement that PQCF's values are right rests on our own checks.
- The open points have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 7. How to reproduce the results

### What you need

A Linux machine with git, curl, Erlang/OTP 27, rebar3 and Rust (cargo); rebar3 compile builds the Rust library. No SANC program is needed. The parton densities CT10 [15] are files in the format of LHAPDF [16] from its server; they are not part of our repository.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout a769101
rebar3 compile
curl -LO https://lhapdfsets.web.cern.ch/current/CT10.tar.gz
tar xzf CT10.tar.gz CT10/CT10_0000.dat CT10/CT10.info
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**Physical input.**

| quantity | value |
|---|---|
| collider | proton and proton, 14 TeV; 7 TeV for the figures of arXiv:1207.4400 |
| 1/α(0), Fermi constant | 137.035999679, 1.16637e-5 / GeV² |
| W boson, mass and width | 80.399 and 2.085 GeV |
| Z boson, mass and width | 91.1876 and 2.4952 GeV |
| Higgs boson, top quark | 120 and 172.9 GeV |
| b, c, s quark | 4.67, 1.2 and 0.15 GeV |
| u, d quark | 0.066 GeV |
| electron, muon, tau | 0.51099891 MeV, 0.105658367 and 1.77682 GeV |
| quark mixing: ud, us, cd, cs | 0.9738, 0.2272, 0.2271, 0.9730; tb: 1 |
| strong coupling | table in CT10.info; 0.1180 at the mass of the Z boson |
| parton densities | CT10, member 0 |
| scale of densities and coupling | mass of the Z or W boson; sum of the masses of the Higgs and the other boson; mass of the top quark |
| cuts, lepton pairs | mass above 20 GeV (Z), both pT above 0.1 GeV |

**Numerical parameters.**

| quantity | value |
|---|---|
| least energy of a hard photon or gluon | 0.0001 of half the energy of the quarks |
| mass of the quarks in the radiation | photons 0.7 GeV (Z) and 0.066 GeV (W); gluons 0.1 GeV (Z), 0.3 GeV for b and 0.05 GeV for light quarks (single top) |
| mass of the quarks from a gluon, single top | 0.1 GeV |
| single top quarks, points for each shift | 5 000 000 with a quark, 200 000 with a gluon in the initial state |
| Z and W, points for each shift | totals 1 000 000, figures 2 000 000, QCD 3 times 1 000 000 with the seeds 1, 101 and 201 |
| random shifts | 8 |

### The commands

**All results**

```sh
escript comparison/sanc/mcsanc.escript CT10
```

The random numbers have a fixed seed, so the digits are the same in every run. The output is stored in comparison/sanc/results/mcsanc.md. An earlier version of this report used the seeds 1, 2 and 3 for the QCD runs at 14 TeV, which shared starts, so that these runs were not independent. The conclusions are the same.

**One part**

```sh
escript comparison/sanc/mcsanc.escript CT10 totals
```

**The parts, with the time on a computer with 20 cores that also does other work.**

| part | content | time |
|---|---|---|
| totals | Z, W and Higgs with Z or W, lowest order and QCD | 5 seconds |
| pieces | table 4 of arXiv:1207.4400 | 2 seconds |
| top_qcd | single top quarks, QCD | 13 minutes |
| top_weak | single top quarks, electroweak | 13 minutes |
| weak | Z and W, electroweak | 16 minutes |
| figures | the curves of both papers | 31 minutes |

### One result in one command

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  #{born := B, delta := D} = pq_hadron:cross({hw, 1},
      #{pdf => "CT10/CT10_0000.dat", info => "CT10/CT10.info"}),
  io:format("~.4f pb, QCD ~.2f per cent~n", [B, 100 * D]),
  halt().'
```

This prints

```sh
0.9281 pb, QCD 17.47 per cent
```

This is the production of a Higgs boson with a W boson of positive charge: 0.9277(1) pb and 17.47(3) % in the paper. Other processes are z, {w, 1}, {w, -1}, hz, {hw, -1}, {top_s, 1} and {top_s, -1}; the number is the charge of the W boson, or 1 for top and -1 for antitop quarks. For {top_s, _} the result is only the part of the initial state.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    mcsanc.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [17].

## 8. Conclusion

The integrator's QCD part is confirmed: all cross sections agree, with a small exception for Z production, where MCFM and PQCF agree with each other. One percentage in the tables is a misprint. The electroweak part is confirmed for Z production, in the total and as a function of the mass, and for the s channel of single top quarks. For W production and for the t channel the published corrections should be checked by the authors.

## References

[1] D. Bardin, S. Bondarenko, P. Christova and others. SANC integrator in the progress: QCD and EW contributions. (2012). <https://arxiv.org/abs/1207.4400>

[2] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[3] A. Arbuzov, D. Bardin, S. Bondarenko and others. One-loop corrections to the Drell-Yan process in SANC (I). The charged current case. Eur.Phys.J.C46:407-412,2006; Erratum-ibid.C50:505,2007; Erratum-ibid.C50:505-505,2007 (2005). <https://arxiv.org/abs/hep-ph/0506110>

[4] A. Arbuzov, D. Bardin, S. Bondarenko and others. One-loop corrections to the Drell–Yan process in SANC (II). The neutral current case. Eur.Phys.J.C54:451-460,2008 (2007). <https://arxiv.org/abs/0711.0625>

[5] J. M. Campbell, R. K. Ellis. MCFM for the Tevatron and the LHC. Nucl.Phys.Proc.Suppl.205-206:10-15,2010 (2010). <https://arxiv.org/abs/1007.3492>

[6] S. G. Bondarenko, A. A. Sapronov. NLO EW and QCD proton-proton cross section calculations with mcsanc-v1.01. Comput.Phys.Commun. 184 (2013) 2343-2350 (2013). <https://arxiv.org/abs/1301.3687>

[7] M. L. Ciccolini, S. Dittmaier, M. Krämer. Electroweak Radiative Corrections to Associated WH and ZH Production at Hadron Colliders. Phys.Rev. D68 (2003) 073003 (2003). <https://arxiv.org/abs/hep-ph/0306234>

[8] D. Bardin, S. Bondarenko, L. Kalinovskaya, V. Kolesnikov, W. von Schlippe. Electroweak Radiative Corrections to Single-top Production. Eur. Phys. J. C 71, 1533 (2011). <https://arxiv.org/abs/1008.1859>

[9] T. Stelzer, Z. Sullivan, S. Willenbrock. Single-Top-Quark Production via W-Gluon Fusion at Next-to-Leading Order. Phys.Rev. D56 (1997) 5919-5927 (1997). <https://arxiv.org/abs/hep-ph/9705398>

[10] B. W. Harris, E. Laenen, L. Phaf, Z. Sullivan, S. Weinzierl. The fully differential single-top-quark cross section in next-to-leading order QCD. Phys. Rev. D 66, 054024 (2002). <https://arxiv.org/abs/hep-ph/0207055>

[11] S. Bondarenko, Y. Dydyshka, L. Kalinovskaya, R. Sadykov, V. Yermolchyk. Hadron-hadron collision mode in ReneSANCe-v1.3.0. arXiv preprint (2022). <https://arxiv.org/abs/2207.04332>

[12] R. Frederix, D. Pagani, I. Tsinikos. Precise predictions for single-top production: the impact of EW corrections and QCD shower on the t-channel signature. (2019). <https://arxiv.org/abs/1907.12586>

[13] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[14] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[15] H.-L. Lai, M. Guzzi, J. Huston and others. New parton distributions for collider physics. Phys.Rev.D82:074024,2010 (2010). <https://arxiv.org/abs/1007.2241>

[16] A. Buckley, J. Ferrando, S. Lloyd and others. LHAPDF6: parton density access in the LHC precision era. (2014). <https://arxiv.org/abs/1412.7420>

[17] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

