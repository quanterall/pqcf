# The program mcsanc 1.01 for the LHC: tables and figures recalculated

Quanterall · 2026-12-29  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

The paper [1] describes the program mcsanc 1.01 for cross sections at the LHC with first-order QCD and electroweak corrections, and tests it against the program MCFM. We recalculate its tables and the figures for Z production with a separate program. Five curves agree: the QCD correction, and the QCD and electroweak corrections together, over the mass of the muon pair, and the electroweak and QCD corrections and the lowest order over the transverse momentum of a muon. For the transverse momentum this holds only if the paper's bins begin about 0.14 GeV higher than the axis says. The tables are those of an earlier paper [2]. All lowest-order cross sections and nine of ten QCD corrections agree; for Z production PQCF and MCFM agree with each other. The QCD correction for antitop quarks in the t channel is misprinted, −4.08 % instead of −4.98 %. The electroweak corrections agree for the Z boson and for top quarks in the s channel, and differ for the W boson and in the t channel. Those for Higgs production are not compared.

**Keywords:** Drell-Yan process, W boson, Z boson, Higgs boson, single top quark, QCD corrections, electroweak corrections, mcsanc, SANC, MCFM, LHC, distributions, PQCF, Lean 4, reproduction

## 1. Introduction

A program that is given to the public needs tests that others can repeat. The paper [1] describes mcsanc 1.01, the integrator of the SANC group [3, 4] for processes at the LHC, and gives such tests: tables of total cross sections, which are the same as in [2], and curves for the production of a Z boson or a virtual photon that becomes a muon pair. The program MCFM [5] is the reference for the QCD part.

This report recalculates both with PQCF. The totals, with the method for single top quarks and the pieces of the corrections, are described in our report on [2]. Here the curves are the main subject.

## 2. What is compared

- **Compared**: the corrections of Z production at 14 TeV as functions of the mass of the muon pair from 20 to 120 GeV and of the transverse momentum of the positive muon from 25 to 50 GeV, each in 50 bins; the lowest order over the transverse momentum; the total cross sections of ten processes with QCD corrections, and seven electroweak corrections.
- **Not compared**: the electroweak corrections for a Higgs boson with a Z or W boson [6]; the speed of the program; the curves over the negative muon's transverse momentum, which the paper uses for the comparison with MCFM. Without cuts on the direction they are nearly the same as those of the positive muon.

## 3. Method

### Curves with gluons

Each event with a gluon from a quark is combined with a second one without the gluon, which has the opposite weight and the same mass of the muon pair. The sum of these second events is known in closed form and is added again. The process with a gluon in the initial state is subtracted in the MS-bar scheme. The method is that of our report on [7]. Two things are new here: the results are distributions, and the scale of the densities is fixed at the mass of the Z boson. The program contained tables that began at a mass of 30 GeV; for a fixed scale and masses from 20 GeV this gave a total that was 0.6 percentage points too low. The comparison with the inclusive formula showed this error, and it is corrected.

### Electroweak corrections

All one-loop diagrams, and photons from quarks and muons with the complete matrix element. A photon is never combined with a muon. The Fermi constant is the coupling.

### Reading the figures

The curves are lines with coordinates in the figure files. The scale is taken from the tick marks. One unit is 0.14 percentage points for the curves over the mass and 0.6 for those over the transverse momentum.

The figure with both corrections has two lines that can be read. One is equal to the QCD correction of the comparison with MCFM. The other differs from it by our electroweak correction, so that it must be the sum of both.

## 4. Results

### The curves

**Differences between PQCF and the paper. The first three rows belong to the figures of the earlier paper.**

| curve | bins | mean difference | root of the mean square | largest | our error |
|---|---|---|---|---|---|
| 7 TeV, mass: complete electroweak | 25 | 0.10 | 0.32 | 0.73 | 0.15 |
| 7 TeV, mass: photons from the leptons | 25 | 0.04 | 0.08 | 0.16 | 0.03 |
| 7 TeV, mass: difference | 25 | 0.05 | 0.30 | 0.63 | 0.15 |
| 14 TeV, mass: QCD | 50 | 0.06 | 0.61 | 2.11 | 0.07 |
| 14 TeV, mass: QCD and electroweak | 50 | −0.17 | 1.01 | 2.00 | 0.14 |
| 14 TeV, pT: electroweak | 50 | −0.09 | 0.24 | 0.55 | 0.15 |
| 14 TeV, pT: QCD | 50 | −0.16 | 2.91 | 13.46 | 1.60 |

**QCD correction over the mass of the muon pair. Every third bin.**

| GeV | PQCF | error | paper |
|---|---|---|---|
| 21.00 | −20.71 | 0.03 | −20.28 |
| 27.00 | −13.23 | 0.05 | −12.83 |
| 33.00 | −7.65 | 0.06 | −7.59 |
| 39.00 | −3.25 | 0.07 | −3.31 |
| 45.00 | 0.11 | 0.07 | 0.55 |
| 51.00 | 2.88 | 0.09 | 3.31 |
| 57.00 | 5.43 | 0.11 | 5.52 |
| 63.00 | 7.37 | 0.07 | 6.90 |
| 69.00 | 9.04 | 0.11 | 8.14 |
| 75.00 | 10.51 | 0.08 | 10.90 |
| 81.00 | 11.89 | 0.05 | 12.14 |
| 87.00 | 13.07 | 0.01 | 12.97 |
| 93.00 | 14.14 | 0.01 | 14.07 |
| 99.00 | 15.16 | 0.03 | 15.31 |
| 105.00 | 16.17 | 0.08 | 15.72 |
| 111.00 | 16.90 | 0.11 | 16.28 |
| 117.00 | 17.65 | 0.10 | 18.76 |

The published curve has steps of 0.14 percentage points and visible fluctuations from bin to bin; our statistical error is 0.07 in the mean. The root of the mean square of the difference is 0.6.

**QCD and electroweak corrections together. Every third bin.**

| GeV | PQCF | error | paper |
|---|---|---|---|
| 21.00 | −20.07 | 0.04 | −19.59 |
| 27.00 | −12.02 | 0.08 | −11.59 |
| 33.00 | −5.13 | 0.07 | −4.97 |
| 39.00 | 1.48 | 0.13 | 1.52 |
| 45.00 | 9.36 | 0.12 | 9.52 |
| 51.00 | 20.14 | 0.20 | 20.55 |
| 57.00 | 36.34 | 0.17 | 37.52 |
| 63.00 | 59.08 | 0.22 | 59.45 |
| 69.00 | 85.15 | 0.16 | 87.03 |
| 75.00 | 104.32 | 0.30 | 104.70 |
| 81.00 | 97.13 | 0.19 | 98.48 |
| 87.00 | 49.33 | 0.02 | 49.52 |
| 93.00 | −4.95 | 0.01 | −5.10 |
| 99.00 | 1.60 | 0.05 | 1.79 |
| 105.00 | 4.80 | 0.22 | 3.31 |
| 111.00 | 6.78 | 0.16 | 8.69 |
| 117.00 | 8.32 | 0.19 | 10.21 |

For the sum the root of the mean square is 1.0 and the mean difference −0.2 percentage points. Below the resonance the electroweak part is large, up to +94 % at 77 GeV, because photons move events from the resonance to lower masses.

### The transverse momentum

The lowest order has a sharp edge at half the mass of the Z boson, 45.6 GeV. Here a small shift of the bins changes the numbers strongly. With bins from 25 to 50 GeV our lowest order differs from the paper's by up to 17 %, although the total is the same. We checked our events with an integral, which agrees to four digits. The paper's numbers agree with bins that begin about 0.14 GeV higher, with a root of the mean square of 0.5 %. The curve of MCFM in the same figure has the same shift, so that it belongs to the histograms and not to the physics. We do not know its origin, and use shifted bins for the curves over the transverse momentum.

**Lowest order over the transverse momentum of the positive muon. The paper shows the cross section with electroweak corrections, which is divided by 1 plus the correction here. Every third bin.**

| GeV | PQCF | paper |
|---|---|---|
| 25.39 | 39.67 | 39.55 |
| 26.89 | 40.58 | 40.44 |
| 28.39 | 41.86 | 41.89 |
| 29.89 | 43.43 | 43.38 |
| 31.39 | 45.33 | 45.15 |
| 32.89 | 47.55 | 47.41 |
| 34.39 | 50.15 | 49.97 |
| 35.89 | 53.25 | 53.15 |
| 37.39 | 57.04 | 56.68 |
| 38.89 | 61.90 | 61.88 |
| 40.39 | 68.57 | 68.21 |
| 41.89 | 78.79 | 78.45 |
| 43.39 | 97.20 | 96.73 |
| 44.89 | 137.46 | 136.83 |
| 46.39 | 45.92 | 45.96 |
| 47.89 | 11.53 | 11.52 |
| 49.39 | 5.43 | 5.40 |

**Electroweak correction over the transverse momentum. Every third bin.**

| GeV | PQCF | error | paper |
|---|---|---|---|
| 25.39 | 3.37 | 0.15 | 3.14 |
| 26.89 | 2.59 | 0.19 | 3.14 |
| 28.39 | 2.65 | 0.22 | 2.51 |
| 29.89 | 2.10 | 0.22 | 2.51 |
| 31.39 | 1.87 | 0.13 | 1.88 |
| 32.89 | 1.94 | 0.16 | 1.88 |
| 34.39 | 1.31 | 0.16 | 1.26 |
| 35.89 | 0.75 | 0.22 | 1.26 |
| 37.39 | 0.36 | 0.16 | 0.63 |
| 38.89 | −0.46 | 0.13 | −0.63 |
| 40.39 | −1.00 | 0.09 | −0.63 |
| 41.89 | −2.08 | 0.10 | −1.88 |
| 43.39 | −4.05 | 0.09 | −3.77 |
| 44.89 | −9.05 | 0.06 | −8.79 |
| 46.39 | −12.08 | 0.05 | −11.93 |
| 47.89 | −8.34 | 0.29 | −8.16 |
| 49.39 | −6.44 | 0.28 | −6.28 |

**QCD correction over the transverse momentum. Every third bin.**

| GeV | PQCF | error | paper |
|---|---|---|---|
| 25.39 | 17.38 | 1.38 | 20.10 |
| 26.89 | 19.59 | 1.09 | 17.60 |
| 28.39 | 17.92 | 1.72 | 18.20 |
| 29.89 | 18.14 | 1.49 | 18.20 |
| 31.39 | 14.34 | 1.80 | 16.90 |
| 32.89 | 17.60 | 1.56 | 15.70 |
| 34.39 | 14.72 | 1.32 | 14.40 |
| 35.89 | 13.25 | 1.52 | 14.40 |
| 37.39 | 14.82 | 1.37 | 12.60 |
| 38.89 | 10.55 | 1.01 | 10.70 |
| 40.39 | 6.20 | 1.24 | 6.30 |
| 41.89 | −1.78 | 1.04 | 0.00 |
| 43.39 | −14.54 | 1.26 | −15.10 |
| 44.89 | −60.49 | 0.44 | −59.60 |
| 46.39 | 67.78 | 1.50 | 69.10 |
| 47.89 | 298.68 | 2.22 | 293.20 |
| 49.39 | 436.66 | 4.09 | 423.20 |

The QCD correction changes from −76 % to more than +400 % within 5 GeV. At the edge, the first order alone is not a good description of nature, but it is a sharp test of two programs. The root of the mean square of the difference is 2.9 percentage points for the QCD correction, with a mean statistical error of 1.6, and 0.24 for the electroweak correction. The largest differences of the QCD correction are above 47 GeV, where it is largest; the greatest is 13 points at 49.4 GeV, with a correction of 437 % and an error of 4. A repeat with other starts of the random numbers gives 441 ± 5 % there, so this difference is probably not a fluctuation of ours; we have not found the reason.

### The total cross sections

**Cross sections in pb and QCD corrections in per cent of the lowest order.**

| process | lowest order | paper | quarks | with a gluon | correction | paper | with correction | paper | MCFM |
|---|---|---|---|---|---|---|---|---|---|
| Z | 3339.4 | 3338(1) | 33.38 | −32.08 | 1.31 | 1.49(3) | 3383.0 | 3388(2) | 3382(1) |
| W+ | 10697.1 | 10696(1) | 29.63 | −14.98 | 14.65 | 14.66(1) | 12263.7 | 12263(4) | 12260(1) |
| W− | 7981.6 | 7981(1) | 30.19 | −16.83 | 13.36 | 13.35(3) | 9047.8 | 9045(4) | 9041(5) |
| H Z | 0.8294 | 0.8291(1) | 24.48 | −7.68 | 16.80 | 16.81(3) | 0.9687 | 0.9685(3) | 0.9686(1) |
| H W+ | 0.9281 | 0.9277(1) | 24.06 | −6.59 | 17.47 | 17.47(3) | 1.0902 | 1.0897(3) | 1.0901(2) |
| H W− | 0.5887 | 0.5883(1) | 24.81 | −8.08 | 16.73 | 16.72(5) | 0.6871 | 0.6866(3) | 0.6870(1) |

**Single top quarks in the s channel.**

| process | lowest order | paper | initial state | final state | correction | paper | with correction | paper | MCFM |
|---|---|---|---|---|---|---|---|---|---|
| top, s channel | 5.135 | 5.134(1) | 18.58 | 16.22 | 34.80 | 34.79(5) | 6.922 | 6.921(2) | 6.923(2) |
| antitop, s channel | 3.206 | 3.205(1) | 17.89 | 16.62 | 34.51 | 34.56(8) | 4.312 | 4.313(2) | 4.309(1) |

**Single top quarks in the t channel.**

| process | lowest order | paper | quarks | gluon, top line | gluon, light line | correction | paper | with correction | paper | MCFM |
|---|---|---|---|---|---|---|---|---|---|---|
| top, t channel | 158.827 | 158.73(2) | 10.61 | −10.51 | −4.20 | −4.11 | −4.17(6) | 152.304 | 152.13(9) | 152.07(14) |
| antitop, t channel | 95.214 | 95.18(2) | 12.49 | −10.37 | −7.01 | −4.88 | −4.08(8) | 90.563 | 90.44(7) | 90.50(8) |

Two points need attention. The QCD correction for Z production is 1.31 % in PQCF and 1.32 % from MCFM's cross section, not 1.49(3) %. And the −4.08(8) % for antitop quarks in the t channel is a misprint: the cross sections of the table give −4.98 %.

**Electroweak corrections for Z and W production.**

| process | lowest order, pb | weak | complete | paper |
|---|---|---|---|---|
| Z | 3339.3 ± 0.0 | 1.28 | 0.227 ± 0.003 | 0.22(1) |
| W+ | 10661.8 ± 0.1 | −0.08 | −0.272 ± 0.002 | −1.23(1) |
| W− | 7951.6 ± 0.0 | −0.08 | −0.257 ± 0.002 | −1.49(1) |

**W production differs.** PQCF gives −0.27 % for W+ and −0.26 % for W−, the papers −1.23(1) % and −1.49(1) %. We calculated this correction in two ways: with events, and with the correction for quarks at 48 fixed energies, folded with the densities. The second way gives −0.27 % and −0.26 %. The lowest orders agree. The same event program agrees within 0.03 percentage points with the later paper on MCSANC [2, 7], which uses other cuts and densities. We found no choice of input that gives the numbers of the table. Without the subtraction of photons parallel to the quarks the result would be −1.08 % and −1.12 %, which does not fit either.

**Electroweak corrections for single top quarks.**

| process | with α(0) | with the Fermi constant | paper |
|---|---|---|---|
| top, s channel | 3.77 | −2.19 | −2.18(1) |
| antitop, s channel | 3.94 | −2.02 | −2.02(2) |
| top, t channel | 4.70 | −1.25 | 3.59(3) |
| antitop, t channel | 4.73 | −1.22 | 3.66(5) |

**The t channel differs.** PQCF gives −1.25 % and −1.22 %, the papers +3.59(3) % and +3.66(5) %. This is not new: in our report on SANC's paper about single top quarks [8] the corrections for quarks at fixed energies differ in this channel, and only there. If we take that paper's numbers at three energies, interpolate the difference and fold it with the densities, we get +3.96 % and +3.98 %, close to the values here. The cause is therefore in the calculation for quarks, not in the integration over the densities. In the earlier report we give the reasons why we think that PQCF's values are right: the box diagrams follow the known law for high energies, and an independent calculation [9] also finds that electroweak corrections lower this cross section.

## 5. How the calculation is checked

- The inclusive QCD corrections come from integrals over known formulas. For Z production, events with gluons give the same result: the test in our repository compares both, and at 14 TeV three runs with independent starts of the random numbers give 1.307, 1.304 and 1.298 %, each with an error of 0.01, against 1.31 %.
- In the process with a gluon that splits into quarks, the small mass of these quarks drops out after the subtraction. This and the conservation of the gluon's current are tests in our repository.
- The dependence on the quark mass of this process is the known logarithm, which a test in the Rust library compares with an integral.
- For the t channel, the masses of the light quarks and the least energy of a gluon were changed by factors of 3 to 5; the results did not change within the errors.
- The lowest orders of single top quarks agree among three modules that were written separately.
- Lean 4, a proof assistant [10], checks seven statements, among them the integral of the matrix element in the s channel, the integral of the splitting function, the sum of the pieces of table 4 of [2] and the range that the cross sections allow for the antitop correction [11]. It does not certify the numerical integration.

## 6. Limitations

- This is a comparison of numbers. Agreement shows that calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- The electroweak corrections for a Higgs boson with a Z or W boson are not calculated here.
- We do not know the reason for the differences in the electroweak corrections for W production and for the t channel. Our statement that PQCF's values are right rests on our own checks.
- The open points have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 7. How to reproduce the results

### What you need

A Linux machine with git, curl, Erlang/OTP 27, rebar3 and Rust (cargo); rebar3 compile builds the Rust library. No SANC program is needed. The parton densities CT10 [12] are files in the format of LHAPDF [13] from its server; they are not part of our repository.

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

The random numbers have a fixed seed, so the digits are the same in every run. The output is stored in comparison/sanc/results/mcsanc.md. An earlier version of this report used the seeds 1, 2 and 3 for the QCD curves, which shared starts, so that the errors of these curves were given too small by a factor of 1.35. The conclusions are the same.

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

The script, the published values and the stored output are in the folder comparison/sanc [14].

## 8. Conclusion

The curves of mcsanc for Z production, with QCD and electroweak corrections, are confirmed by a calculation with other formulas, over a range where the corrections change between −20 % and more than +100 %. Users who compare with the curves over the transverse momentum should take care of the position of the bins. In the tables, one percentage is a misprint, and the electroweak corrections for W production and for the t channel of single top quarks should be checked by the authors.

## References

[1] S. G. Bondarenko, A. A. Sapronov. NLO EW and QCD proton-proton cross section calculations with mcsanc-v1.01. Comput.Phys.Commun. 184 (2013) 2343-2350 (2013). <https://arxiv.org/abs/1301.3687>

[2] D. Bardin, S. Bondarenko, P. Christova and others. SANC integrator in the progress: QCD and EW contributions. (2012). <https://arxiv.org/abs/1207.4400>

[3] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[4] A. Arbuzov, D. Bardin, S. Bondarenko and others. One-loop corrections to the Drell–Yan process in SANC (II). The neutral current case. Eur.Phys.J.C54:451-460,2008 (2007). <https://arxiv.org/abs/0711.0625>

[5] J. M. Campbell, R. K. Ellis. MCFM for the Tevatron and the LHC. Nucl.Phys.Proc.Suppl.205-206:10-15,2010 (2010). <https://arxiv.org/abs/1007.3492>

[6] M. L. Ciccolini, S. Dittmaier, M. Krämer. Electroweak Radiative Corrections to Associated WH and ZH Production at Hadron Colliders. Phys.Rev. D68 (2003) 073003 (2003). <https://arxiv.org/abs/hep-ph/0306234>

[7] S. Bondarenko, Y. Dydyshka, L. Kalinovskaya, R. Sadykov, V. Yermolchyk. Hadron-hadron collision mode in ReneSANCe-v1.3.0. arXiv preprint (2022). <https://arxiv.org/abs/2207.04332>

[8] D. Bardin, S. Bondarenko, L. Kalinovskaya, V. Kolesnikov, W. von Schlippe. Electroweak Radiative Corrections to Single-top Production. Eur. Phys. J. C 71, 1533 (2011). <https://arxiv.org/abs/1008.1859>

[9] R. Frederix, D. Pagani, I. Tsinikos. Precise predictions for single-top production: the impact of EW corrections and QCD shower on the t-channel signature. (2019). <https://arxiv.org/abs/1907.12586>

[10] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[11] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[12] H.-L. Lai, M. Guzzi, J. Huston and others. New parton distributions for collider physics. Phys.Rev.D82:074024,2010 (2010). <https://arxiv.org/abs/1007.2241>

[13] A. Buckley, J. Ferrando, S. Lloyd and others. LHAPDF6: parton density access in the LHC precision era. (2014). <https://arxiv.org/abs/1412.7420>

[14] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

