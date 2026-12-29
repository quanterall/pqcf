# Distributions of SANC's event generator for W production: setup found and curves reproduced

Quanterall · 2026-12-29  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

The paper of 2008 describes the standard modules of the SANC system. Its only results are figures. Four of them show W production at a proton collider with one-loop electroweak corrections, but the paper does not print the energy, the input or the cuts. We find the setup by calculation with PQCF, an open library in Erlang and Rust: it is that of the tuned comparison of the TeV4LHC workshop, for 14 TeV and in the scheme with α(0). With the photons of the quarks subtracted in the DIS scheme, the corrections as functions of the transverse mass and of the muon's transverse momentum agree with the curves within the statistical errors; below the peak the mean differences are 0.018 ± 0.015 and 0.026 ± 0.014 percentage points. We also compare with the numbers of three programs from the workshop, for two colliders and two leptons. Our corrections agree with those of HORACE within 0.005 percentage points in all four cases.

**Keywords:** SANC, WINHAC, HORACE, Drell-Yan, W boson, LHC, electroweak corrections, DIS scheme, PQCF, Lean 4, reproduction

## 1. Introduction

SANC is a system that produces formulas and programs for one-loop corrections [1]. The paper [2] is a guide to its standard modules: which processes they cover, how files and particles are named, and which options the programs have. It shows results in five plots:

- the distributions of the transverse mass and of the muon's transverse momentum in p p → W⁺ → μ⁺ν, at the lowest order and with the correction, from an event generator (two plots);
- the relative corrections to both (two plots);
- a comparison with the program WINHAC [3].

The last plot is the same file as in [4], which has its own report. This report covers the other four.

## 2. What is compared

- **Compared**: the 220 points of the lowest order and of the relative corrections, read from the coordinates in the figure files, and the eight cross sections and corrections of SANC, HORACE [5] and WGRAD2 [6] with bare cuts in [7].
- **Not compared**: the corrected distributions, which are the product of both and are drawn with less precision; the results of the workshop with smearing and recombination of electrons and photons ("calo" cuts). The options of the programs, the screenshots and the interfaces to PYTHIA [8] and HERWIG [9] contain no numbers.

## 3. Method

### The setup

The guide says that its packages contain the setups of three workshops: Les Houches 2005 [10], TeV4LHC [7] and Les Houches 2007 [11]. It does not say which one belongs to the figures. We calculated the lowest order with the input of the first two and compared it with the curves. The third was not tested.

### The correction

The calculation is that of our report on [4]: the complete one-loop correction with one real photon, for on-shell masses and a fixed width, with cuts, on the parton densities MRST2004QED [12]. The event loop is written in Rust.

One part is new. Photons from the incoming quarks give logarithms of the quarks' masses, which belong to the parton densities. How they are removed is a convention, the factorization scheme. The library had the MS-bar scheme. We added the DIS scheme as it is defined in [13], which is recommended for these densities [14] and used by the workshop.

## 4. Results

### Lowest order

**Lowest order in pb. The differences are means without sign over the bins, in pb/GeV.**

| input | with cuts | transverse mass 50-100 GeV | difference | pT 20-50 GeV | difference |
|---|---|---|---|---|---|
| TeV4LHC | 5039.1 | 4266.5 | 0.17 | 5013.6 | 0.33 |
| Les Houches 2005 | 4982.6 | 4218.9 | 1.29 | 4956.9 | 2.41 |
| SANC, figures |  | 4260.5 |  | 5006.2 |  |

With the input of TeV4LHC the sums over the bins agree with those of the figures within 0.15 per cent. The other input is wrong by 1 per cent in the sum and by several per cent at the peak. The setup of the figures is therefore that of TeV4LHC, which is also that of [4]: protons of 14 TeV, transverse momenta of muon and neutrino above 20 GeV and a pseudorapidity of the muon below 2.5.

The curves can be read to about 0.1 pb/GeV for the transverse mass and 0.2 pb/GeV for the momentum. The figures lie on average 0.15 per cent below our numbers. We did not find the reason; it can come from the drawing.

### Correction

**Parts of the correction to the cross section with cuts, in per cent.**

| part | PQCF |
|---|---|
| one loop and photons without those of the quarks | 3.751 |
| its weak part | 5.737 |
| square of half the weak part | 0.0823 |
| photons of the quarks, MS-bar | 0.0246 ± 0.0005 |
| photons of the quarks, DIS | 0.0472 ± 0.0005 |

The photons of the quarks change the total by less than 0.05 per cent. They matter for the shape: above 41 GeV they raise the correction to the muon's momentum by about 1.5 percentage points, because the W boson recoils against the photon.

We compared the curves with six combinations: no photons of the quarks, MS-bar or DIS, each without and with the square of the one-loop amplitude. The square is of a higher order. The guide lists an option that keeps it, so it had to be tested.

**Transverse mass, SANC minus PQCF in percentage points, below and above 82 GeV. "Square per bin" is the mean square of the difference divided by its error; about 1 is expected.**

| photons of the quarks | square | below the peak: mean | error | square per bin | above: mean | error | square per bin |
|---|---|---|---|---|---|---|---|
| none | no | 0.099 | 0.015 | 2.32 | 0.140 | 0.073 | 0.46 |
| MS-bar | no | 0.039 | 0.015 | 1.17 | 0.083 | 0.075 | 0.37 |
| DIS | no | 0.018 | 0.015 | 0.98 | 0.062 | 0.075 | 0.34 |
| none | yes | 0.017 | 0.015 | 0.99 | 0.064 | 0.073 | 0.30 |
| MS-bar | yes | −0.043 | 0.015 | 1.21 | 0.006 | 0.075 | 0.30 |
| DIS | yes | −0.065 | 0.015 | 1.50 | −0.014 | 0.075 | 0.30 |

**The same for the transverse momentum of the muon, below and above 41 GeV.**

| photons of the quarks | square | below the peak: mean | error | square per bin | above: mean | error | square per bin |
|---|---|---|---|---|---|---|---|
| none | no | 0.001 | 0.014 | 5.37 | 1.566 | 0.071 | 29.78 |
| MS-bar | no | 0.049 | 0.014 | 1.43 | 0.063 | 0.073 | 0.52 |
| DIS | no | 0.026 | 0.014 | 1.20 | 0.043 | 0.073 | 0.50 |
| none | yes | −0.082 | 0.014 | 6.21 | 1.490 | 0.071 | 27.23 |
| MS-bar | yes | −0.034 | 0.014 | 1.28 | −0.013 | 0.073 | 0.48 |
| DIS | yes | −0.056 | 0.014 | 1.50 | −0.034 | 0.073 | 0.49 |

- Without the photons of the quarks the momentum above 41 GeV disagrees by 1.6 percentage points. These photons are in the figures.
- The DIS scheme without the square describes all four ranges. The mean differences are at most 1.9 times their errors.
- MS-bar without the square is less good: below the peak it differs by 2.6 and 3.5 errors.
- With the square and DIS the means below the peak are off by about four errors. The curves do not contain the square.

**Correction in per cent, every third bin. The error of SANC is the bar drawn in the figure.**

| transverse mass, GeV | PQCF | error | SANC | error bar |
|---|---|---|---|---|
| 50.5 | 5.43 | 0.06 | 5.42 | 0.09 |
| 53.5 | 5.94 | 0.06 | 5.96 | 0.09 |
| 56.5 | 6.53 | 0.08 | 6.54 | 0.09 |
| 59.5 | 6.58 | 0.07 | 6.62 | 0.08 |
| 62.5 | 6.32 | 0.09 | 6.44 | 0.08 |
| 65.5 | 6.09 | 0.06 | 6.10 | 0.08 |
| 68.5 | 5.73 | 0.05 | 5.86 | 0.07 |
| 71.5 | 5.29 | 0.07 | 5.30 | 0.07 |
| 74.5 | 4.52 | 0.06 | 4.42 | 0.07 |
| 77.5 | 2.68 | 0.02 | 2.64 | 0.06 |
| 80.5 | −2.59 | 0.02 | −2.65 | 0.05 |
| 83.5 | −1.35 | 0.13 | −1.20 | 0.14 |
| 86.5 | −0.34 | 0.21 | −0.45 | 0.24 |
| 89.5 | 0.26 | 0.16 | 0.50 | 0.34 |
| 92.5 | 0.70 | 0.20 | 0.52 | 0.43 |
| 95.5 | 0.67 | 0.14 | 0.79 | 0.52 |
| 98.5 | 0.96 | 0.23 | 0.42 | 0.61 |

**The same for the transverse momentum of the muon.**

| pT, GeV | PQCF | error | SANC | error bar |
|---|---|---|---|---|
| 20.25 | 7.22 | 0.06 | 7.10 | 0.10 |
| 21.75 | 7.90 | 0.04 | 7.76 | 0.10 |
| 23.25 | 7.40 | 0.07 | 7.62 | 0.10 |
| 24.75 | 7.21 | 0.09 | 7.34 | 0.09 |
| 26.25 | 6.85 | 0.06 | 7.16 | 0.09 |
| 27.75 | 6.68 | 0.08 | 6.66 | 0.08 |
| 29.25 | 6.32 | 0.07 | 6.36 | 0.08 |
| 30.75 | 5.96 | 0.07 | 6.05 | 0.08 |
| 32.25 | 5.60 | 0.07 | 5.48 | 0.08 |
| 33.75 | 5.11 | 0.05 | 5.19 | 0.08 |
| 35.25 | 4.52 | 0.05 | 4.50 | 0.07 |
| 36.75 | 3.66 | 0.04 | 3.83 | 0.07 |
| 38.25 | 2.03 | 0.04 | 2.05 | 0.06 |
| 39.75 | −2.59 | 0.02 | −2.55 | 0.05 |
| 41.25 | −2.73 | 0.08 | −2.75 | 0.11 |
| 42.75 | −0.71 | 0.13 | −0.45 | 0.21 |
| 44.25 | 0.65 | 0.21 | 0.65 | 0.30 |
| 45.75 | 0.72 | 0.24 | 1.24 | 0.40 |
| 47.25 | 1.60 | 0.20 | 1.71 | 0.49 |
| 48.75 | 1.65 | 0.18 | 2.59 | 0.59 |

### Numbers of the workshop

**Lowest order in pb with bare cuts, W⁺. Errors are in brackets.**

| process | PQCF | HORACE | SANC | WGRAD2 |
|---|---|---|---|---|
| Tevatron electron | 773.502 | 773.509 (0.005) | 773.510 (0.002) | 773.516 (0.005) |
| Tevatron muon | 773.502 | 773.509 (0.005) | 773.510 (0.002) | 773.516 (0.005) |
| LHC electron | 5039.136 | 5039.110 (0.040) | 5039.210 (0.010) | 5039.160 (0.070) |
| LHC muon | 5039.136 | 5039.110 (0.040) | 5039.210 (0.010) | 5039.160 (0.070) |

**Correction in per cent with bare cuts and the DIS scheme. The last column adds the square of the one-loop amplitude.**

| process | PQCF | HORACE | SANC | WGRAD2 | PQCF with the square |
|---|---|---|---|---|---|
| Tevatron electron | 2.284 ± 0.003 | 2.279 ± 0.003 | 2.270 ± 0.010 | 2.268 ± 0.007 | 2.367 |
| Tevatron muon | 3.970 ± 0.002 | 3.965 ± 0.003 | 3.951 ± 0.007 | 3.955 ± 0.002 | 4.052 |
| LHC electron | 2.015 ± 0.004 | 2.014 ± 0.002 | 1.990 ± 0.010 | 1.990 ± 0.010 | 2.097 |
| LHC muon | 3.800 ± 0.004 | 3.798 ± 0.004 | 3.775 ± 0.007 | 3.786 ± 0.003 | 3.882 |

The lowest order agrees with all three programs within 0.1 pb at the LHC and within 0.01 pb at the Tevatron. The corrections agree with HORACE within 0.005 percentage points in all four cases, which is the size of the combined errors. SANC and WGRAD2 are lower than PQCF by 0.011 to 0.025 percentage points, up to 3 times the combined error with SANC and 5 times with WGRAD2. The three programs differ from each other by similar amounts. The square of the amplitude would add about 0.08 percentage points and is excluded here too.

## 5. How the calculation is checked

- The lowest order comes from random points and, separately, from fixed nodes.
- The two methods also agree for proton and antiproton. On the way we found that our formula for the fixed nodes ignored the antiproton; it was corrected, and a unit test was added.
- The photons of the quarks do not depend on the quarks' mass in either scheme. This is a unit test.
- For a simple density the difference between DIS and MS-bar is a known integral. A second unit test calculates it separately.
- Without photons the transverse mass is twice the muon's momentum. The two lowest-order figures of SANC obey this.
- Lean 4, a proof assistant [15], checks five statements [16]: the relation of transverse mass and momentum, the square of a real and of a complex amplitude, the difference of the two schemes, and that the quarks' mass enters both in the same way. It does not certify the integration or the loop diagrams.

## 6. Limitations

- The setup is inferred from the numbers and not confirmed by the authors.
- The points are read from figures. The statistical errors of the figures are large above the peak, about 0.6 percentage points at 100 GeV.
- The errors of our numbers come from eight random shifts and are themselves uncertain by about a quarter.
- SANC, HORACE and WGRAD2 were not run.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 7. How to reproduce the results

### What you need

A Linux machine with git, curl, Erlang/OTP 27, rebar3 and Rust (cargo); rebar3 compile builds the Rust library. No SANC program is needed. The parton densities are a file from the LHAPDF server [17]; they are not part of our repository.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout b906ea1
rebar3 compile
curl -LO https://lhapdfsets.web.cern.ch/current/MRST2004qed_proton.tar.gz
tar xzf MRST2004qed_proton.tar.gz
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**Physical input, from the TeV4LHC workshop.**

| quantity | value |
|---|---|
| energy | protons 14 000 GeV; proton and antiproton 1960 GeV |
| W boson, mass and width | 80.37399 and 2.0836 GeV, fixed width |
| Z boson, mass | 91.1876 GeV |
| Higgs boson and top quark, mass | 115 and 174 GeV |
| coupling | 1/137.03599911, scheme with α(0) |
| quark mixing, ud and cs, us and cd | 0.975, 0.222 |
| quarks u, d, s, c, b, mass | 0.06983, 0.06984, 0.15, 1.2, 4.6 GeV |
| electron, muon, tau, mass | 0.51099892 MeV, 0.105658369, 1.77699 GeV |
| parton densities, scale | MRST2004QED, member 0, MW |
| cuts | pT of lepton and neutrino above 20 GeV, pseudorapidity of the lepton below 2.5 |

**Input of Les Houches 2005 where it differs.**

| quantity | value |
|---|---|
| W boson, mass and width | 80.425 and 2.124 GeV |
| top and bottom quark, mass | 178 and 4.3 GeV |
| quarks u and d, mass | 0.066 GeV |

**Numerical parameters.**

| quantity | value |
|---|---|
| points for each shift | lowest order 300 000, correction 4 000 000, workshop 2 000 000 |
| random shifts | 8, seed 1 |
| least energy of a hard photon | 0.0001 of half the partons' energy |
| mass of the quarks in the subtraction | 0.7 GeV |

### The commands

**All results**

```sh
escript comparison/sanc/sanc_modules.escript \
    MRST2004qed_proton/MRST2004qed_proton_0000.dat
```

This took about 20 to 30 minutes on a busy computer with 20 cores. The random numbers have a fixed seed, so the digits are the same in every run. The output is stored in comparison/sanc/results/sanc_modules.md.

**One part**

```sh
escript comparison/sanc/sanc_modules.escript \
    MRST2004qed_proton/MRST2004qed_proton_0000.dat lowest
```

The parts are lowest, correction and workshop. The first takes less than a minute.

### One result in one command

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  Grid = "MRST2004qed_proton/MRST2004qed_proton_0000.dat",
  [begin #{delta := {D, E}} = pq_dy_w:quarks_bins(#{pdf => Grid,
      mq => 0.7, points => 400000, scheme => S}),
    io:format("~s ~.4f +- ~.4f per cent~n", [S, 100 * D, 100 * E])
   end || S <- [msbar, dis]], halt().'
```

This prints

```sh
msbar 0.0243 +- 0.0062 per cent
dis 0.0469 +- 0.0062 per cent
```

These are the photons of the quarks in both schemes, with fewer points than in the table. The option scheme is msbar or dis, mq is the mass that drops out, and points the number of points for each shift. The function pq_dy_w:run gives the rest of the correction.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    sanc_modules.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [18].

## 8. Conclusion

The figures of the paper can be reproduced although it does not print their setup. They belong to the tuned comparison of the TeV4LHC workshop, contain the photons of the incoming quarks in the DIS scheme and do not contain the square of the one-loop amplitude. In the numbers of that workshop our corrections agree with HORACE within 0.005 percentage points and are 0.011 to 0.025 above those of SANC and WGRAD2, a difference that the workshop's programs also have between each other.

## References

[1] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[2] A. Andonov, A. Arbuzov, D. Bardin and others. Standard SANC Modules. Comput. Phys. Commun. 181, 305 (2010). <https://arxiv.org/abs/0812.4207>

[3] W. Placzek, S. Jadach. Multiphoton Radiation in Leptonic W-Boson Decays. Eur.Phys.J.C29:325-339,2003 (2003). <https://arxiv.org/abs/hep-ph/0302065>

[4] D. Bardin, S. Bondarenko, S. Jadach, L. Kalinovskaya, W. Placzek. Implementation of SANC EW corrections in WINHAC Monte Carlo generator. Acta Phys.Polon.B40:75-92,2009 (2008). <https://arxiv.org/abs/0806.3822>

[5] C. M. Carloni Calame, G. Montagna, O. Nicrosini, A. Vicini. Precision electroweak calculation of the charged current Drell-Yan process. JHEP 0612, 016 (2006). <https://arxiv.org/abs/hep-ph/0609170>

[6] U. Baur, S. Keller, D. Wackeroth. Electroweak Radiative Corrections to W Boson Production in Hadronic Collisions. Phys.Rev. D59 (1999) 013002 (1998). <https://arxiv.org/abs/hep-ph/9807417>

[7] C. E. Gerber, P. Murat, T. M. P. Tait and others. Tevatron-for-LHC Report: Top and Electroweak Physics. (2007). <https://arxiv.org/abs/0705.3251>

[8] T. Sjöstrand, S. Mrenna, P. Skands. A Brief Introduction to PYTHIA 8.1. Comput.Phys.Commun.178:852-867,2008 (2007). <https://arxiv.org/abs/0710.3820>

[9] M. Bahr, S. Gieseke, M. A. Gigg and others. Herwig++ Physics and Manual. Eur.Phys.J.C58:639-707,2008 (2008). <https://arxiv.org/abs/0803.0883>

[10] C. Buttar, S. Dittmaier, V. Drollinger and others. Les Houches Physics at TeV Colliders 2005, Standard Model and Higgs working group: Summary report. (2006). <https://arxiv.org/abs/hep-ph/0604120>

[11] C. Buttar, J. D'Hondt, M. Kramer and others. Standard Model Handles and Candles Working Group: Tools and Jets Summary Report (2008). <https://arxiv.org/abs/0803.0678>

[12] A. D. Martin, R. G. Roberts, W. J. Stirling, R. S. Thorne. Parton distributions incorporating QED contributions. Eur.Phys.J.C39:155-161,2005 (2004). <https://arxiv.org/abs/hep-ph/0411040>

[13] S. Dittmaier, M. Kramer. Electroweak radiative corrections to W-boson production at hadron colliders. Phys.Rev.D65:073007,2002 (2001). <https://arxiv.org/abs/hep-ph/0109062>

[14] K. P. O. Diener, S. Dittmaier, W. Hollik. Electroweak higher-order effects and theoretical uncertainties in deep-inelastic neutrino scattering. Phys. Rev. D 72, 093002 (2005). <https://arxiv.org/abs/hep-ph/0509084>

[15] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[16] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[17] A. Buckley, J. Ferrando, S. Lloyd and others. LHAPDF6: parton density access in the LHC precision era. (2014). <https://arxiv.org/abs/1412.7420>

[18] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

