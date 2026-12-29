# QCD corrections to W and Z production in SANC: the paper of 2009 recalculated

Quanterall · 2026-12-29  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

A paper of 2009 compares the QCD corrections to W and Z production at the LHC in the SANC system with the program MCFM. We recalculate its formulas and its two figures with PQCF, an open library in Erlang and Rust. For Z production with cuts we find 242.5 ± 0.4 pb; both programs of the paper give the same within 0.1 pb. For W production with a muon between 25 and 50 GeV we find 1764.3 ± 1.1 pb; SANC gives 1767.9 pb and MCFM 1759.2 pb. The two programs differ mainly just above the cut of 25 GeV, and there our result agrees with SANC. One printed formula, the constant for virtual and soft gluons, lacks a term π²/2. This would change the cross sections by more than a quarter, but the published curves contain the right value, so only the printed formula is wrong.

**Keywords:** Drell-Yan process, W boson, Z boson, QCD corrections, SANC, MCFM, LHC, parton densities, PQCF, Lean 4, reproduction

## 1. Introduction

W and Z bosons at a proton collider are made by a quark and an antiquark. The first correction of the strong interaction has two parts: a gluon from the quarks, and a gluon in a proton that takes the place of a quark. Both have been known since 1979 [1, 2]. The paper [3] derives them again in the SANC system [4], with small masses for the quarks, and compares two distributions with the program MCFM [5]. Its formulas for the first part come from the paper [6], which is the subject of an earlier report of ours.

We compare the formulas with the known ones, and the two figures with a separate calculation.

## 2. What is compared

- **Compared**: the formulas for gluons from the quarks, for a gluon in the initial state, and for the terms that belong to the parton densities; the lowest order with the mass of the lepton; the curves over the transverse momentum pT of the muon in W⁺ production and over the mass of the pair in Z production, 100 bins each, with the points of SANC and the lines of MCFM.
- **Not compared**: the subtraction at the level of single events and the kinematics, which the paper describes without numbers.

## 3. Method

### The calculation

The loop of our report on [7] is used. A gluon from the quarks has the same matrix element as a photon that only the quarks radiate, with 4/3 αs in place of α times the squared charge. Each event with a gluon is combined with one without it, of opposite weight and the same mass of the pair. The sum of these second events is known in closed form and is added to the densities. The process with a gluon in the initial state is subtracted in the MS-bar scheme. The event loop is written in Rust, with evenly distributed points and random shifts.

### The input

The paper gives the masses, widths, couplings, the densities CTEQ6L1 [8] and the cuts: pT above 25 GeV, pseudorapidity below 1.2 in size, and a mass of the pair above 20 GeV for Z production. It does not say which particles the cuts apply to in W production. We require 25 GeV for the muon and the neutrino, and the limit on the direction for the muon only. The energy of 14 TeV is not stated either. The lowest order in the figure confirms these choices.

### Reading the figures

The figures are drawings with coordinates. The histograms are lines, and each point of SANC is a cross made of two lines, whose centre is the value. The scale comes from the tick marks. One unit of the drawing is 0.11 pb/GeV in the first figure and 0.02 in the second.

## 4. Results

### The formulas

**Gluon in the initial state.** The bracket of the paper is, with z the ratio of the pair's squared mass to that of the quark and gluon, −7/4 times the splitting function plus 9/8 − z/4. This is equal to half of 1/2 + 3z − 7z²/2, the known coefficient [1].

**Gluons from the quarks.** The logarithms and the subtraction are right, and the mass of the quark and the energy that separates soft from hard gluons drop out. The constant for virtual and soft gluons does not agree. In units of αs times 4/3 over π the paper has −1/2 − π²/6 for Z production, and twice this in half the unit for W production. The known value is −1/2 + π²/3.

**The constant after the subtraction.**

|  | value |
|---|---|
| printed, −4 − π²/6 | −5.6449 |
| in PQCF, −4 + π²/3 | −0.7101 |
| difference, π²/2 | 4.9348 |

**What the missing term means for the cross section, in per cent of the lowest order.**

| process | αs | effect |
|---|---|---|
| W | 0.1326 | 27.77 |
| Z | 0.1300 | 27.23 |

The missing π²/2 arises when the double logarithm of the vertex is continued from negative to positive squared energies. The same term is missing in [6].

**The program was right.** With the printed constant the cross sections in the figures would be lower by more than a quarter of the lowest order. The points of SANC agree with our calculation and with MCFM, as the next sections show. So the error is in the printed formula only.

### W production

**W⁺: cross section in parts of the figure, in pb. The numbers of the paper, of SANC and of MCFM are sums over the bins of the figure. The parts and the last line are separate calculations.**

| pT, GeV | lowest order | paper | with QCD | error | SANC | MCFM |
|---|---|---|---|---|---|---|
| 25 to 30 | 427.3 | 427.6 | 238.0 | 1.2 | 239.5 | 230.1 |
| 30 to 35 | 526.5 | 526.9 | 492.4 | 2.3 | 492.8 | 490.4 |
| 35 to 40 | 848.1 | 848.6 | 524.5 | 0.8 | 525.6 | 526.5 |
| 40 to 45 | 230.0 | 230.3 | 388.8 | 1.5 | 389.2 | 389.7 |
| 45 to 50 | 12.8 | 12.8 | 120.7 | 0.7 | 120.9 | 122.5 |
| 25 to 50 | 2044.7 | 2046.1 | 1764.3 | 1.1 | 1767.9 | 1759.2 |

The lowest order agrees within 0.1 per cent, which confirms the input. With QCD, our cross section is 0.2 per cent below SANC and 0.3 per cent above MCFM. Both differences are larger than our statistical error of 0.06 per cent; the paper does not give the errors of the two programs.

Most of the difference between SANC and MCFM comes from the first 5 GeV above the cut. There SANC has 239.5 pb, MCFM 230.1 pb, and we find 238.0 ± 1.2 pb. So our result supports SANC in this region. The paper does not mention the difference. Close to the cut the correction is large and negative, because a gluon with little energy decides whether the neutrino passes, and calculations differ in how they treat such events. We cannot say which property of MCFM causes the difference. Above 45 GeV we also find 120.7 ± 0.7 pb, close to the 120.9 pb of SANC; MCFM has 122.5 pb.

**W⁺: cross section in pb with cuts and all transverse momenta, which is more than the figure shows.**

| lowest order | gluons, per cent | gluon and quark, per cent | with QCD |
|---|---|---|---|
| 2056.7 | 21.58 ± 0.06 | −29.13 ± 0.01 | 1901.4 ± 1.3 |

**W⁺: transverse momentum of the muon in pb/GeV, four bins together.**

| pT, GeV | lowest order | paper | with QCD | error | SANC | MCFM |
|---|---|---|---|---|---|---|
| 25.5 | 79.41 | 79.46 | −13.11 | 1.51 | −12.27 | −16.34 |
| 26.5 | 82.29 | 82.30 | 40.45 | 1.59 | 41.58 | 40.62 |
| 27.5 | 85.27 | 85.35 | 60.75 | 1.66 | 60.57 | 58.72 |
| 28.5 | 88.47 | 88.55 | 71.45 | 1.58 | 71.12 | 69.15 |
| 29.5 | 91.83 | 91.92 | 78.42 | 1.49 | 78.47 | 77.93 |
| 30.5 | 95.55 | 95.69 | 87.43 | 1.84 | 86.71 | 85.44 |
| 31.5 | 99.69 | 99.71 | 91.04 | 1.57 | 91.61 | 91.92 |
| 32.5 | 104.44 | 104.55 | 99.25 | 1.55 | 100.27 | 97.58 |
| 33.5 | 109.99 | 110.02 | 103.92 | 1.78 | 103.93 | 104.41 |
| 34.5 | 116.85 | 116.91 | 110.78 | 1.98 | 110.24 | 111.02 |
| 35.5 | 125.53 | 125.72 | 115.53 | 2.15 | 117.22 | 116.52 |
| 36.5 | 137.50 | 137.56 | 122.22 | 1.89 | 121.60 | 122.81 |
| 37.5 | 155.48 | 155.54 | 127.00 | 1.69 | 125.78 | 126.00 |
| 38.5 | 186.36 | 186.41 | 118.52 | 1.53 | 117.30 | 116.87 |
| 39.5 | 243.20 | 243.39 | 41.23 | 1.82 | 43.72 | 44.31 |
| 40.5 | 160.43 | 160.59 | 77.10 | 1.37 | 77.52 | 76.81 |
| 41.5 | 38.86 | 38.87 | 124.58 | 0.87 | 124.59 | 124.97 |
| 42.5 | 15.99 | 16.05 | 84.27 | 0.63 | 83.55 | 83.89 |
| 43.5 | 8.98 | 8.96 | 58.89 | 0.46 | 59.13 | 59.39 |
| 44.5 | 5.76 | 5.78 | 43.93 | 0.29 | 44.36 | 44.67 |
| 45.5 | 4.10 | 4.04 | 34.78 | 0.27 | 34.58 | 35.07 |
| 46.5 | 3.02 | 3.04 | 27.83 | 0.26 | 28.00 | 28.12 |
| 47.5 | 2.33 | 2.35 | 22.82 | 0.21 | 22.68 | 23.29 |
| 48.5 | 1.86 | 1.86 | 18.98 | 0.19 | 19.23 | 19.48 |
| 49.5 | 1.51 | 1.50 | 16.28 | 0.17 | 16.44 | 16.52 |

**W⁺: differences over the 100 bins, in pb/GeV.**

| curves | mean | root of the mean square | largest | mean error of PQCF |
|---|---|---|---|---|
| lowest order, PQCF − paper | −0.058 | 0.148 | 0.448 | — |
| with QCD, PQCF − SANC | −0.142 | 3.100 | 11.232 | 2.375 |
| with QCD, PQCF − MCFM | 0.207 | 3.366 | 10.932 | 2.375 |
| with QCD, SANC − MCFM | 0.349 | 2.074 | 7.080 | — |

### Z production

**Z: cross section with cuts for a mass between 50 and 100 GeV, in pb.**

|  | lowest order | with QCD | error |
|---|---|---|---|
| PQCF | 224.42 | 242.52 | 0.42 |
| SANC | — | 242.56 | — |
| MCFM | — | 242.52 | — |

The three programs agree within our error of 0.2 per cent. Below the resonance the correction is negative at first: at 50 GeV both muons can just pass the cuts, and a gluon takes away what they need.

**Z: mass of the pair near the resonance, in pb/GeV.**

| mass, GeV | lowest order | with QCD | error | SANC | MCFM |
|---|---|---|---|---|---|
| 86.25 | 3.711 | 4.003 | 0.066 | 3.974 | 3.939 |
| 86.75 | 4.486 | 4.834 | 0.042 | 4.834 | 4.835 |
| 87.25 | 5.544 | 5.982 | 0.080 | 5.983 | 6.024 |
| 87.75 | 7.041 | 7.660 | 0.066 | 7.617 | 7.570 |
| 88.25 | 9.179 | 9.913 | 0.119 | 9.951 | 9.998 |
| 88.75 | 12.412 | 13.377 | 0.076 | 13.570 | 13.535 |
| 89.25 | 17.439 | 18.937 | 0.122 | 19.119 | 19.091 |
| 89.75 | 25.416 | 27.808 | 0.178 | 27.862 | 27.979 |
| 90.25 | 37.551 | 41.664 | 0.205 | 41.422 | 41.251 |
| 90.75 | 51.726 | 57.310 | 0.357 | 57.184 | 57.114 |
| 91.25 | 57.682 | 63.748 | 0.425 | 63.958 | 63.891 |
| 91.75 | 48.466 | 53.830 | 0.229 | 53.961 | 53.945 |
| 92.25 | 34.045 | 38.181 | 0.271 | 37.979 | 37.926 |
| 92.75 | 22.815 | 25.424 | 0.242 | 25.593 | 25.514 |
| 93.25 | 15.622 | 17.579 | 0.082 | 17.527 | 17.510 |
| 93.75 | 11.126 | 12.380 | 0.117 | 12.485 | 12.509 |
| 94.25 | 8.234 | 9.233 | 0.054 | 9.255 | 9.304 |
| 94.75 | 6.277 | 7.017 | 0.050 | 7.123 | 7.113 |
| 95.25 | 4.948 | 5.654 | 0.047 | 5.593 | 5.591 |
| 95.75 | 3.982 | 4.516 | 0.088 | 4.521 | 4.505 |
| 96.25 | 3.282 | 3.715 | 0.048 | 3.715 | 3.727 |
| 96.75 | 2.736 | 3.068 | 0.047 | 3.118 | 3.142 |

**Z: differences over the 100 bins, in pb/GeV.**

| curves | mean | root of the mean square | largest | mean error of PQCF |
|---|---|---|---|---|
| PQCF − SANC | −0.001 | 0.061 | 0.242 | 0.047 |
| PQCF − MCFM | 0.000 | 0.071 | 0.413 | 0.047 |
| SANC − MCFM | 0.001 | 0.031 | 0.171 | — |

## 5. How the calculation is checked

- The loop gives the same total as the closed formulas for the inclusive cross section; this is a test in our repository and was used in our report on [9].
- The energy that separates soft from hard gluons and the small mass of the quarks drop out; this was tested in our report on [7].
- For Z production the result agrees with MCFM in two reports, here and in the one on [9], with different densities and cuts.
- Lean 4, a proof assistant [10], checks six statements: the coefficient for a gluon in the initial state, the cancellation of the quark's mass, the form for two different masses, the missing term, its size for W production, and the lowest order with the lepton's mass [11]. It does not certify the numerical integration.

## 6. Limitations

- This is a comparison of numbers. Agreement shows that calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- The energy of the protons and the particles to which the cuts apply are inferred from the lowest order.
- In single bins of the transverse momentum our statistical error is larger than the differences between SANC and MCFM.
- SANC and MCFM themselves were not run.
- The missing term has not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 7. How to reproduce the results

### What you need

A Linux machine with git, curl, Erlang/OTP 27, rebar3 and Rust (cargo); rebar3 compile builds the Rust library. SANC and MCFM are not needed. The parton densities [8] are files in the format of LHAPDF [12] from its server; they are not part of our repository.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout 79c2323
rebar3 compile
curl -LO https://lhapdfsets.web.cern.ch/current/cteq6l1.tar.gz
tar xzf cteq6l1.tar.gz cteq6l1/cteq6l1_0000.dat
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**Physical input.**

| quantity | value |
|---|---|
| collider | proton and proton, 14 TeV |
| Fermi constant | 1.16639e-5 / GeV² |
| W boson, mass and width | 80.419 and 2.06 GeV |
| Z boson, mass and width | 91.188 and 2.49 GeV |
| quark mixing: ud and cs, us and cd | 0.975, 0.222 |
| strong coupling | 0.1326 for W, 0.130 for Z production |
| parton densities | CTEQ6L1 |
| scale of the densities | mass of the W or Z boson |
| cuts, W production | pT of muon and neutrino above 25 GeV, pseudorapidity of the muon below 1.2 |
| cuts, Z production | pT of both muons above 25 GeV, pseudorapidity below 1.2, mass above 20 GeV |

**Numerical parameters.**

| quantity | value |
|---|---|
| least energy of a hard gluon | 0.0001 of half the energy of the quarks |
| mass of the quarks in the loop | 0.1 GeV, drops out |
| points for each shift | 6 000 000 for W, 1 000 000 for Z production |
| random shifts | 8, seed 1 |

### The commands

**All results**

```sh
escript comparison/sanc/dy_qcd.escript cteq6l1/cteq6l1_0000.dat
```

This takes about 30 minutes on a computer with 20 cores that also does other work. The random numbers have a fixed seed, so the digits are the same in every run. The output is stored in comparison/sanc/results/dy_qcd.md.

**One part**

```sh
escript comparison/sanc/dy_qcd.escript cteq6l1/cteq6l1_0000.dat constant
```

The parts are constant, regions, w and z. After the last three the number of points for each shift can follow, for example 100000 for a quick test with larger errors.

### One result in one command

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  #{born := {B, _}, delta := {D, E}} = pq_dy_qcd:run(
      #{pdf => "cteq6l1/cteq6l1_0000.dat", slopes => average,
        boson => z, scale => 91.188, alphas => 0.130,
        gf => 1.16639e-5, mw => 80.419, mz => 91.188, gz => 2.49,
        pt => {25.0, 25.0}, eta => {1.2, 1.2}, mass => 20.0,
        points => 50000}),
  io:format("~.1f pb, QCD ~.1f +- ~.1f per cent~n",
            [B, 100 * D, 100 * E]),
  halt().'
```

This prints

```sh
233.9 pb, QCD 9.0 +- 0.4 per cent
```

This is Z production with cuts for all masses above 20 GeV, in less than a minute. The option boson is w or z, scale the scale of the densities, alphas the strong coupling, pt and eta are the cuts on the two leptons, points the number of points for each shift.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    dy_qcd.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [13].

## 8. Conclusion

The figures of the paper are confirmed. For Z production three calculations give the same cross section and the same curve. For W production they agree within 0.3 per cent in total; just above the cut on the transverse momentum SANC and MCFM differ by 4 per cent, and our result agrees with SANC. The formulas are right except for the constant of virtual and soft gluons, where π²/2 is missing in print but not in the program. The same term is missing in an earlier paper of the group.

## References

[1] G. Altarelli, R. K. Ellis, G. Martinelli. Large perturbative corrections to the Drell-Yan process in QCD. Nucl. Phys. B 157, 461 (1979). <https://doi.org/10.1016/0550-3213(79)90116-0>

[2] J. Kubar-André, F. E. Paige. Gluon corrections to the Drell-Yan model. Phys. Rev. D 19, 221 (1979). <https://doi.org/10.1103/PhysRevD.19.221>

[3] A. Andonov, A. Arbuzov, S. B. P. Christova, V. Kolesnikov, G. Nanava, R. Sadykov. NLO QCD corrections to Drell-Yan processes in the SANC framework. Phys.Atom.Nucl.73:1761-1769,2010 (2009). <https://arxiv.org/abs/0901.2785>

[4] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[5] J. M. Campbell, R. K. Ellis. An update on vector boson pair production at hadron colliders. Phys.Rev.D60:113006,1999 (1999). <https://arxiv.org/abs/hep-ph/9905386>

[6] A. Andonov, A. Arbuzov, S. Bondarenko, P. Christova, V. Kolesnikov, R. Sadykov. QCD branch in SANC. (2006). <https://arxiv.org/abs/hep-ph/0610268>

[7] S. Bondarenko, Y. Dydyshka, L. Kalinovskaya, R. Sadykov, V. Yermolchyk. Hadron-hadron collision mode in ReneSANCe-v1.3.0. arXiv preprint (2022). <https://arxiv.org/abs/2207.04332>

[8] J. Pumplin, D. R. Stump, J. Huston, H. L. Lai, P. Nadolsky, W. K. Tung. New Generation of Parton Distributions with Uncertainties from Global QCD Analysis. JHEP 0207:012,2002 (2002). <https://arxiv.org/abs/hep-ph/0201195>

[9] D. Bardin, S. Bondarenko, P. Christova and others. SANC integrator in the progress: QCD and EW contributions. (2012). <https://arxiv.org/abs/1207.4400>

[10] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[11] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[12] A. Buckley, J. Ferrando, S. Lloyd and others. LHAPDF6: parton density access in the LHC precision era. (2014). <https://arxiv.org/abs/1412.7420>

[13] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

