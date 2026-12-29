# Polarised e⁺e⁻ → μ⁺μ⁻ recalculated: the lowest-order and hard-photon cross sections of arXiv:2005.04748

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the lowest-order and hard-photon cross sections of muon pair production with polarised beams published by the SANC group [1]. All 30 lowest-order values, in the α(0) and the Gμ scheme, agree within two printed errors, 29 of them within one. For the hard photons the paper compares SANC, CalcHEP and WHIZARD, which differ from each other by up to 1.5 % for equal beam helicities; there PQCF agrees with SANC. The weak and the complete one-loop corrections are not recalculated here.

**Keywords:** electroweak corrections, polarised beams, electron-positron collider, SANC, PQCF, reproduction, muon pairs

## 1. Introduction

Muon pair production is the simplest process of electron-positron annihilation and a precise test of the electroweak couplings. The SANC group has published it with complete one-loop corrections and with polarised beams, in two electroweak schemes [1]. The paper's comparison of three programs for the hard photons shows a disagreement for equal helicities. A fourth calculation can say which value to trust.

The corrections come from the group's system SANC [2], and its generator ReneSANCe uses them for simulated events [3]; the methods for such corrections are reviewed in [4]. Polarised beams are planned for the linear colliders ILC [5] and CLIC [6], and [7] describes what they are good for. The circular colliders CEPC [8] and FCC-ee [9] need the same cross sections with still higher precision. For the lowest order and the hard photons there are other programs to compare with, among them CalcHEP [10] and WHIZARD [11], which takes its amplitudes from O'Mega [12].

## 2. What is compared

- **Compared**: the lowest-order cross sections in both schemes (30 values) and the hard-photon cross sections of SANC, CalcHEP and WHIZARD (12 values each).
- **Not compared**: the weak and the complete electroweak corrections, the asymmetries and the distributions. PQCF has no virtual corrections for this process yet.

## 3. Method

The calculation is written in Erlang and does not use SANC, CalcHEP or WHIZARD. The input parameters are those the paper prints, unless stated otherwise below. There is no cut on the angles.

**Lowest order** (module pq_ee_born). The electron is massless, so only its left- and right-handed couplings appear, and each polarised cross section is a sum over the beams' helicities weighted with (1 ± P(1))(1 ± P(2))/4. The remaining integral over the scattering angle is done numerically in double precision. For the Gμ scheme the paper names no value of the Fermi constant. With Gμ = 1.16637·10⁻⁵ GeV⁻² and α = √2 Gμ MW² sW²/π all its values follow.

**Hard photons** (pq_ee_hard). The amplitudes with one more photon are computed at tree level with the electron's mass kept everywhere: in the spinors, the propagators and the phase space. Photons along a beam therefore need no special treatment, and cross sections for equal helicities, which exist by the mass alone, come out with the others. The phase space is sampled with lattices in five variables; each has 8 copies with independent random shifts, and their spread is the error in brackets. Here ω is 10⁻⁴ of the beam energy, and the muon's mass is kept too.

## 4. Results

**Lowest-order cross sections in the α(0) scheme. P(1) is the electron's polarisation, P(2) the positron's.**

| √s, GeV | P(1), P(2) | published, pb | PQCF, pb | difference / error |
|---|---|---|---|---|
| 250 | 0, 0 | 1.6537(1) | 1.65371 | 0.1 |
| 250 | −0.8, 0 | 1.8040(1) | 1.80399 | −0.1 |
| 250 | −0.8, 0.3 | 2.2572(1) | 2.25723 | 0.3 |
| 250 | 0.8, 0 | 1.5034(1) | 1.50343 | 0.3 |
| 250 | 0.8, −0.3 | 1.8440(1) | 1.84397 | −0.3 |
| 500 | 0, 0 | 0.40084(1) | 0.400852 | 1.2 |
| 500 | −0.8, 0 | 0.43351(1) | 0.433510 | 0.0 |
| 500 | −0.8, 0.3 | 0.54196(1) | 0.541961 | 0.1 |
| 500 | 0.8, 0 | 0.36820(1) | 0.368195 | −0.5 |
| 500 | 0.8, −0.3 | 0.45215(1) | 0.452152 | 0.2 |
| 1000 | 0, 0 | 0.099570(1) | 0.0995701 | 0.1 |
| 1000 | −0.8, 0 | 0.107474(1) | 0.1074741 | 0.1 |
| 1000 | −0.8, 0.3 | 0.134335(1) | 0.1343349 | −0.1 |
| 1000 | 0.8, 0 | 0.091666(1) | 0.0916661 | 0.1 |
| 1000 | 0.8, −0.3 | 0.112599(1) | 0.1125989 | −0.1 |

**The same in the Gμ scheme.**

| √s, GeV | P(1), P(2) | published, pb | PQCF, pb | difference / error |
|---|---|---|---|---|
| 250 | 0, 0 | 1.7611(1) | 1.76113 | 0.3 |
| 250 | −0.8, 0 | 1.9212(1) | 1.92116 | −0.4 |
| 250 | −0.8, 0.3 | 2.4039(1) | 2.40385 | −0.5 |
| 250 | 0.8, 0 | 1.6011(1) | 1.60109 | −0.1 |
| 250 | 0.8, −0.3 | 1.9638(1) | 1.96374 | −0.6 |
| 500 | 0, 0 | 0.42689(1) | 0.426890 | 0.0 |
| 500 | −0.8, 0 | 0.46167(1) | 0.461669 | −0.1 |
| 500 | −0.8, 0.3 | 0.57717(1) | 0.577164 | −0.6 |
| 500 | 0.8, 0 | 0.39211(1) | 0.392111 | 0.1 |
| 500 | 0.8, −0.3 | 0.48152(1) | 0.481522 | 0.2 |
| 1000 | 0, 0 | 0.106038(1) | 0.1060377 | −0.3 |
| 1000 | −0.8, 0 | 0.114455(1) | 0.1144551 | 0.1 |
| 1000 | −0.8, 0.3 | 0.143061(1) | 0.1430607 | −0.3 |
| 1000 | 0.8, 0 | 0.097620(1) | 0.0976203 | 0.3 |
| 1000 | 0.8, −0.3 | 0.119913(1) | 0.1199128 | −0.2 |

**Cross sections with a hard photon. SANC, CalcHEP and WHIZARD as published.**

| √s, GeV | P(1), P(2) | SANC, fb | CalcHEP, fb | WHIZARD, fb | PQCF, fb |
|---|---|---|---|---|---|
| 250 | −1, −1 | 169.0(1) | 169.8(1) | 167.3(1) | 169.0(2) |
| 250 | 1, −1 | 8802(1) | 8824(2) | 8802(1) | 8800(4) |
| 250 | −1, 1 | 11263(1) | 11294(2) | 11261(2) | 11261(5) |
| 250 | 1, 1 | 169.0(1) | 169.8(1) | 168.4(1) | 168.8(2) |
| 500 | −1, −1 | 47.38(1) | 47.63(3) | 46.81(1) | 47.37(6) |
| 500 | 1, −1 | 2314(1) | 2318(1) | 2313(1) | 2313.5(9) |
| 500 | −1, 1 | 2899(1) | 2905(1) | 2900(1) | 2898.4(12) |
| 500 | 1, 1 | 47.38(1) | 47.55(4) | 46.94(1) | 47.32(11) |
| 1000 | −1, −1 | 12.65(1) | 12.70(1) | 12.48(2) | 12.65(2) |
| 1000 | 1, −1 | 624.7(1) | 626.1(1) | 624.7(1) | 624.7(2) |
| 1000 | −1, 1 | 778.8(1) | 780.3(2) | 778.8(1) | 778.6(3) |
| 1000 | 1, 1 | 12.65(1) | 12.70(1) | 12.54(1) | 12.63(4) |

## 5. Equal helicities

A massless electron and positron of equal helicity do not annihilate into a photon or a Z. With a hard photon they can, because the photon may flip the electron's helicity; the rate exists by the electron's mass alone. It is a sensitive test of how a program treats that mass. CalcHEP is about 0.5 % above SANC there, and WHIZARD about 1 % below. PQCF keeps the mass exactly and agrees with SANC.

A symmetry gives a test without any calculation. Exchanging particles with antiparticles together with a reflection (CP) turns the helicities −1, −1 into 1, 1, so the two total cross sections must be equal. SANC's are, at all three energies. WHIZARD's are not: 167.3(1) and 168.4(1) fb at 250 GeV, 46.81(1) and 46.94(1) at 500 GeV, 12.48(2) and 12.54(1) at 1 TeV. The errors stated for WHIZARD are therefore too small for these values.

## 6. How the calculation is checked

- The pair by photon exchange alone, for muons and for a heavy quark, is compared with the closed form.
- The hard-photon amplitudes vanish when the photon's polarisation is replaced by its momentum, and for a small ω the cross section depends on it as the soft-photon factor says.
- Lean 4, a proof assistant, checks the algebra on which the programs rely, for all values of the variables: for this process the dependence on the polarisations, the couplings, the propagators and the sampling densities [13]. It does not certify the numbers in the tables, which are double-precision or Monte Carlo results.

## 7. Limitations

- This is a comparison of numbers. Agreement shows that two calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- Where the two differ, this report says which checks PQCF's value has passed. The differences have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.
- The hard-photon values of PQCF have a larger statistical error than the published ones.

## 8. How to reproduce the results

### What you need

A Linux machine with git, Erlang/OTP 27 and rebar3. Nothing else is needed for the numbers: no SANC, CalcHEP, WHIZARD or CAIN, no Python and no Rust. (Without Rust the build prints that it skips the native library, which these calculations do not use.) The commands below were run in a new clone at the commit given.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout d7487ac
rebar3 compile
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**The input of the calculation.**

| quantity | value |
|---|---|
| fine structure constant α(0) | 1/137.03599976 |
| W mass | 80.4514958 GeV |
| Z mass | 91.1867 GeV |
| Z width | 2.49977 GeV |
| Higgs mass | 125 GeV |
| electron mass (hard photons) | 0.51099907 MeV |
| Fermi constant (Gμ scheme) | 1.16637·10⁻⁵ GeV⁻² |
| muon mass (hard photons) | 0.105658389 GeV |
| cut | none |
| least photon energy ω | 10⁻⁴ √s/2 |

### The commands

**Tables 1 and 2, the lowest order in both schemes**

```sh
escript comparison/ee/born.escript all | grep 2005.04748
```

The script has no parameters but "all", which prints every value; without it only those outside the printed error appear. The input is in comparison/ee/born.config: for each paper the constants, the cut and the published values. It takes about a second. Each line gives the paper, the process, the energy, the polarisations {P(1), P(2)}, the published value with its error, and PQCF's value.

**Table 3, the hard photons**

```sh
escript comparison/ee/hard.escript muon 400000 1
```

The arguments are PROCESS, POINTS and SEED. POINTS is the number of points in each of 8 copies of the sampling lattice, SEED the start of the random numbers. With the same POINTS and SEED (default 1) the result is the same to the last digit. Another SEED gives a statistically independent value; the error falls with more points. The photon's least energy ω is 10⁻⁴ √s/2. Each line gives the energy, the polarisations, and the cross section in pb with its error.

### Another energy, polarisation or parameter

Every number can be computed alone. pq_ee_born:total takes the process, the energy in GeV, the polarisations {P(1), P(2)} and the options: cos_max is the cut on |cos θ|, 1 for none. For example, the third value at 250 GeV:

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
P = #{alpha => 1 / 137.03599976, mw => 80.4514958, mz => 91.1867, gz => 2.49977, mh => 125.0},
X = pq_ee_born:total({pair, muon}, 250, {-0.8, 0.3}, #{cos_max => 1, parameters => P}),
io:format("~.6g pb~n", [X]),
halt().'
```

This prints 2.25723 pb, where 2.2572(1) is published.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    ee_born.lean ee_hard.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 2 of 2 certificates valid".

The published values with their inputs, and the points and seeds of the Monte Carlo runs, are in the same folder [14].

## 9. Conclusion

The lowest-order values are confirmed in both schemes. For hard photons PQCF supports SANC's values where the three published programs differ. The virtual corrections remain to be compared.

## References

[1] S. Bondarenko, Ya. Dydyshka, L. Kalinovskaya, R. Sadykov, V. Yermolchyk. One-loop electroweak radiative corrections to lepton pair production in polarized electron-positron collisions. Phys. Rev. D 102, 033004 (2020). <https://arxiv.org/abs/2005.04748>

[2] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[3] R. Sadykov, V. Yermolchyk. Polarized NLO EW e⁺e⁻ cross section calculations with ReneSANCe-v1.0.0. arXiv preprint (2020). <https://arxiv.org/abs/2001.10755>

[4] A. Denner, S. Dittmaier. Electroweak Radiative Corrections for Collider Physics. arXiv preprint (2019). <https://arxiv.org/abs/1912.06823>

[5] H. Baer, T. Barklow, K. Fujii and others. The International Linear Collider Technical Design Report - Volume 2: Physics. arXiv preprint (2013). <https://arxiv.org/abs/1306.6352>

[6] L. Linssen, A. Miyamoto, M. Stanitzki, H. Weerts. Physics and Detectors at CLIC: CLIC Conceptual Design Report. arXiv preprint (2012). <https://arxiv.org/abs/1202.5940>

[7] G. Moortgat-Pick, T. Abe, G. Alexander and others. The role of polarized positrons and electrons in revealing fundamental interactions at the Linear Collider. Phys.Rept.460:131-243 (2008). <https://arxiv.org/abs/hep-ph/0507011>

[8] The CEPC Study Group. CEPC Conceptual Design Report: Volume 2 - Physics & Detector. arXiv preprint (2018). <https://arxiv.org/abs/1811.10545>

[9] A. Blondel, J. Gluza, S. Jadach and others. Theory for the FCC-ee: Report on the 11th FCC-ee Workshop. CERN Yellow Reports: Monographs, CERN-2020-003 (2019). <https://arxiv.org/abs/1905.05078>

[10] A. Belyaev, N. D. Christensen, A. Pukhov. CalcHEP 3.4 for collider physics within and beyond the Standard Model. arXiv preprint (2012). <https://arxiv.org/abs/1207.6082>

[11] W. Kilian, T. Ohl, J. Reuter. WHIZARD: Simulating Multi-Particle Processes at LHC and ILC. Eur.Phys.J.C71:1742 (2011). <https://arxiv.org/abs/0708.4233>

[12] M. Moretti, T. Ohl, J. Reuter. O'Mega: An Optimizing Matrix Element Generator. arXiv preprint (2001). <https://arxiv.org/abs/hep-ph/0102195>

[13] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[14] Quanterall. PQCF's comparison with seven SANC papers on e⁺e⁻ and e⁻e⁻ processes: all tables, scripts and input. <https://github.com/quanterall/pqcf/blob/main/comparison/ee/README.md>

