# Polarised e⁺e⁻ → γZ recalculated: lowest order, hard photons, QED and weak corrections of arXiv:2111.11490

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the cross sections of e⁺e⁻ → γZ with polarised beams published by the SANC group [1], with all parts of the one-loop correction derived anew in PQCF. All 21 lowest-order values and all 21 weak corrections agree within the printed error, for energies of 250, 500 and 1000 GeV and seven combinations of beam polarisations. The 21 QED corrections agree to 0.04 % of the lowest-order cross section, 18 of them within two errors. The results in the Gμ scheme agree as well. Only one value is in doubt: a small hard-photon cross section at 1 TeV, 0.202 pb, which by symmetry must equal another in the same table, 0.206 pb.

**Keywords:** electroweak corrections, polarised beams, electron-positron collider, SANC, PQCF, reproduction, photon and Z production

## 1. Introduction

The production of a photon with a Z boson tests the couplings among the neutral gauge bosons, which are absent in the Standard Model at lowest order. The SANC group has published its cross section with complete one-loop electroweak corrections and polarised beams [1], and gives the QED and the weak corrections separately. This makes the paper a strong test: each part can be compared on its own.

The corrections come from the group's system SANC [2], and its generator ReneSANCe uses them for simulated events [3]; the methods for such corrections are reviewed in [4]. Polarised beams are planned for the linear colliders ILC [5] and CLIC [6], and [7] describes what they are good for. The circular colliders CEPC [8] and FCC-ee [9] need the same cross sections with still higher precision. For the lowest order and the hard photons there are other programs to compare with, among them CalcHEP [10] and WHIZARD [11], which takes its amplitudes from O'Mega [12].

## 2. What is compared

- **Compared**: the lowest order, the QED and the weak corrections (21 values each), the hard-photon cross sections of SANC, CalcHEP and WHIZARD (12 values each), and the weak corrections in the Gμ scheme (3 values).
- **Not compared**: the angular distributions and the left-right asymmetry, which the paper gives as figures.

## 3. Method

The calculation is written in Erlang and does not use SANC, CalcHEP or WHIZARD. The input parameters are those the paper prints, unless stated otherwise below. The Z and at least one photon have |cos θ| &lt; 0.9; the hard-photon table is calculated without such a cut.

**Lowest order** (module pq_ee_born). The electron is massless, so only its left- and right-handed couplings appear, and each polarised cross section is a sum over the beams' helicities weighted with (1 ± P(1))(1 ± P(2))/4. The remaining integral over the scattering angle is done numerically in double precision. The amplitude is that of Brown and Mikaelian [13].

**Hard photons** (pq_ee_hard). The amplitudes with one more photon are computed at tree level with the electron's mass kept everywhere: in the spinors, the propagators and the phase space. Photons along a beam therefore need no special treatment, and cross sections for equal helicities, which exist by the mass alone, come out with the others. The phase space is sampled with lattices in five variables; each has 8 copies with independent random shifts, and their spread is the error in brackets. Here ω is 10⁻⁴ of the beam energy.

**QED corrections** (pq_ee_qed). The virtual photon on the electron line, soft photons below an energy ω and the hard photons above it. The virtual part is derived in PQCF: traces in d dimensions, then reduction to master integrals. The collinear logarithms are fixed by the known result for a neutral current [14]. The poles in d − 4 cancel.

**Weak corrections** (pq_ee_weak_gz) use the on-shell scheme with α(0) and the conventions of Denner [15]. The Z and W between the electron's lines and on the outer Z are derived in PQCF. The self-energies have all fermions, and the fermion triangles γ*, Z* → γZ are included; they are 0.1 % at 250 and 500 GeV.

## 4. Results

**Lowest-order cross sections. P(1) is the electron's polarisation, P(2) the positron's.**

| √s, GeV | P(1), P(2) | published, pb | PQCF, pb | difference / error |
|---|---|---|---|---|
| 250 | 0, 0 | 4.094(1) | 4.0945 | 0.5 |
| 250 | 1, −1 | 6.353(1) | 6.3528 | −0.2 |
| 250 | −1, 1 | 10.025(1) | 10.0251 | 0.1 |
| 250 | −0.8, 0.3 | 6.087(1) | 6.0870 | 0.0 |
| 250 | 0.8, −0.3 | 4.067(1) | 4.0673 | 0.3 |
| 250 | −0.8, 0 | 4.829(1) | 4.8289 | −0.1 |
| 250 | 0.8, 0 | 3.360(1) | 3.3600 | 0.0 |
| 500 | 0, 0 | 0.8335(1) | 0.83348 | −0.2 |
| 500 | 1, −1 | 1.2932(1) | 1.29320 | 0.0 |
| 500 | −1, 1 | 2.0407(1) | 2.04073 | 0.3 |
| 500 | −0.8, 0.3 | 1.2391(1) | 1.23909 | −0.1 |
| 500 | 0.8, −0.3 | 0.82795(1) | 0.827946 | −0.4 |
| 500 | −0.8, 0 | 0.98299(1) | 0.982989 | −0.1 |
| 500 | 0.8, 0 | 0.68398(1) | 0.683975 | −0.5 |
| 1000 | 0, 0 | 0.19860(1) | 0.198595 | −0.5 |
| 1000 | 1, −1 | 0.30813(1) | 0.308132 | 0.2 |
| 1000 | −1, 1 | 0.48625(1) | 0.486248 | −0.2 |
| 1000 | −0.8, 0.3 | 0.29524(1) | 0.295240 | 0.0 |
| 1000 | 0.8, −0.3 | 0.19728(1) | 0.197276 | −0.4 |
| 1000 | −0.8, 0 | 0.23422(1) | 0.234218 | −0.2 |
| 1000 | 0.8, 0 | 0.16297(1) | 0.162972 | 0.2 |

**Cross sections with a second, hard photon. SANC, CalcHEP and WHIZARD as published.**

| √s, GeV | P(1), P(2) | SANC, pb | CalcHEP, pb | WHIZARD, pb | PQCF, pb |
|---|---|---|---|---|---|
| 250 | −1, −1 | 2.51(1) | 2.53(1) | 2.53(1) | 2.532(7) |
| 250 | 1, −1 | 69.74(1) | 69.75(1) | 69.75(1) | 69.76(2) |
| 250 | −1, 1 | 110.09(1) | 110.09(1) | 110.07(2) | 110.08(3) |
| 250 | 1, 1 | 2.53(1) | 2.53(1) | 2.53(1) | 2.536(11) |
| 500 | −1, −1 | 0.74(1) | 0.76(1) | 0.76(1) | 0.754(7) |
| 500 | 1, −1 | 17.04(1) | 17.03(1) | 17.05(1) | 17.037(5) |
| 500 | −1, 1 | 26.89(1) | 26.88(1) | 26.90(1) | 26.885(8) |
| 500 | 1, 1 | 0.75(1) | 0.76(1) | 0.76(1) | 0.755(6) |
| 1000 | −1, −1 | 0.202(1) | 0.206(1) | 0.206(1) | 0.206(5) |
| 1000 | 1, −1 | 4.604(1) | 4.603(1) | 4.603(1) | 4.604(2) |
| 1000 | −1, 1 | 7.266(1) | 7.267(1) | 7.265(1) | 7.265(3) |
| 1000 | 1, 1 | 0.206(1) | 0.206(1) | 0.206(1) | 0.206(4) |

**The QED correction in per cent of the lowest-order cross section, for P(1), P(2) as in the head. The printed error is 0.01; that of PQCF, common to a row, is given with ±.**

| √s |  | 0, 0 | 1, −1 | −1, 1 | −0.8, 0.3 | 0.8, −0.3 | −0.8, 0 | 0.8, 0 |
|---|---|---|---|---|---|---|---|---|
| 250 GeV | SANC | 7.63 | 7.52 | 7.50 | 7.57 | 7.60 | 7.61 | 7.65 |
|  | PQCF, ±0.007 | 7.639 | 7.513 | 7.513 | 7.577 | 7.609 | 7.620 | 7.666 |
| 500 GeV | SANC | 7.35 | 7.21 | 7.20 | 7.26 | 7.33 | 7.33 | 7.40 |
|  | PQCF, ±0.006 | 7.358 | 7.202 | 7.202 | 7.282 | 7.322 | 7.335 | 7.393 |
| 1000 GeV | SANC | 7.56 | 7.38 | 7.39 | 7.51 | 7.52 | 7.55 | 7.58 |
|  | PQCF, ±0.007 | 7.574 | 7.416 | 7.416 | 7.497 | 7.537 | 7.550 | 7.608 |

**The weak correction in per cent of the lowest-order cross section. The printed error is 0.01.**

|  |  | 0, 0 | 1, −1 | −1, 1 | −0.8, 0.3 | 0.8, −0.3 | −0.8, 0 | 0.8, 0 |
|---|---|---|---|---|---|---|---|---|
| 250 GeV | SANC | 2.01 | 11.68 | −4.12 | −3.55 | 10.31 | −3.08 | 9.32 |
|  | PQCF | 2.006 | 11.677 | −4.123 | −3.546 | 10.314 | −3.084 | 9.320 |
| 500 GeV | SANC | −1.69 | 11.60 | −10.12 | −9.33 | 9.72 | −8.69 | 8.36 |
|  | PQCF | −1.694 | 11.600 | −10.118 | −9.325 | 9.727 | −8.689 | 8.360 |
| 1000 GeV | SANC | −8.13 | 11.47 | −20.55 | −19.38 | 8.71 | −18.45 | 6.70 |
|  | PQCF | −8.129 | 11.474 | −20.552 | −19.382 | 8.712 | −18.445 | 6.697 |

In the Gμ scheme the cross sections of the paper's Table 3 give weak corrections of −3.706, −7.406 and −13.838 % at the three energies. PQCF has −3.707, −7.406 and −13.841 %.

## 5. A value that breaks a symmetry

Exchanging particles with antiparticles together with a reflection (CP) turns an electron and a positron of helicity −1, −1 into a pair of helicity 1, 1. The total cross sections for the two must therefore be equal. In the hard-photon table SANC's values at 1 TeV are 0.202(1) and 0.206(1) pb. CalcHEP and WHIZARD have 0.206(1) for both, and PQCF 0.206 with a larger error. The value 0.202 is probably a statistical fluctuation larger than its stated error. Its effect is small: equal helicities make up about 3 % of the hard-photon cross section of unpolarised beams, and the deviation is 2 % of one of the two values.

## 6. How the calculation is checked

- The poles in d − 4 cancel for both helicities, for any masses of the W, the top quark and the Higgs boson.
- Far above the Z mass, γZ with a photon's couplings goes over to γγ, for which the QED correction is known in closed form and comes out to 10⁻⁹.
- The QED correction does not depend on ω.
- Lean 4, a proof assistant, checks the algebra on which the programs rely, for all values of the variables: the dependence on the polarisations, the couplings, and the statements that the evaluation of the QED and weak corrections uses [16]. It does not certify the numbers in the tables, which are double-precision or Monte Carlo results.

## 7. Limitations

- This is a comparison of numbers. Agreement shows that two calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- Where the two differ, this report says which checks PQCF's value has passed. The differences have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.
- The weak corrections with α(0) depend on effective light-quark masses (0.062, 0.083 and 0.215 GeV here), which stand for the hadronic vacuum polarisation.
- PQCF's QED corrections have a Monte Carlo error of up to 0.007 %, below the printed one of 0.01 %.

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
| Z mass | 91.1876 GeV |
| Z width | 2.49977 GeV |
| Higgs mass | 125 GeV |
| electron mass (hard photons) | 0.51099907 MeV |
| light quarks u, d, s | 0.062, 0.083, 0.215 GeV |
| c, b quarks | 1.5, 4.7 GeV |
| cut, except in Table 2 |  / cos θ / &lt; 0.9 for the Z and at least one photon |
| least photon energy ω | 10⁻⁴ √s/2 |

The masses of the other fermions are those of pq_ew:parameters().

### The commands

**Table 1, the lowest order**

```sh
escript comparison/ee/born.escript all | grep 2111.11490
```

The script has no parameters but "all", which prints every value; without it only those outside the printed error appear. The input is in comparison/ee/born.config: for each paper the constants, the cut and the published values. It takes about a second. Each line gives the paper, the process, the energy, the polarisations {P(1), P(2)}, the published value with its error, and PQCF's value.

**Table 2, the hard photons**

```sh
escript comparison/ee/hard.escript gamma_z 200000 1
```

The arguments are PROCESS, POINTS and SEED. POINTS is the number of points in each of 8 copies of the sampling lattice, SEED the start of the random numbers. With the same POINTS and SEED (default 1) the result is the same to the last digit. Another SEED gives a statistically independent value; the error falls with more points. The photon's least energy ω is 10⁻⁴ √s/2. Each line gives the energy, the polarisations, and the cross section in pb with its error.

**Table 3, the QED corrections**

```sh
escript comparison/ee/qed.escript gamma_z 4000000 1
```

The arguments are PROCESS, POINTS and SEED as for the hard photons. Each line gives the lowest-order cross section and the QED correction in per cent of it, with its Monte Carlo error. With 4000000 points it takes several minutes on six cores; 200000 give a first check in less than a minute, with a larger error.

**Table 4, the weak corrections**

```sh
escript comparison/ee/weak.escript | grep -A 7 "gamma Z"
```

The script has no parameters. The head of each block has the unpolarised correction in the Gμ scheme. These integrals have no random numbers.

### Another energy, polarisation or parameter

Every number can be computed alone. pq_ee_weak:delta takes the process, the energy in GeV, the polarisations {P(1), P(2)} and the options; scheme => gmu gives the Gμ scheme. For example, the weak correction at 500 GeV for fully polarised beams:

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
P = #{alpha => 1 / 137.03599976, mw => 80.451495, mz => 91.1876, mh => 125.0},
X = pq_ee_weak:delta(gamma_z, 500, {-1, 1}, #{cos_max => 0.9, parameters => P}),
io:format("~.3f %~n", [X]),
halt().'
```

This prints −10.118 %, where −10.12(1) is published.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    ee_born.lean ee_hard.lean ee_qed.lean \
    ee_weak_gz.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 4 of 4 certificates valid".

The published values with their inputs, and the points and seeds of the Monte Carlo runs, are in the same folder [17].

## 9. Conclusion

Two calculations made separately agree for every table of the paper, polarised beams included, apart from one small hard-photon value. For the stated input, the published corrections are confirmed at the level of their printed error.

## References

[1] S. Bondarenko, Ya. Dydyshka, L. Kalinovskaya, L. Rumyantsev, R. Sadykov, V. Yermolchyk. One-loop electroweak radiative corrections to polarized e⁺e⁻ → γZ process (2021). <https://arxiv.org/abs/2111.11490>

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

[13] R. W. Brown, K. O. Mikaelian. Phys. Rev. D 19, 922 (1979). <https://doi.org/10.1103/PhysRevD.19.922>

[14] F. A. Berends, W. L. van Neerven, G. J. H. Burgers. Nucl. Phys. B 297, 429 (1988). <https://doi.org/10.1016/0550-3213(88)90313-6>

[15] A. Denner. Techniques for the calculation of electroweak radiative corrections at the one-loop level and results for W-physics at LEP200. Fortschr. Phys. 41, 307 (1993). <https://arxiv.org/abs/0709.1075>

[16] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[17] Quanterall. PQCF's comparison with seven SANC papers on e⁺e⁻ and e⁻e⁻ processes: all tables, scripts and input. <https://github.com/quanterall/pqcf/blob/main/comparison/ee/README.md>

