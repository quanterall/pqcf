# Polarised e⁺e⁻ → ZZ recalculated: lowest order, hard photons, QED and weak corrections of arXiv:2401.13402

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the cross sections of e⁺e⁻ → ZZ with polarised beams published by the SANC group [1], with all parts of the one-loop correction derived anew in PQCF. The 21 weak corrections agree to 0.013 % of the lowest-order cross section or better, for energies of 250, 500 and 1000 GeV and seven combinations of polarisations, and all 21 QED corrections agree within the errors. Twenty of the 21 lowest-order values agree within 2.5 units of the last printed digit; the last, 0.94571 pb at 1 TeV, is a misprint of the decimal point for 0.094571 pb.

**Keywords:** electroweak corrections, polarised beams, electron-positron collider, SANC, PQCF, reproduction, Z pairs

## 1. Introduction

Z pairs are a background to Higgs production and a test of the neutral gauge couplings. The SANC group has recalculated their cross section with complete one-loop electroweak corrections and polarised beams [1], and gives the QED and the weak corrections separately, so each part can be compared on its own.

The corrections come from the group's system SANC [2], and its generator ReneSANCe uses them for simulated events [3]; the methods for such corrections are reviewed in [4]. Polarised beams are planned for the linear colliders ILC [5] and CLIC [6], and [7] describes what they are good for. The circular colliders CEPC [8] and FCC-ee [9] need the same cross sections with still higher precision. For the lowest order and the hard photons there are other programs to compare with, among them CalcHEP [10] and WHIZARD [11], which takes its amplitudes from O'Mega [12].

## 2. What is compared

- **Compared**: the lowest order, the QED and the weak corrections (21 values each), the hard-photon cross sections of SANC, CalcHEP and WHIZARD (9 values each), and the weak corrections in the Gμ scheme (3 values).
- **Not compared**: the photon radiation beyond the first order, the decay of the Z pair to four muons, and the distributions.

## 3. Method

The calculation is written in Erlang and does not use SANC, CalcHEP or WHIZARD. The input parameters are those the paper prints, unless stated otherwise below. There is no cut on the angles.

**Lowest order** (module pq_ee_born). The electron is massless, so only its left- and right-handed couplings appear, and each polarised cross section is a sum over the beams' helicities weighted with (1 ± P(1))(1 ± P(2))/4. The remaining integral over the scattering angle is done numerically in double precision. The amplitude is that of Brown and Mikaelian [13].

**Hard photons** (pq_ee_hard). The amplitudes with one more photon are computed at tree level with the electron's mass kept everywhere: in the spinors, the propagators and the phase space. Photons along a beam therefore need no special treatment, and cross sections for equal helicities, which exist by the mass alone, come out with the others. The phase space is sampled with lattices in five variables; each has 8 copies with independent random shifts, and their spread is the error in brackets. Here ω is 10⁻⁴ of the beam energy.

**QED corrections** (pq_ee_qed). The virtual photon on the electron line, soft photons below an energy ω and the hard photons above it. The virtual part is derived in PQCF: traces in d dimensions, then reduction to master integrals. The collinear logarithms are fixed by the known result for a neutral current [14]. The poles in d − 4 cancel.

**Weak corrections** (pq_ee_weak_zz) use the on-shell scheme with α(0) and the conventions of Denner [15]: the Z and W between the electron's lines and on the outer Z, a box with the Higgs boson between two Z, the self-energies with all fermions, and the fermion triangles with three Z, which are at most 0.04 %.

## 4. Results

**Lowest-order cross sections. P(1) is the electron's polarisation, P(2) the positron's. The value at 1000 GeV for 0.8, 0 is discussed below.**

| √s, GeV | P(1), P(2) | published, pb | PQCF, pb | difference / error |
|---|---|---|---|---|
| 250 | 0, 0 | 1.0198(1) | 1.01980 | 0.0 |
| 250 | 1, −1 | 1.2070(1) | 1.20699 | −0.1 |
| 250 | −1, 1 | 2.8722(1) | 2.87221 | 0.1 |
| 250 | −0.8, 0.3 | 1.7225(1) | 1.72249 | −0.1 |
| 250 | 0.8, −0.3 | 0.80661(1) | 0.806614 | 0.4 |
| 250 | −0.8, 0 | 1.3529(1) | 1.35284 | −0.6 |
| 250 | 0.8, 0 | 0.68675(1) | 0.686754 | 0.4 |
| 500 | 0, 0 | 0.38530(1) | 0.385297 | −0.3 |
| 500 | 1, −1 | 0.45604(1) | 0.456020 | −2.0 |
| 500 | −1, 1 | 1.08518(2) | 1.085169 | −0.6 |
| 500 | −0.8, 0.3 | 0.65079(1) | 0.650785 | −0.5 |
| 500 | 0.8, −0.3 | 0.30476(1) | 0.304752 | −0.8 |
| 500 | −0.8, 0 | 0.51115(1) | 0.511127 | −2.3 |
| 500 | 0.8, 0 | 0.25947(1) | 0.259467 | −0.3 |
| 1000 | 0, 0 | 0.14044(1) | 0.140439 | −0.1 |
| 1000 | 1, −1 | 0.16622(1) | 0.166217 | −0.3 |
| 1000 | −1, 1 | 0.39556(2) | 0.395538 | −1.1 |
| 1000 | −0.8, 0.3 | 0.23722(1) | 0.237207 | −1.3 |
| 1000 | 0.8, −0.3 | 0.11108(1) | 0.111081 | 0.1 |
| 1000 | −0.8, 0 | 0.18631(1) | 0.186303 | −0.7 |
| 1000 | 0.8, 0 | 0.94571(1) | 0.094574 | −85113.6 |

**Cross sections with a hard photon. SANC, CalcHEP and WHIZARD as published.**

| √s, GeV | P(1), P(2) | SANC, fb | CalcHEP, fb | WHIZARD, fb | PQCF, fb |
|---|---|---|---|---|---|
| 250 | 0, 0 | 985.3(1) | 985.2(1) | 985.4(1) | 985.31(5) |
| 250 | 1, −1 | 1165.8(1) | 1165.7(1) | 1166.0(1) | 1165.84(6) |
| 250 | −1, 1 | 2774.2(1) | 2774.1(1) | 2774.3(1) | 2774.3(2) |
| 500 | 0, 0 | 433.1(1) | 433.1(1) | 433.2(1) | 433.11(9) |
| 500 | 1, −1 | 511.7(1) | 511.9(1) | 511.7(1) | 511.80(11) |
| 500 | −1, 1 | 1217.8(1) | 1217.6(1) | 1218.1(1) | 1217.9(3) |
| 1000 | 0, 0 | 173.0(1) | 173.0(1) | 173.0(1) | 173.01(13) |
| 1000 | 1, −1 | 204.2(1) | 204.3(1) | 204.2(1) | 204.2(2) |
| 1000 | −1, 1 | 486.0(1) | 486.1(1) | 486.0(1) | 486.0(4) |

**The QED correction in per cent of the lowest-order cross section, for P(1), P(2) as in the head. The printed error is 0.01; that of PQCF, common to a row, is given with ±.**

| √s |  | 0, 0 | 1, −1 | −1, 1 | −0.8, 0.3 | 0.8, −0.3 | −0.8, 0 | 0.8, 0 |
|---|---|---|---|---|---|---|---|---|
| 250 GeV | SANC | −1.36 | −1.39 | −1.39 | −1.38 | −1.37 | −1.37 | −1.34 |
|  | PQCF, ±0.004 | −1.361 | −1.388 | −1.388 | −1.376 | −1.362 | −1.368 | −1.348 |
| 500 GeV | SANC | 9.49 | 9.32 | 9.32 | 9.40 | 9.49 | 9.46 | 9.58 |
|  | PQCF, ±0.021 | 9.515 | 9.338 | 9.338 | 9.418 | 9.508 | 9.472 | 9.600 |
| 1000 GeV | SANC | 15.90 | 15.58 | 15.59 | 15.73 | 15.89 | 15.82 | 16.06 |
|  | PQCF, ±0.077 | 15.949 | 15.626 | 15.626 | 15.772 | 15.935 | 15.871 | 16.103 |

**The weak correction in per cent of the lowest-order cross section. The printed error is 0.01 or 0.02.**

|  |  | 0, 0 | 1, −1 | −1, 1 | −0.8, 0.3 | 0.8, −0.3 | −0.8, 0 | 0.8, 0 |
|---|---|---|---|---|---|---|---|---|
| 250 GeV | SANC | 0.29 | 23.32 | −9.39 | −8.59 | 19.24 | −7.93 | 16.48 |
|  | PQCF | 0.284 | 23.319 | −9.396 | −8.594 | 19.242 | −7.937 | 16.478 |
| 500 GeV | SANC | −2.25 | 23.17 | −12.94 | −12.05 | 18.67 | −11.33 | 15.62 |
|  | PQCF | −2.255 | 23.170 | −12.940 | −12.054 | 18.670 | −11.329 | 15.619 |
| 1000 GeV | SANC | −4.72 | 23.13 | −16.43 | −15.46 | 18.21 | −14.67 | 14.87 |
|  | PQCF | −4.732 | 23.138 | −16.443 | −15.472 | 18.205 | −14.678 | 14.861 |

In the Gμ scheme the cross sections of the paper's Table 3 give weak corrections of −5.82, −8.45 and −11.01 % at the three energies. PQCF has −5.81, −8.45 and −11.01 %.

At 1 TeV PQCF's weak correction is 0.01 lower for a left-handed electron, 1.2 to 1.3 printed errors.

## 5. A misprint in the lowest order

At 1 TeV, for P(1) = 0.8 and an unpolarised positron beam, the paper prints 0.94571(1) pb. PQCF gives 0.094574 pb. The ratio of this column to the unpolarised one is 0.673 at 250 and 500 GeV, which with 0.14044 pb gives 0.0946 pb as well. The decimal point is misplaced; the corrections in the same column are not affected.

## 6. How the calculation is checked

- The poles in d − 4 cancel for both helicities.
- The lowest order is compared with the closed form of the total cross section, and the left-right asymmetry does not depend on energy or angle.
- The QED correction does not depend on ω.
- Lean 4, a proof assistant, checks the algebra on which the programs rely, for all values of the variables: the dependence on the polarisations, the couplings, the antiderivative of the cross section, and the statements that the evaluation of the QED and weak corrections uses [16]. It does not certify the numbers in the tables, which are double-precision or Monte Carlo results.

## 7. Limitations

- This is a comparison of numbers. Agreement shows that two calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- Where the two differ, this report says which checks PQCF's value has passed. The differences have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.
- The weak corrections with α(0) depend on effective light-quark masses, which stand for the hadronic vacuum polarisation.
- In the Gμ scheme the loops are taken with α(Gμ) here, as the published numbers for this process require.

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
| fine structure constant α(0) | 0.0072973525693 |
| W mass | 80.379 GeV |
| Z mass | 91.1876 GeV |
| Z width | 2.4952 GeV |
| Higgs mass | 125 GeV |
| electron mass (photons) | 0.51099895 MeV |
| top quark, tau lepton | 172.76, 1.77686 GeV |
| light quarks u, d, s | 0.062, 0.083, 0.215 GeV |
| c, b quarks | 1.5, 4.7 GeV |
| cut | none |
| least photon energy ω | 10⁻⁴ √s/2 |

The masses of the other fermions are those of pq_ew:parameters().

### The commands

**Table 1, the lowest order**

```sh
escript comparison/ee/born.escript all | grep 2401.13402
```

The script has no parameters but "all", which prints every value; without it only those outside the printed error appear. The input is in comparison/ee/born.config: for each paper the constants, the cut and the published values. It takes about a second. Each line gives the paper, the process, the energy, the polarisations {P(1), P(2)}, the published value with its error, and PQCF's value.

**Table 2, the hard photons**

```sh
escript comparison/ee/hard.escript z_z 40000 1
```

The arguments are PROCESS, POINTS and SEED. POINTS is the number of points in each of 8 copies of the sampling lattice, SEED the start of the random numbers. With the same POINTS and SEED (default 1) the result is the same to the last digit. Another SEED gives a statistically independent value; the error falls with more points. The photon's least energy ω is 10⁻⁴ √s/2. Each line gives the energy, the polarisations, and the cross section in pb with its error.

**Table 3, the QED corrections**

```sh
escript comparison/ee/qed.escript z_z 200000 1
```

The arguments are PROCESS, POINTS and SEED as for the hard photons. Each line gives the lowest-order cross section and the QED correction in per cent of it, with its Monte Carlo error.

**Table 4, the weak corrections**

```sh
escript comparison/ee/weak.escript | grep -A 7 "Z Z"
```

The script has no parameters. The head of each block has the unpolarised correction in the Gμ scheme. These integrals have no random numbers.

### Another energy, polarisation or parameter

Every number can be computed alone. pq_ee_born:total takes the process, the energy in GeV, the polarisations {P(1), P(2)} and the options: cos_max is the cut on |cos θ|, 1 for none. For example, the misprinted value:

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
P = pq_ee_born:parameters(),
X = pq_ee_born:total(z_z, 1000, {0.8, 0}, #{cos_max => 1, parameters => P}),
io:format("~.6g pb~n", [X]),
halt().'
```

This prints 9.45744e-2 pb, where 0.94571(1) is printed.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    ee_born.lean ee_hard.lean ee_qed.lean \
    ee_weak_zz.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 4 of 4 certificates valid".

The published values with their inputs, and the points and seeds of the Monte Carlo runs, are in the same folder [17].

## 9. Conclusion

Two calculations made separately agree for the lowest order, the hard photons, the QED and the weak corrections, polarised beams included, apart from one misplaced decimal point.

## References

[1] S. Bondarenko, Ya. Dydyshka, L. Kalinovskaya, R. Sadykov, V. Yermolchyk. One-loop electroweak radiative corrections to polarized e⁺e⁻ → ZZ process (2024). <https://arxiv.org/abs/2401.13402>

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

