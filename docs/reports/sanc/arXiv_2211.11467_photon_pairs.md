# Polarised e⁺e⁻ → γγ recalculated: lowest order, hard photons, QED and weak corrections of arXiv:2211.11467

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the cross sections of photon-pair production in polarised e⁺e⁻ annihilation published by the SANC group [1], with the QED and weak corrections derived anew in PQCF. Thirteen of the 15 lowest-order values agree; the other two, at 160 and 365 GeV, differ in the last digits from both PQCF and BabaYaga. The weak corrections agree for unpolarised beams, but not for polarised ones, where the published values are inconsistent with the paper's own figure of the Z boson's contribution. Six of the nine QED corrections agree; three are 0.07 to 0.08 % higher in PQCF. Both differences are open.

**Keywords:** electroweak corrections, polarised beams, electron-positron collider, SANC, PQCF, reproduction, photon pairs

## 1. Introduction

Photon pairs can measure the luminosity of an electron-positron collider independently of Bhabha scattering, if their cross section is known precisely. The SANC group has published it with complete one-loop corrections and polarised beams [1], and gives the QED and the weak corrections separately.

The corrections come from the group's system SANC [2], and its generator ReneSANCe uses them for simulated events [3]; the methods for such corrections are reviewed in [4]. Polarised beams are planned for the linear colliders ILC [5] and CLIC [6], and [7] describes what they are good for. The circular colliders CEPC [8] and FCC-ee [9] need the same cross sections with still higher precision. For the lowest order and the hard photons there are other programs to compare with, among them CalcHEP [10] and WHIZARD [11], which takes its amplitudes from O'Mega [12].

## 2. What is compared

- **Compared**: the lowest order (15 values), the hard-photon cross sections (3), the QED and the weak corrections (9 values each).
- **Not compared**: the QED results at 1 to 365 GeV in the comparison with BabaYaga, and the distributions.

## 3. Method

The calculation is written in Erlang and does not use SANC, CalcHEP or WHIZARD. The input parameters are those the paper prints, unless stated otherwise below. At least two photons have |cos θ| &lt; 0.9. For its comparison with BabaYaga the paper refers to other papers for the cuts: 45° to 135° at 1 and 10 GeV and 20° to 160° from 91 GeV on give the published numbers.

**Lowest order** (module pq_ee_born). The electron is massless, so only its left- and right-handed couplings appear, and each polarised cross section is a sum over the beams' helicities weighted with (1 ± P(1))(1 ± P(2))/4. The remaining integral over the scattering angle is done numerically in double precision.

**Hard photons** (pq_ee_hard). The amplitudes with one more photon are computed at tree level with the electron's mass kept everywhere: in the spinors, the propagators and the phase space. Photons along a beam therefore need no special treatment, and cross sections for equal helicities, which exist by the mass alone, come out with the others. The phase space is sampled with lattices in five variables; each has 8 copies with independent random shifts, and their spread is the error in brackets. Here ω is 10⁻⁴ of the beam energy.

**QED corrections** (pq_ee_qed). The virtual photon on the electron line, soft photons below an energy ω and the hard photons above it. The virtual part is derived in PQCF: traces in d dimensions, then reduction to master integrals. The collinear logarithms are fixed by the known result for a neutral current [13]. The poles in d − 4 cancel.

**Weak corrections** (pq_ee_weak). A virtual Z or W in the on-shell scheme with α(0), derived in PQCF in the same way. The Z acts on both helicities of the electron, the W on the left-handed one only.

## 4. Results

**Lowest-order cross sections, |cos θ| &lt; 0.9. P(1) is the electron's polarisation, P(2) the positron's.**

| √s, GeV | P(1), P(2) | published, pb | PQCF, pb | difference / error |
|---|---|---|---|---|
| 250 | 0, 0 | 4.2617(1) | 4.26165 | −0.5 |
| 250 | 0.8, 0.3 | 3.2388(1) | 3.23885 | 0.5 |
| 250 | −0.8, 0.3 | 5.2845(1) | 5.28444 | −0.6 |
| 500 | 0, 0 | 1.06542(1) | 1.065412 | −0.8 |
| 500 | 0.8, 0.3 | 0.80972(1) | 0.809713 | −0.7 |
| 500 | −0.8, 0.3 | 1.32112(1) | 1.321111 | −0.9 |
| 1000 | 0, 0 | 0.266353(1) | 0.2663530 | 0.0 |
| 1000 | 0.8, 0.3 | 0.202429(1) | 0.2024283 | −0.7 |
| 1000 | −0.8, 0.3 | 0.330279(1) | 0.3302777 | −1.3 |

**Lowest order, 20° to 160°, from the paper's comparison with BabaYaga.**

| √s, GeV | P(1), P(2) | published, pb | PQCF, pb | difference / error |
|---|---|---|---|---|
| 91 | 0, 0 | 39.822(1) | 39.8214 | −0.6 |
| 160 | 0, 0 | 12.884(1) | 12.8813 | −2.7 |
| 240 | 0, 0 | 5.7252(1) | 5.72502 | −1.8 |
| 365 | 0, 0 | 2.4758(2) | 2.47522 | −2.9 |

**Lowest order, 45° to 135°, likewise.**

| √s, GeV | P(1), P(2) | published, nb | PQCF, nb | difference / error |
|---|---|---|---|---|
| 1 | 0, 0 | 137.532(1) | 137.5306 | −1.4 |
| 10 | 0, 0 | 1.3755(1) | 1.37531 | −1.9 |

**Cross sections with a third, hard photon. SANC, CalcHEP and WHIZARD as published.**

| √s, GeV | P(1), P(2) | SANC, pb | CalcHEP, pb | WHIZARD, pb | PQCF, pb |
|---|---|---|---|---|---|
| 250 | 0, 0 | 4.467(2) | 4.465(1) | 4.465(1) | 4.4656(4) |
| 500 | 0, 0 | 1.177(1) | 1.177(1) | 1.180(1) | 1.17752(7) |
| 1000 | 0, 0 | 0.3095(1) | 0.3096(1) | 0.3097(1) | 0.30966(2) |

**The QED correction in per cent of the lowest-order cross section, for P(1), P(2) as in the head.**

| √s |  | 0, 0 | 0.8, 0.3 | −0.8, 0.3 |
|---|---|---|---|---|
| 250 GeV | SANC | 6.42(4) | 6.48(1) | 6.32(2) |
|  | PQCF, ±0.008 | 6.399 | 6.498 | 6.339 |
| 500 GeV | SANC | 6.67(2) | 6.72(2) | 6.62(2) |
|  | PQCF, ±0.006 | 6.688 | 6.787 | 6.627 |
| 1000 GeV | SANC | 6.90(2) | 7.00(2) | 6.90(4) |
|  | PQCF, ±0.006 | 6.976 | 7.075 | 6.916 |

**The weak correction in per cent of the lowest-order cross section.**

|  |  | 0, 0 | 0.8, 0.3 | −0.8, 0.3 |
|---|---|---|---|---|
| 250 GeV | SANC | −0.32(1) | −0.13(1) | −0.57(1) |
|  | PQCF | −0.320 | −0.116 | −0.595 |
| 500 GeV | SANC | −2.01(1) | 0.24(1) | −5.05(1) |
|  | PQCF | −2.014 | −0.752 | −3.716 |
| 1000 GeV | SANC | −5.14(1) | −2.39(1) | −8.85(1) |
|  | PQCF | −5.144 | −1.964 | −9.433 |

## 5. The lowest order at 160 and 365 GeV

The paper prints 12.884(1) and 2.4758(2) pb. PQCF gives 12.8813 and 2.4752. BabaYaga's values, printed beside them, are 12.881 and 2.4752, and PQCF gives all six of BabaYaga's lowest-order values to their last digit. The difference is about 2·10⁻⁴.

## 6. The weak corrections with polarised beams

For unpolarised beams the three values agree to the last printed digit. For polarised beams they agree at 250 GeV within 0.03, and at 500 GeV and 1 TeV they do not.

The published values can be tested without PQCF. The two polarised columns fix the corrections for a left-handed and for a right-handed electron, and the unpolarised column is consistent with them. For the right-handed electron the table gives −0.03, 1.41 and −0.96 % at the three energies. A right-handed electron does not couple to the W, so this is the virtual Z's part alone. The paper's figure of the Z's part for unpolarised beams is a smooth curve, about −0.1 % at 500 GeV and −0.4 % at 1 TeV. PQCF has −0.12 and −0.39 % for it, and from it −0.01, −0.10 and −0.31 % for the right-handed electron. A value that jumps from −0.03 to 1.41 and to −0.96 does not fit such a curve.

The difference between the table and PQCF is equal and opposite for the two helicities. This is why it does not show without polarisation. Its origin is not known.

## 7. The QED corrections

Six of the nine values agree within 1.4 combined errors. The other three, one at 500 GeV and two at 1 TeV, are 0.07 to 0.08 % higher in PQCF, 3.2 to 3.6 combined errors. At 1 TeV most of it may come from the hard photons: SANC's 0.3095(1) pb is below WHIZARD's 0.3097(1) and PQCF's 0.30966(2), by 0.06(4) % of the lowest-order cross section. The virtual and soft part has no counterpart in the paper's tables. PQCF's agrees with the known closed form to 10⁻⁹.

## 8. How the calculation is checked

- The poles in d − 4 cancel, for the Z and the W separately.
- Both weak parts vanish as s/M² at low energy, which tests the renormalisation without a published number.
- The virtual and soft photons are compared with the known closed form, and the QED correction does not depend on ω.
- Lean 4, a proof assistant, checks the algebra on which the programs rely, for all values of the variables: the dependence on the polarisations, the couplings, and exact statements used by the QED and weak corrections [14]. It does not certify the numbers in the tables, which are double-precision or Monte Carlo results.

## 9. Limitations

- This is a comparison of numbers. Agreement shows that two calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- Where the two differ, this report says which checks PQCF's value has passed. The differences have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.
- The weak corrections of the figure were read from the plot, so the comparison with it is only approximate.

## 10. How to reproduce the results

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
| cut, Tables 1, 4, 5 and 6 |  / cos θ / &lt; 0.9 for at least two photons |
| cut, Table 2 | 20° &lt; θ &lt; 160° |
| cut, Table 3 | 45° &lt; θ &lt; 135° |
| least photon energy ω | 10⁻⁴ √s/2 |

### The commands

**Tables 1 to 3, the lowest order**

```sh
escript comparison/ee/born.escript all | grep 2211.11467
```

The script has no parameters but "all", which prints every value; without it only those outside the printed error appear. The input is in comparison/ee/born.config: for each paper the constants, the cut and the published values. It takes about a second. Each line gives the paper, the process, the energy, the polarisations {P(1), P(2)}, the published value with its error, and PQCF's value.

**Table 4, the hard photons**

```sh
escript comparison/ee/hard.escript gamma_gamma 4000000 1
```

The arguments are PROCESS, POINTS and SEED. POINTS is the number of points in each of 8 copies of the sampling lattice, SEED the start of the random numbers. With the same POINTS and SEED (default 1) the result is the same to the last digit. Another SEED gives a statistically independent value; the error falls with more points. The photon's least energy ω is 10⁻⁴ √s/2. Each line gives the energy, the polarisations, and the cross section in pb with its error.

**Table 5, the QED corrections**

```sh
escript comparison/ee/qed.escript gamma_gamma 4000000 1
```

The arguments are PROCESS, POINTS and SEED as for the hard photons. Each line gives the lowest-order cross section and the QED correction in per cent of it, with its Monte Carlo error. With 4000000 points it takes several minutes on six cores; 200000 give a first check in less than a minute, with a larger error.

**Table 6, the weak corrections**

```sh
escript comparison/ee/weak.escript | head -12
```

The script has no parameters. The head of each block has the parts of the Z and the W for a left- and a right-handed electron, which the section on the polarised beams uses. These integrals have no random numbers.

### Another energy, polarisation or parameter

Every number can be computed alone. pq_ee_weak:delta takes the process, the energy in GeV, the polarisations {P(1), P(2)} and the options. For example, the disputed weak correction at 500 GeV:

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
X = pq_ee_weak:delta(gamma_gamma, 500, {0.8, 0.3}, #{cos_max => 0.9}),
io:format("~.3f %~n", [X]),
halt().'
```

This prints −0.752 %, where 0.24(1) is published.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    ee_born.lean ee_hard.lean ee_qed.lean \
    ee_weak.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 4 of 4 certificates valid".

The published values with their inputs, and the points and seeds of the Monte Carlo runs, are in the same folder [15].

## 11. Conclusion

The lowest-order cross sections and the weak corrections without polarisation are confirmed. The weak corrections with polarised beams at 500 GeV and 1 TeV should be checked by the authors, since they disagree with the paper's own figure. Three of the nine QED corrections differ by 0.07 to 0.08 %, which matters if this process is to measure a luminosity to 10⁻³ or better.

## References

[1] S. Bondarenko, Ya. Dydyshka, L. Kalinovskaya, A. Kampf, L. Rumyantsev, R. Sadykov, V. Yermolchyk. One-loop radiative corrections to photon-pair production in polarized positron-electron annihilation. Phys. Rev. D 107, 073003 (2023). <https://arxiv.org/abs/2211.11467>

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

[13] F. A. Berends, W. L. van Neerven, G. J. H. Burgers. Nucl. Phys. B 297, 429 (1988). <https://doi.org/10.1016/0550-3213(88)90313-6>

[14] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[15] Quanterall. PQCF's comparison with seven SANC papers on e⁺e⁻ and e⁻e⁻ processes: all tables, scripts and input. <https://github.com/quanterall/pqcf/blob/main/comparison/ee/README.md>

