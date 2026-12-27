# Polarised Bhabha scattering recalculated: the lowest-order and hard-photon cross sections of arXiv:1801.00125

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the lowest-order and hard-photon cross sections of polarised Bhabha scattering, e⁺e⁻ → e⁺e⁻, published by the SANC group [1], with PQCF, a separate program. All 12 lowest-order values at 250, 500 and 1000 GeV agree within two units of the last printed digit, and all 12 hard-photon values agree within the errors. The comparison shows that the published tables were computed with a Z mass of 91.1867 GeV, not with the printed 91.1876 GeV. The virtual corrections, and with them the complete one-loop cross sections, are not recalculated here.

**Keywords:** electroweak corrections, polarised beams, electron-positron collider, SANC, PQCF, reproduction, Bhabha scattering

## 1. Introduction

Bhabha scattering measures the luminosity of electron-positron colliders, so its cross section must be known precisely, also for polarised beams. The SANC group has published it with complete one-loop electroweak corrections [1], together with a comparison with WHIZARD for the parts that WHIZARD can compute. This report repeats two of these parts with a third program, PQCF [2].

The corrections come from the group's system SANC [3], and its generator ReneSANCe uses them for simulated events [4]; the methods for such corrections are reviewed in [5]. Polarised beams are planned for the linear colliders ILC [6] and CLIC [7], and [8] describes what they are good for. The circular colliders CEPC [9] and FCC-ee [10] need the same cross sections with still higher precision. For the lowest order and the hard photons there are other programs to compare with, among them CalcHEP [11] and WHIZARD [12], which takes its amplitudes from O'Mega [13].

## 2. What is compared

- **Compared**: the lowest-order cross sections (12 values of the paper's table with the one-loop results) and the cross sections with a hard photon above 1 GeV (12 values of the comparison with WHIZARD).
- **Not compared**: the one-loop cross sections and the relative corrections δ, the left-right asymmetry, and the angular distributions. PQCF has no virtual corrections for this process yet.

## 3. Method

The calculation is written in Erlang and does not use SANC, CalcHEP or WHIZARD. The input parameters are those the paper prints, unless stated otherwise below. Both final leptons have |cos θ| &lt; 0.9.

**Lowest order** (module pq_ee_born). The electron is massless, so only its left- and right-handed couplings appear, and each polarised cross section is a sum over the beams' helicities weighted with (1 ± P(1))(1 ± P(2))/4. The remaining integral over the scattering angle is done numerically in double precision.

**Hard photons** (pq_ee_hard). The amplitudes with one more photon are computed at tree level with the electron's mass kept everywhere: in the spinors, the propagators and the phase space. Photons along a beam therefore need no special treatment, and cross sections for equal helicities, which exist by the mass alone, come out with the others. The phase space is sampled with lattices in five variables; each has 8 copies with independent random shifts, and their spread is the error in brackets.

## 4. Results

**Lowest-order cross sections. P(1) is the electron's polarisation, P(2) the positron's; the brackets give the printed error in the last digit.**

| √s, GeV | P(1), P(2) | published, pb | PQCF, pb | difference / error |
|---|---|---|---|---|
| 250 | 0, 0 | 56.6763(1) | 56.67623 | −0.7 |
| 250 | −0.8, 0 | 57.7738(1) | 57.77383 | 0.3 |
| 250 | −0.8, −0.6 | 56.2725(4) | 56.27207 | −1.1 |
| 250 | −0.8, 0.6 | 59.2753(5) | 59.27560 | 0.6 |
| 500 | 0, 0 | 14.3789(1) | 14.37890 | 0.0 |
| 500 | −0.8, 0 | 15.0305(1) | 15.03054 | 0.4 |
| 500 | −0.8, −0.6 | 12.7061(1) | 12.70600 | −1.0 |
| 500 | −0.8, 0.6 | 17.3550(2) | 17.35509 | 0.4 |
| 1000 | 0, 0 | 3.67921(1) | 3.679209 | −0.1 |
| 1000 | −0.8, 0 | 3.90568(1) | 3.905683 | 0.3 |
| 1000 | −0.8, −0.6 | 3.03577(3) | 3.035783 | 0.4 |
| 1000 | −0.8, 0.6 | 4.77562(5) | 4.775582 | −0.8 |

With the Z mass discussed below, 10 of the 12 values agree within one printed error and all within two, which is rounding.

**Cross sections with a photon above 1 GeV. SANC and WHIZARD as published.**

| √s, GeV | P(1), P(2) | SANC, pb | WHIZARD, pb | PQCF, pb |
|---|---|---|---|---|
| 250 | 0, 0 | 48.65(1) | 48.62(1) | 48.70(9) |
| 250 | −0.8, 0 | 49.56(1) | 49.58(1) | 49.66(9) |
| 250 | −0.8, −0.6 | 48.78(1) | 48.74(1) | 48.83(9) |
| 250 | −0.8, 0.6 | 50.44(1) | 50.40(1) | 50.50(10) |
| 500 | 0, 0 | 15.12(1) | 15.14(1) | 15.15(3) |
| 500 | −0.8, 0 | 15.79(1) | 15.81(1) | 15.82(3) |
| 500 | −0.8, −0.6 | 13.55(1) | 13.54(1) | 13.55(3) |
| 500 | −0.8, 0.6 | 18.11(2) | 18.07(1) | 18.09(4) |
| 1000 | 0, 0 | 4.694(1) | 4.693(1) | 4.695(9) |
| 1000 | −0.8, 0 | 4.975(1) | 4.976(1) | 4.979(10) |
| 1000 | −0.8, −0.6 | 3.913(1) | 3.912(1) | 3.914(7) |
| 1000 | −0.8, 0.6 | 6.043(2) | 6.041(1) | 6.043(13) |

## 5. A Z mass that differs from the printed one

The paper prints a Z mass of 91.1876 GeV. With it, PQCF's lowest-order values at 1 TeV differ from the table by up to 19 printed errors. With 91.1867 GeV all twelve agree. That is the value printed in the group's later paper on lepton pairs [14], so the tables were most likely made with it. The effect is below 10⁻⁴ of the cross section; it matters only to somebody who reproduces the numbers.

## 6. How the calculation is checked

- Photon exchange alone is compared with its closed form at four angles.
- The hard-photon amplitudes vanish when the photon's polarisation is replaced by its momentum, and for a small ω the cross section depends on it as the soft-photon factor says.
- Lean 4, a proof assistant, checks the algebra on which the programs rely, for all values of the variables: for this process the dependence on the polarisations, the couplings, the propagators and the sampling densities [15]. It does not certify the numbers in the tables, which are double-precision or Monte Carlo results.

## 7. Limitations

- This is a comparison of numbers. Agreement shows that two calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- Where the two differ, this report says which checks PQCF's value has passed. The differences have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.
- The hard-photon values have a Monte Carlo error of about 0.2 %, larger than the published ones.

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
| Z mass | 91.1867 GeV (the paper prints 91.1876) |
| Z width | 2.49977 GeV |
| Higgs mass | 125 GeV |
| electron mass (hard photons) | 0.51099907 MeV |
| cut |  / cos θ / &lt; 0.9 for both leptons |
| least photon energy ω | 1 GeV |

### The commands

**Table 1, the lowest order**

```sh
escript comparison/ee/born.escript all | grep 1801.00125
```

The script has no parameters but "all", which prints every value; without it only those outside the printed error appear. The input is in comparison/ee/born.config: for each paper the constants, the cut and the published values. It takes about a second. Each line gives the paper, the process, the energy, the polarisations {P(1), P(2)}, the published value with its error, and PQCF's value.

**Table 2, the hard photons**

```sh
escript comparison/ee/hard.escript bhabha 500000 1
```

The arguments are PROCESS, POINTS and SEED. POINTS is the number of points in each of 8 copies of the sampling lattice, SEED the start of the random numbers. With the same POINTS and SEED (default 1) the result is the same to the last digit. Another SEED gives a statistically independent value; the error falls with more points. The photon's least energy ω is 1 GeV. Each line gives the energy, the polarisations, and the cross section in pb with its error.

### Another energy, polarisation or parameter

Every number can be computed alone. pq_ee_born:total takes the process, the energy in GeV, the polarisations {P(1), P(2)} and the options: cos_max is the cut on |cos θ|, 1 for none. For example, the last value at 250 GeV:

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
P = #{alpha => 1 / 137.03599976, mw => 80.4514958, mz => 91.1867, gz => 2.49977, mh => 125.0},
X = pq_ee_born:total(bhabha, 250, {-0.8, 0.6}, #{cos_max => 0.9, parameters => P}),
io:format("~.6g pb~n", [X]),
halt().'
```

This prints 59.2756 pb, where 59.2753(5) is published. With mz => 91.1876 one sees the effect of the printed Z mass.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    ee_born.lean ee_hard.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 2 of 2 certificates valid".

The published values with their inputs, and the points and seeds of the Monte Carlo runs, are in the same folder [16].

## 9. Conclusion

The lowest-order and the hard-photon parts of the paper are confirmed by a separate calculation. The only correction to make is the Z mass in the list of input parameters. The virtual corrections remain to be compared.

## References

[1] D. Bardin, Ya. Dydyshka, L. Kalinovskaya, L. Rumyantsev, A. Arbuzov, R. Sadykov, S. Bondarenko. One-loop electroweak radiative corrections to polarized Bhabha scattering. Phys. Rev. D 98, 013001 (2018). <https://arxiv.org/abs/1801.00125>

[2] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[3] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[4] R. Sadykov, V. Yermolchyk. Polarized NLO EW e⁺e⁻ cross section calculations with ReneSANCe-v1.0.0. arXiv preprint (2020). <https://arxiv.org/abs/2001.10755>

[5] A. Denner, S. Dittmaier. Electroweak Radiative Corrections for Collider Physics. arXiv preprint (2019). <https://arxiv.org/abs/1912.06823>

[6] H. Baer, T. Barklow, K. Fujii and others. The International Linear Collider Technical Design Report - Volume 2: Physics. arXiv preprint (2013). <https://arxiv.org/abs/1306.6352>

[7] L. Linssen, A. Miyamoto, M. Stanitzki, H. Weerts. Physics and Detectors at CLIC: CLIC Conceptual Design Report. arXiv preprint (2012). <https://arxiv.org/abs/1202.5940>

[8] G. Moortgat-Pick, T. Abe, G. Alexander and others. The role of polarized positrons and electrons in revealing fundamental interactions at the Linear Collider. Phys.Rept.460:131-243 (2008). <https://arxiv.org/abs/hep-ph/0507011>

[9] The CEPC Study Group. CEPC Conceptual Design Report: Volume 2 - Physics & Detector. arXiv preprint (2018). <https://arxiv.org/abs/1811.10545>

[10] A. Blondel, J. Gluza, S. Jadach and others. Theory for the FCC-ee: Report on the 11th FCC-ee Workshop. CERN Yellow Reports: Monographs, CERN-2020-003 (2019). <https://arxiv.org/abs/1905.05078>

[11] A. Belyaev, N. D. Christensen, A. Pukhov. CalcHEP 3.4 for collider physics within and beyond the Standard Model. arXiv preprint (2012). <https://arxiv.org/abs/1207.6082>

[12] W. Kilian, T. Ohl, J. Reuter. WHIZARD: Simulating Multi-Particle Processes at LHC and ILC. Eur.Phys.J.C71:1742 (2011). <https://arxiv.org/abs/0708.4233>

[13] M. Moretti, T. Ohl, J. Reuter. O'Mega: An Optimizing Matrix Element Generator. arXiv preprint (2001). <https://arxiv.org/abs/hep-ph/0102195>

[14] S. Bondarenko, Ya. Dydyshka, L. Kalinovskaya, R. Sadykov, V. Yermolchyk. One-loop electroweak radiative corrections to lepton pair production in polarized electron-positron collisions. Phys. Rev. D 102, 033004 (2020). <https://arxiv.org/abs/2005.04748>

[15] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[16] Quanterall. PQCF's comparison with seven SANC papers on e⁺e⁻ and e⁻e⁻ processes: all tables, scripts and input. <https://github.com/quanterall/pqcf/blob/main/comparison/ee/README.md>

