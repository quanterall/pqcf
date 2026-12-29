# Polarised Møller scattering recalculated: the lowest-order and hard-photon cross sections of arXiv:2203.10538

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the lowest-order cross sections of polarised e⁻e⁻ → e⁻e⁻ and μ⁺μ⁺ → μ⁺μ⁺ scattering published by the SANC group [1], from 250 GeV to 3 TeV, and the hard-photon cross sections at 250 GeV. All 27 lowest-order values and all 5 hard-photon values agree. For antimuons the agreement requires that the polarisation in the table's head is read as that of the corresponding μ⁻: with the definition in the paper's text the columns (0.8, 0.8) and (−0.8, −0.8) are exchanged. The one-loop corrections are not recalculated here.

**Keywords:** electroweak corrections, polarised beams, electron-positron collider, SANC, PQCF, reproduction, Møller scattering, muon collider

## 1. Introduction

Møller scattering of polarised beams measures the weak mixing angle, and its antimuon counterpart is proposed for μTRISTAN, a collider of positive muons. The SANC group has published both with one-loop electroweak corrections [1].

The corrections come from the group's system SANC [2], and its generator ReneSANCe uses them for simulated events [3]; the methods for such corrections are reviewed in [4]. Polarised beams are planned for the linear colliders ILC [5] and CLIC [6], and [7] describes what they are good for. The circular colliders CEPC [8] and FCC-ee [9] need the same cross sections with still higher precision. For the lowest order and the hard photons there are other programs to compare with, among them CalcHEP [10] and WHIZARD [11], which takes its amplitudes from O'Mega [12].

## 2. What is compared

- **Compared**: the lowest-order cross sections of the paper's Table 2 (e⁻e⁻, 18 values) and Table 3 (μ⁺μ⁺, 9 values), and the hard-photon cross sections of its Table 1 (5 values of each of three programs).
- **Not compared**: the one-loop cross sections and corrections, and the angular distributions. PQCF has no virtual corrections for this process yet.

## 3. Method

The calculation is written in Erlang and does not use SANC, CalcHEP or WHIZARD. The input parameters are those the paper prints, unless stated otherwise below. Both final particles have |cos θ| &lt; 0.9.

**Lowest order** (module pq_ee_born). The electron is massless, so only its left- and right-handed couplings appear, and each polarised cross section is a sum over the beams' helicities weighted with (1 ± P(1))(1 ± P(2))/4. The remaining integral over the scattering angle is done numerically in double precision.

**Hard photons** (pq_ee_hard). The amplitudes with one more photon are computed at tree level with the electron's mass kept everywhere: in the spinors, the propagators and the phase space. Photons along a beam therefore need no special treatment, and cross sections for equal helicities, which exist by the mass alone, come out with the others. The phase space is sampled with lattices in five variables; each has 8 copies with independent random shifts, and their spread is the error in brackets. Here ω is 10⁻⁴ of the beam energy.

## 4. Results

**Lowest-order cross sections of e⁻e⁻ → e⁻e⁻. P(1) and P(2) are the polarisations of the two beams.**

| √s, GeV | P(1), P(2) | published, pb | PQCF, pb | difference / error |
|---|---|---|---|---|
| 250 | 0, 0 | 94.661(1) | 94.6612 | 0.2 |
| 250 | 0.8, 0.8 | 120.152(1) | 120.1524 | 0.4 |
| 250 | −0.8, −0.8 | 136.377(1) | 136.3774 | 0.4 |
| 380 | 0, 0 | 42.969(1) | 42.9680 | −1.0 |
| 380 | 0.8, 0.8 | 55.739(1) | 55.7395 | 0.5 |
| 380 | −0.8, −0.8 | 65.487(1) | 65.4867 | −0.3 |
| 500 | 0, 0 | 25.498(1) | 25.4979 | −0.1 |
| 500 | 0.8, 0.8 | 33.430(1) | 33.4299 | −0.1 |
| 500 | −0.8, −0.8 | 39.984(1) | 39.9845 | 0.5 |
| 1000 | 0, 0 | 6.657(1) | 6.6572 | 0.2 |
| 1000 | 0.8, 0.8 | 8.850(1) | 8.8497 | −0.3 |
| 1000 | −0.8, −0.8 | 10.865(1) | 10.8648 | −0.2 |
| 1500 | 0, 0 | 2.992(1) | 2.9921 | 0.1 |
| 1500 | 0.8, 0.8 | 3.989(1) | 3.9892 | 0.2 |
| 1500 | −0.8, −0.8 | 4.928(1) | 4.9283 | 0.3 |
| 3000 | 0, 0 | 0.7536(1) | 0.75364 | 0.4 |
| 3000 | 0.8, 0.8 | 1.007(1) | 1.0066 | −0.4 |
| 3000 | −0.8, −0.8 | 1.249(1) | 1.2486 | −0.4 |

**Lowest-order cross sections of μ⁺μ⁺ → μ⁺μ⁺, with the signs of P as in the published table, read as those of the corresponding μ⁻.**

| √s, GeV | P(1), P(2) | published, pb | PQCF, pb | difference / error |
|---|---|---|---|---|
| 600 | 0, 0 | 17.974(1) | 17.9743 | 0.3 |
| 600 | 0.8, 0.8 | 23.690(1) | 23.6897 | −0.3 |
| 600 | −0.8, −0.8 | 28.601(1) | 28.6014 | 0.4 |
| 1000 | 0, 0 | 6.6572(1) | 6.65718 | −0.2 |
| 1000 | 0.8, 0.8 | 8.8497(1) | 8.84974 | 0.4 |
| 1000 | −0.8, −0.8 | 10.8648(1) | 10.86484 | 0.4 |
| 2000 | 0, 0 | 1.6903(1) | 1.69030 | 0.0 |
| 2000 | 0.8, 0.8 | 2.2559(1) | 2.25591 | 0.1 |
| 2000 | −0.8, −0.8 | 2.7935(1) | 2.79348 | −0.2 |

**Cross sections of e⁻e⁻ with a hard photon at 250 GeV. SANC, WHIZARD and CalcHEP as published.**

| √s, GeV | P(1), P(2) | SANC, pb | WHIZARD, pb | CalcHEP, pb | PQCF, pb |
|---|---|---|---|---|---|
| 250 | 0, 0 | 170.12(1) | 170.13(1) | 170.11(2) | 170.3(2) |
| 250 | −1, −1 | 284.58(1) | 284.58(1) | 284.55(2) | 284.8(3) |
| 250 | −1, 1 | 74.00(1) | 74.00(1) | 74.00(2) | 74.1(2) |
| 250 | 1, −1 | 74.01(1) | 74.02(1) | 74.00(2) | 74.1(2) |
| 250 | 1, 1 | 247.90(1) | 247.90(1) | 247.86(2) | 248.1(3) |

## 5. The sign of the antimuon's polarisation

The table for μ⁺μ⁺ has the larger cross section for P = −0.8, −0.8, as the table for e⁻e⁻ has. The left-handed coupling to the Z is the larger one, so for electrons this is right. For an antimuon, however, the same coupling belongs to positive helicity. If P is the helicity of the μ⁺, as the paper defines it, the larger value belongs to 0.8, 0.8 and the two columns are exchanged. If P is that of the corresponding μ⁻, the table is right as it stands. A reader who plans beam polarisations for μTRISTAN should know which is meant: at 2 TeV the two values differ by 24 %.

## 6. How the calculation is checked

- Photon exchange alone is compared with its closed form at four angles, and the cross section is symmetric in the angle, as it must be for equal particles.
- The hard-photon amplitudes vanish when the photon's polarisation is replaced by its momentum, and for a small ω the cross section depends on it as the soft-photon factor says.
- Lean 4, a proof assistant, checks the algebra on which the programs rely, for all values of the variables: for this process the dependence on the polarisations, the couplings, the propagators and the sampling densities [13]. It does not certify the numbers in the tables, which are double-precision or Monte Carlo results.

## 7. Limitations

- This is a comparison of numbers. Agreement shows that two calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- Where the two differ, this report says which checks PQCF's value has passed. The differences have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.
- The hard-photon values of PQCF have an error of about 0.1 to 0.3 %, much larger than the published ones.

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
| cut |  / cos θ / &lt; 0.9 for both particles |
| least photon energy ω | 10⁻⁴ √s/2 |

### The commands

**Tables 1 and 2, the lowest order**

```sh
escript comparison/ee/born.escript all | grep 2203.10538
```

The script has no parameters but "all", which prints every value; without it only those outside the printed error appear. The input is in comparison/ee/born.config: for each paper the constants, the cut and the published values. It takes about a second. Each line gives the paper, the process, the energy, the polarisations {P(1), P(2)}, the published value with its error, and PQCF's value.

**Table 3, the hard photons**

```sh
escript comparison/ee/hard.escript moller 400000 1
```

The arguments are PROCESS, POINTS and SEED. POINTS is the number of points in each of 8 copies of the sampling lattice, SEED the start of the random numbers. With the same POINTS and SEED (default 1) the result is the same to the last digit. Another SEED gives a statistically independent value; the error falls with more points. The photon's least energy ω is 10⁻⁴ √s/2. Each line gives the energy, the polarisations, and the cross section in pb with its error.

### Another energy, polarisation or parameter

Every number can be computed alone. pq_ee_born:total takes the process, the energy in GeV, the polarisations {P(1), P(2)} and the options: cos_max is the cut on |cos θ|, 1 for none. For example, the last value for electrons at 3 TeV:

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
P = pq_ee_born:parameters(),
X = pq_ee_born:total(moller, 3000, {-0.8, -0.8}, #{cos_max => 0.9, parameters => P}),
io:format("~.6g pb~n", [X]),
halt().'
```

This prints 1.24859 pb, where 1.249(1) is published. For μ⁺μ⁺ use the same call; the polarisations are then those of the corresponding μ⁻, the negative of the antimuons' helicities.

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

The lowest-order and the hard-photon values of the paper are confirmed. The meaning of the polarisation's sign for μ⁺μ⁺ should be stated. The one-loop corrections, which reach −12 % and +17 % at 3 TeV, remain to be compared.

## References

[1] S. G. Bondarenko, L. V. Kalinovskaya, L. A. Rumyantsev, V. L. Yermolchyk. One-loop electroweak radiative corrections to polarized Møller scattering (2022). <https://arxiv.org/abs/2203.10538>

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

