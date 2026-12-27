# Polarised e⁺e⁻ → ZH recalculated: lowest order, hard photons and the complete one-loop correction of arXiv:1812.10965

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the cross sections of e⁺e⁻ → ZH with polarised beams published by the SANC group [1]: the lowest order, the hard photons and the complete correction of order α, all derived anew in PQCF. All 12 lowest-order values agree. The complete correction agrees within the printed error at 250 GeV, and within 0.03 % of the lowest-order cross section at 500 GeV. At 1 TeV PQCF is 0.15 to 0.18 % lower. A later paper of the same group [2] has values that agree with PQCF there, so the published 1 TeV corrections are the ones in doubt. One hard-photon value at 250 GeV, 47.6 fb, contradicts the others in its own table and should be about 96.7 fb.

**Keywords:** electroweak corrections, polarised beams, electron-positron collider, SANC, PQCF, reproduction, Higgs boson

## 1. Introduction

ZH production is the main source of Higgs bosons at an electron-positron collider of 250 GeV. The SANC group has published its cross section with complete one-loop electroweak corrections for polarised beams [1]. The paper gives the whole correction only, so a comparison tests the weak, virtual, soft and hard parts together.

The corrections come from the group's system SANC [3], and its generator ReneSANCe uses them for simulated events [2]; the methods for such corrections are reviewed in [4]. Polarised beams are planned for the linear colliders ILC [5] and CLIC [6], and [7] describes what they are good for. The circular colliders CEPC [8] and FCC-ee [9] need the same cross sections with still higher precision. For the lowest order and the hard photons there are other programs to compare with, among them CalcHEP [10] and WHIZARD [11], which takes its amplitudes from O'Mega [12].

## 2. What is compared

- **Compared**: all values of the paper's three tables at 250, 500 and 1000 GeV: the lowest order, the hard photons and the correction δ. The one-loop cross section follows from the lowest order and δ.
- **Not compared**: the distributions of the left-right asymmetry.

## 3. Method

The calculation is written in Erlang and does not use SANC, CalcHEP or WHIZARD. The input parameters are those the paper prints, unless stated otherwise below. There is no cut on the angles.

**Lowest order** (module pq_ee_born). The electron is massless, so only its left- and right-handed couplings appear, and each polarised cross section is a sum over the beams' helicities weighted with (1 ± P(1))(1 ± P(2))/4. The remaining integral over the scattering angle is done numerically in double precision.

**Hard photons** (pq_ee_hard). The amplitudes with one more photon are computed at tree level with the electron's mass kept everywhere: in the spinors, the propagators and the phase space. Photons along a beam therefore need no special treatment, and cross sections for equal helicities, which exist by the mass alone, come out with the others. The phase space is sampled with lattices in five variables; each has 8 copies with independent random shifts, and their spread is the error in brackets. Here ω = 1 GeV.

**Virtual and soft photons** (pq_ee_qed) are those of the electron line, with soft photons up to the same 1 GeV.

**Weak corrections** (pq_ee_weak_zh) use the on-shell scheme with α(0) and the conventions of Denner [13]. The program enumerates the diagrams with every boson and ghost from the Feynman rules, takes the traces in d dimensions and reduces the integrals. It includes the vertices γ*, Z* → ZH with bosons and fermions, the electron's vertices, the self-energies, and the boxes with two Z and two W.

## 4. Results

**Lowest-order cross sections. P(1) is the electron's polarisation, P(2) the positron's.**

| √s, GeV | P(1), P(2) | published, fb | PQCF, fb | difference / error |
|---|---|---|---|---|
| 250 | 0, 0 | 225.59(1) | 225.587 | −0.3 |
| 250 | −0.8, 0 | 266.05(1) | 266.051 | 0.1 |
| 250 | −0.8, −0.6 | 127.42(1) | 127.421 | 0.1 |
| 250 | −0.8, 0.6 | 404.69(1) | 404.682 | −0.8 |
| 500 | 0, 0 | 53.74(1) | 53.738 | −0.2 |
| 500 | −0.8, 0 | 63.38(1) | 63.377 | −0.3 |
| 500 | −0.8, −0.6 | 30.35(1) | 30.353 | 0.3 |
| 500 | −0.8, 0.6 | 96.40(1) | 96.400 | 0.0 |
| 1000 | 0, 0 | 12.05(1) | 12.054 | 0.4 |
| 1000 | −0.8, 0 | 14.217(1) | 14.2168 | −0.2 |
| 1000 | −0.8, −0.6 | 6.809(1) | 6.8089 | −0.1 |
| 1000 | −0.8, 0.6 | 21.62(1) | 21.625 | 0.5 |

**Cross sections with a photon above 1 GeV.**

| √s, GeV | P(1), P(2) | SANC, fb | PQCF, fb |
|---|---|---|---|
| 250 | 0, 0 | 82.0(1) | 81.9871(11) |
| 250 | −0.8, 0 | 47.6(1) | 96.6913(12) |
| 250 | −0.8, −0.6 | 46.3(1) | 46.3218(6) |
| 250 | −0.8, 0.6 | 147.1(1) | 147.061(2) |
| 500 | 0, 0 | 38.95(1) | 38.953(2) |
| 500 | −0.8, 0 | 45.92(1) | 45.920(2) |
| 500 | −0.8, −0.6 | 22.10(1) | 22.1027(10) |
| 500 | −0.8, 0.6 | 69.74(1) | 69.737(3) |
| 1000 | 0, 0 | 11.67(1) | 11.6663(8) |
| 1000 | −0.8, 0 | 13.75(1) | 13.7470(9) |
| 1000 | −0.8, −0.6 | 6.65(1) | 6.6503(6) |
| 1000 | −0.8, 0.6 | 20.85(1) | 20.8437(13) |

**The complete correction of order α in per cent of the lowest-order cross section, for P(1), P(2) as in the head. The printed error is 0.01. The rows "weak part" are PQCF's.**

|  |  | 0, 0 | −0.8, 0 | −0.8, −0.6 | −0.8, 0.6 |
|---|---|---|---|---|---|
| 250 GeV | SANC | −8.28 | −15.99 | −12.29 | −17.15 |
|  | PQCF | −8.281 | −15.992 | −12.297 | −17.155 |
|  | weak part | 2.473 | −5.237 | −1.552 | −6.397 |
| 500 GeV | SANC | 16.17 | 7.80 | 12.16 | 6.43 |
|  | PQCF | 16.164 | 7.779 | 12.135 | 6.407 |
|  | weak part | 1.958 | −6.395 | −2.402 | −7.653 |
| 1000 GeV | SANC | 20.97 | 11.31 | 16.84 | 9.57 |
|  | PQCF | 20.808 | 11.140 | 16.695 | 9.390 |
|  | weak part | −5.615 | −15.199 | −10.618 | −16.642 |

At 250 GeV the corrections agree within the printed error for all four polarisations. At 500 GeV the unpolarised values agree, and the polarised ones are 0.02 to 0.03 lower in PQCF, two to three printed errors.

## 5. The difference at 1 TeV

PQCF's correction is 0.15 to 0.18 % lower for every polarisation. Both parts of it have a second check at this energy:

- The hard photons are 96.79 % of the lowest-order cross section. A one-dimensional integral of the initial-state radiator over the lowest-order cross section gives 96.79 % as well.
- The weak part's dependence on the energy agrees with three other programs, as the next table shows.

**The weak correction in per cent for a Higgs mass of 100 GeV, unpolarised, against SANC, Grace-Loop and Denner et al., who agree with each other to six digits [14].**

| √s, GeV | 500 | 1000 | 2000 |
|---|---|---|---|
| three programs | 4.1524 | −2.1656 | −11.5414 |
| PQCF | 4.2160 | −2.1007 | −11.4745 |
| difference | 0.064 | 0.065 | 0.067 |

A constant of 0.065 remains there. A change of the up quark's effective mass by 7 MeV gives a constant of this size, and the table's source does not state these masses, so the input is a likely cause, but this is not shown. A constant cannot explain a difference that appears at 1 TeV and not at 250 GeV.

The question is settled by the group's own later paper on the generator ReneSANCe [2]. It gives the one-loop cross sections at 1 TeV for fully polarised beams, from which those for any polarisation follow. The input is the same except for the Z mass, 91.1867 instead of 91.1876 GeV.

**The complete correction at 1 TeV in per cent for the polarisations P(1), P(2). The second line is calculated from the table for 1 TeV in [2].**

| source | 0, 0 | −0.8, 0 | −0.8, −0.6 | −0.8, 0.6 |
|---|---|---|---|---|
| this paper (2018) | 20.97 | 11.31 | 16.84 | 9.57 |
| ReneSANCe (2020) | 20.80 | 11.14 | 16.69 | 9.39 |
| PQCF | 20.81 | 11.14 | 16.70 | 9.39 |

PQCF and the later paper agree within 0.01 for all four. What was different in the calculation of the earlier paper is not known.

## 6. A misprint in the hard-photon table

For P(1) = −0.8 and an unpolarised positron beam at 250 GeV the paper prints 47.6(1) fb. The cross section is linear in each polarisation, so this value must be the mean of those for P(2) = −0.6 and 0.6, 46.3 and 147.1 fb, which is 96.7 fb. PQCF gives 96.69 fb. The complete correction in the same row is not affected: it agrees with PQCF.

## 7. How the calculation is checked

- The poles in d − 4 cancel for both helicities, and the photon's vertex is transverse for s → 0.
- The renormalisation reproduces the W masses in the table of an older comparison [14] to 3 MeV.
- The equal-helicity cross section with a photon is the known helicity-flip probability folded with the lowest order.
- Lean 4, a proof assistant, checks the algebra on which the programs rely, for all values of the variables: the dependence on the polarisations, the couplings, and exact statements used by the weak corrections [15]. It does not certify the numbers in the tables, which are double-precision or Monte Carlo results.

## 8. Limitations

- This is a comparison of numbers. Agreement shows that two calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- Where the two differ, this report says which checks PQCF's value has passed. The differences have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.
- The corrections with α(0) depend on effective light-quark masses, which stand for the hadronic vacuum polarisation.
- The weak part is written for a Higgs mass below twice the W mass.

## 9. How to reproduce the results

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
| cut | none |
| least photon energy ω | 1 GeV |

The masses of the other fermions are those of pq_ew:parameters().

### The commands

**Table 1, the lowest order**

```sh
escript comparison/ee/born.escript all | grep 1812.10965
```

The script has no parameters but "all", which prints every value; without it only those outside the printed error appear. The input is in comparison/ee/born.config: for each paper the constants, the cut and the published values. It takes about a second. Each line gives the paper, the process, the energy, the polarisations {P(1), P(2)}, the published value with its error, and PQCF's value.

**Table 2, the hard photons**

```sh
escript comparison/ee/hard.escript higgs_z 40000 1
```

The arguments are PROCESS, POINTS and SEED. POINTS is the number of points in each of 8 copies of the sampling lattice, SEED the start of the random numbers. With the same POINTS and SEED (default 1) the result is the same to the last digit. Another SEED gives a statistically independent value; the error falls with more points. The photon's least energy ω is 1 GeV. Each line gives the energy, the polarisations, and the cross section in pb with its error.

**Table 3, the complete correction**

```sh
escript comparison/ee/weak.escript | grep -A 4 "Z H"
```

The script has no parameters. It prints the weak part and that of soft and virtual photons, both in per cent of the lowest order. The complete correction is their sum plus the hard photons of Table 2 in per cent of Table 1. Unpolarised at 250 GeV: 2.473 − 47.099 + 100 · 81.987/225.59 = −8.28.

### Another energy, polarisation or parameter

Every number can be computed alone. pq_ee_born:total takes the process, the energy in GeV, the polarisations {P(1), P(2)} and the options: cos_max is the cut on |cos θ|, 1 for none. For example, the last value at 250 GeV:

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
P = #{alpha => 1 / 137.03599976, mw => 80.4514958, mz => 91.1876, gz => 2.49977, mh => 125.0},
X = pq_ee_born:total(higgs_z, 250, {-0.8, 0.6}, #{cos_max => 1, parameters => P}),
io:format("~.6g pb~n", [X]),
halt().'
```

This prints 0.404682 pb, that is 404.68 fb, where 404.69(1) is published.

The rows of PQCF in Table 4 (4.2160, −2.1007 and −11.4745 %) are printed by:

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
P = #{alpha => 1 / 137.0359895, mz => 91.177, mw => 80.231815, mh => 100.0,
      me => 0.51099906e-3, mmu => 0.10565839, mtau => 1.7841, mu => 0.041,
      md => 0.041, mc => 1.5, ms => 0.15, mb => 4.5, mt => 140.0},
[io:format("~p GeV: ~.4f %~n", [E, pq_ee_weak:delta(higgs_z, E, {0, 0}, #{parameters => P})])
 || E <- [500, 1000, 2000]],
halt().'
```

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    ee_born.lean ee_hard.lean ee_qed.lean \
    ee_weak_zh.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 4 of 4 certificates valid".

The published values with their inputs, and the points and seeds of the Monte Carlo runs, are in the same folder [16].

## 10. Conclusion

The paper's results are confirmed at 250 GeV, the energy that matters most for this process, for all polarisations. At 1 TeV its corrections are 0.15 to 0.18 % too high: PQCF and the same group's later program agree with each other and not with them.

## References

[1] S. Bondarenko, Ya. Dydyshka, L. Kalinovskaya, L. Rumyantsev, R. Sadykov, V. Yermolchyk. One-loop electroweak radiative corrections to polarized e⁺e⁻ → ZH. Phys. Rev. D 100, 073002 (2019). <https://arxiv.org/abs/1812.10965>

[2] R. Sadykov, V. Yermolchyk. Polarized NLO EW e⁺e⁻ cross section calculations with ReneSANCe-v1.0.0. arXiv preprint (2020). <https://arxiv.org/abs/2001.10755>

[3] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[4] A. Denner, S. Dittmaier. Electroweak Radiative Corrections for Collider Physics. arXiv preprint (2019). <https://arxiv.org/abs/1912.06823>

[5] H. Baer, T. Barklow, K. Fujii and others. The International Linear Collider Technical Design Report - Volume 2: Physics. arXiv preprint (2013). <https://arxiv.org/abs/1306.6352>

[6] L. Linssen, A. Miyamoto, M. Stanitzki, H. Weerts. Physics and Detectors at CLIC: CLIC Conceptual Design Report. arXiv preprint (2012). <https://arxiv.org/abs/1202.5940>

[7] G. Moortgat-Pick, T. Abe, G. Alexander and others. The role of polarized positrons and electrons in revealing fundamental interactions at the Linear Collider. Phys.Rept.460:131-243 (2008). <https://arxiv.org/abs/hep-ph/0507011>

[8] The CEPC Study Group. CEPC Conceptual Design Report: Volume 2 - Physics & Detector. arXiv preprint (2018). <https://arxiv.org/abs/1811.10545>

[9] A. Blondel, J. Gluza, S. Jadach and others. Theory for the FCC-ee: Report on the 11th FCC-ee Workshop. CERN Yellow Reports: Monographs, CERN-2020-003 (2019). <https://arxiv.org/abs/1905.05078>

[10] A. Belyaev, N. D. Christensen, A. Pukhov. CalcHEP 3.4 for collider physics within and beyond the Standard Model. arXiv preprint (2012). <https://arxiv.org/abs/1207.6082>

[11] W. Kilian, T. Ohl, J. Reuter. WHIZARD: Simulating Multi-Particle Processes at LHC and ILC. Eur.Phys.J.C71:1742 (2011). <https://arxiv.org/abs/0708.4233>

[12] M. Moretti, T. Ohl, J. Reuter. O'Mega: An Optimizing Matrix Element Generator. arXiv preprint (2001). <https://arxiv.org/abs/hep-ph/0102195>

[13] A. Denner. Techniques for the calculation of electroweak radiative corrections at the one-loop level and results for W-physics at LEP200. Fortschr. Phys. 41, 307 (1993). <https://arxiv.org/abs/0709.1075>

[14] D. Bardin, S. Bondarenko, L. Kalinovskaya, G. Nanava, L. Rumyantsev, W. von Schlippe. SANCnews: sector ffbb. Comput. Phys. Commun. 177, 738 (2007). <https://arxiv.org/abs/hep-ph/0506120>

[15] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[16] Quanterall. PQCF's comparison with seven SANC papers on e⁺e⁻ and e⁻e⁻ processes: all tables, scripts and input. <https://github.com/quanterall/pqcf/blob/main/comparison/ee/README.md>

