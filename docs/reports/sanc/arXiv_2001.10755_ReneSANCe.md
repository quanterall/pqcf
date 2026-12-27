# The generator ReneSANCe recalculated: polarised e⁺e⁻ → ZH and Bhabha scattering of arXiv:2001.10755

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the reference cross sections of the Monte Carlo generator ReneSANCe [1] for fully polarised beams at 250, 500 and 1000 GeV. For e⁺e⁻ → ZH every published value is compared: the lowest order, the hard photons, the sum of lowest order, virtual and soft corrections, and the complete one-loop cross section. All agree within the printed errors, one unit or two of the last digit, for both choices of the photon energy that separates soft and hard. This includes 1 TeV, where an earlier paper of the group differs from PQCF by 0.15 to 0.18 %; the present values settle that question. For Bhabha scattering the lowest-order and hard-photon cross sections agree, the 24 hard-photon values within 1.5 combined errors. One lowest-order value, 55.253 pb, is a misprint of 55.263 pb.

**Keywords:** electroweak corrections, polarised beams, electron-positron collider, Monte Carlo generator, SANC, ReneSANCe, PQCF, reproduction, Higgs boson, Bhabha scattering

## 1. Introduction

ReneSANCe generates events of e⁺e⁻ → e⁺e⁻ and e⁺e⁻ → ZH with complete one-loop electroweak corrections, for polarised beams and with all masses kept [1]. Its paper gives cross sections for the four combinations of fully polarised beams, from which those for any polarisation follow, and gives the parts of the correction separately. That makes it a stronger test than a table of the complete correction alone.

The corrections come from the group's system SANC [2]; for ZH they were first published in [3] and for Bhabha scattering in [4]. The paper compares its parts with CalcHEP [5], WHIZARD [6], aITALC [7] and Grace-Loop [8]. Electroweak corrections in general are reviewed in [9]. Polarised beams are planned for the linear colliders ILC [10] and CLIC [11], and [12] describes their uses.

## 2. What is compared

- **Compared for ZH**: all values of the tables for 250, 500 and 1000 GeV: the lowest order, and for two values of ω the hard photons, B+v+s (lowest order, virtual and soft corrections) and their sum, the one-loop cross section.
- **Compared for Bhabha scattering**: the lowest order (12 values) and the hard photons for two values of ω (24 values).
- **Not compared**: B+v+s and the one-loop cross section of Bhabha scattering, for which PQCF has no virtual corrections yet, and the generator's distributions.

## 3. Method

The lowest order is a closed formula or a one-dimensional integral. The virtual and soft part for ZH is that of our report on the one-loop paper [3]: weak corrections with all masses, derived anew in PQCF, and the photonic part in closed form. The hard photons are integrated by a quasi-Monte Carlo method over the complete tree-level amplitudes with the electron's mass. The inner loop is written in Rust; an Erlang version of the same formulas gives the same digits at the same points and is used where the Rust library is missing.

For equal helicities there is no lowest order and no soft photon, and the paper sets ω to zero. PQCF takes ω = 10⁻⁶ of the beam energy, below which the contribution is negligible.

## 4. ZH with polarised beams

In the tables log ω is the decimal logarithm of the least photon energy in units of the beam energy, and the number in brackets is the error in the last digits. The column of the lowest order has the published value and PQCF's.

**e⁺e⁻ → ZH at 250 GeV, fb.**

| P(e⁺), P(e⁻) | log ω | lowest order | hard | PQCF | B+v+s | PQCF | one loop | PQCF |
|---|---|---|---|---|---|---|---|---|
| −1, −1 | 0 | 0 | 0.0260(1) | 0.025999(1) |  |  | 0.0260(1) | 0.025999(1) |
| 1, 1 | 0 | 0 | 0.0260(1) | 0.025999(1) |  |  | 0.0260(1) | 0.025999(1) |
| −1, 1 | −5 | 350.00(1) / 349.994 | 400.85(1) | 400.85388(31) | −28.82(1) | −28.821 | 372.03(1) | 372.03277(31) |
| −1, 1 | −4 | 350.00(1) / 349.994 | 306.51(1) | 306.50619(23) | 65.53(1) | 65.529 | 372.04(1) | 372.03538(23) |
| 1, −1 | −5 | 552.45(1) / 552.447 | 632.74(1) | 632.72669(48) | −177.74(1) | −177.738 | 455.00(1) | 454.98836(48) |
| 1, −1 | −4 | 552.45(1) / 552.447 | 483.80(1) | 483.80384(36) | −28.81(1) | −28.811 | 454.99(1) | 454.99248(36) |

**e⁺e⁻ → ZH at 500 GeV, fb.**

| P(e⁺), P(e⁻) | log ω | lowest order | hard | PQCF | B+v+s | PQCF | one loop | PQCF |
|---|---|---|---|---|---|---|---|---|
| −1, −1 | 0 | 0 | 0.2199(1) | 0.219981(31) |  |  | 0.2199(1) | 0.219981(31) |
| 1, 1 | 0 | 0 | 0.2200(1) | 0.219980(32) |  |  | 0.2200(1) | 0.219980(32) |
| −1, 1 | −5 | 83.373(1) / 83.373 | 121.97(1) | 121.97095(50) | −12.05(1) | −12.054 | 109.92(1) | 109.91656(50) |
| −1, 1 | −4 | 83.373(1) / 83.373 | 98.26(1) | 98.25892(40) | 11.66(1) | 11.657 | 109.92(1) | 109.91637(40) |
| 1, −1 | −5 | 131.60(1) / 131.600 | 192.53(1) | 192.52471(79) | −53.16(1) | −53.159 | 139.37(1) | 139.36587(79) |
| 1, −1 | −4 | 131.60(1) / 131.600 | 155.10(1) | 155.09652(63) | −15.73(1) | −15.731 | 139.37(1) | 139.36557(63) |

**e⁺e⁻ → ZH at 1000 GeV, fb.**

| P(e⁺), P(e⁻) | log ω | lowest order | hard | PQCF | B+v+s | PQCF | one loop | PQCF |
|---|---|---|---|---|---|---|---|---|
| −1, −1 | 0 | 0 | 0.1327(1) | 0.132710(32) |  |  | 0.1327(1) | 0.132710(32) |
| 1, 1 | 0 | 0 | 0.1327(1) | 0.132709(33) |  |  | 0.1327(1) | 0.132709(33) |
| −1, 1 | −5 | 18.702(1) / 18.702 | 30.874(1) | 30.87605(18) | −4.979(1) | −4.979 | 25.895(1) | 25.89673(18) |
| −1, 1 | −4 | 18.702(1) / 18.702 | 25.280(1) | 25.27959(15) | 0.617(1) | 0.617 | 25.897(1) | 25.89669(15) |
| 1, −1 | −5 | 29.521(1) / 29.521 | 48.734(2) | 48.73622(28) | −16.644(1) | −16.644 | 32.090(2) | 32.09196(28) |
| 1, −1 | −4 | 29.521(1) / 29.521 | 39.904(1) | 39.90249(23) | −7.810(1) | −7.811 | 32.094(1) | 32.09191(23) |

The hard photons and B+v+s each change by up to 150 fb between the two values of ω, and their sum does not. Both parts agree separately.

## 5. The question at 1 TeV

Our report on the group's first paper on ZH [3] found its one-loop corrections at 1 TeV 0.15 to 0.18 % higher than PQCF's for all polarisations. From the table for 1 TeV above, the corrections for those polarisations can be calculated.

**The complete one-loop correction to ZH at 1 TeV in per cent, for the polarisations of electron and positron.**

| source | 0, 0 | −0.8, 0 | −0.8, −0.6 | −0.8, 0.6 |
|---|---|---|---|---|
| arXiv:1812.10965 (2018) | 20.97 | 11.31 | 16.84 | 9.57 |
| ReneSANCe (2020) | 20.80 | 11.14 | 16.69 | 9.39 |
| PQCF | 20.81 | 11.14 | 16.70 | 9.39 |

ReneSANCe agrees with PQCF, so the values of 2018 are the ones in doubt.

## 6. Bhabha scattering

Both final leptons must have |cos θ| &lt; 0.9.

**Bhabha scattering at 250 GeV, pb.**

| P(e⁺), P(e⁻) | lowest order | PQCF | hard, log ω = −6 | PQCF | hard, log ω = −5 | PQCF |
|---|---|---|---|---|---|---|
| −1, −1 | 55.263(1) | 55.2626 | 154.99(1) | 154.985(19) | 127.65(1) | 127.651(16) |
| −1, 1 | 55.346(1) | 55.3459 | 152.23(1) | 152.266(23) | 125.11(1) | 125.125(20) |
| 1, −1 | 60.834(1) | 60.8339 | 167.56(1) | 167.588(24) | 137.71(1) | 137.745(21) |
| 1, 1 | 55.253(1) | 55.2626 | 154.99(1) | 154.985(19) | 127.66(1) | 127.651(16) |

**Bhabha scattering at 500 GeV, pb.**

| P(e⁺), P(e⁻) | lowest order | PQCF | hard, log ω = −6 | PQCF | hard, log ω = −5 | PQCF |
|---|---|---|---|---|---|---|
| −1, −1 | 10.554(1) | 10.5543 | 31.406(1) | 31.4053(54) | 25.866(1) | 25.8646(44) |
| −1, 1 | 16.574(1) | 16.5744 | 48.166(3) | 48.1710(100) | 39.547(2) | 39.5523(81) |
| 1, −1 | 19.832(1) | 19.8326 | 57.618(3) | 57.619(12) | 47.300(3) | 47.3039(94) |
| 1, 1 | 10.554(1) | 10.5543 | 31.407(1) | 31.4053(54) | 25.865(1) | 25.8646(44) |

**Bhabha scattering at 1000 GeV, pb.**

| P(e⁺), P(e⁻) | lowest order | PQCF | hard, log ω = −6 | PQCF | hard, log ω = −5 | PQCF |
|---|---|---|---|---|---|---|
| −1, −1 | 2.2208(1) | 2.2208 | 6.9922(2) | 6.99186(97) | 5.7579(1) | 5.75763(83) |
| −1, 1 | 4.5715(1) | 4.5714 | 14.040(1) | 14.0422(27) | 11.532(1) | 11.5308(23) |
| 1, −1 | 5.7038(1) | 5.7038 | 17.512(1) | 17.5134(33) | 14.381(1) | 14.3801(28) |
| 1, 1 | 2.2208(1) | 2.2208 | 6.9920(2) | 6.99186(97) | 5.7579(1) | 5.75763(82) |

The lowest order for (1, 1) at 250 GeV is printed as 55.253(1) pb. Parity makes it equal to that for (−1, −1), 55.263 pb, and the paper's own lines for CalcHEP and WHIZARD have 55.263. It is a misprint; the relative correction in the same row, 11.46 %, belongs to 55.263.

## 7. How the calculation is checked

- The one-loop cross section does not depend on ω, and the poles of the virtual corrections cancel for both helicities.
- The amplitudes with a photon vanish when the photon's polarisation is replaced by its momentum, and have the right soft limit.
- The equal-helicity cross section is the known helicity-flip probability folded with the lowest order.
- The Rust and the Erlang version agree to 10⁻⁹ or better at the same points for all processes.
- Lean 4, a proof assistant, checks the algebra on which the programs rely, for all values of the variables [13]. It does not certify the numbers in the tables, which are double-precision or Monte Carlo results.

## 8. Limitations

- This is a comparison of numbers. Agreement shows that two calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- The differences and questions raised here have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.
- The errors of the hard-photon values are estimated from eight shifted copies of the sampling lattice.
- The corrections with α(0) depend on effective light-quark masses, which stand for the hadronic vacuum polarisation.

## 9. How to reproduce the results

### What you need

A Linux machine with git, Erlang/OTP 27 and rebar3. Rust (cargo) is optional: if it is installed, rebar3 compile also builds the fast library, and the Monte Carlo runs are 12 to 40 times faster. Without it they give the same digits. No SANC, CalcHEP or WHIZARD is needed. The commands below were run in a new clone at the commit given.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout 4af9dd6
rebar3 compile
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**The input of the calculation, from the paper.**

| quantity | value |
|---|---|
| fine structure constant α(0) | 1/137.03599976 |
| W mass | 80.4515 GeV |
| Z mass; Z width | 91.1867 GeV; 2.49977 GeV |
| Higgs mass | 125 GeV |
| electron mass | 0.51099907 MeV |
| muon; τ mass | 105.658389 MeV; 1.77705 GeV |
| quarks u, d, s | 0.062, 0.083, 0.215 GeV |
| quarks c, b, t | 1.5, 4.7, 173.8 GeV |
| cuts | none for ZH; both angles with abs(cos θ) &lt; 0.9 for Bhabha scattering |

### The commands

**ZH**

```sh
escript comparison/sanc/renesance.escript zh 8
```

The arguments are the process, the number of points in millions for each of 8 copies of the sampling lattice, and optionally the energies in GeV. The tables of this report were made with 8 million points, which takes about a minute with Rust on 8 processors. Without Rust the program prints a warning that the library is not available and is much slower. This command, for one energy and 100 000 points, then takes about a minute and has errors below 0.1 %:

```sh
escript comparison/sanc/renesance.escript zh 0.1 250
```

**Bhabha scattering**

```sh
escript comparison/sanc/renesance.escript bhabha 8
```

This takes about 5 minutes with Rust. For a quick look, one energy with fewer points takes less than a minute:

```sh
escript comparison/sanc/renesance.escript bhabha 2 1000
```

The random numbers have a fixed start, so the same command gives the same digits. The output is stored in comparison/sanc/results.

### Another energy, polarisation or parameter

The hard photons of ZH at 365 GeV for all four helicity combinations, electron first. omega is the least photon energy in GeV; the process names are higgs_z, bhabha, moller, z_z, gamma_z, gamma_gamma and {pair, muon}, and cos_max => C sets a cut on the angles.

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
P = maps:merge(pq_ee_hard:parameters(), #{alpha => 1 / 137.03599976,
      mz => 91.1867, mw => 80.4515, gz => 2.49977, mh => 125.0, me => 0.51099907e-3}),
H = pq_ee_hard:helicity_totals(higgs_z, 365.0,
      #{omega => 1.0e-4 * 365 / 2, points => 200000, copies => 8, parameters => P}),
[io:format("~s: ~.3f(~b) fb~n", [K, 1000 * V, ceil(1.0e6 * D)]) || {K, {V, D}} <- lists:sort(maps:to_list(H))],
halt().'
```

This prints:

```sh
++: 0.181(1) fb
+-: 184.660(6) fb
-+: 291.477(9) fb
--: 0.181(1) fb
```

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    ee_born.lean ee_hard.lean ee_qed.lean ee_weak_zh.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 4 of 4 certificates valid".

The scripts, the published values and the stored output are in the folder comparison/sanc [14].

## 10. Conclusion

ReneSANCe's numbers for ZH are confirmed completely, part by part, and those for Bhabha scattering as far as PQCF can calculate them. The paper also decides an older disagreement at 1 TeV in favour of its own and PQCF's values.

## References

[1] R. Sadykov, V. Yermolchyk. Polarized NLO EW e⁺e⁻ cross section calculations with ReneSANCe-v1.0.0. arXiv preprint (2020). <https://arxiv.org/abs/2001.10755>

[2] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[3] S. Bondarenko, Ya. Dydyshka, L. Kalinovskaya, L. Rumyantsev, R. Sadykov, V. Yermolchyk. One-loop electroweak radiative corrections to polarized e⁺e⁻ → ZH. Phys. Rev. D 100, 073002 (2019). <https://arxiv.org/abs/1812.10965>

[4] D. Bardin, Ya. Dydyshka, L. Kalinovskaya, L. Rumyantsev, A. Arbuzov, R. Sadykov, S. Bondarenko. One-loop electroweak radiative corrections to polarized Bhabha scattering. Phys. Rev. D 98, 013001 (2018). <https://arxiv.org/abs/1801.00125>

[5] A. Belyaev, N. D. Christensen, A. Pukhov. CalcHEP 3.4 for collider physics within and beyond the Standard Model. arXiv preprint (2012). <https://arxiv.org/abs/1207.6082>

[6] W. Kilian, T. Ohl, J. Reuter. WHIZARD: Simulating Multi-Particle Processes at LHC and ILC. Eur.Phys.J.C71:1742 (2011). <https://arxiv.org/abs/0708.4233>

[7] A. Lorca, T. Riemann. An Integrated Tool for Loop Calculations: aITALC. Comput.Phys.Commun. 174 71-82 (2006). <https://arxiv.org/abs/hep-ph/0412047>

[8] G. Belanger, F. Boudjema, J. Fujimoto and others. GRACE at ONE-LOOP: Automatic calculation of 1-loop diagrams in the electroweak theory with gauge parameter independence checks. Phys.Rept.430:117-209 (2006). <https://arxiv.org/abs/hep-ph/0308080>

[9] A. Denner, S. Dittmaier. Electroweak Radiative Corrections for Collider Physics. arXiv preprint (2019). <https://arxiv.org/abs/1912.06823>

[10] H. Baer, T. Barklow, K. Fujii and others. The International Linear Collider Technical Design Report - Volume 2: Physics. arXiv preprint (2013). <https://arxiv.org/abs/1306.6352>

[11] L. Linssen, A. Miyamoto, M. Stanitzki, H. Weerts. Physics and Detectors at CLIC: CLIC Conceptual Design Report. arXiv preprint (2012). <https://arxiv.org/abs/1202.5940>

[12] G. Moortgat-Pick, T. Abe, G. Alexander and others. The role of polarized positrons and electrons in revealing fundamental interactions at the Linear Collider. Phys.Rept.460:131-243 (2008). <https://arxiv.org/abs/hep-ph/0507011>

[13] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[14] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

