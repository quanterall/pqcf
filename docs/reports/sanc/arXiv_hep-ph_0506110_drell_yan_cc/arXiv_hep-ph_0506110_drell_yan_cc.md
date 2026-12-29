# One-loop corrections to the charged-current Drell-Yan process recalculated: the tables of arXiv:hep-ph/0506110

Quanterall · 2026-12-28  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

The paper [1] gives the one-loop electroweak corrections to the production of a W boson from two quarks that decays to a lepton and a neutrino, calculated with the SANC system. We recalculate its three tables for free quarks from Feynman diagrams and simulated photons. At six of seven energies between 40 GeV and 2 TeV all corrections agree to the printed digits or within 0.1 %. At 80 GeV, next to the resonance, the paper has 2.48 % and PQCF 2.41 %; an independent paper has 2.42 %. The paper's formula for hard photons is confirmed to five digits, and so are its 40 bins of the lepton's energy and angle. The results in the α(0) scheme need masses of 66 MeV for the light quarks, not the 4.85 MeV of the input that the paper refers to. Three formulas in the arXiv version have misprints that do not affect the tables; an erratum in the journal was not available to us. The two tables for protons need parton distributions that we did not have, and are not compared.

**Keywords:** Drell-Yan process, W boson, electroweak corrections, factorization scheme, hard photons, SANC, PQCF, Lean 4, reproduction

## 1. Introduction

At a hadron collider, a quark and an antiquark can form a W boson that decays to a charged lepton and a neutrino. This is the charged-current Drell-Yan process. It is used to measure the mass of the W boson, and it is a background to searches for new particles. The electroweak corrections are needed for both [2, 3, 4].

The paper [1] calculates them with the SANC system [5]. It compares its results with those of Dittmaier and Krämer [6], whose input it uses. PQCF is a third calculation, made without the programs of the other two.

## 2. What is compared

- **Compared**: table 1 with the lowest order and the corrections at seven energies, in four versions; table 2 with two input schemes; the table of hard photons in 20 bins of the muon's energy and 20 of its angle; and the closed formula for hard photons.
- **Not compared**: the two tables for proton collisions. They need the parton distributions CTEQ4L [7] and MRST2004QED [8], which we did not have.

## 3. Method

**Diagrams**: self-energies, vertices, and boxes with a photon or a Z boson are calculated in the on-shell scheme [9]. They are the routines used for neutrino scattering on quarks in the report on [10], now with the quarks annihilating.

**Resonance**: the diagrams contain the logarithm of s − M², which diverges on the resonance. As in both papers, the width of the W cuts it off: s − M² is replaced by s − M² + iMΓ. The factor of this logarithm is known in closed form [6]. Averaged over the angle it is −4/3 in units of α/4π, and PQCF's diagrams give −1.332.

**Photons**: soft photons are integrated analytically. For hard photons we use the paper's formula, after checking it with a photon loop in Rust that has the complete amplitude with all masses.

**Quark masses**: the correction contains logarithms of the quark masses. They are either kept, or subtracted in the MS-bar scheme, because they belong to the parton distributions [11, 12].

## 4. Results

### The corrections at seven energies

**Lowest order and correction with quark masses of 4.85 MeV. The columns differ in the coupling of the photon: 1/137.036 or 1/132.544.**

| √s, GeV | σ₀, pb | paper | δ, α(0), % | paper | δ, 1/132.544, % | paper |
|---|---|---|---|---|---|---|
| 40 | 2.6460 | 2.646 | −1.70 | −1.70 | −1.76 | −1.76 |
| 80 | 7991.4 | 7991.4 | −7.69 | −7.62 | −7.95 | −7.87 |
| 120 | 8.9058 | 8.906 | 89.9 | 89.9 | 92.9 | 92.9 |
| 200 | 1.3880 | 1.388 | 125.3 | 125.3 | 129.6 | 129.6 |
| 500 | 0.16457 | 0.165 | 155.9 | 155.9 | 161.2 | 161.2 |
| 1000 | 3.9554e-2 | 0.0396 | 166.9 | 166.9 | 172.5 | 172.5 |
| 2000 | 9.7929e-3 | 0.00979 | 173.0 | 173.0 | 178.9 | 178.9 |

**Correction after subtraction of the quark masses, for two scales, against the paper and against hep-ph/0109062.**

| √s, GeV | scale √s, % | paper | scale M_W, % | paper | hep-ph/0109062 |
|---|---|---|---|---|---|
| 40 | 0.57 | 0.56 | 0.74 | 0.73 | 0.7 |
| 80 | 2.41 | 2.48 | 2.41 | 2.48 | 2.42 |
| 120 | −17.18 | −17.2 | −12.88 | −12.9 | −12.9 |
| 200 | −16.01 | −16.0 | −3.17 | −3.2 | −3.3 |
| 500 | −17.96 | −17.9 | 11.58 | 11.6 | 12 |
| 1000 | −23.19 | −23.2 | 18.76 | 18.8 | 19 |
| 2000 | −31.55 | −31.5 | 22.78 | 22.8 | 23 |

The correction with quark masses is large above the resonance, because a photon can take away the surplus energy and leave a W boson on its resonance. Here the agreement tests the hard photons. After the subtraction at the scale √s the negative corrections at high energy remain, which come from the exchange of W and Z bosons. Here the agreement tests the diagrams.

### The point next to the resonance

**The correction at 80 GeV in per cent.**

|  | δ |
|---|---|
| PQCF, log(s − M² + i M Γ) | 2.41 |
| PQCF, log(s − M²) | 2.50 |
| paper | 2.48 |
| hep-ph/0109062 | 2.42 |

At 80 GeV the paper's three numbers are higher than ours by 0.07 to 0.08 %. Only here does the width in the logarithm matter. Without it, PQCF would give 2.50 %, which is close to the paper but not equal. We do not know the reason for the difference. The paper mentions small deviations from [6] and suggests the treatment of the scheme as the reason; PQCF uses the same coupling as the paper and agrees with [6].

### The two schemes

**Cross sections with the Fermi constant and with α(0) as input. The mass is that of the up and down quark in the vacuum polarisation.**

| √s, GeV | σ₁, Fermi | paper | σ₀, α(0) | paper | σ₁, 66 MeV | σ₁, 4.85 MeV | paper |
|---|---|---|---|---|---|---|---|
| 40 | 2.6649 | 2.665 | 2.4535 | 2.454 | 2.6172 | 2.6503 | 2.617 |
| 80 | 8177.7 | 8183.2 | 7410.2 | 7410.2 | 8024.4 | 8124.3 | 8029.5 |
| 120 | 7.7959 | 7.796 | 8.2580 | 8.258 | 7.7209 | 7.8322 | 7.721 |
| 200 | 1.3455 | 1.345 | 1.2870 | 1.287 | 1.3243 | 1.3417 | 1.324 |
| 500 | 0.18300 | 0.183 | 0.15260 | 0.153 | 0.17878 | 0.18084 | 0.179 |
| 1000 | 4.6733e-2 | 0.0467 | 3.6677e-2 | 0.0368 | 4.5519e-2 | 4.6013e-2 | 0.0455 |
| 2000 | 1.1951e-2 | 0.01195 | 9.0805e-3 | 0.00908 | 1.1623e-2 | 1.1745e-2 | 0.01162 |

With α(0) as input, the correction contains the running of the coupling, which depends on the masses of the light quarks. In [6] they are 4.85 MeV, chosen to reproduce measured data. The paper says that it uses this input. Its numbers, however, are those for 66 MeV, a value it names later for another table. With 4.85 MeV the corrected cross sections are higher by 1.35 % of the lowest order. The difference between the two schemes, which the paper takes as a measure of the uncertainty, is then smaller: 0.5 % instead of 1.8 % at 40 GeV.

At 1000 GeV the paper's lowest order for α(0), 0.0368, should be 0.0367.

### Hard photons

**Hard photons above 10⁻⁴ of the beam energy, in units of α/4π of the lowest order, for equal masses of 8 MeV.**

| √s, GeV | formula | loop | formula with Q_l = +1 |
|---|---|---|---|
| 40 | 754.79 | 754.775(23) | 733.90 |
| 80 | 737.29 | 737.268(16) | 722.56 |
| 120 | 2379.02 | 2378.981(76) | 2355.11 |
| 200 | 3047.28 | 3047.268(73) | 3023.45 |
| 1000 | 4067.40 | 4067.409(80) | 4044.12 |

The formula agrees with the complete amplitude to five digits at all energies. For this, the charge Q with index l must be −1. The paper calls it the charge of the charged lepton, but the lepton in the process is the positive one. With +1 the formula would be wrong by up to 3 %.

**Cross section with a hard photon at 200 GeV and a muon below 95 GeV, in pb.**

| bin | muon energy | paper | 66 MeV | cosine | paper | 66 MeV |
|---|---|---|---|---|---|---|
| 1 | 0.0006 | 0.0006 | 0.0006 | 0.5865 | 0.5867 | 0.4207 |
| 2 | 0.0010 | 0.0010 | 0.0010 | 0.3539 | 0.3538 | 0.2584 |
| 3 | 0.0023 | 0.0023 | 0.0020 | 0.1858 | 0.1857 | 0.1397 |
| 4 | 0.0452 | 0.0452 | 0.0327 | 0.1113 | 0.1111 | 0.0855 |
| 5 | 0.0569 | 0.0569 | 0.0412 | 0.0742 | 0.0740 | 0.0579 |
| 6 | 0.0549 | 0.0549 | 0.0400 | 0.0541 | 0.0541 | 0.0428 |
| 7 | 0.0546 | 0.0546 | 0.0398 | 0.0427 | 0.0427 | 0.0338 |
| 8 | 0.0563 | 0.0563 | 0.0412 | 0.0360 | 0.0360 | 0.0283 |
| 9 | 0.0603 | 0.0603 | 0.0442 | 0.0321 | 0.0321 | 0.0250 |
| 10 | 0.0667 | 0.0667 | 0.0490 | 0.0299 | 0.0298 | 0.0230 |
| 11 | 0.0754 | 0.0755 | 0.0555 | 0.0288 | 0.0287 | 0.0219 |
| 12 | 0.0868 | 0.0868 | 0.0638 | 0.0283 | 0.0284 | 0.0213 |
| 13 | 0.1008 | 0.1008 | 0.0742 | 0.0286 | 0.0286 | 0.0212 |
| 14 | 0.1176 | 0.1175 | 0.0865 | 0.0292 | 0.0292 | 0.0214 |
| 15 | 0.1372 | 0.1372 | 0.1011 | 0.0298 | 0.0299 | 0.0218 |
| 16 | 0.1604 | 0.1605 | 0.1182 | 0.0302 | 0.0302 | 0.0217 |
| 17 | 0.1882 | 0.1881 | 0.1391 | 0.0294 | 0.0294 | 0.0211 |
| 18 | 0.2228 | 0.2227 | 0.1656 | 0.0263 | 0.0263 | 0.0187 |
| 19 | 0.2736 | 0.2739 | 0.2058 | 0.0186 | 0.0187 | 0.0133 |
| 20 | 0.0000 | 0.0000 | 0.0000 | 0.0059 | 0.0059 | 0.0043 |
| sum | 1.762 | 1.762 | 1.302 | 1.762 | 1.761 | 1.302 |

These numbers are absolute. The paper does not give all parameters for this table. With α = 1/128.887 for all couplings and 0.975 for the quark mixing, both from [6], and quark masses of 4.85 MeV, all 40 bins agree within 0.0003 pb. The columns for 66 MeV show that the table is sensitive to the masses. The paper compared the same bins with CompHEP [13].

## 5. Misprints in the formulas

This section is about the last version on arXiv, from January 2006. The journal published an erratum of one page in 2007 (Eur. Phys. J. C 50, 505), which we could not read. It may already correct some of these points.

- **Lowest order**: the formula for the angular distribution has the W mass squared and 2π in the denominator. It must be the fourth power of the mass and 2π². Otherwise the dimension is wrong. The paper's numbers belong to the correct formula.
- **Propagators**: in the splitting of the two W propagators the pole is written as (M − iΓ)². It must be M² − iMΓ, as in the lowest order. The splitting itself holds for any pole.
- **Charge of the lepton**: see the section on hard photons.

The coupling 1/132.544 in the paper's footnote is not the one that follows from its input. The Fermi constant with these masses gives 1/131.96. This changes the corrections by 0.4 % of their value.

## 6. How the calculation is checked

- The ultraviolet poles cancel.
- The result does not depend on the regulating mass or on the cut between soft and hard photons; a test changes both.
- The logarithm of the resonance has the known factor below and above the resonance.
- The hard photons were calculated in two ways, which agree to five digits.
- Lean 4, a proof assistant [14], checks the algebra: the splitting of the propagators, the factor −4/3, the lowest order, and that the formula for hard photons has the soft limit of the classical current with the charge −1, not with +1 [15]. It does not certify the diagrams, the integrals or the numbers in the tables.

## 7. Limitations

- This is a comparison of numbers. Agreement shows that calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- The differences raised here have not yet been discussed with the authors, and the erratum of 2007 was not available to us.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.
- The numbers in brackets are statistical errors of the photon loop, from eight shifted copies of the lattice.
- The width of the W is constant and is put into the logarithm by hand, as in both papers. Corrections with more than one photon [16, 17] are not included.

## 8. How to reproduce the results

### What you need

A Linux machine with git, Erlang/OTP 27, rebar3 and Rust (cargo). Rust is required here: rebar3 compile builds PQCF's library with it, and both the diagrams and the photon loop use this library. If cargo is missing, a warning is printed and the commands below stop with the error nif_not_loaded. No SANC program is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout 81a43e4
rebar3 compile
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**Physical input, from hep-ph/0109062.**

| quantity | value |
|---|---|
| W boson, mass and width | 80.35 and 2.08699 GeV |
| Z and Higgs boson | 91.1867 and 150 GeV |
| Fermi constant | 1.16637 · 10⁻⁵ GeV⁻² |
| fine structure constant α(0) | 1/137.0359895 |
| top, bottom, charm and strange quark | 174.17, 4.5, 1.55 and 0.15 GeV |
| up and down quark | 4.85 MeV; 66 MeV in the vacuum polarisation where stated |
| leptons | 0.51099907 MeV, 0.105658389 and 1.77705 GeV |

**Numerical parameters.**

| quantity | value |
|---|---|
| regulating mass of all fermions | 10⁻⁴ of the W mass |
| photon mass squared | 10⁻¹⁹ of the W mass squared |
| cut on the photon energy | 10⁻⁴ of the beam energy; 0.5 GeV for the bins |
| angles for the diagrams | 12 |
| points of the photon loop | 400,000 for each of 8 copies; 1 million for the bins |

### The commands

**All tables**

```sh
escript comparison/sanc/dy_cc.escript
```

This takes about two minutes with Rust on 20 processors. The same command gives the same digits. The output is stored in comparison/sanc/results/dy_cc.md.

**One part**

```sh
escript comparison/sanc/dy_cc.escript resonance
```

The parts are total, resonance, hard and bins. A second argument multiplies the number of points of the photon loop.

### One energy

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  O = #{rs => 200},
  #{born := B, delta := D, msbar := M} = pq_dy_cc:correction(O),
  io:format("lowest order ~.4f pb~n", [B]),
  io:format("correction ~.1f %, MS-bar ~.2f %~n", [100*D, 100*M]),
  halt().'
```

This prints:

```sh
lowest order 1.3880 pb
correction 125.3 %, MS-bar -3.06 %
```

These are the values with the coupling 1/137.036. Other keys of O are alpha (the coupling), mu_f (the scale in GeV), mu and md (quark masses), light (quark masses in the vacuum polarisation), gw, cut and nodes. pq_dy_cc:photons/1 is the photon loop, pq_dy_cc:hard/1 the formula.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    dy_cc.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [18].

## 9. Conclusion

The paper's results for free quarks are confirmed, with one open difference of 0.07 % next to the resonance. A reader who uses its α(0) results should know that they belong to light quark masses of 66 MeV. The three misprints are in formulas only.

## References

[1] A. Arbuzov, D. Bardin, S. Bondarenko and others. One-loop corrections to the Drell-Yan process in SANC (I). The charged current case. Eur.Phys.J.C46:407-412,2006; Erratum-ibid.C50:505,2007; Erratum-ibid.C50:505-505,2007 (2005). <https://arxiv.org/abs/hep-ph/0506110>

[2] D. Wackeroth, W. Hollik. Electroweak Radiative Corrections to Resonant Charged Gauge Boson Production. Phys.Rev.D55:6788-6818,1997 (1996). <https://arxiv.org/abs/hep-ph/9606398>

[3] U. Baur, S. Keller, D. Wackeroth. Electroweak Radiative Corrections to W Boson Production in Hadronic Collisions. Phys.Rev. D59 (1999) 013002 (1998). <https://arxiv.org/abs/hep-ph/9807417>

[4] U. Baur, D. Wackeroth. Electroweak Radiative Corrections to pp/ppbar -> W+/- -> l+/- nu Beyond the Pole Approximation. Phys.Rev.D70:073015,2004 (2004). <https://arxiv.org/abs/hep-ph/0405191>

[5] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[6] S. Dittmaier, M. Kramer. Electroweak radiative corrections to W-boson production at hadron colliders. Phys.Rev.D65:073007,2002 (2001). <https://arxiv.org/abs/hep-ph/0109062>

[7] H. L. Lai, J. Huston, S. Kuhlmann and others. Improved Parton Distributions from Global Analysis of Recent Deep Inelastic Scattering and Inclusive Jet Data. Phys.Rev.D55:1280-1296,1997 (1996). <https://arxiv.org/abs/hep-ph/9606399>

[8] A. D. Martin, R. G. Roberts, W. J. Stirling, R. S. Thorne. Parton distributions incorporating QED contributions. Eur.Phys.J.C39:155-161,2005 (2004). <https://arxiv.org/abs/hep-ph/0411040>

[9] A. Denner. Techniques for the calculation of electroweak radiative corrections at the one-loop level and results for W-physics at LEP200. Fortschr. Phys. 41, 307 (1993). <https://arxiv.org/abs/0709.1075>

[10] A. B. Arbuzov, D. Y. Bardin, L. V. Kalinovskaya. Radiative Corrections to Neutrino Deep Inelastic Scattering Revisited. JHEP 0506, 078 (2005). <https://arxiv.org/abs/hep-ph/0407203>

[11] H. Spiesberger. QED Radiative Corrections for Parton Distributions. Phys.Rev.D52:4936-4940,1995 (1994). <https://arxiv.org/abs/hep-ph/9412286>

[12] M. Roth, S. Weinzierl. QED corrections to the evolution of parton distributions. Phys.Lett.B590:190-198,2004 (2004). <https://arxiv.org/abs/hep-ph/0403200>

[13] E. Boos, V. Bunichev, M. Dubinin and others. CompHEP 4.4 - Automatic Computations from Lagrangians to Events. Nucl. Instrum. Meth. A 534, 250 (2004). <https://arxiv.org/abs/hep-ph/0403113>

[14] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[15] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[16] W. Placzek, S. Jadach. Multiphoton Radiation in Leptonic W-Boson Decays. Eur.Phys.J.C29:325-339,2003 (2003). <https://arxiv.org/abs/hep-ph/0302065>

[17] C. M. C. Calame, G. Montagna, O. Nicrosini, M. Treccani. Higher-order QED corrections to W-boson mass determination at hadron colliders. Phys.Rev. D69 (2004) 037301 (2003). <https://arxiv.org/abs/hep-ph/0303102>

[18] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

