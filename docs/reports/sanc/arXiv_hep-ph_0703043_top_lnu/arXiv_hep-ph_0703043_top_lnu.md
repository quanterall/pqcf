# The decay of a top quark to b l ν with one-loop corrections recalculated: the tables of arXiv:hep-ph/0703043

Quanterall · 2026-12-28  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

The paper [1] gives the one-loop electroweak corrections to the decay of a top quark to a b quark, a lepton and a neutrino, calculated with the SANC system. We recalculate its tables from Feynman diagrams and simulated photons. The lowest order and the corrections to the two single decays, t → W b and W → e ν, agree to all printed digits in both input schemes. The complete correction does not: the paper has 7.47 %, PQCF 7.00 %. A later SANC paper has 6.99 % for the same input. The difference is 2α/π, a constant that we had seen before when the width of the W boson replaces the mass of the photon. The table of hard photons fits a tau lepton, which the paper does not say. The paper explains the much lower numbers of CompHEP by a simplified treatment of the W boson. PQCF confirms this for photons above 1 GeV, but only in part for softer ones.

**Keywords:** top quark, semileptonic decay, electroweak corrections, cascade approximation, hard photons, W width, SANC, CompHEP, PQCF, Lean 4, reproduction

## 1. Introduction

A top quark decays almost always to a b quark and a W boson, and the W can decay to a lepton and a neutrino. One can calculate the whole decay at once, or the two steps separately. The second way is simpler but neglects effects of the width of the W boson.

The paper [1] does both with the SANC system [2, 3], and compares its lowest order and its hard photons with CompHEP [4] and PYTHIA [5]. Two years later, the same group published a second paper on this decay [6]. PQCF had already been compared with the second one. This report closes the gap to the first.

## 2. What is compared

- **Compared**: all tables but for two columns, that is the lowest order for four widths of the W boson, the complete correction and that of the two single decays in two input schemes, and the decay with a hard photon for six energy limits.
- **Not compared**: the values of CompHEP and PYTHIA for the lowest order in table 1, whose parameters are not given, and the figures.

## 3. Method

**Complete decay**: vertices, self-energies, and boxes with a photon or a Z boson in the on-shell scheme [7], with soft photons in closed form and hard photons from a loop in Rust. This is the calculation of our report on [6]. The masses of the b quark and the lepton drop out.

**Single decays**: the same diagrams with the W boson on its mass shell.

**Scheme with the Fermi constant**: the correction is lower by Δr, the correction to the decay of the muon, for each of the two W vertices.

**Hard photons**: the complete amplitude with all masses. The photon energy is measured in the rest frame of the top quark.

## 4. Results

### Lowest order and the two single decays

**Lowest order in the α(0) scheme. The width of the W boson is reduced by hand.**

| width | complete | paper | two decays | paper |
|---|---|---|---|---|
| Γ | 0.14948 | 0.14948 | 0.15187 | 0.15187 |
| Γ/10 | 1.5163 | 1.5163 | 1.5187 | 1.5187 |
| Γ/100 | 15.185 | 15.185 | 15.187 | 15.187 |
| Γ/1000 | 151.87 | 151.87 | 151.87 | 151.87 |

**The two decays and their combination, α(0) scheme.**

|  | t → W b | paper | W → e ν | paper | combined | paper |
|---|---|---|---|---|---|---|
| lowest order, GeV | 1.4800 | 1.4800 | 0.21970 | 0.21970 | 0.15187 | 0.15187 |
| correction, % | 4.49 | 4.49 | 2.54 | 2.54 | 7.15 | 7.15 |

**The same with the Fermi constant.**

|  | t → W b | paper | W → e ν | paper | combined | paper |
|---|---|---|---|---|---|---|
| lowest order, GeV | 1.5321 | 1.5321 | 0.22742 | 0.22742 | 0.16274 | 0.16274 |
| correction, % | 1.64 | 1.64 | −0.32 | −0.32 | 1.31 | 1.31 |

All numbers agree to the printed digits.

### The complete correction

**Correction to the complete decay in per cent. The last column is the later SANC paper.**

| scheme | lowest order, GeV | paper | PQCF | PQCF + 2 α/π | paper | 0903.1533 |
|---|---|---|---|---|---|---|
| α(0) | 0.14948 | 0.14948 | 6.9980(19) | 7.46 | 7.47, 7.46 | 6.993 |
| Fermi | 0.16018 | 0.16018 | 1.28 | 1.75 | 1.75 | — |

The paper's correction is higher than ours by 0.47 % in both schemes. The later paper [6] uses the same input and agrees with PQCF. So the number changed between the two SANC papers. The later paper cites the earlier one, but we did not find a remark on this change.

The difference equals 2α/π = 0.465 % within the accuracy of the printed widths. We think that this is not an accident. In the complete decay some logarithms diverge when the W boson is on its mass shell. Both papers cut them off with the width of the W boson, following [8]. If this is done in the virtual part but not consistently in the photons, a constant remains, which does not vanish even for a very small width. In our report on [6] it was α/π for each of the two decays. This is an inference from the size of the difference; we do not have the program that made the numbers.

The cascade of the two decays gives 7.15 %. The paper concludes that complete and cascade calculations deviate considerably. With the corrected number the cascade is still different, but it now lies above the complete result, not below. Adding the two corrections, not multiplying them, gives 7.03 %. This is the limit of the complete decay for a small width.

### Hard photons: the lepton

**Decay width with a photon above the given energy, in 0.01 GeV. PQCF is multiplied by one factor for all energies.**

| least energy, GeV | SANC | PQCF, tau | PQCF, muon |
|---|---|---|---|
| 10 | 0.2592 | 0.2596 | 0.2643 |
| 1 | 0.8582 | 0.8556 | 0.8554 |
| 0.1 | 1.5000 | 1.5003 | 1.4957 |
| 0.01 | 2.1495 | 2.1507 | 2.1417 |
| 0.001 | 2.8005 | 2.8019 | 2.7884 |
| 0.0001 | 3.4525 | 3.4530 | 3.4348 |

The paper used other couplings for this table, tuned to CompHEP, and does not list them. One free factor is therefore needed for the comparison. For a tau lepton it is 1.215. The lowest order in table 1 of the paper is higher than that with α(0) by a factor of 1.136, and if only α is changed, this gives 1.211 for the photons. The two agree. For a muon the factor would be 0.656, which no change of couplings of this size can give. With the tau lepton all six values agree within 0.3 %.

So the table belongs to the decay with a tau lepton. The paper does not name the lepton for this table; the figures next to it are for a muon. A reader who takes the values for a muon gets too few photons, by almost a factor of two.

### Hard photons: CompHEP

The values of CompHEP are lower than those of SANC, by a factor of three for soft photons. The paper explains this by the W propagator. CompHEP uses the real part of a propagator. In a product of two different propagators, one before and one after the photon, a term with the square of the width is then lost.

We tested this explanation. PQCF can leave out this term, in the sum over photon polarisations that belongs to Feynman's gauge:

**Decay width with a photon without the term, divided by the complete result.**

| least energy, GeV | PQCF | CompHEP / SANC |
|---|---|---|
| 10 | 0.988 | 0.995 |
| 1 | 0.813 | 0.814 |
| 0.1 | 0.596 | 0.569 |
| 0.01 | 0.495 | 0.448 |
| 0.001 | 0.440 | 0.383 |
| 0.0001 | 0.406 | 0.342 |

At 10 and 1 GeV the ratios agree within 0.007. For softer photons the lost term explains most of the effect, but CompHEP is lower still, by up to 16 %. The paper says that SANC reproduces the CompHEP distributions very well with this recipe; it shows them for photons above 1 GeV, where we agree. We do not know what is missing below. The effect depends on the gauge, as the two parts of the amplitude are not gauge invariant separately, and CompHEP may treat further terms in another way.

For users the conclusion is that of the paper: soft photons next to the resonance need the complete propagators.

## 5. How the calculation is checked

- The complete correction agrees with that of [6], and for a small width with the sum of the two decays.
- The loop for hard photons is the one of that report, where it cancelled the dependence on the cut, now with the masses of the particles.
- The slope of the hard photons with the energy limit agrees with table 2 without any free factor.
- Lean 4, a proof assistant [9], checks the algebra of the two propagators and the arithmetic of the paper's tables: the combination of the two decays, the shift between the schemes, and that the difference of the complete corrections is 2α/π within 0.02 % [10]. It does not certify the diagrams, the integrals or the photon loop.

## 6. Limitations

- This is a comparison of numbers. Agreement shows that calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- PQCF and the later SANC paper agree on the complete correction. They still differ in the decay to quarks, see the reports on [6] and [11].
- The differences raised here have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.
- A consistent treatment of the width in all parts needs a complex W mass [12], which was not used here.

## 7. How to reproduce the results

### What you need

A Linux machine with git, Erlang/OTP 27, rebar3 and Rust (cargo). Rust is required here: rebar3 compile builds PQCF's library with it, and both the diagrams and the photon loop use this library. If cargo is missing, a warning is printed and the commands below stop with the error nif_not_loaded. No SANC or CompHEP program is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout 6f1b8c9
rebar3 compile
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**Physical input, as in the paper.**

| quantity | value |
|---|---|
| W boson, mass and width | 80.403 and 2.141 GeV |
| Z and Higgs boson | 91.1876 and 120 GeV |
| Fermi constant | 1.16637 · 10⁻⁵ GeV⁻² |
| fine structure constant α(0) | 1/137.03599911 |
| top, bottom, charm and strange quark | 174.2, 4.7, 1.5 and 0.215 GeV |
| up and down quark | 62 and 83 MeV |
| leptons | 0.51099892 MeV, 0.105658369 and 1.77699 GeV |

**Numerical parameters.**

| quantity | value |
|---|---|
| mass of b quark and leptons in the complete correction | 10⁻³ of the W mass; drops out |
| cut on the photon energy there | 10⁻⁵ of the W mass |
| points of the photon loop | 1 million for each of 8 copies; 400,000 for table 2 |

### The commands

**All tables**

```sh
escript comparison/sanc/top_lnu.escript
```

This takes about one to two minutes with Rust on 20 processors. The same command gives the same digits. The output is stored in comparison/sanc/results/top_lnu.md.

**One part**

```sh
escript comparison/sanc/top_lnu.escript hard
```

The parts are born, complete, cascade and hard. A second argument multiplies the number of points of the photon loop.

### The complete correction in one command

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  #{born := B, delta := {D, E}} = pq_top_weak:width(#{}),
  io:format("lowest order ~.5f GeV~n", [B]),
  io:format("correction ~.2f %, error ~.2f~n", [100*D, 100*E]),
  halt().'
```

This prints:

```sh
lowest order 0.14948 GeV
correction 7.00 %, error 0.00
```

The paper's value for this number is 7.47 %. Hard photons are calculated by pq_top_weak:photons/1. Its options are ml (mass of the lepton), mb, e_min (least energy), alpha, points, and real_products => true for the propagators as in CompHEP.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    top_lnu.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [13].

## 8. Conclusion

The paper's lowest order and single decays are confirmed. For the complete correction one should use the later value, 7.0 % in the α(0) scheme, which is 1.3 % with the Fermi constant, not 7.5 % and 1.8 %. The table of hard photons is for a tau lepton.

## References

[1] A. Arbuzov, D. Bardin, S. Bondarenko and others. SANCnews: Sector 4f, Charged Current. Eur.Phys.J.C51:585-591,2007 (2007). <https://arxiv.org/abs/hep-ph/0703043>

[2] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[3] A. Andonov, D. Bardin, S. Bondarenko and others. Project SANC (former CalcPHEP): Support of Analytic and Numeric calculations for experiments at Colliders. (2002). <https://arxiv.org/abs/hep-ph/0209297>

[4] E. Boos, V. Bunichev, M. Dubinin and others. CompHEP 4.4 - Automatic Computations from Lagrangians to Events. Nucl. Instrum. Meth. A 534, 250 (2004). <https://arxiv.org/abs/hep-ph/0403113>

[5] T. Sjostrand, S. Mrenna, P. Skands. PYTHIA 6.4 Physics and Manual. JHEP 0605:026,2006 (2006). <https://arxiv.org/abs/hep-ph/0603175>

[6] D. Bardin, S. Bondarenko, P. Christova, L. Kalinovskaya, V. Kolesnikov, W. von Schlippe. SANCnews: top decays in QCD and EW sectors. Phys. Part. Nucl. Lett. 7, 72 (2010). <https://arxiv.org/abs/0903.1533>

[7] A. Denner. Techniques for the calculation of electroweak radiative corrections at the one-loop level and results for W-physics at LEP200. Fortschr. Phys. 41, 307 (1993). <https://arxiv.org/abs/0709.1075>

[8] D. Wackeroth, W. Hollik. Electroweak Radiative Corrections to Resonant Charged Gauge Boson Production. Phys.Rev.D55:6788-6818,1997 (1996). <https://arxiv.org/abs/hep-ph/9606398>

[9] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[10] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[11] D. Bardin, S. Bondarenko, P. Christova and others. Standard SANC modules for NLO QCD Radiative Corrections to Single-top Production. arXiv preprint (2011). <https://arxiv.org/abs/1110.3622>

[12] A. Denner, S. Dittmaier. The complex-mass scheme for perturbative calculations with unstable particles. Nucl. Phys. B Proc. Suppl. 160, 22 (2006). <https://arxiv.org/abs/hep-ph/0605312>

[13] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

