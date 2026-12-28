# A fermion pair, a Z boson and a photon with one-loop corrections recalculated: the tables of arXiv:0710.3083

Quanterall · 2026-12-28  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

The paper [1] gives one-loop electroweak corrections to three processes that are described by one amplitude: the annihilation of a fermion pair to a Z boson and a photon, the production of a Z boson by an electron and a photon, and the decay of a Z boson to a muon pair and a photon. We recalculate its tables from Feynman diagrams. All lowest orders agree. The production of a Z boson agrees completely: the corrections at five energies within the statistical errors, and the paper's comparison of three programs up to a constant 0.03 %, which comes from input that the paper does not list. Cross sections and widths with two photons agree for muons. The complete corrections of the annihilation do not agree. The paper's are higher, by 17 to 32 % of the lowest order for electrons and by less for quarks. The difference has the form of a hard photon within one degree of the beam. We could not find its cause. The correction to the mass distribution in the decay does not agree either.

**Keywords:** Z boson, photon, electron-photon collisions, radiative Z decay, electroweak corrections, hard photons, SANC, PQCF, Lean 4, reproduction

## 1. Introduction

The production of a Z boson with a photon is a test of the couplings between gauge bosons, at electron and at hadron colliders [2]. In electron-photon collisions the same amplitude gives the production of a single Z boson [3], and in the decay of a Z boson a muon pair with a photon. The three processes differ only in which particles come in and which go out.

The paper [1] calculates the amplitude once with the SANC system [4, 5] and uses it for all three. This makes it a good test: an error in the common part would show in all of them. Later SANC papers treat the annihilation of polarised electrons again [6]; PQCF agrees with them.

## 2. What is compared

- **Compared**: the lowest order of all processes; cross sections and widths with two photons; the complete correction of the annihilation of electrons, u and d quarks; the correction to the production of a Z boson, with soft photons only and complete; the distribution of the muon pair's mass in the decay.
- **Not compared**: the figure, and the second column of each table, which repeats the first one with another cut between soft and hard photons.

## 3. Method

- **Weak part**: diagrams with a virtual Z or W boson, self-energies, counterterms and fermion triangles in the on-shell scheme [7, 8]. For a quark, the partner in the diagrams with a W boson has a charge, so that ten structures of couplings are needed; for an electron there are fewer. They are reduced to scalar integrals with exact arithmetic.
- **Three regions**: the scalar integrals are calculated for any signs of the three invariants. One set of tables of diagrams serves the annihilation, the production and the decay.
- **Virtual and soft photons**: in closed form, with the fermion's mass in the logarithms only.
- **Hard photons**: a Monte Carlo loop in Rust with the complete amplitude of a fermion line with a Z boson and two photons, and with all masses. For the production and the decay the loop is new in PQCF.

## 4. Results

### Lowest order

**Lowest order in pb, all angles to the beams between 1 and 179 degrees.**

| process | 200 GeV | 500 GeV | 1000 GeV | 2000 GeV | 5000 GeV |
|---|---|---|---|---|---|
| e⁻ e⁺ → Z γ | 27.8564 | 3.37367 | 0.816569 | 0.202556 | 3.23389e-2 |
| paper | 27.8548 | 3.37334 | 0.816485 | 0.202534 | 3.23355e-2 |
| u anti-u → Z γ | 4.75164 | 0.575468 | 0.139287 | 3.45512e-2 | 5.51625e-3 |
| paper | 4.75040 | 0.575400 | 0.139270 | 3.45480e-2 | 5.51600e-3 |
| d anti-d → Z γ | 1.52362 | 0.184525 | 4.46627e-2 | 1.10789e-2 | 1.76880e-3 |
| paper | 1.52300 | 0.184500 | 4.46580e-2 | 1.10780e-2 | 1.76860e-3 |
| e⁻ γ → e⁻ Z | 8.33758 | 1.79159 | 0.468381 | 0.118416 | 1.90062e-2 |
| paper | 8.33810 | 1.79168 | 0.468400 | 0.118420 | 1.90070e-2 |

**Lowest order in pb without cuts, with the input of CompHEP.**

| process | 100 GeV | 200 GeV | 500 GeV | 1000 GeV | 2000 GeV |
|---|---|---|---|---|---|
| e⁻ e⁺ → Z γ | 2482.1 | 86.231 | 11.652 | 2.9846 | 0.77818 |
| paper | 2482.0 | 86.230 | 11.652 | 2.9845 | 0.77816 |
| μ⁻ μ⁺ → Z γ | 1349.5 | 49.087 | 6.9786 | 1.8469 | 0.49556 |
| paper | 1349.5 | 49.086 | 6.9785 | 1.8469 | 0.49555 |
| e⁻ γ → e⁻ Z | 82.266 | 23.716 | 5.5747 | 1.5343 | 0.40648 |
| paper | 82.266 | 23.716 | 5.5747 | 1.5343 | 0.40648 |

All values agree within 0.05 %. The second table fits a coupling of 1/127.9 and a squared sine of the weak mixing angle of 0.23113. The paper calls this the CompHEP input [9] without giving the numbers; we found them from the table.

### Two photons

**Cross section in pb with photons above 1 GeV; statistical errors of the last digits in brackets.**

| process | energy, GeV | PQCF | SANC | CompHEP |
|---|---|---|---|---|
| μ⁻ μ⁺ → Z γ γ | 100 | 173.828(18) | 173.82(3) | 173.82(3) |
| μ⁻ μ⁺ → Z γ γ | 200 | 14.1360(27) | 14.138(3) | 14.083(21) |
| μ⁻ μ⁺ → Z γ γ | 500 | 2.7980(7) | 2.7978(9) | 2.7627(21) |
| μ⁻ μ⁺ → Z γ γ | 1000 | 0.9229(3) | 0.9228(4) | 0.9045(11) |
| μ⁻ μ⁺ → Z γ γ | 2000 | 0.3026(1) | 0.3024(2) | 0.2936(4) |
| e⁻ e⁺ → Z γ γ | 100 | 588.251(33) | 586.7(7) | 586.7(3) |
| e⁻ e⁺ → Z γ γ | 200 | 43.6537(53) | 43.26(8) | 42.48(5) |
| e⁻ e⁺ → Z γ γ | 500 | 7.7928(25) | 7.69(2) | 7.47(1) |
| e⁻ e⁺ → Z γ γ | 1000 | 2.4026(15) | 2.341(6) | unstable |
| e⁻ e⁺ → Z γ γ | 2000 | 0.7416(8) | 0.717(2) | unstable |
| μ⁻ γ → μ⁻ Z γ | 100 | 4.0148(54) | 4.012(1) | 4.014(0) |
| μ⁻ γ → μ⁻ Z γ | 200 | 3.6752(61) | 3.689(2) | 3.688(1) |
| μ⁻ γ → μ⁻ Z γ | 500 | 1.3671(38) | 1.368(1) | 1.364(1) |
| μ⁻ γ → μ⁻ Z γ | 1000 | 0.4976(8) | 0.4986(6) | 0.4973(6) |
| μ⁻ γ → μ⁻ Z γ | 2000 | 0.1699(11) | 0.1682(3) | 0.1678(3) |

**Width in keV of the decay with two photons.**

| least energy, GeV | PQCF | SANC | CompHEP |
|---|---|---|---|
| 0.1 | 4393.02(128) | 4393(2) | 4392(3) |
| 1.0 | 1359.52(97) | 1358(1) | 1359(1) |
| 2.0 | 793.50(64) | 794.4(4) | 794.0(5) |
| 5.0 | 294.61(30) | 294.1(2) | 294.6(2) |

For muons, for the production and for the decay PQCF and SANC agree. The largest deviation is 1 %, for the production at 2 TeV, or 1.5 standard errors; the most significant one is 0.4 % at 200 GeV, or about two. For electrons SANC is lower than PQCF, by 0.3 % at 100 GeV and 3 % at 2 TeV. CompHEP is lower still, and the paper calls it unstable there. The peaks of photons along electrons are very narrow at these energies and are easily missed by an integration. The PQCF loop has separate variables for them, and it is the same program as for the muons, only with another mass.

### Production of a Z boson

**Correction in per cent with photons up to 0.025 of the energy.**

| energy, GeV | angle of the electron | PQCF | paper | difference |
|---|---|---|---|---|
| 100 | 20° | −5.926 | −5.956 | 0.030 |
| 100 | 90° | −8.526 | −8.556 | 0.030 |
| 100 | 160° | −9.975 | −10.005 | 0.030 |
| 100 | 20° to 160° | −9.009 | −9.039 | 0.030 |
| 100 | 1° to 179° | −10.244 | −10.273 | 0.029 |
| 500 | 20° | −30.048 | −30.079 | 0.031 |
| 500 | 90° | −26.714 | −26.744 | 0.030 |
| 500 | 160° | −23.024 | −23.054 | 0.030 |
| 500 | 20° to 160° | −25.660 | −25.690 | 0.030 |
| 500 | 1° to 179° | −22.282 | −22.313 | 0.031 |
| 2000 | 20° | −41.545 | −41.575 | 0.030 |
| 2000 | 90° | −41.951 | −41.981 | 0.030 |
| 2000 | 160° | −33.964 | −33.994 | 0.030 |
| 2000 | 20° to 160° | −39.499 | −39.529 | 0.030 |
| 2000 | 1° to 179° | −30.805 | −30.845 | 0.040 |

This is the table in which the paper compares SANC with Denner and Dittmaier, Nucl. Phys. B398 (1993) 265, and another program; see also [3]. PQCF is higher by 0.029 to 0.031 % for 14 of the 15 values, whatever the energy and the angle. A constant difference comes from the vacuum polarisation or the strength of the Z boson's coupling, and not from the diagrams. The paper does not list the masses that were used here. We took values of 1992; the correction changes by 0.03 % if the top quark is lighter by 1 GeV. For the range from 1 to 179 degrees at 2 TeV the difference is 0.040 %.

**Complete correction to the production in per cent.**

| energy, GeV | weak | photons | sum | paper | difference |
|---|---|---|---|---|---|
| 200 | 2.05 | 3.43 | 5.482(74) | 5.54(1) | −0.06 |
| 500 | 1.11 | 8.25 | 9.359(61) | 9.35(1) | 0.01 |
| 1000 | −0.77 | 12.02 | 11.243(79) | 11.29(1) | −0.05 |
| 2000 | −4.65 | 15.81 | 11.16(19) | 11.23(1) | −0.07 |
| 5000 | −13.76 | 20.94 | 7.18(19) | 7.16(1) | 0.02 |

The complete correction agrees at all five energies within the statistical errors.

### Annihilation

**Complete correction for electrons in per cent. Last column: see the text.**

| energy, GeV | weak | photons | sum | paper | difference | over the logarithm |
|---|---|---|---|---|---|---|
| 200 | 2.77 | 21.17 | 23.933(19) | 55.7(2) | −31.77 | 1.95 |
| 500 | 1.41 | 23.92 | 25.325(27) | 54.6(3) | −29.27 | 1.62 |
| 1000 | −0.80 | 26.02 | 25.219(28) | 51.9(4) | −26.68 | 1.37 |
| 2000 | −4.80 | 28.21 | 23.409(39) | 47.4(6) | −23.99 | 1.15 |
| 5000 | −13.85 | 31.33 | 17.476(59) | 34.9(8) | −17.42 | 0.77 |

**Complete correction for u quarks in per cent.**

| energy, GeV | weak | photons | sum | paper | difference | over the logarithm |
|---|---|---|---|---|---|---|
| 200 | 2.06 | 4.55 | 6.6109(40) | 12.41(2) | −5.80 | 1.95 |
| 500 | 0.04 | 5.93 | 5.9721(64) | 12.48(3) | −6.51 | 1.72 |
| 1000 | −3.19 | 6.89 | 3.7079(69) | 10.34(4) | −6.63 | 1.51 |
| 2000 | −8.85 | 7.89 | −0.963(12) | 5.54(6) | −6.50 | 1.30 |
| 5000 | −21.56 | 9.31 | −12.253(28) | −5.67(11) | −6.58 | 1.13 |

**Complete correction for d quarks in per cent.**

| energy, GeV | weak | photons | sum | paper | difference | over the logarithm |
|---|---|---|---|---|---|---|
| 200 | 2.89 | 1.06 | 3.9496(10) | 5.274(4) | −1.32 | 1.96 |
| 500 | −0.37 | 1.41 | 1.0372(14) | 2.549(6) | −1.51 | 1.72 |
| 1000 | −5.08 | 1.65 | −3.4239(20) | −1.869(10) | −1.55 | 1.50 |
| 2000 | −13.25 | 1.90 | −11.3458(25) | −9.807(14) | −1.54 | 1.29 |
| 5000 | −31.33 | 2.26 | −29.0748(67) | −27.486(23) | −1.59 | 1.14 |

The paper's corrections are higher than ours for all fermions. The differences are not random. The last column shows them, with the sign changed, divided by the square of the charge and by the logarithm ln(E²/m²), where E is the momentum at right angles to the beam of a photon with half the total energy and an angle of one degree. This is the logarithm of a photon emitted within one degree of the beam.

- At 200 GeV the three numbers are 1.95, 1.95 and 1.96, although the differences themselves are 31.77, 5.80 and 1.32 %.
- For the two quarks they stay equal up to 5 TeV within 0.01 or 0.02.
- For electrons they become smaller at higher energy. This fits the first comparison above, in which the paper's integration misses a part of the photons of electrons.

So the paper contains a contribution with one hard photon close to the beam that PQCF does not have. Both calculations accept such a photon if the other photon and the Z boson are between 1 and 179 degrees. We tried other readings of the cuts, among them: no condition on the Z boson, a condition in its own frame, a smaller angle, and a least energy of the second photon. None gives the paper's numbers at all five energies. Without the condition on the Z boson the result would depend on the cut between soft and hard photons, and the paper's does not.

We cannot decide which of the two calculations is right from the paper alone. In favour of PQCF:

- its weak part agrees with other calculations for electrons, and the same amplitude gives the production of a Z boson correctly;
- its photon part agrees within 0.04 % with the later SANC paper [6] for photons more than 26 degrees from the beam;
- the hard photons without angular cuts agree with the paper for muons.

What is not tested by any of these is the condition of one degree.

### Mass of the muon pair in the decay

**Decay to a muon pair and a photon.**

| mass, GeV | lowest order | paper | weak | virtual and soft | hard | sum | paper |
|---|---|---|---|---|---|---|---|
| 1 | 7.918 | 7.918 | 2.05 | −20.31 | 28.78(17) | 10.5 | 9299.2 |
| 10 | 18.58 | 18.57 | 2.54 | −44.34 | 49.938(61) | 8.1 | 1.4 |
| 20 | 22.63 | 22.63 | 2.61 | −51.69 | 56.661(58) | 7.6 | −3.0 |
| 50 | 39.99 | 39.98 | 2.67 | −62.70 | 66.015(87) | 6.0 | −10.1 |
| 70 | 89.12 | 89.11 | 2.68 | −67.17 | 67.699(59) | 3.2 | −14.6 |

The lowest order agrees. The correction does not. The paper has +9299 % at 1 GeV, and it falls to −14.6 % at 70 GeV. PQCF has +10.5 % and +3.2 %. The hard photons of the decay were confirmed above through the widths, and the integral over the mass distribution gives these widths. We assumed that the mass is that of the two muons, as the paper says. At 1 GeV our virtual part is an approximation, because it neglects the muon's mass where a muon is almost parallel to the photon. This cannot explain a factor of 90. The cause is not known.

### A misprint

For u quarks at 1 TeV the second cross section is printed as 0.17159 pb. Its own correction of 10.28 % gives 0.15359 pb.

## 5. How the calculation is checked

- For electrons the weak part agrees with an older PQCF module, which was made from its own diagrams, to 14 digits.
- The ultraviolet poles cancel for every charge, both helicities and all three regions.
- The amplitude with two photons vanishes if a photon's polarisation is replaced by its momentum. The integral over the mass of the muon pair gives the width.
- The complete corrections do not change with the cut between soft and hard photons, from 10⁻² to 10⁻⁵ of the beam energy in the annihilation.
- Lean 4, a proof assistant [10], checks the lowest order in the regions, the phase space of the decay with two photons, and the arithmetic of the misprint [11]. It does not certify the diagrams, the integrals or the photon loop.

## 6. Limitations

- This is a comparison of numbers. Agreement shows that calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- Two sets of input parameters are inferred from the numbers or taken from the literature, as described above.
- The mass of the quarks is only a regulator for photons along the beam. A real prediction needs parton distributions.
- The open differences have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 7. How to reproduce the results

### What you need

A Linux machine with git, Erlang/OTP 27, rebar3 and Rust (cargo). Rust is required here: rebar3 compile builds PQCF's library with it, and the photon loops use this library. If cargo is missing, a warning is printed and the parts with hard photons stop with the error nif_not_loaded. No SANC program is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout 91f41df
rebar3 compile
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**Physical input. First column of numbers: complete corrections, the input list of [12]; second: production with soft photons only.**

| quantity | corrections | soft photons |
|---|---|---|
| fine structure constant | 1/137.03599911 | 1/137.0359895 |
| W boson, mass | 80.403 GeV | 80.231815 GeV |
| Z boson, mass | 91.1876 GeV | 91.175 GeV |
| Higgs boson | 120 GeV | 100 GeV |
| top and bottom quark | 174.2 and 4.7 GeV | 140 and 4.5 GeV |
| charm and strange quark | 1.5 and 0.215 GeV | 1.5 and 0.15 GeV |
| up and down quark | 62 and 83 MeV | 41 MeV |
| electron | 0.51099892 MeV | 0.51099906 MeV |
| muon | 0.105658369 GeV | 0.105658387 GeV |
| tau lepton | 1.77699 GeV | 1.7841 GeV |

For cross sections without cuts and widths, the fine structure constant is 1/127.9 and the squared sine of the mixing angle 0.23113.

**Cuts and numerical parameters.**

| quantity | value |
|---|---|
| angles of photon, Z boson and electron | 1 to 179 degrees |
| hard photons, annihilation | at least one within the angles |
| cut between soft and hard photons | 10⁻⁴ of half the energy; drops out |
| the same in the decay | 10⁻⁴ GeV |
| points, annihilation | 400,000 for each of 8 copies |
| points, production | 300,000 for each of 32 copies |
| points, decay | 50,000 for each of 16 copies |

### The commands

**All tables**

```sh
escript comparison/sanc/z_gamma.escript
```

This takes about four minutes on 20 processors. The same command gives the same digits. The output is stored in comparison/sanc/results/z_gamma.md.

**One part**

```sh
escript comparison/sanc/z_gamma.escript compton
```

The parts are born, hard, compton, electron, quarks and decay.

### One correction in one command

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  R = pq_z_gamma:correction(production, #{rs => 500}),
  [io:format("~p ~.4g~n", [K, V]) || {K, V} <- lists:sort(maps:to_list(R))],
  halt().'
```

This prints the parts of the correction and their sum delta relative to the lowest order, and the cross sections in pb:

```sh
born 1.792
corrected 1.962
delta 9.503e-2
error 2.401e-3
hard 1.093
virtual_soft -1.009
weak 1.113e-2
```

The paper's value for delta is 9.35 %. For the annihilation, write annihilation for production; the option fermion => up or down selects a quark. Other options are degrees (the angle to the beam), cut, points, copies and the masses.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    z_gamma.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [13].

## 8. Conclusion

For the production of a Z boson by an electron and a photon the paper is confirmed in all numbers, and so are its hard photons for muons. This also confirms the common amplitude. The tables of the annihilation and of the decay's mass distribution are not confirmed. For the annihilation the difference is traced to hard photons within one degree of the beam. The authors' program, or a statement of how the cut on the angle was made, would settle the question.

## References

[1] D. Bardin, S. Bondarenko, L. Kalinovskaya, G. Nanava, L. Rumyantsev, W. von Schlippe. Electroweak radiative corrections to the three channels of the process f₁ anti-f₁ Z A → 0. Eur.Phys.J.C54:187-197,2008 (2007). <https://arxiv.org/abs/0710.3083>

[2] E. Accomando, A. Denner, C. Meier. Electroweak corrections to Wγ and Zγ production at the LHC. Eur.Phys.J.C47:125-146,2006 (2005). <https://arxiv.org/abs/hep-ph/0509234>

[3] A. Denner, S. Dittmaier. Gauge-Boson Production in Electron-Photon Collisions. (1993). <https://arxiv.org/abs/hep-ph/9308360>

[4] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[5] A. Andonov, D. Bardin, S. Bondarenko and others. Project SANC (former CalcPHEP): Support of Analytic and Numeric calculations for experiments at Colliders. (2002). <https://arxiv.org/abs/hep-ph/0209297>

[6] S. Bondarenko, Ya. Dydyshka, L. Kalinovskaya, L. Rumyantsev, R. Sadykov, V. Yermolchyk. One-loop electroweak radiative corrections to polarized e⁺e⁻ → γZ process (2021). <https://arxiv.org/abs/2111.11490>

[7] A. Denner. Techniques for the calculation of electroweak radiative corrections at the one-loop level and results for W-physics at LEP200. Fortschr. Phys. 41, 307 (1993). <https://arxiv.org/abs/0709.1075>

[8] R. K. Ellis, G. Zanderighi. Scalar one-loop integrals for QCD. JHEP 0802, 002 (2008). <https://arxiv.org/abs/0712.1851>

[9] E. Boos, V. Bunichev, M. Dubinin and others. CompHEP 4.4 - Automatic Computations from Lagrangians to Events. Nucl. Instrum. Meth. A 534, 250 (2004). <https://arxiv.org/abs/hep-ph/0403113>

[10] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[11] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[12] D. Bardin, S. Bondarenko, L. Kalinovskaya, G. Nanava, L. Rumyantsev, W. von Schlippe. SANCnews: Sector ffbb. Comput.Phys.Commun.177:738-756,2007 (2005). <https://arxiv.org/abs/hep-ph/0506120>

[13] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

