# Hard gluon radiation in prompt-photon production recalculated: the cross sections of arXiv:2506.09700

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the cross sections for the annihilation of a charm quark and its antiquark into a photon and two gluons, published in [1] for the SANC system. PQCF calculates the tree-level amplitudes with massive quarks numerically, for each helicity and each colour order. All 15 cross sections, for unpolarised quarks and four helicity combinations at 24, 91 and 500 GeV, agree with ReneSANCe, CalcHEP and WHIZARD within 1.4 units of the last printed digit. PQCF's values have statistical errors of about 0.02 %, against 0.1 to 1 % for the published ones. The photon and rapidity distributions, which the paper shows as figures, are not compared.

**Keywords:** prompt photons, gluon bremsstrahlung, polarised quarks, helicity amplitudes, SANC, PQCF, reproduction

## 1. Introduction

Prompt photons come directly from the scattering of quarks and gluons. With polarised protons they give access to the polarisation of the gluons, which is a goal of the experiment SPD at the collider NICA [2, 3] and of the programme at RHIC [4].

For predictions beyond the lowest order the radiation of a further gluon or photon is needed. The paper derives the amplitudes for this radiation in a spinor formalism related to that of [5], for quarks with mass and all helicities. It is meant for the generator ReneSANCe [6, 7] of the SANC system [8]. The author tests them with CalcHEP [9] and WHIZARD [10, 11] for one process, the annihilation of charm quarks into a photon and two gluons.

## 2. What is compared

- **Compared**: the four tables of the paper, 15 cross sections.
- **Not compared**: the distributions in the photon's angle and rapidity, which the paper gives only as figures, and the radiation of a second photon, for which it has no numbers.

## 3. Method

The amplitude has eight diagrams: six with the photon and the two gluons in all orders along the quark line, and two with the three-gluon vertex. PQCF groups them by the order of the two colour matrices. Each of the two groups is independent of the gauge by itself. The spinors and polarisation vectors are evaluated numerically, with the quark's mass everywhere.

The squares of the groups have the colour factor 16/3, and their interference has −2/3 for each of the two mixed products. The average over the quarks' colours gives 1/9, and the two equal gluons 1/2. The strong coupling is kept at its value at the Z mass for all energies, as in the paper.

The phase space is integrated by a quasi-Monte Carlo method. The sampling follows the peaks for a soft photon, for a small mass of the gluon pair and for a soft gluon. The inner loop is written in Rust; an Erlang version of the same formulas gives the same digits.

Every photon and gluon must have at least 10⁻⁴ of the beam energy and an angle between 20 and 160 degrees to the beams, and the two gluons together a mass above 1 GeV.

## 4. Results

The first helicity is that of the antiquark. The published values are written out here: 106(1)·10² in the paper is 10600(100) below.

**Charm quark + antiquark → gγg at 24 GeV, cross section in pb.**

|  | 0, 0 | + + | − − | + − | − + |
|---|---|---|---|---|---|
| ReneSANCe | 10600(100) | 1670(10) | 1670(10) | 19700(100) | 19700(100) |
| CalcHEP | 10600(100) | 1670(10) | 1670(10) | 19700(100) | 19700(100) |
| WHIZARD | 10600(100) | 1660(10) | 1660(10) | 19600(100) | 19600(100) |
| PQCF | 10675.36(139) | 1669.51(40) | 1669.51(40) | 19681.22(244) | 19681.22(244) |

**Charm quark + antiquark → gγg at 91 GeV, cross section in pb.**

|  | 0, 0 | + + | − − | + − | − + |
|---|---|---|---|---|---|
| ReneSANCe | 1330(10) | 15.22(1) | 15.22(1) | 2650(10) | 2650(10) |
| CalcHEP | 1330(10) | 15.21(1) | 15.21(1) | 2660(10) | 2660(10) |
| WHIZARD | 1330(10) | 15.21(1) | 15.21(1) | 2640(10) | 2640(10) |
| PQCF | 1330.70(29) | 15.2072(50) | 15.2072(50) | 2646.19(57) | 2646.19(57) |

**Charm quark + antiquark → gγg at 500 GeV, cross section in pb.**

|  | 0, 0 | + + | − − | + − | − + |
|---|---|---|---|---|---|
| ReneSANCe | 69.8(1) | 0.0259(1) | 0.0259(1) | 139(1) | 139(1) |
| CalcHEP | 69.7(1) | 0.0259(1) | 0.0259(1) | 139(1) | 139(1) |
| WHIZARD | 69.7(2) | 0.0259(1) | 0.0259(2) | 139(1) | 139(1) |
| PQCF | 69.7558(57) | 0.0259266(18) | 0.0259266(18) | 139.486(12) | 139.486(12) |

All published values agree with PQCF's within 1.4 units of their last digit; the error given for them is one or two units.

Quarks of equal helicity annihilate only because of their mass. The ratio of equal to opposite helicities is 1/12 at 24 GeV, 1/174 at 91 GeV and 1/5400 at 500 GeV. The paper's text describes the suppression at 91 GeV as one order of magnitude; its own table gives two.

## 5. How the calculation is checked

- Each colour group vanishes, to 10⁻¹² of a typical amplitude, when the polarisation of the photon or of either gluon is replaced by its momentum. Without the three-gluon vertex this fails for the gluons.
- Parity makes the cross sections for ++ and −−, and for +− and −+, equal. PQCF finds this to all digits.
- The Rust and the Erlang version agree to 10⁻⁹ or better at the same points.
- Lean 4, a proof assistant [12], checks the algebra on which the program relies, for all values of the variables: the colour factors, the current of the gluon pair under a change of gauge, the light-like momenta and the sampling density [13]. It does not certify the numbers in the tables, which are Monte Carlo results.

## 6. Limitations

- This is a comparison of numbers. Agreement shows that two calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- The differences and questions raised here have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.
- This is one part of a cross section beyond the lowest order. It depends on the cuts, and is not a prediction for an experiment by itself.
- The errors are estimated from eight shifted copies of the sampling lattice. The values for different helicities use the same points, so their errors are correlated. Thirteen runs with different starts of the random numbers scatter by 0.014 to 0.029 %. At 500 GeV the errors in our table are too small by factors of 1.6 to 2.4, and the values are about two of the true errors above the mean of all runs; at the other energies the errors are right within a third. The comparison with the paper does not depend on this.

## 7. How to reproduce the results

### What you need

A Linux machine with git, Erlang/OTP 27 and rebar3. Rust (cargo) is recommended: if it is installed, rebar3 compile also builds the fast library. Without it a warning is printed, the digits are the same, and the runs are slower. No SANC program, CalcHEP or WHIZARD is needed. The commands below were run in a new clone at the commit given.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout 3719200
rebar3 compile
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**The input of the calculation, from the paper.**

| quantity | value |
|---|---|
| fine structure constant α(0) | 1/137.035999084 |
| strong coupling | 0.1178 at all energies |
| charm quark | mass 1.67 GeV, charge 2/3 |
| energy of photon and gluons | above 10⁻⁴ of the beam energy |
| angle of photon and gluons | 20 to 160 degrees |
| mass of the gluon pair | above 1 GeV |

### The commands

**All tables**

```sh
escript comparison/sanc/prompt.escript
```

This takes about ten seconds with Rust on 20 processors. The optional argument is the number of points in millions for each of 8 copies of the sampling lattice; the tables were made with the default, 1. A second argument, for example 1001, gives other starts of the random numbers; the default is 1, and neighbouring numbers share starts. The same command gives the same digits. The output is stored in comparison/sanc/results/prompt.md. Without Rust 0.02 is a reasonable number; its errors are about 0.2 %, and it takes about a minute.

### Another energy, polarisation or quark

Bottom quarks at 200 GeV, with half-polarised beams and a gluon pair above 5 GeV. The polarisations are those of the quark and the antiquark. The further options are alpha, omega (the energy cut as a part of the beam energy) and cos_max.

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
O = #{charge => 1 / 3, mass => 4.7, mgg => 5.0, alpha_s => 0.118, points => 100000},
{X, D} = pq_qq_prompt:total(200, {-0.5, 0.5}, O),
io:format("~.3f(~.3f) pb~n", [X, D]),
halt().'
```

This prints:

```sh
62.941(0.035) pb
```

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    qq_prompt.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [14].

## 8. Conclusion

The cross sections of the paper are confirmed by an independent calculation with smaller errors, for all helicities and energies. The distributions remain to be compared.

## References

[1] A. A. Kampf. Hard bremsstrahlung for the production of prompt photons. arXiv preprint (2025). <https://arxiv.org/abs/2506.09700>

[2] The SPD Collaboration, V. Abazov, V. Abramov and others. Technical Design Report of the Spin Physics Detector at NICA. Natural Sci. Rev. 1, 1 (2024). <https://arxiv.org/abs/2404.08317>

[3] A. Arbuzov, A. Bacchetta, M. Butenschoen and others. On the physics potential to study the gluon content of proton and deuteron at NICA SPD. arXiv preprint (2020). <https://arxiv.org/abs/2011.15005>

[4] E.-C. Aschenauer, K. Barish, A. Bazilevsky and others. The RHIC Cold QCD Program. arXiv preprint (2023). <https://arxiv.org/abs/2302.00605>

[5] S. Dittmaier. Weyl-van-der-Waerden formalism for helicity amplitudes of massive particles. Phys. Rev. D 59, 016007 (1998). <https://arxiv.org/abs/hep-ph/9805445>

[6] R. Sadykov, V. Yermolchyk. Polarized NLO EW e⁺e⁻ cross section calculations with ReneSANCe-v1.0.0. arXiv preprint (2020). <https://arxiv.org/abs/2001.10755>

[7] S. Bondarenko, Y. Dydyshka, L. Kalinovskaya, R. Sadykov, V. Yermolchyk. Hadron-hadron collision mode in ReneSANCe-v1.3.0. arXiv preprint (2022). <https://arxiv.org/abs/2207.04332>

[8] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[9] A. Belyaev, N. D. Christensen, A. Pukhov. CalcHEP 3.4 for collider physics within and beyond the Standard Model. arXiv preprint (2012). <https://arxiv.org/abs/1207.6082>

[10] W. Kilian, T. Ohl, J. Reuter. WHIZARD: Simulating Multi-Particle Processes at LHC and ILC. Eur.Phys.J.C71:1742 (2011). <https://arxiv.org/abs/0708.4233>

[11] M. Moretti, T. Ohl, J. Reuter. O'Mega: An Optimizing Matrix Element Generator. arXiv preprint (2001). <https://arxiv.org/abs/hep-ph/0102195>

[12] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[13] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[14] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

