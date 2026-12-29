# W production with photons and electroweak corrections: the statements of a talk on WINHAC recalculated

Quanterall · 2026-12-29  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

The talk arXiv:0911.0572 presents the event generator WINHAC. It has no tables and no figures, but its text makes statements in numbers. We test those we can with PQCF, an open library in Erlang and Rust, also against the papers behind them. (1) Photons of higher order move the W boson's mass by about 10 MeV: we find 6 to 10 MeV downwards for muons, where HORACE has 9.4 MeV. (2) Electroweak corrections reach 20 to 30 per cent at large transverse momentum: we reproduce the two tables of the paper cited for this, if the correction is calculated with the coupling of the Fermi constant and not with that at low energy. (3) The scheme for photons from the quarks differs from the usual one by less than 0.05 per cent: this holds for the total rate, but not for leptons above 50 GeV, where these photons add 1.3 to 1.7 per cent.

**Keywords:** WINHAC, HORACE, SANC, W boson mass, multiphoton radiation, electroweak corrections, transverse momentum, PQCF, Lean 4, reproduction

## 1. Introduction

The mass of the W boson is measured from the leptons of its decay. Photons from the lepton change its momentum, and so the measured mass. A program for the measurement must describe them well.

The talk [1] describes such a program, WINHAC. It generates any number of photons from the lepton [2] and has electroweak corrections of the first order with modules of the SANC group [3]. The talk refers to other papers for all results. Two of these comparisons were recalculated with PQCF before: the one with SANC [4] and a later one at the LHC [5].

## 2. What is compared

**Statements of the talk with numbers.**

| statement | what we do |
|---|---|
| photons beyond the first order can shift the mass by about 10 MeV | calculated, compared with hep-ph/0303102 |
| corrections beyond photons from the lepton can reach 20 to 30 per cent | calculated, compared with hep-ph/0109062 |
| two schemes for photons from the quarks differ by less than 0.05 per cent | calculated |
| WINHAC and SANC agree better than one per mil | compared in our report on 0806.3822 |
| WINHAC and HORACE agree at the per mil level | not compared |
| remaining weak corrections of the decay are 0.2 to 0.3 per cent | not compared |

The papers behind the first two statements are [6] and [7]. The agreement of WINHAC and HORACE is shown in [8]. For the last statement one needs the corrections of the decay alone. PQCF has them only together with those of the production.

## 3. Method

### The shift of the mass

The transverse mass of the lepton and the neutrino is the quantity that is fitted. Our model is simple on purpose:

- The W boson has no transverse momentum, so the transverse mass is M sin θ. M follows the resonance, and θ the lowest order.
- A photon goes along the lepton and leaves it the share x of its energy. The transverse mass then becomes smaller by the square root of x.
- One photon has the probability L (1 + x²) / (1 − x) with L = α / (2π) (log(M² / m²) − 1), where m is the mass of the lepton. The rate without a photon follows from the sum of all probabilities, which is 1. Any number of photons is the exponential of this operation.

For muons L is 0.0143. As in [6], a spectrum of lower order takes the place of the data. It is fitted between 65 and 100 GeV in 100 bins by one of higher order with another mass, and both are normalised in this range. A detector is described only by a relative resolution. The loops are written in Rust.

### Large transverse momentum

Here we use the complete correction of the first order from the report on [4]: loop diagrams, photons from all particles, and photons of the quarks absorbed in the parton densities in the scheme MS-bar. The input and the cuts are those of [7]: a lepton with a pseudorapidity below 1.2 and a neutrino with more than 25 GeV of transverse momentum. That paper used the densities CTEQ4L, which are not available in the present format. We take MRST2004QED [9]. The lowest order therefore differs by 2 to 15 per cent, but the relative corrections depend little on the densities.

In the scheme of the Fermi constant the lowest order has the coupling

α(G) = √2 G M² (1 − M² / Z²) / π = 1 / 131.96,

with the masses M and Z of the two bosons. For the correction itself one can use α(G) or 1 / 137.036. The difference is of higher order, a factor of 1.0385. We show both.

## 4. Results

### The shift of the mass

**Shift of the fitted mass in MeV: photons of the first order against none, and higher orders against the first.**

| lepton | resolution, per cent | first order | second order | all higher orders |
|---|---|---|---|---|
| muon | none | 90.6 | −5.7 | −5.5 |
| muon | 2 | 140.3 | −8.5 | −8.3 |
| muon | 3 | 164.8 | −9.3 | −9.1 |
| muon | 4 | 185.2 | −9.8 | −9.6 |
| muon, narrower window | none | 84.1 | −6.1 | −5.9 |
| muon, other densities | none | 89.9 | −5.8 | −5.6 |
| electron, photons not added | none | 185.0 | −24.1 | −22.5 |
| muon, figure of hep-ph/0303102 | detector | 109.6 |  | −9.4 |

The published values are the lowest points of the curves in the figure of [6], with a model of the detector of D0. Our values depend on the resolution, and those of HORACE lie in their range. The sign is the same: more photons of higher order make the spectrum harder than the first order alone does, so the fitted mass becomes smaller.

- Nearly the whole effect of the higher orders comes from the second one. Third and further photons give 0.2 MeV.
- The errors of our numbers from the finite grid are about 0.3 MeV. The width of the bins matters more: with 35 bins in place of 100 the shift at first order is 96 in place of 91 MeV.
- For electrons HORACE finds 19 and −1.3 MeV, because photons close to an electron are measured together with it. Our line for electrons does not have this and shows how large the effect would be otherwise.

### Large transverse momentum, LHC

**W⁺ at the LHC above a least transverse momentum of the lepton: lowest order in pb and correction in per cent. Published: hep-ph/0109062, with an error of 0.1 to 0.2.**

| pT above, GeV | lowest order | published | electrons | error | with α of Gμ | published | muons | error | with α of Gμ | published |
|---|---|---|---|---|---|---|---|---|---|---|
| 25 | 2.143e+3 | 1.934e+3 | −5.14 | 0.02 | −5.34 | −5.5 | −2.72 | 0.01 | −2.82 | −2.9 |
| 50 | 13.07 | 11.50 | −8.83 | 0.03 | −9.17 | −9.2 | −4.74 | 0.03 | −4.92 | −4.9 |
| 100 | 0.9411 | 0.8198 | −11.52 | 0.02 | −11.97 | −11.8 | −8.21 | 0.02 | −8.52 | −8.5 |
| 200 | 0.1147 | 0.1015 | −15.96 | 0.01 | −16.57 | −16.5 | −12.68 | 0.03 | −13.17 | −13.1 |
| 500 | 5.461e-3 | 5.277e-3 | −26.31 | 0.02 | −27.32 | −27.5 | −22.59 | 0.01 | −23.46 | −23.4 |
| 1000 | 2.612e-4 | 3.019e-4 | −37.74 | 0.02 | −39.20 | −39.1 | −33.36 | 0.01 | −34.64 | −34.5 |

### Large transverse momentum, Tevatron

**The same for the Tevatron.**

| pT above, GeV | lowest order | published | electrons | error | with α of Gμ | published | muons | error | with α of Gμ | published |
|---|---|---|---|---|---|---|---|---|---|---|
| 25 | 461.8 | 407.0 | −5.05 | 0.02 | −5.25 | −5.4 | −2.67 | 0.01 | −2.77 | −2.9 |
| 50 | 2.773 | 2.481 | −9.27 | 0.03 | −9.63 | −9.7 | −5.04 | 0.03 | −5.23 | −5.3 |
| 75 | 0.4349 | 0.3991 | −10.86 | 0.02 | −11.28 | −11.2 | −7.07 | 0.01 | −7.35 | −7.3 |
| 100 | 0.1391 | 0.1305 | −12.52 | 0.02 | −13.00 | −12.9 | −8.70 | 0.01 | −9.03 | −9.0 |
| 200 | 5.894e-3 | 6.020e-3 | −18.09 | 0.02 | −18.78 | −18.8 | −13.63 | 0.01 | −14.16 | −14.2 |
| 300 | 4.373e-4 | 4.821e-4 | −22.95 | 0.02 | −23.84 | −23.8 | −17.79 | 0.02 | −18.47 | −18.5 |

With the coupling α(G) all 24 corrections agree with the published ones within 0.2 percentage points, and 18 of them within 0.1. With the coupling at low energy ours are smaller in size by 4 per cent, which is 1.4 percentage points at the largest momentum. The paper describes the coupling as a part of the chosen scheme, and its table is in the scheme of the Fermi constant. So α(G) also stands in the correction.

The statement of the talk holds: for muons at the LHC the correction is −23 per cent above 500 GeV and −35 per cent above 1000 GeV. It speaks of corrections beyond photons from the lepton. The weak-like part in the next table has none of them; it is −16 and −25 per cent.

### Photons from the quarks

**LHC: parts of the correction that do not depend on the lepton, in per cent.**

| pT above, GeV | weak-like part | photons of the quarks, MS-bar | photons of the quarks, DIS |
|---|---|---|---|
| 25 | −0.11 | 0.033 | 0.047 |
| 50 | −1.32 | 1.653 | 1.672 |
| 100 | −4.43 | 1.101 | 1.129 |
| 200 | −8.39 | 1.196 | 1.227 |
| 500 | −16.46 | 0.840 | 0.850 |
| 1000 | −24.91 | 0.287 | 0.238 |

**Tevatron: the same.**

| pT above, GeV | weak-like part | photons of the quarks, MS-bar | photons of the quarks, DIS |
|---|---|---|---|
| 25 | −0.11 | 0.022 | 0.054 |
| 50 | −1.13 | 1.308 | 1.340 |
| 75 | −2.52 | 0.559 | 0.581 |
| 100 | −3.71 | 0.493 | 0.501 |
| 200 | −6.88 | 0.327 | 0.270 |
| 300 | −9.46 | 0.169 | 0.032 |

WINHAC leaves photons from the quarks to another program. It subtracts them, and the talk says that its result is then close to the scheme MS-bar, within 0.05 per cent. The difference between the two is the third column.

- **Total rate**: above 25 GeV it is 0.03 per cent at the LHC and 0.02 per cent at the Tevatron, both with a statistical error of 0.02. The statement is confirmed.
- **Above 50 GeV**: here the difference is 1.7 per cent at the LHC and 1.3 per cent at the Tevatron; it becomes smaller again at larger momenta. Such leptons are rare without a photon from a quark, since half the mass of the W boson is 40 GeV. A photon from a quark gives the W boson a transverse momentum. The statement does not hold there, and a program that leaves out these photons must take them from elsewhere, as the talk intends.

## 5. How the calculation is checked

- The shift: without photons the fit gives back the mass, also a changed one; the mean loss agrees with the exact value π²/6 − 5/8 in units of L; in Rust, powers of the transverse mass are multiplied by the exact factors, and a narrow resonance gives the exact share.
- The complete correction: the parts are tested in the report on [4] against SANC and WINHAC.
- Lean 4, a proof assistant [10], checks six statements [11]: the transverse mass after a photon, the share of events above a transverse mass and its two ends, the mean energy 4/3 L of a photon, and the formula for the best fit. It does not certify the numerical work.

## 6. Limitations

- The model for the shift has no transverse momentum of the W boson, no angles of the photons, no cuts on the lepton and only a simple resolution. It gives the size of the effect, not a correction for an experiment.
- The published shifts are read from a figure.
- That the tables of [7] use α(G) in the correction is inferred from the numbers and from the paper's description of the scheme.
- WINHAC itself was not run. Another calculation of the same corrections [12] was not compared.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 7. How to reproduce the results

### What you need

A Linux machine with git, curl, Erlang/OTP 27, rebar3 and Rust (cargo); rebar3 compile builds the Rust library. The parton densities are a file from the LHAPDF server [13]; it is not part of our repository.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout 57b5530
rebar3 compile
curl -LO https://lhapdfsets.web.cern.ch/current/MRST2004qed_proton.tar.gz
tar xzf MRST2004qed_proton.tar.gz
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**Input for the shift.**

| quantity | value |
|---|---|
| W boson, mass and width | 80.423 and 2.12 GeV |
| muon and electron, mass | 105.65836 and 0.51099907 MeV |
| fine structure constant | 1/137.03599976 |
| luminosity of the partons | falls like the third power of the mass |
| grid | 2400 steps from 55 to 300 GeV |

**Input for large transverse momentum.**

| quantity | value |
|---|---|
| energy | 14 TeV (two protons), 2 TeV (proton and antiproton) |
| Fermi constant, fine structure constant | 1.16637/100 000 GeV⁻², 1/137.0359895 |
| W boson, mass and width | 80.35 and 2.08699 GeV |
| Z boson, Higgs boson, top quark, mass | 91.1867, 150 and 174.17 GeV |
| electron and muon, mass | 0.51099907 and 105.658389 MeV |
| parton densities | MRST2004qed_proton, member 0, scale: mass of the W boson |
| points | 300 000 for each of 8 random shifts, fixed seed |

### The commands

**All results**

```sh
P=MRST2004qed_proton/MRST2004qed_proton_0000.dat
escript comparison/sanc/winhac_talk.escript $P
```

This took 24 minutes on a busy computer with 20 cores, nearly all of it for the loop diagrams of the second part. The first part takes seconds. The random numbers have a fixed seed, so the digits are the same in every run. The output is stored in comparison/sanc/results/winhac_talk.md.

**One part**

```sh
escript comparison/sanc/winhac_talk.escript $P shift
escript comparison/sanc/winhac_talk.escript $P large 100000
```

The number after the part is that of the points for each shift.

### One result in one command

This needs no parton densities.

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  O = #{ml => 0.10565836, mw => 80.423, resolution => 0.02},
  io:format("first order ~.1f MeV, higher orders ~.1f MeV~n",
    [1000 * pq_w_shift:shift(0, 1, O),
     1000 * pq_w_shift:shift(1, all, O)]), halt().'
```

This prints

```sh
first order 140.3 MeV, higher orders -8.3 MeV
```

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    winhac_talk.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [14].

## 8. Conclusion

The statements we could test are right in size. Two details are new: the tables behind the second statement need the larger coupling in the correction, and the third statement is true for the total rate but not for leptons above 50 GeV.

## References

[1] W. Placzek. WINHAC - the Monte Carlo event generator for single W-boson production in hadronic collisions. PoS EPS-HEP2009:340,2009 (2009). <https://arxiv.org/abs/0911.0572>

[2] W. Placzek, S. Jadach. Multiphoton Radiation in Leptonic W-Boson Decays. Eur.Phys.J.C29:325-339,2003 (2003). <https://arxiv.org/abs/hep-ph/0302065>

[3] A. Arbuzov, D. Bardin, S. Bondarenko and others. One-loop corrections to the Drell-Yan process in SANC (I). The charged current case. Eur.Phys.J.C46:407-412,2006; Erratum-ibid.C50:505,2007; Erratum-ibid.C50:505-505,2007 (2005). <https://arxiv.org/abs/hep-ph/0506110>

[4] D. Bardin, S. Bondarenko, S. Jadach, L. Kalinovskaya, W. Placzek. Implementation of SANC EW corrections in WINHAC Monte Carlo generator. Acta Phys.Polon.B40:75-92,2009 (2008). <https://arxiv.org/abs/0806.3822>

[5] W. Placzek, S. Jadach, M. W. Krasny. Drell-Yan processes with WINHAC. (2013). <https://arxiv.org/abs/1310.5994>

[6] C. M. C. Calame, G. Montagna, O. Nicrosini, M. Treccani. Higher-order QED corrections to W-boson mass determination at hadron colliders. Phys.Rev. D69 (2004) 037301 (2003). <https://arxiv.org/abs/hep-ph/0303102>

[7] S. Dittmaier, M. Kramer. Electroweak radiative corrections to W-boson production at hadron colliders. Phys.Rev.D65:073007,2002 (2001). <https://arxiv.org/abs/hep-ph/0109062>

[8] C. M. C. Calame, S. Jadach, G. Montagna, O. Nicrosini, W. Placzek. Comparisons of the Monte Carlo programs HORACE and WINHAC for single-W-boson production at hadron colliders. Acta Phys.Polon. B35 (2004) 1643-1674 (2004). <https://arxiv.org/abs/hep-ph/0402235>

[9] A. D. Martin, R. G. Roberts, W. J. Stirling, R. S. Thorne. Parton distributions incorporating QED contributions. Eur.Phys.J.C39:155-161,2005 (2004). <https://arxiv.org/abs/hep-ph/0411040>

[10] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[11] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[12] U. Baur, D. Wackeroth. Electroweak Radiative Corrections to pp/ppbar -> W+/- -> l+/- nu Beyond the Pole Approximation. Phys.Rev.D70:073015,2004 (2004). <https://arxiv.org/abs/hep-ph/0405191>

[13] A. Buckley, J. Ferrando, S. Lloyd and others. LHAPDF6: parton density access in the LHC precision era. (2014). <https://arxiv.org/abs/1412.7420>

[14] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

