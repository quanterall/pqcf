# A fermion pair with a Higgs and a Z boson at one loop recalculated: the tables of hep-ph/0506120

Quanterall · 2026-12-28  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

The paper [1] adds processes with two fermions and two bosons to the SANC system. We recalculate its numerical tables with our own program. The one-loop correction to ZH production in electron-positron annihilation agrees in all eight rows within 0.00002 per cent, for Higgs bosons between 100 and 800 GeV. The decay of a Higgs boson into an electron pair and a Z boson agrees to 0.00005 in the relative correction, also where the correction is ten times the lowest order. Hard photons agree within 7 parts in 100,000 in the decay and within the Monte Carlo errors in production. The figure for the decay into four muons agrees within 0.6 per cent for heavy Higgs bosons and within 4 per cent for light ones; its curves for single resonances cannot be reproduced below the threshold for two Z bosons. Two input parameters that the paper does not state were inferred. Two printed numbers and two printed formulas contain slips. The comparison with the generator Prophecy4f is not repeated.

**Keywords:** Higgs boson, Z boson, Higgs-strahlung, Higgs boson decay, electroweak corrections, bremsstrahlung, SANC, CompHEP, PQCF, Lean 4, reproduction

## 1. Introduction

The production of a Higgs boson together with a Z boson is the main process of an electron-positron collider built to study the Higgs boson. Its electroweak corrections were first calculated around 1992 [2, 3] and later with automatic systems [4, 5, 6]. The same amplitude, with the particles arranged differently, describes the decay of a Higgs boson into a lepton pair and a Z boson. This decay is part of the channel with four leptons [7, 8], in which the Higgs boson was later seen at the LHC.

The paper [1] is the second description of the SANC system after [9]. It presents both arrangements, the emission of photons, and a generator for the decay into four muons. For its integrals it uses the authors' own library and LoopTools [10]. We have compared later SANC papers on ZH production before [11, 12].

## 2. What is compared

- **Compared**: the one-loop correction to ZH production; the lowest order and hard photons in the production of HZ and ZZ; the decay into a lepton pair and a Z boson at lowest order and with all one-loop corrections, in two schemes; hard photons in this decay; the figure with the decay into four muons at lowest order; and the printed formulas for the photon corrections and the lowest order.
- **Not compared**: the table with the generator Prophecy4f. It needs the authors' own way to combine three samples of events.
- **Not compared**: ZZ production at one loop. The paper reports a difference of about 10 % from an older calculation [13], but gives no numbers.

## 3. Method

- **Loops**: all diagrams with a pair of massless fermions, a Higgs and a Z boson, in the on-shell scheme and 't Hooft-Feynman gauge [14]. Traces in d dimensions are reduced to scalar integrals with exact arithmetic.
- **Two processes, one amplitude**: the decay uses the amplitude of the production with other values of the invariants. The integrals then have several thresholds at once. We derived them for any signs of the invariants, as one integral each.
- **Square of the loops**: in the decay a virtual photon can create the lepton pair, by way of the decay of the Higgs boson into a Z boson and a photon. This part grows as 1/s for a small mass √s of the pair, so its square has to be kept.
- **Photons**: soft and virtual photons in closed form. Hard photons in the decay are integrated with all masses by Gauss quadrature; in production by a Monte Carlo program in Rust and, for HZ, also with the paper's formula.

## 4. Results

### ZH production

The paper refers to [3] for the input and prints only the masses of the W boson. With the values of a review by one of its authors [14] the corrections come out 0.06 per cent too high in all rows. We therefore looked for the input that gives the printed numbers.

**The W mass calculated from the Fermi constant. Third column: with a Z mass of 91.175 GeV and 0.046 GeV for the u and d quarks. Last column: with the values of the review.**

| MH, GeV | printed | PQCF | with MZ = 91.177 and mu = md = 0.041 |
|---|---|---|---|
| 100 | 80.231815 | 80.231815 | 80.228842 |
| 300 | 80.159313 | 80.159313 | 80.156296 |
| 800 | 80.081409 | 80.081410 | 80.078346 |

With a Z mass of 91.175 GeV and a mass of 0.046 GeV for the u and d quarks the three W masses come out to one millionth of a GeV. The table of corrections then agrees as well. These are two independent tests, because the W masses do not involve the process at all.

**One-loop correction in per cent without the photons of the electron line.**

| √s, GeV | MH, GeV | Denner et al. | Grace-Loop | SANC | PQCF | PQCF − SANC |
|---|---|---|---|---|---|---|
| 500 | 100 | 4.1524 | 4.15239 | 4.15239 | 4.15240 | 0.00001 |
| 500 | 300 | 6.9017 | 6.90166 | 6.90166 | 6.90167 | 0.00001 |
| 1000 | 100 | −2.1656 | −2.16561 | −2.16560 | −2.16559 | 0.00001 |
| 1000 | 300 | −2.4995 | −2.49949 | −2.49949 | −2.49948 | 0.00001 |
| 1000 | 800 | 26.1094 | 26.10942 | 26.10942 | 26.10943 | 0.00001 |
| 2000 | 100 | −11.5414 | −11.54131 | −11.54136 | −11.54134 | 0.00002 |
| 2000 | 300 | −12.8226 | −12.82256 | −12.82256 | −12.82254 | 0.00002 |
| 2000 | 800 | 11.2468 | 11.24680 | 11.24680 | 11.24682 | 0.00002 |

Our own earlier comparison with this table, for one Higgs mass, had left the constant difference open. It is now explained by the input.

### Photons in production

The paper says that its parameters are those of CompHEP [15] and does not list them. An electric charge of 0.31345 and sin θ = 0.48076 for the weak mixing angle give all ten cross sections of the lowest order. These two numbers are the only fit. Everything with hard photons is then a prediction.

**Production of HZ for a Higgs mass of 130 GeV.**

| √s, GeV | lowest order | PQCF | photon above 1 GeV, SANC | CompHEP | PQCF, formula | PQCF, Monte Carlo |
|---|---|---|---|---|---|---|
| 250 | 0.219840 | 0.219840 | 0.0803090 | 0.080306(2) | 0.0803085 | 0.0803090(17) |
| 300 | 0.174540 | 0.174543 | 0.0911680 | 0.091168(2) | 0.0911671 | 0.0911678(22) |
| 500 | 0.056890 | 0.056889 | 0.0436500 | 0.043651(1) | 0.0436499 | 0.0436502(18) |
| 1000 | 0.012898 | 0.012898 | 0.0132460 | 0.013242(3) | 0.0132466 | 0.0132466(9) |
| 2000 | 0.003132 | 0.003132 | 0.0040293 | 0.0040287(4) | 0.0040294 | 0.0040294(4) |

**Production of ZZ.**

| √s, GeV | lowest order | PQCF | photon above 1 GeV, SANC | CompHEP | PQCF, Monte Carlo |
|---|---|---|---|---|---|
| 250 | 1.075800 | 1.075754 | 0.52262 | 0.52258(2) | 0.522605(22) |
| 300 | 0.829710 | 0.829711 | 0.46800 | 0.46801(1) | 0.468001(32) |
| 500 | 0.406440 | 0.406438 | 0.29114 | 0.29111(2) | 0.291157(62) |
| 1000 | 0.148150 | 0.148144 | 0.13375 | 0.13374(1) | 0.133807(93) |
| 2000 | 0.049760 | 0.049761 | 0.54563 | 0.54563(6) | 0.054564(47) |

All values agree within the errors. One number is misprinted, for both programs: for ZZ at 2000 GeV the cross section with a photon is 0.054563 pb and not 0.54563 pb. The printed value would be eleven times the lowest order.

### The decay into a lepton pair and a Z boson

**The decay at a pair mass √s and an angle θ between the lepton and the Z boson.**

| lepton | cos θ | √s, GeV | lowest order | PQCF | one loop | PQCF | correction | PQCF |
|---|---|---|---|---|---|---|---|---|
| electron | 0.9 | 1 | 0.04760 | 0.04761 | 0.54806 | 0.54806 | 10.51230 | 10.51225 |
| electron | 0.9 | 3 | 0.04910 | 0.04911 | 0.10413 | 0.10414 | 1.12053 | 1.12054 |
| electron | 0.9 | 10 | 0.06596 | 0.06596 | 0.07078 | 0.07078 | 0.07301 | 0.07304 |
| electron | 0.9 | 38 | 0.09604 | 0.09604 | 0.09875 | 0.09876 | 0.02829 | 0.02833 |
| electron | 0.5 | 1 | 0.18725 | 0.18726 | 0.53457 | 0.53458 | 1.85478 | 1.85478 |
| electron | 0.5 | 3 | 0.18788 | 0.18788 | 0.22763 | 0.22764 | 0.21159 | 0.21161 |
| electron | 0.5 | 10 | 0.19473 | 0.19473 | 0.20006 | 0.20007 | 0.02737 | 0.02740 |
| electron | 0.5 | 38 | 0.09768 | 0.09769 | 0.10044 | 0.10045 | 0.02823 | 0.02826 |
| electron | 0.0 | 1 | 0.24960 | 0.24960 | 0.52882 | 0.52882 | 1.11867 | 1.11867 |
| electron | 0.0 | 3 | 0.24983 | 0.24983 | 0.28303 | 0.28304 | 0.13289 | 0.13290 |
| electron | 0.0 | 10 | 0.25221 | 0.25222 | 0.25801 | 0.25802 | 0.02296 | 0.02300 |
| electron | 0.0 | 38 | 0.09842 | 0.09843 | 0.10120 | 0.10121 | 0.02820 | 0.02824 |
| muon | 0.9 | 1 | 0.05533 | 0.05534 | 0.54441 | 0.54449 | 8.84841 | 8.83976 |
| muon | 0.9 | 3 | 0.04996 | 0.04997 | 0.10480 | 0.10486 | 1.09749 | 1.09855 |
| muon | 0.9 | 10 | 0.06602 | 0.06602 | 0.07081 | 0.07084 | 0.07266 | 0.07296 |
| muon | 0.9 | 38 | 0.09603 | 0.09604 | 0.09875 | 0.09876 | 0.02829 | 0.02833 |
| muon | 0.5 | 1 | 0.18573 | 0.18574 | 0.52538 | 0.52522 | 1.82862 | 1.82773 |
| muon | 0.5 | 3 | 0.18770 | 0.18771 | 0.22739 | 0.22737 | 0.21144 | 0.21128 |
| muon | 0.5 | 10 | 0.19470 | 0.19470 | 0.20003 | 0.20004 | 0.02740 | 0.02740 |
| muon | 0.5 | 38 | 0.09768 | 0.09769 | 0.10044 | 0.10045 | 0.02823 | 0.02826 |
| muon | 0.0 | 1 | 0.24395 | 0.24395 | 0.51713 | 0.51687 | 1.11982 | 1.11873 |
| muon | 0.0 | 3 | 0.24919 | 0.24920 | 0.28238 | 0.28232 | 0.13317 | 0.13291 |
| muon | 0.0 | 10 | 0.25214 | 0.25215 | 0.25795 | 0.25795 | 0.02303 | 0.02300 |
| muon | 0.0 | 38 | 0.09842 | 0.09842 | 0.10044 | 0.10120 | 0.02823 | 0.02824 |

- **Electrons**: the relative corrections agree within 0.00005. At a pair mass of 1 GeV the correction is ten times the lowest order.
- **Muons**: the lowest order agrees. The correction differs by up to 0.001 of its size, or 0.0006 of the cross section. We calculate the loops for massless leptons and keep only the velocity of the muon. This reproduces the paper closely, so its loops treat the muon mass in nearly the same way.
- **Muon mass in the photon exchange**: for a real vector current the square of the photon exchange at a right angle is larger by 4m²/s, which is 4.5 % at a pair mass of 1 GeV. Neither calculation has this term.
- **A misprint**: for muons at 38 GeV and a right angle the paper repeats the two numbers of the row above, 0.10044 and 0.02823. The values should be 0.10120 and 0.02820, as for electrons.

**Parts of the relative correction for electrons. The square of the photon exchange is contained in the loops.**

| √s, GeV | cos θ | all loops | square of the photon exchange | photons | sum |
|---|---|---|---|---|---|
| 1 | 0.0 | 1.11809 | 1.11203 | 0.00058 | 1.11867 |
| 1 | 0.9 | 10.50185 | 10.53355 | 0.01044 | 10.51230 |
| 3 | 0.0 | 0.13231 | 0.12560 | 0.00059 | 0.13290 |
| 3 | 0.9 | 1.11042 | 1.13971 | 0.01012 | 1.12054 |
| 10 | 0.0 | 0.02231 | 0.01258 | 0.00068 | 0.02300 |
| 10 | 0.9 | 0.06551 | 0.07786 | 0.00753 | 0.07304 |
| 38 | 0.0 | 0.02653 | 0.00098 | 0.00171 | 0.02824 |
| 38 | 0.9 | 0.02654 | 0.00102 | 0.00179 | 0.02833 |

The table shows why the full square is needed. The paper does not say so explicitly, but its numbers contain it: without the products of the photon exchange with the other loops the correction would change by up to 0.01.

**The decay integrated over the angle.**

| lepton | √s, GeV | lowest order | PQCF | one loop | PQCF | correction | PQCF |
|---|---|---|---|---|---|---|---|
| electron | 1 | 3.330 | 3.330 | 10.73 | 10.733 | 2.224 | 2.224 |
| electron | 3 | 3.345 | 3.345 | 4.186 | 4.186 | 0.252 | 0.252 |
| electron | 10 | 3.511 | 3.511 | 3.618 | 3.618 | 0.030 | 0.030 |
| electron | 38 | 1.949 | 1.949 | 2.004 | 2.004 | 0.028 | 0.028 |
| muon | 1 | 3.327 | 3.327 | 10.57 | 10.563 | 2.176 | 2.175 |
| muon | 3 | 3.344 | 3.344 | 4.184 | 4.184 | 0.251 | 0.251 |
| muon | 10 | 3.511 | 3.511 | 3.617 | 3.617 | 0.030 | 0.030 |
| muon | 38 | 1.949 | 1.949 | 2.004 | 2.004 | 0.028 | 0.028 |

**Total width for muons.**

|  | published | PQCF |
|---|---|---|
| lowest order | 5.592 | 5.5922 |
| one loop | 5.774 | 5.7738 |
| correction, per cent | 3.2 | 3.247 |

The largest difference is again in the row of muons at 1 GeV, 0.07 %.

**The user's guide of the paper: another scheme and Higgs mass.**

| lepton | cos θ | √s, GeV | lowest order | PQCF | one loop | PQCF | correction | PQCF |
|---|---|---|---|---|---|---|---|---|
| electron | 0.9 | 1 | 0.02019 | 0.02019 | 0.21060 | 0.21060 | 9.43022 | 9.43013 |
| electron | 0.9 | 3 | 0.02144 | 0.02145 | 0.04321 | 0.04321 | 1.01508 | 1.01509 |
| electron | 0.9 | 10 | 0.03505 | 0.03505 | 0.03874 | 0.03875 | 0.10537 | 0.10540 |
| electron | 0.9 | 28 | 0.04261 | 0.04262 | 0.04602 | 0.04602 | 0.07984 | 0.07986 |
| electron | 0.5 | 1 | 0.07914 | 0.07915 | 0.21495 | 0.21495 | 1.71589 | 1.71588 |
| electron | 0.5 | 3 | 0.07964 | 0.07964 | 0.09898 | 0.09898 | 0.24281 | 0.24282 |
| electron | 0.5 | 10 | 0.08478 | 0.08479 | 0.09150 | 0.09150 | 0.07922 | 0.07924 |
| electron | 0.5 | 28 | 0.04353 | 0.04354 | 0.04701 | 0.04701 | 0.07976 | 0.07977 |
| electron | 0.0 | 1 | 0.10546 | 0.10546 | 0.21695 | 0.21696 | 1.05716 | 1.05716 |
| electron | 0.0 | 3 | 0.10562 | 0.10563 | 0.12394 | 0.12394 | 0.17343 | 0.17343 |
| electron | 0.0 | 10 | 0.10698 | 0.10699 | 0.11510 | 0.11511 | 0.07586 | 0.07588 |
| electron | 0.0 | 28 | 0.04394 | 0.04395 | 0.04745 | 0.04745 | 0.07972 | 0.07974 |

Here too the relative corrections agree within 0.0001.

### Hard photons in the decay

**The decay with a photon and a least mass of one lepton and the photon. The couplings are those found above from the production.**

| lepton | least mass, GeV | SANC | CompHEP | PQCF | PQCF/SANC − 1, 10⁻⁵ |
|---|---|---|---|---|---|
| electron | photon energy 0.1 | 57.4560 | 55.3(5) | 57.4554 | −1.1 |
| electron | 1 | 17.9820 | 17.96(1) | 17.9816 | −2.5 |
| electron | 2 | 13.0940 | 13.10(1) | 13.0940 | 0.1 |
| electron | 3 | 10.3950 | 10.39(1) | 10.3947 | −3.0 |
| electron | 5 | 7.2097 | 7.198(5) | 7.2095 | −2.4 |
| electron | 10 | 3.4621 | 3.458(2) | 3.4620 | −1.8 |
| muon | photon energy 0.1 | 18.9170 | 18.91(1) | 18.9170 | −0.0 |
| muon | 1 | 9.6862 | 9.678(7) | 9.6859 | −3.2 |
| muon | 2 | 6.8385 | 6.837(5) | 6.8382 | −4.0 |
| muon | 3 | 5.3224 | 5.323(4) | 5.3222 | −3.1 |
| muon | 5 | 3.5885 | 3.586(3) | 3.5884 | −2.4 |
| muon | 10 | 1.6396 | 1.646(1) | 1.6395 | −4.0 |
| tau | photon energy 0.1 | 5.9714 | 5.983(4) | 5.9711 | −4.8 |
| tau | 2 | 5.0085 | 5.016(4) | 5.0083 | −4.7 |
| tau | 3 | 2.9539 | 2.959(2) | 2.9538 | −5.0 |
| tau | 5 | 1.7377 | 1.741(1) | 1.7376 | −6.5 |
| tau | 10 | 0.6827 | 0.6832(5) | 0.6827 | −4.8 |

The deviations are below 7 parts in 100,000. Almost all have the same sign, which points to a small difference in an input parameter. CompHEP was unstable for electrons and soft photons, as the paper says; our value supports the number of SANC, 57.456.

### Four muons at lowest order

The figure of the paper is stored as a drawing with coordinates, so the curves can be read to 0.1 per cent.

**The three curves: all contributions, one Z boson on its mass shell, and two. Effects of identical muons are neglected.**

| MH, GeV | all | PQCF | % | one resonance | PQCF | % | two resonances | PQCF | % |
|---|---|---|---|---|---|---|---|---|---|
| 110 | 1.24e-8 | 1.26e-8 | 1.9 | 7.92e-9 | 5.54e-9 | −30.0 |  |  |  |
| 120 | 5.58e-8 | 5.76e-8 | 3.4 | 4.83e-8 | 4.13e-8 | −14.4 |  |  |  |
| 130 | 1.96e-7 | 1.88e-7 | −3.7 | 1.86e-7 | 1.70e-7 | −8.7 |  |  |  |
| 140 | 5.59e-7 | 5.47e-7 | −2.1 | 5.55e-7 | 5.19e-7 | −6.5 |  |  |  |
| 150 | 1.42e-6 | 1.42e-6 | −0.0 | 1.44e-6 | 1.36e-6 | −5.8 | 6.22e-9 |  |  |
| 160 | 3.44e-6 | 3.43e-6 | −0.4 | 3.66e-6 | 3.36e-6 | −8.1 | 1.29e-7 |  |  |
| 170 | 8.89e-6 | 8.83e-6 | −0.6 | 1.24e-5 | 8.82e-6 | −29.0 | 3.38e-6 |  |  |
| 180 | 3.71e-5 | 3.69e-5 | −0.6 | 6.88e-5 | 4.08e-5 | −40.6 | 3.15e-5 |  |  |
| 190 | 2.12e-4 | 2.11e-4 | −0.4 | 4.32e-4 | 4.40e-4 | 1.8 | 2.19e-4 | 2.30e-4 | 4.9 |
| 200 | 3.58e-4 | 3.56e-4 | −0.4 | 7.32e-4 | 7.33e-4 | 0.2 | 3.75e-4 | 3.78e-4 | 0.8 |
| 220 | 6.44e-4 | 6.40e-4 | −0.6 | 1.31e-3 | 1.30e-3 | −0.4 | 6.68e-4 | 6.65e-4 | −0.4 |
| 240 | 9.86e-4 | 9.80e-4 | −0.6 | 2.00e-3 | 1.99e-3 | −0.6 | 1.02e-3 | 1.01e-3 | −0.6 |
| 256 | 1.32e-3 | 1.31e-3 | −0.5 | 2.67e-3 | 2.66e-3 | −0.4 | 1.36e-3 | 1.35e-3 | −0.6 |

- **Scheme**: the curves belong to α(0). In the scheme with the Fermi constant they would be 11 % higher.
- **All contributions**: agreement within 0.6 % from 150 GeV on. Below, the differences are 2 to 4 % with changing sign.
- **Products of widths**: these agree within 1 % from 200 GeV on. Below the threshold for two Z bosons the curves of the paper are higher than the printed formulas. The curve for two resonances does not vanish there, as it does in the formula. The Z bosons must have been given a distribution of masses, as in the authors' generator. We tried windows of different size around the Z mass; none describes both curves.
- **One resonance far above the threshold**: this curve is twice the full result, because either Z boson can be the one on its mass shell.

## 5. Slips in the printed formulas

- **The sum of the photon corrections**. The virtual, soft and hard parts of the paper add up to −3/4 times the lowest order plus a second term. In the printed sum the factor −3/4 is replaced by 1. With −3/4 the correction over all angles is 3α/4π, as the paper states, and the tables agree. The second term also needs the factor v² + a² with the couplings of the lepton to the Z boson.
- **The lowest order with the lepton's mass**. The printed formula agrees with our derivation except for a factor: the velocity of the lepton in the rest frame of the pair is missing. The numbers of the paper contain it.

## 6. How the calculation is checked

- The ultraviolet poles cancel between the diagrams.
- The integrals agree with a second program that uses 30 digits, on both sides of the thresholds. The boxes agree with a direct integration with complex masses.
- For a small mass of the pair the photon exchange gives the width of the decay into a Z boson and a photon. It agrees within 0.1 % with another PQCF module, which has other diagrams.
- Tables of earlier papers that use the same module did not change.
- Lean 4, a proof assistant [16], checks eight statements: the kinematics of the decay, the lowest order with masses, the angular distribution of the photon correction and its total, the sum of the paper's three photon parts, that the printed sum cannot be right, and algebra behind two integrals or amplitudes [17]. It does not certify the diagrams or the integrals.

## 7. Limitations

- This is a comparison of numbers. Agreement shows that calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- The Z mass and the light quark masses of the first table, and two couplings of CompHEP, are inferred from printed numbers.
- The square of the box diagrams alone, about 0.0006 of the lowest order, is calculated as if these diagrams had the spin structure of the lowest order. The imaginary parts of the loops are kept only in the photon exchange. These two approximations are the likely reason for the remaining differences of 0.00004, but we have not shown this.
- The comparison with Prophecy4f and the curves for resonances below the threshold are open.
- The open points have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 8. How to reproduce the results

### What you need

A Linux machine with git, Erlang/OTP 27 and rebar3. Rust (cargo) is required for one part only, the hard photons in production; rebar3 compile then builds the library. For all other parts a warning that cargo is missing can be ignored. No SANC or CompHEP program is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout c21d60d
rebar3 compile
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**Physical input; masses and widths in GeV. A: ZH production at one loop. B: the decay and four muons. C: hard photons.**

| quantity | A | B | C |
|---|---|---|---|
| fine structure constant | 1/137.0359895 | 1/137.03599911 | 0.31345²/4π |
| Fermi constant, GeV⁻² | 1.16637·10⁻⁵ | 1.16637·10⁻⁵ | not used |
| Z boson, mass | 91.175 (inferred) | 91.1876 | 91.1876 |
| Z boson, width | not used | 2.4952 | 2.4952 |
| W boson, mass | first table | 80.403 | from sin θ = 0.48076 |
| Higgs boson, mass | 100, 300, 800 | 130 or 120 | 130 |
| electron, mass | 0.00051099906 | 0.00051099892 | as B |
| muon, mass | 0.10565839 | 0.105658369 | as B |
| τ lepton, mass | 1.7841 | 1.77699 | as B |
| quarks u, d | 0.046 (inferred) | 0.062, 0.083 | not used |
| quarks c, s | 1.5, 0.15 | 1.5, 0.215 | not used |
| quarks t, b | 140, 4.5 | 174.2, 4.7 | not used |

**Numerical parameters.**

| quantity | value |
|---|---|
| points for the angle, decay | 12 |
| points for the pair's mass, total width | 32 |
| points for hard photons in the decay | 48 × 40 × 12 |
| Monte Carlo points, HZ and ZZ | 8 × 50000 and 8 × 200000 |
| least photon energy in production | 1 GeV |

### The commands

**All tables**

```sh
escript comparison/sanc/ffbb.escript
```

This takes less than a minute on 8 processors. The same command gives the same digits, also for the Monte Carlo part. The output is stored in comparison/sanc/results/ffbb.md.

**One part**

```sh
escript comparison/sanc/ffbb.escript decay
```

The parts are loops, photons, decay, alpha, hard and four. Only photons needs the Rust library.

### One result in one command

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  P = pq_h_ffz:input(#{lepton => electron, scheme => gmu,
        parameters => #{mh => 130.0, mw => 80.403, mz => 91.1876,
                        alpha => 1/137.03599911, mt => 174.2}}),
  #{born := B, one_loop := O} = pq_h_ffz:double(3.0, 0.5, P),
  io:format("~.5f ~.5f~n", [1.0e8 * B, 1.0e8 * O]),
  halt().'
```

This prints

```sh
0.18788 0.22764
```

These are the lowest order and the one-loop result for electrons at a pair mass of 3 GeV and cos θ = 0.5, in 10⁻⁸/GeV. The paper has 0.18788 and 0.22763. Other options are lepton (electron, muon or tau), scheme (gmu or alpha0) and the other masses in GeV.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    h_ffz.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [18].

## 9. Conclusion

The one-loop results of the paper for ZH production and for the decay of a Higgs boson into a lepton pair and a Z boson are confirmed by an independent calculation, and so are its results for hard photons. The input for two of the tables could be recovered from the printed numbers. Two printed numbers and two formulas should be corrected. The shape of two curves in one figure and the comparison with another generator remain open.

## References

[1] D. Bardin, S. Bondarenko, L. Kalinovskaya, G. Nanava, L. Rumyantsev, W. von Schlippe. SANCnews: Sector ffbb. Comput.Phys.Commun.177:738-756,2007 (2005). <https://arxiv.org/abs/hep-ph/0506120>

[2] B. A. Kniehl. Radiative corrections for associated ZH production at future e⁺e⁻ colliders. Z. Phys. C 55, 605 (1992). <https://doi.org/10.1007/BF01561297>

[3] A. Denner, J. Küblbeck, R. Mertig, M. Böhm. Electroweak radiative corrections to e⁺e⁻ → HZ. Z. Phys. C 56, 261 (1992). <https://doi.org/10.1007/BF01555523>

[4] G. Belanger, F. Boudjema, J. Fujimoto and others. GRACE at ONE-LOOP: Automatic calculation of 1-loop diagrams in the electroweak theory with gauge parameter independence checks. Phys.Rept.430:117-209 (2006). <https://arxiv.org/abs/hep-ph/0308080>

[5] G. Belanger, F. Boudjema, J. Fujimoto and others. Full one-loop electroweak radiative corrections to single Higgs production in e+ e-. Phys.Lett.B559:252-262,2003 (2002). <https://arxiv.org/abs/hep-ph/0212261>

[6] A. Denner, S. Dittmaier, M. Roth, M. M. Weber. Electroweak radiative corrections to single Higgs-boson production in e+e- annihilation. Phys.Lett.B560:196-203,2003 (2003). <https://arxiv.org/abs/hep-ph/0301189>

[7] A. Bredenstein, A. Denner, S. Dittmaier, M. M. Weber. Precise predictions for the Higgs-boson decay H -> W W/Z Z -> 4 leptons. Phys.Rev.D74:013004,2006 (2006). <https://arxiv.org/abs/hep-ph/0604011>

[8] A. Bredenstein, A. Denner, S. Dittmaier, M. M. Weber. Radiative corrections to the semileptonic and hadronic Higgs-boson decays H -> W W/Z Z -> 4 fermions. JHEP 0702:080,2007 (2006). <https://arxiv.org/abs/hep-ph/0611234>

[9] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[10] T. Hahn, M. Perez-Victoria. Automatized One-Loop Calculations in 4 and D dimensions. Comput.Phys.Commun.118:153-165 (1999). <https://arxiv.org/abs/hep-ph/9807565>

[11] S. Bondarenko, Ya. Dydyshka, L. Kalinovskaya, L. Rumyantsev, R. Sadykov, V. Yermolchyk. One-loop electroweak radiative corrections to polarized e⁺e⁻ → ZH. Phys. Rev. D 100, 073002 (2019). <https://arxiv.org/abs/1812.10965>

[12] A. Arbuzov, S. Bondarenko, L. Kalinovskaya, R. Sadykov, V. Yermolchyk. Electroweak effects in e⁺ e⁻ → Z H process. arXiv preprint (2021). <https://arxiv.org/abs/2105.11708>

[13] A. Denner, T. Sack. Electroweak radiative corrections to e⁺e⁻ → Z⁰Z⁰. Nucl. Phys. B 306, 221 (1988). <https://doi.org/10.1016/0550-3213(88)90691-8>

[14] A. Denner. Techniques for the calculation of electroweak radiative corrections at the one-loop level and results for W-physics at LEP200. Fortschr. Phys. 41, 307 (1993). <https://arxiv.org/abs/0709.1075>

[15] E. Boos, V. Bunichev, M. Dubinin and others. CompHEP 4.4 - Automatic Computations from Lagrangians to Events. Nucl. Instrum. Meth. A 534, 250 (2004). <https://arxiv.org/abs/hep-ph/0403113>

[16] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[17] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[18] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

