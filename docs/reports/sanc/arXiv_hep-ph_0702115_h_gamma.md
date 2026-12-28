# A lepton pair, a Higgs boson and a photon at one loop recalculated: the tables of hep-ph/0702115

Quanterall · 2026-12-28  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

The paper [1] treats three processes with one amplitude: the production of a Higgs boson with a photon in electron-positron annihilation, the decay of a Higgs boson to a muon pair and a photon, and the production of a Higgs boson by an electron and a photon. Without the small masses of the leptons all three start at one loop. We recalculate them from Feynman diagrams. The form factors printed in the paper agree with our amplitude to seven digits in all three regions. The decay agrees within 0.1 to 0.9 %, and the production by an electron and a photon within 1.2 % with the paper and with an earlier calculation. The cross section of the annihilation does not agree. The paper's figure is 5 to 28 % below our result at 500 GeV and 2 to 5 % above it at 1500 GeV, although we use the same formulas. A calculation of 1996 by another group supports our result. The sum of the loops and the lowest order of the decay also differs, by a fixed part of the lowest order. We could not find the cause of either difference.

**Keywords:** Higgs boson, photon, electron-photon collisions, radiative Higgs decay, one-loop amplitude, SANC, PQCF, Lean 4, reproduction

## 1. Introduction

A Higgs boson does not couple directly to a photon. The coupling of a Higgs boson to two photons, or to a photon and a Z boson, comes from loops of W bosons and heavy quarks [2]. Three processes with a light lepton pair test it: e⁻e⁺ → γH [3, 4], H → μ⁻μ⁺γ [5, 6] and e⁻γ → e⁻H [7, 8]. The lowest order is proportional to the lepton's mass. For electrons it can be neglected, and the loops are the leading contribution.

The paper [1] calculates the amplitude once with the SANC system [9] and uses it in three regions of its variables. It continues the work on a fermion pair, a Z boson and a photon [10], for which we have made a similar comparison.

## 2. What is compared

- **Compared**: the printed form factors; the curves of the annihilation and two printed values; all tables of the decay; the complete table of the production.
- **Not compared**: the figure of the distribution of the muon pair's mass.

## 3. Method

- **Diagrams**: a virtual photon or Z boson that goes to a photon and a Higgs boson through W bosons or fermions; boxes with W and with Z bosons; the counterterm of the mixing of the photon and the Z boson [11]. The diagrams are reduced to scalar integrals with exact arithmetic.
- **Integrals**: complex, for any signs of the three invariants, in closed form or with one numerical integration.
- **Second evaluation**: the form factors printed in the paper were programmed separately. They use the same scalar integrals but not our diagrams.
- **Decay**: the sum over the spins of the muons is made with the muon's mass. This matters where the pair's mass is close to two muon masses, and for the interference with the lowest order, which vanishes without the mass.
- **Production**: the exchange of a photon has a pole that is cut by the electron's mass. Close to the pole the integral is done exactly.

## 4. Results

### The amplitude

**Amplitude in units of the W boson's mass for a Higgs boson of 120 GeV at one point of each region; b1 and b2 are the coefficients of the two spin structures.**

| region | helicity | structure | diagrams | printed form factors |
|---|---|---|---|---|
| annihilation | left | b1 | 0.3126137 − 0.1185047 i | 0.3126137 − 0.1185047 i |
| annihilation | left | b2 | 0.2615416 − 4.003516e−3 i | 0.2615416 − 4.003524e−3 i |
| annihilation | right | b1 | −2.682345e−2 − 5.237566e−2 i | −2.682345e−2 − 5.237566e−2 i |
| annihilation | right | b2 | −3.118210e−2 − 5.237566e−2 i | −3.118210e−2 − 5.237566e−2 i |
| production | left | b1 | −1.462082 − 0.3108755 i | −1.462082 − 0.3108755 i |
| production | left | b2 | −1.716699 − 0.2158140 i | −1.716699 − 0.2158140 i |
| production | right | b1 | −0.1563626 + 9.495668e−3 i | −0.1563627 + 9.495660e−3 i |
| production | right | b2 | −0.1484229 + 1.687132e−2 i | −0.1484229 + 1.687133e−2 i |
| decay | left | b1 | −4.444092 − 3.682581e−2 i | −4.444092 − 3.682581e−2 i |
| decay | left | b2 | −4.264607 − 3.682581e−2 i | −4.264607 − 3.682581e−2 i |
| decay | right | b1 | 41.97494 − 9.986204e−2 i | 41.97494 − 9.986204e−2 i |
| decay | right | b2 | 41.95930 − 9.986204e−2 i | 41.95930 − 9.986204e−2 i |

**Checks of the diagrams.**

| region | pole | violation |
|---|---|---|
| annihilation | 4.6e−14 | 2.7e−8 |
| production | 8.2e−8 | 5.9e−9 |
| decay | 2.7e−14 | 1.6e−8 |

The two evaluations agree to seven digits. So the formulas of the paper are confirmed as printed. The ultraviolet poles cancel, and the amplitude vanishes when the photon's polarisation is replaced by its momentum.

### Annihilation

**Cross section in fb. The figure's curves are stored as coordinates in the paper's source and were read from there.**

| MH, GeV | 500 GeV, PQCF | figure | difference, % | 1500 GeV, PQCF | figure | difference, % |
|---|---|---|---|---|---|---|
| 110 | 3.915e−2 | 3.572e−2 | 9.59 | 8.656e−3 | 8.936e−3 | −3.14 |
| 120 | 4.032e−2 | 3.691e−2 | 9.23 | 9.064e−3 | 9.376e−3 | −3.33 |
| 140 | 4.455e−2 | 4.117e−2 | 8.20 | 1.032e−2 | 1.073e−2 | −3.79 |
| 160 | 6.148e−2 | 5.815e−2 | 5.73 | 1.427e−2 | 1.493e−2 | −4.45 |
| 180 | 6.027e−2 | 5.702e−2 | 5.70 | 1.545e−2 | 1.629e−2 | −5.16 |
| 200 | 5.198e−2 | 4.853e−2 | 7.10 | 1.512e−2 | 1.593e−2 | −5.08 |
| 250 | 3.001e−2 | 2.655e−2 | 13.02 | 1.270e−2 | 1.330e−2 | −4.49 |
| 300 | 1.614e−2 | 1.321e−2 | 22.16 | 1.066e−2 | 1.107e−2 | −3.74 |
| 350 | 7.957e−3 | 5.920e−3 | 34.41 | 9.057e−3 | 9.339e−3 | −3.02 |
| 400 | 2.780e−3 | 2.010e−3 | 38.33 | 7.864e−3 | 8.043e−3 | −2.23 |

**Cross section in fb for two masses of the top quark; the paper's values are from its text.**

| mt, GeV | PQCF | paper | difference, % |
|---|---|---|---|
| 174.2 | 1.614e−2 | 1.32e−2 | 22.25 |
| 140.0 | 2.188e−2 | 1.89e−2 | 15.76 |

The paper's cross sections do not agree with ours. The deviation depends on the energy and on the mass of the Higgs boson, so it is not a matter of the coupling constant. The paper's formulas give our result, as shown above. We therefore looked for a slip in a program that uses them: an exchange of the two leptons in a part of the amplitude, a missing part, real parts only, and one or two wrong factors. None reproduces the figure. The paper itself reports only a qualitative agreement with the calculation of Djouadi and others [3].

**Three calculations. PQCF here with two of the four couplings equal to 1/128.**

| MH, GeV | 500 GeV, PQCF | Djouadi et al. | ratio | SANC / PQCF | 1500 GeV, PQCF | Djouadi et al. | ratio | SANC / PQCF |
|---|---|---|---|---|---|---|---|---|
| 110 | 4.455e−2 | 4.449e−2 | 0.999 | 0.802 | 9.923e−3 | 9.613e−3 | 0.969 | 0.900 |
| 120 | 4.589e−2 | 4.582e−2 | 0.998 | 0.804 | 1.039e−2 | 1.005e−2 | 0.967 | 0.902 |
| 140 | 5.074e−2 | 5.059e−2 | 0.997 | 0.811 | 1.183e−2 | 1.140e−2 | 0.963 | 0.907 |
| 160 | 7.010e−2 | 6.968e−2 | 0.994 | 0.829 | 1.635e−2 | 1.558e−2 | 0.953 | 0.913 |
| 180 | 6.866e−2 | 7.045e−2 | 1.026 | 0.831 | 1.771e−2 | 1.726e−2 | 0.975 | 0.920 |
| 200 | 5.916e−2 | 5.988e−2 | 1.012 | 0.820 | 1.733e−2 | 1.674e−2 | 0.966 | 0.919 |
| 250 | 3.409e−2 | 3.468e−2 | 1.017 | 0.779 | 1.455e−2 | 1.428e−2 | 0.981 | 0.914 |
| 300 | 1.831e−2 | 1.857e−2 | 1.014 | 0.722 | 1.220e−2 | 1.202e−2 | 0.985 | 0.907 |
| 350 | 9.049e−3 | 9.188e−3 | 1.015 | 0.654 | 1.036e−2 | 1.027e−2 | 0.991 | 0.901 |
| 400 | 3.166e−3 | 3.188e−3 | 1.007 | 0.635 | 9.000e−3 | 8.906e−3 | 0.990 | 0.894 |

We read the curves of that calculation from its source. It does not state the coupling constant for this process. With two of the four couplings at the scale of the W boson, our choice, its cross sections agree with ours within 3 % at 500 GeV and within 5 % at 1500 GeV, over a range in which they change by a factor of 22. The ratio of the paper's figure to PQCF lies between 0.83 and 0.64 at 500 GeV. The choice of the coupling moves all values of a column by the same factor, so it cannot make the paper's curves agree.

### Decay

**Lowest order in GeV with a least energy of the photon.**

| least energy of the photon, GeV | PQCF | SANC | GRACE | CompHEP |
|---|---|---|---|---|
| 7.0e+1 | 2.0491e−9 | 2.0491e−9 | 2.0490(1)e−9 | 2.0489(1)e−9 |
| 5.0e+1 | 1.4188e−8 | 1.4188e−8 | 1.4187(1)e−8 | 1.4189(1)e−8 |
| 1.0e+1 | 1.0030e−7 | 1.0030e−7 | 1.0029(1)e−7 | 1.0030(1)e−7 |
| 1.0 | 2.6264e−7 | 2.6264e−7 | 2.6265(2)e−7 | 2.6266(1)e−7 |
| 0.10 | 4.3325e−7 | 4.3326e−7 | 4.3329(2)e−7 | 4.3325(1)e−7 |
| 1.0e−2 | 6.0473e−7 | 6.0474e−7 | unstable | unstable |

This table uses the input of CompHEP [12], which we inferred from the numbers: a coupling of 1/127.9 and a squared sine of the mixing angle of 0.23113. GRACE [13] and CompHEP are the paper's columns.

**Lowest order in 10⁻⁸ GeV in two schemes.**

| masses | α(0), PQCF | paper | Gμ, PQCF | paper |
|---|---|---|---|---|
| 2 mμ to 148.997 | 23.5009 | 23.4990 | 24.3271 | 24.3250 |
| 2 mμ to 139.642 | 8.9735 | 8.9737 | 9.2890 | 9.2891 |
| MZ ± 40 | 5.5041 | 5.5040 | 5.6976 | 5.6975 |
| MZ ± 20 | 2.0188 | 2.0188 | 2.0898 | 2.0898 |

**Loops without the lowest order, in 10⁻⁶ GeV.**

| least mass, GeV | α(0), PQCF | paper | difference, % | Gμ, PQCF | paper |
|---|---|---|---|---|---|
| 2 mμ | 1.55704 | 1.54394 | 0.85 | 1.61179 | 1.59822 |
| 1 | 1.45876 | 1.45652 | 0.15 | 1.51005 | 1.50773 |
| 10 | 1.29930 | 1.29776 | 0.12 | 1.34498 | 1.34339 |
| 30 | 1.22740 | 1.22548 | 0.16 | 1.27056 | 1.26857 |
| 50 | 1.19843 | 1.19604 | 0.20 | 1.24056 | 1.23809 |
| 70 | 1.17465 | 1.17259 | 0.18 | 1.21595 | 1.21381 |

**The approximation with a Z resonance, in 10⁻⁶ GeV.**

| least mass, GeV | α(0), PQCF | paper | difference, % | Gμ, PQCF | paper |
|---|---|---|---|---|---|
| 2 mμ | 1.17341 | 1.17006 | 0.29 | 1.21466 | 1.2112 |
| 1 | 1.17341 | 1.17006 | 0.29 | 1.21466 | 1.2112 |
| 10 | 1.17341 | 1.17006 | 0.29 | 1.21466 | 1.2112 |
| 30 | 1.17314 | 1.16981 | 0.28 | 1.21439 | 1.2109 |
| 50 | 1.17102 | 1.16771 | 0.28 | 1.21219 | 1.2088 |
| 70 | 1.16001 | 1.15659 | 0.30 | 1.20079 | 1.1973 |

- The lowest order agrees within one or two units of the last digit.
- The loops are 0.12 to 0.20 % above the paper for a mass of the pair above 1 GeV, and 0.85 % from two muon masses on. The larger value is from the region where the muon's mass matters.
- In the approximation with a Z resonance the paper gives a product of two widths. The dependence on the least mass shows how it was made: the width of the Higgs boson and that of the Z boson are taken at the mass of the pair. We then have the same dependence, with a constant difference of 0.3 %.
- The columns with the Fermi constant are the others times 1.03516, in the paper as here.

**Loops and lowest order together, in 10⁻⁶ GeV.**

| masses | loops | interference | sum, PQCF | paper | difference, % | Gμ, PQCF | paper |
|---|---|---|---|---|---|---|---|
| 2 mμ to 148.997 | 1.5570 | −0.00186 | 1.7902 | 1.7536 | 2.09 | 1.8531 | 1.8152 |
| 2 mμ to 139.642 | 1.5570 | −0.00186 | 1.6449 | 1.6239 | 1.29 | 1.7027 | 1.6810 |
| MZ ± 40 | 1.1970 | −0.00023 | 1.2518 | 1.2443 | 0.60 | 1.2958 | 1.2880 |
| MZ ± 20 | 1.1687 | −0.00010 | 1.1888 | 1.1822 | 0.56 | 1.2306 | 1.2238 |

The sums do not agree as well as their parts. In the first two rows the paper's own loops and lowest order add up to 1.7789 and 1.6337, and it prints 1.7536 and 1.6239. The missing parts are 0.108 and 0.109 of the lowest order. An interference of the two would have to be this large and negative. We calculate it with the muon's mass, and it is −0.0019 in both rows. It also does not grow for soft photons, as the missing part does. The missing part looks like a correction of −11 % to the lowest order. The paper says that terms of this order are neglected.

### Production by an electron and a photon

**Cross section in fb at 500 GeV. The last two columns are the deviations of the third one.**

| MH, GeV | PQCF | without helicity change | SANC | Gabrielli et al. | without, to SANC, % | without, to Gabrielli et al., % |
|---|---|---|---|---|---|---|
| 80 | 8.219 | 8.472 | 8.400 | 8.38 | 0.86 | 1.10 |
| 100 | 8.654 | 8.929 | 8.850 | 8.85 | 0.89 | 0.89 |
| 120 | 9.553 | 9.863 | 9.770 | 9.80 | 0.96 | 0.65 |
| 140 | 11.49 | 11.88 | 11.76 | 11.8 | 0.99 | 0.65 |
| 160 | 20.43 | 21.13 | 20.91 | 21.1 | 1.06 | 0.15 |
| 180 | 20.21 | 20.90 | 20.67 | 20.9 | 1.13 | 0.02 |
| 200 | 16.60 | 17.17 | 16.99 | 17.2 | 1.09 | −0.15 |
| 300 | 5.767 | 5.957 | 5.900 | 5.97 | 0.97 | −0.21 |
| 400 | 1.601 | 1.639 | 1.640 | 1.64 | −0.07 | −0.07 |

**The same at 1000 GeV.**

| MH, GeV | PQCF | without helicity change | SANC | Gabrielli et al. | without, to SANC, % | without, to Gabrielli et al., % |
|---|---|---|---|---|---|---|
| 80 | 9.130 | 9.388 | 9.310 | 9.29 | 0.84 | 1.06 |
| 100 | 9.745 | 10.03 | 9.950 | 9.94 | 0.78 | 0.88 |
| 120 | 10.93 | 11.25 | 11.16 | 11.2 | 0.82 | 0.46 |
| 140 | 13.39 | 13.79 | 13.68 | 13.7 | 0.83 | 0.69 |
| 160 | 24.29 | 25.05 | 24.82 | 25.0 | 0.92 | 0.20 |
| 180 | 24.50 | 25.28 | 25.04 | 25.3 | 0.95 | −0.09 |
| 200 | 20.59 | 21.24 | 21.05 | 21.2 | 0.92 | 0.21 |
| 300 | 8.242 | 8.514 | 8.440 | 8.53 | 0.87 | −0.19 |
| 400 | 2.679 | 2.768 | 2.740 | 2.78 | 1.01 | −0.44 |

**The same at 1500 GeV.**

| MH, GeV | PQCF | without helicity change | SANC | Gabrielli et al. | without, to SANC, % | without, to Gabrielli et al., % |
|---|---|---|---|---|---|---|
| 80 | 9.592 | 9.851 | 9.760 | 9.74 | 0.93 | 1.14 |
| 100 | 10.27 | 10.56 | 10.48 | 10.5 | 0.72 | 0.53 |
| 120 | 11.56 | 11.89 | 11.80 | 11.8 | 0.73 | 0.73 |
| 140 | 14.22 | 14.63 | 14.52 | 14.6 | 0.75 | 0.19 |
| 160 | 25.92 | 26.68 | 26.48 | 26.6 | 0.77 | 0.32 |
| 180 | 26.25 | 27.04 | 26.81 | 27.0 | 0.84 | 0.13 |
| 200 | 22.15 | 22.82 | 22.64 | 22.8 | 0.81 | 0.11 |
| 300 | 9.125 | 9.411 | 9.330 | 9.43 | 0.87 | −0.20 |
| 400 | 3.075 | 3.174 | 3.150 | 3.18 | 0.75 | −0.20 |

The input is that of Gabrielli, Ilyin and Mele [7]. That paper gives a coupling of 1/137 for each vertex with a photon that is on or almost on its mass shell, and 1/128 for the others. We take three couplings of the first kind and one of the second. The deviations from both programs are then 1.2 % at most.

This agreement needs one more condition. When an electron emits an almost real photon, its helicity can change. The probability is proportional to the square of the electron's mass, but it is divided by the fourth power of the momentum transfer. After the integration the mass drops out, and the contribution is not small: it lowers the cross section by 2 to 3 %. The third column leaves it out and agrees with both programs. The second column contains it. We conclude that both papers have neglected this term. A prediction should include it.

## 5. How the calculation is checked

- The amplitude has two evaluations, from diagrams and from printed form factors.
- The poles cancel and the photon is transverse, in every region and for both helicities.
- For a virtual photon of mass zero the vertex is the known coupling of a Higgs boson to two photons.
- The sums over the spins agree with a direct multiplication of Dirac matrices to 14 digits.
- The integrals do not change with more points. A first version had lost digits in the box with W bosons near an end of its integration; the comparison with the printed form factors showed this, and it was corrected.
- Lean 4, a proof assistant [14], checks the sums over the spins, a formula used in the W box, and the arithmetic of the tables [15]. It does not certify the diagrams, the integrals or the integration over angles.

## 6. Limitations

- This is a comparison of numbers. Agreement shows that calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- The two evaluations of the amplitude share the scalar integrals. The boxes with W bosons were compared with another PQCF module at two points; the box with Z bosons is tested only by the transversality and by the agreement of the final results.
- The coupling constants in two of the comparisons are inferred, as described above.
- Corrections to the lowest order of the decay are not included.
- The mass of the Higgs boson is that of the paper, not the measured one.
- The open differences have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 7. How to reproduce the results

### What you need

A Linux machine with git, Erlang/OTP 27 and rebar3. Rust is not needed here: if cargo is missing, rebar3 compile prints a warning that can be ignored. No SANC program is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout 3403439
rebar3 compile
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**Physical input. First column of numbers: decay and annihilation, the input list of [16]; second: production, from [7].**

| quantity | decay, annihilation | production |
|---|---|---|
| fine structure constant | 1/137.03599911 | 1/137 and 1/128 |
| W boson, mass | 80.403 GeV | 80.291 GeV |
| Z boson, mass and width | 91.1876 and 2.4952 GeV | 91.187 GeV |
| Fermi constant | 1.16637·10⁻⁵ GeV⁻² | not used |
| top and bottom quark | 174.2 and 4.7 GeV | 175 and 4.3 GeV |
| charm quark and tau lepton | 1.5 and 1.77699 GeV | left out |
| up, down and strange quark | 62, 83 and 215 MeV | the same |
| muon | 0.105658369 GeV | not used |
| electron | 0.51099892 MeV | the same |

The Higgs boson has 150 GeV in the decay. The mass of the W boson for the production follows from a squared sine of 0.2247.

**Numerical parameters.**

| quantity | value |
|---|---|
| points for the angle or the momentum transfer | 16, production 24 |
| points for the pair's mass | 12 in each of 7 pieces |
| option for more points | nodes |

### The commands

**All tables**

```sh
escript comparison/sanc/h_gamma.escript
```

This takes about 20 seconds on 20 processors. The same command gives the same digits. The output is stored in comparison/sanc/results/h_gamma.md.

**One part**

```sh
escript comparison/sanc/h_gamma.escript annihilation
```

The parts are amplitude, annihilation, born, decay, resonance and production.

### One result in one command

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  S = pq_h_gamma:annihilation(#{rs => 500, mh => 300.0}),
  P = pq_h_gamma:production(#{rs => 500, mh => 120.0}),
  D = pq_h_gamma:decay(#{from => 10.0}),
  io:format("~.4g fb, ~.4g fb, ~.5g GeV~n",
            [S, P, maps:get(loops, D)]),
  halt().'
```

This prints

```sh
1.614e-2 fb, 9.101 fb, 1.2993e-6 GeV
```

The first number is the cross section of the annihilation, where the paper has 1.32·10⁻² fb. The second is the production with α(0) at all vertices. The third is the width of the decay for a pair above 10 GeV, where the paper has 1.29776·10⁻⁶ GeV. Other options are the masses, alpha, to (the largest mass of the pair), nodes and flip => false, which leaves out the change of the electron's helicity.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    h_gamma.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [17].

## 8. Conclusion

The formulas of the paper are confirmed, and so are its results for the decay and for the production by an electron and a photon, within about one per cent. Its cross sections for the annihilation are not confirmed. They do not follow from the paper's own formulas, and an independent calculation supports ours. The sum of the lowest order and the loops in the decay contains a contribution that the paper does not explain. The authors' program would settle both questions.

## References

[1] D. Bardin, S. Bondarenko, L. Kalinovskaya, G. Nanava, L. Rumyantsev. The three channels of the process f₁ anti-f₁ H A → 0 in the SANC framework. Eur.Phys.J.C52:83-92,2007 (2007). <https://arxiv.org/abs/hep-ph/0702115>

[2] A. Djouadi, V. Driesen, W. Hollik, A. Kraft. The Higgs - photon - Z boson coupling revisited. Eur.Phys.J.C1:163-175,1998 (1997). <https://arxiv.org/abs/hep-ph/9701342>

[3] A. Djouadi, V. Driesen, W. Hollik, J. Rosiek. Associated Production of Higgs Bosons and a Photon in High-Energy e⁺ e⁻ Collisions. Nucl.Phys. B491 (1997) 68-102 (1996). <https://arxiv.org/abs/hep-ph/9609420>

[4] A. Abbasabadi, D. Bowser-Chao, D. A. Dicus, W. W. Repko. Higgs-photon associated production at e anti-e colliders. Phys.Rev. D52 (1995) 3919-3928 (1995). <https://arxiv.org/abs/hep-ph/9507463>

[5] A. Abbasabadi, D. Bowser-Chao, D. A. Dicus, W. W. Repko. Radiative Higgs Boson Decays H → f anti-f γ. Phys. Rev. D 55, 5647 (1997) (1996). <https://arxiv.org/abs/hep-ph/9611209>

[6] A. Abbasabadi, W. W. Repko. Higgs boson decay to μ anti-μ γ. Phys.Rev. D62 (2000) 054025 (2000). <https://arxiv.org/abs/hep-ph/0004167>

[7] E. Gabrielli, V. A. Ilyin, B. Mele. Z-gamma-Higgs vertex effects in Higgs production at future e-gamma linear colliders. Phys.Rev.D56:5945-5961,1997; Erratum-ibid.D58:119902,1998 (1997). <https://arxiv.org/abs/hep-ph/9702414>

[8] A. T. Banin, I. F. Ginzburg, I. P. Ivanov. Anomalous interactions in Higgs boson production at photon colliders. Phys. Rev. D 59, 115001 (1999) (1998). <https://arxiv.org/abs/hep-ph/9806515>

[9] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[10] D. Bardin, S. Bondarenko, L. Kalinovskaya, G. Nanava, L. Rumyantsev, W. von Schlippe. Electroweak radiative corrections to the three channels of the process f₁ anti-f₁ Z A → 0. Eur.Phys.J.C54:187-197,2008 (2007). <https://arxiv.org/abs/0710.3083>

[11] A. Denner. Techniques for the calculation of electroweak radiative corrections at the one-loop level and results for W-physics at LEP200. Fortschr. Phys. 41, 307 (1993). <https://arxiv.org/abs/0709.1075>

[12] E. Boos, V. Bunichev, M. Dubinin and others. CompHEP 4.4 - Automatic Computations from Lagrangians to Events. Nucl. Instrum. Meth. A 534, 250 (2004). <https://arxiv.org/abs/hep-ph/0403113>

[13] F. Yuasa, J. Fujimoto, T. Ishikawa and others. Automatic Computation of Cross Sections in HEP. Prog.Theor.Phys.Suppl. 138 (2000) 18-23 (2000). <https://arxiv.org/abs/hep-ph/0007053>

[14] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[15] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[16] D. Bardin, S. Bondarenko, L. Kalinovskaya, G. Nanava, L. Rumyantsev, W. von Schlippe. SANCnews: Sector ffbb. Comput.Phys.Commun.177:738-756,2007 (2005). <https://arxiv.org/abs/hep-ph/0506120>

[17] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

