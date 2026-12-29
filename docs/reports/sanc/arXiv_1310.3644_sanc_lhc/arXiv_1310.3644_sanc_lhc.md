# Electroweak corrections to W and Z production at the LHC: the tuned comparison of SANC, HORACE, WGRAD2 and ZGRAD2 recalculated

Quanterall · 2026-12-29  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

The paper arXiv:1310.3644 reviews the SANC system and shows its electroweak corrections to W and Z production at 14 TeV next to those of HORACE, WGRAD2 and ZGRAD2 in eight figures. We calculate all eight distributions with PQCF, an open library in Erlang and Rust. The total corrections agree with SANC and HORACE within 0.03 percentage points for the W boson, and with SANC within 0.02 points for the Z boson, where HORACE is about 0.1 points lower. The curves of SANC agree with ours within 0.05 points on average. ZGRAD2 differs by up to 4 points near the Z peak. The input is not printed in the paper; it is that of two workshops. The remaining ten figures, on photons from leptons, are those of an earlier paper that we compared before.

**Keywords:** SANC, HORACE, WGRAD2, ZGRAD2, Drell-Yan, W boson, Z boson, electroweak corrections, LHC, PQCF, Lean 4, reproduction

## 1. Introduction

The production of W and Z bosons with a decay into leptons is measured at the LHC to about one per cent. For the mass of the W boson the predictions must be better than that, and electroweak corrections matter. They change the distributions of the leptons near the resonance by 10 per cent and more.

The paper [1] describes the SANC system [2] and its results for these processes. It shows complete corrections of the first order from SANC and two other groups each: HORACE [3] [4] and WGRAD2 [5] for W bosons, HORACE and ZGRAD2 [6] for Z bosons. It takes them from two workshop reports [7] [8]. We compare them with a fourth, independent calculation.

## 2. What is compared

- **Compared**: the eight figures with complete corrections, for electrons and muons: the transverse mass of the lepton pair and the transverse momentum of the charged lepton for W⁺ bosons, the mass of the pair and the transverse momentum of the positive lepton for Z bosons. Each has three curves. We also compare the total numbers of the workshops.
- **Compared before**: the ten figures on photons from the final leptons, SANC against PHOTOS [9]. They have the same content as figures of [10], for which PQCF has a separate report. We checked the drawing commands of the files: nine figures are equal up to a few of several hundred coordinates, and in the tenth one curve is moved by a few units.
- **Not compared**: the program mcsanc [11] [12], which the paper describes without numbers.

## 3. Method

### The setup

The paper does not print the input. It is that of the workshops: two protons with 14 TeV, the scheme with α(0), the densities MRST2004QED [13], a fixed scale equal to the mass of the boson, and photons of the quarks absorbed in the scheme DIS. Each charged lepton has a transverse momentum above 20 GeV and a pseudorapidity below 2.5; for W bosons the missing transverse momentum is above 20 GeV, for Z bosons the mass of the pair is above 50 GeV. A photon close to a lepton is not added to it ("bare" cuts).

### The calculation

The correction has all loop diagrams of the first order and the photons of the quarks, the leptons and between them. The parts are described in PQCF's reports on [14] and other papers. For Z bosons the scheme DIS is new in this work; its kernels are those already used for W bosons. The event loops are written in Rust.

### The bins of the figures

The curves are drawn through points without the edges of the bins. We found the edges by comparison: for Z bosons a point stands at the lower edge of its bin, for W bosons at the upper edge. With another choice the steep parts of the curves disagree by several points.

## 4. Results

### Total numbers

**Z boson: lowest order in pb and correction in per cent. The published numbers are those of the second workshop.**

| leptons | quantity | PQCF | HORACE | SANC | ZGRAD2 |
|---|---|---|---|---|---|
| electrons | lowest order | 739.34 ± 0.01 | 739.34 ± 0.03 | 739.34 ± 0.00 | 737.80 ± 0.70 |
| electrons | correction | 0.508 ± 0.010 | 0.400 ± 0.010 | 0.504 ± 0.001 | 0.710 ± 0.090 |
| muons | lowest order | 739.34 ± 0.01 | 739.33 ± 0.03 | 739.34 ± 0.00 | 740.00 ± 1.00 |
| muons | correction | 3.157 ± 0.002 | 3.090 ± 0.010 | 3.153 ± 0.000 | 3.200 ± 0.200 |

**W⁺ boson: lowest order in pb and correction in per cent. The published numbers are those of the first workshop.**

| leptons | quantity | PQCF | HORACE | SANC | WGRAD2 |
|---|---|---|---|---|---|
| electrons | lowest order | 5039.21 ± 0.05 | 5039.11 ± 0.04 | 5039.21 ± 0.01 | 5039.16 ± 0.07 |
| electrons | correction | 2.015 ± 0.004 | 2.014 ± 0.002 | 1.990 ± 0.010 | 1.990 ± 0.010 |
| muons | lowest order | 5039.21 ± 0.05 | 5039.11 ± 0.04 | 5039.21 ± 0.01 | 5039.16 ± 0.07 |
| muons | correction | 3.800 ± 0.004 | 3.798 ± 0.004 | 3.775 ± 0.007 | 3.786 ± 0.003 |

- **Lowest order**: agreement within the errors, except for a difference of 0.002 per cent from HORACE for W bosons.
- **Z boson, correction**: ours agrees with SANC. For muons the error of 0.002 in the table is too small, 0.01 is realistic, see the limitations. HORACE is 0.07 to 0.1 points lower than both, much more than its error.
- **W boson, correction**: ours agrees with HORACE. SANC is about 0.02 points lower.

### All curves

**Z boson: published minus ours over all bins, in percentage points. An uncertainty of 0.03 points for the reading of the figures is included.**

| leptons | distribution | program | bins | weighted mean | its error | root mean square | mean square over the squared error |
|---|---|---|---|---|---|---|---|
| electrons | mass of the pair | HORACE | 30 | −0.106 | 0.021 | 0.39 | 2.44 |
| electrons | mass of the pair | SANC | 30 | −0.021 | 0.021 | 0.43 | 1.17 |
| electrons | mass of the pair | ZGRAD2 | 30 | −0.302 | 0.021 | 0.90 | 264.26 |
| electrons | pT of the positive lepton | HORACE | 80 | −0.116 | 0.032 | 0.68 | 1.72 |
| electrons | pT of the positive lepton | SANC | 80 | −0.048 | 0.032 | 0.68 | 1.45 |
| electrons | pT of the positive lepton | ZGRAD2 | 80 | 0.324 | 0.032 | 1.05 | 21.28 |
| muons | mass of the pair | HORACE | 30 | −0.057 | 0.015 | 0.25 | 2.25 |
| muons | mass of the pair | SANC | 30 | 0.001 | 0.015 | 0.19 | 0.90 |
| muons | mass of the pair | ZGRAD2 | 30 | −0.450 | 0.015 | 0.62 | 227.69 |
| muons | pT of the positive lepton | HORACE | 80 | −0.076 | 0.017 | 0.32 | 1.16 |
| muons | pT of the positive lepton | SANC | 80 | −0.023 | 0.017 | 0.32 | 0.85 |
| muons | pT of the positive lepton | ZGRAD2 | 80 | 0.208 | 0.017 | 0.64 | 21.31 |

**The same for the W boson.**

| leptons | distribution | program | bins | weighted mean | its error | root mean square | mean square over the squared error |
|---|---|---|---|---|---|---|---|
| electrons | transverse mass | HORACE | 74 | 0.012 | 0.016 | 0.50 | 1.83 |
| electrons | transverse mass | SANC | 74 | −0.028 | 0.016 | 0.75 | 3.13 |
| electrons | transverse mass | WGRAD2 | 74 | 0.039 | 0.016 | 0.66 | 3.55 |
| electrons | pT of the charged lepton | HORACE | 119 | −0.023 | 0.018 | 0.38 | 1.54 |
| electrons | pT of the charged lepton | SANC | 119 | −0.044 | 0.018 | 0.43 | 1.67 |
| electrons | pT of the charged lepton | WGRAD2 | 119 | −0.017 | 0.018 | 0.45 | 2.27 |
| muons | transverse mass | HORACE | 74 | 0.008 | 0.011 | 0.35 | 2.28 |
| muons | transverse mass | SANC | 74 | −0.027 | 0.011 | 0.55 | 5.36 |
| muons | transverse mass | WGRAD2 | 74 | 0.024 | 0.011 | 0.36 | 2.67 |
| muons | pT of the charged lepton | HORACE | 119 | −0.007 | 0.013 | 0.29 | 1.40 |
| muons | pT of the charged lepton | SANC | 119 | −0.030 | 0.013 | 0.32 | 1.64 |
| muons | pT of the charged lepton | WGRAD2 | 119 | −0.005 | 0.013 | 0.28 | 1.58 |

The last column would be about 1 to 1.4 if all differences were statistical. In three repeats with other starts of the random numbers it changes by up to a factor of three. For Z bosons this is so for SANC, and nearly so for HORACE. The curves of the W boson have visible fluctuations of their own at high transverse mass, whose size the paper does not give; they are not in our errors.

The weighted means for HORACE and SANC are stable in the repeats, within 0.07 points. Those for ZGRAD2 are not: for the mass of electron pairs we found −0.30, −0.57, −0.36 and −0.96. The difference from ZGRAD2 changes from bin to bin, and the mean depends on the weights, which come from the errors. These four means and their errors should not be used.

ZGRAD2 is different: at the Z peak its correction does not follow the others. Between 85 and 90 GeV it is 3.8 points below SANC and ours for electrons and 2.5 points for muons. Far from the peak it is close again.

### Distributions of the Z boson

**Mass of the electron pair: correction in per cent.**

| from, GeV | to | PQCF | error | HORACE | SANC | ZGRAD2 |
|---|---|---|---|---|---|---|
| 50.00 | 55.00 | 2.91 | 0.18 | 3.04 | 3.04 | 3.48 |
| 55.00 | 60.00 | 10.40 | 0.15 | 10.21 | 10.21 | 10.59 |
| 60.00 | 65.00 | 54.93 | 0.16 | 54.99 | 55.05 | 54.88 |
| 65.00 | 70.00 | 113.18 | 0.23 | 113.51 | 113.45 | 112.91 |
| 70.00 | 75.00 | 158.44 | 0.35 | 158.34 | 158.34 | 157.31 |
| 75.00 | 80.00 | 174.09 | 0.21 | 174.14 | 174.41 | 174.08 |
| 80.00 | 85.00 | 141.49 | 0.06 | 141.46 | 141.46 | 140.92 |
| 85.00 | 90.00 | 38.61 | 0.04 | 38.33 | 38.60 | 34.80 |
| 90.00 | 95.00 | −23.52 | 0.01 | −23.61 | −23.55 | −23.12 |
| 95.00 | 100.00 | −21.51 | 0.04 | −21.55 | −21.49 | −19.81 |
| 100.00 | 105.00 | −15.98 | 0.19 | −16.17 | −16.06 | −16.17 |
| 105.00 | 110.00 | −13.25 | 0.17 | −13.19 | −13.08 | −12.53 |
| 110.00 | 115.00 | −11.39 | 0.35 | −11.23 | −11.18 | −10.58 |
| 115.00 | 120.00 | −9.58 | 0.27 | −9.55 | −9.55 | −9.01 |
| 120.00 | 125.00 | −8.45 | 0.44 | −8.68 | −8.57 | −8.03 |
| 125.00 | 130.00 | −7.54 | 0.36 | −7.81 | −7.97 | −7.49 |
| 130.00 | 135.00 | −7.05 | 0.48 | −7.11 | −7.00 | −7.11 |
| 135.00 | 140.00 | −6.68 | 0.48 | −6.67 | −6.51 | −6.24 |
| 140.00 | 145.00 | −5.83 | 0.33 | −5.97 | −6.18 | −6.18 |
| 145.00 | 150.00 | −6.02 | 0.74 | −5.37 | −5.80 | −5.53 |
| 150.00 | 155.00 | −4.66 | 0.47 | −5.48 | −5.59 | −4.99 |
| 155.00 | 160.00 | −5.39 | 0.65 | −5.37 | −4.72 | −4.88 |

**Mass of the muon pair: correction in per cent.**

| from, GeV | to | PQCF | error | HORACE | SANC | ZGRAD2 |
|---|---|---|---|---|---|---|
| 50.00 | 55.00 | 8.30 | 0.14 | 8.39 | 8.39 | 8.60 |
| 55.00 | 60.00 | 13.49 | 0.12 | 13.40 | 13.43 | 13.69 |
| 60.00 | 65.00 | 36.81 | 0.18 | 36.82 | 36.88 | 36.61 |
| 65.00 | 70.00 | 66.20 | 0.14 | 66.22 | 66.25 | 65.89 |
| 70.00 | 75.00 | 89.29 | 0.13 | 89.22 | 89.25 | 88.81 |
| 75.00 | 80.00 | 97.12 | 0.06 | 97.10 | 97.22 | 96.89 |
| 80.00 | 85.00 | 79.19 | 0.05 | 79.28 | 79.25 | 78.80 |
| 85.00 | 90.00 | 23.72 | 0.02 | 23.55 | 23.70 | 21.21 |
| 90.00 | 95.00 | −9.97 | 0.01 | −10.02 | −9.96 | −10.44 |
| 95.00 | 100.00 | −9.08 | 0.01 | −9.13 | −9.10 | −8.13 |
| 100.00 | 105.00 | −6.24 | 0.07 | −6.35 | −6.26 | −7.54 |
| 105.00 | 110.00 | −4.79 | 0.08 | −4.69 | −4.69 | −5.05 |
| 110.00 | 115.00 | −3.68 | 0.15 | −3.63 | −3.60 | −3.66 |
| 115.00 | 120.00 | −2.71 | 0.15 | −2.68 | −2.83 | −2.53 |
| 120.00 | 125.00 | −2.25 | 0.09 | −2.32 | −2.21 | −1.79 |
| 125.00 | 130.00 | −1.59 | 0.21 | −1.76 | −1.76 | −1.47 |
| 130.00 | 135.00 | −1.29 | 0.19 | −1.35 | −1.32 | −1.14 |
| 135.00 | 140.00 | −1.24 | 0.16 | −1.02 | −0.93 | −0.64 |
| 140.00 | 145.00 | −0.88 | 0.23 | −0.52 | −0.76 | −1.14 |
| 145.00 | 150.00 | −0.77 | 0.37 | −0.16 | −0.43 | −0.67 |
| 150.00 | 155.00 | 0.06 | 0.15 | −0.28 | −0.31 | −0.40 |
| 155.00 | 160.00 | −0.08 | 0.22 | −0.22 | −0.01 | −0.13 |

**Transverse momentum of the positive muon, every fourth bin: correction in per cent.**

| from, GeV | to | PQCF | error | HORACE | SANC | ZGRAD2 |
|---|---|---|---|---|---|---|
| 20.00 | 20.50 | 2.62 | 0.13 | 2.55 | 2.48 | 4.45 |
| 22.00 | 22.50 | 8.08 | 0.37 | 8.64 | 8.67 | 8.48 |
| 24.00 | 24.50 | 8.60 | 0.15 | 8.81 | 8.97 | 8.88 |
| 26.00 | 26.50 | 8.98 | 0.17 | 8.58 | 8.54 | 8.05 |
| 28.00 | 28.50 | 8.55 | 0.22 | 8.34 | 8.50 | 8.51 |
| 30.00 | 30.50 | 8.14 | 0.30 | 8.33 | 8.19 | 8.06 |
| 32.00 | 32.50 | 7.77 | 0.25 | 7.76 | 7.77 | 7.27 |
| 34.00 | 34.50 | 7.22 | 0.20 | 7.07 | 7.27 | 7.70 |
| 36.00 | 36.50 | 6.87 | 0.18 | 6.56 | 6.66 | 6.41 |
| 38.00 | 38.50 | 6.04 | 0.21 | 5.90 | 5.92 | 5.56 |
| 40.00 | 40.50 | 4.88 | 0.11 | 4.82 | 4.90 | 4.98 |
| 42.00 | 42.50 | 3.19 | 0.17 | 3.19 | 3.22 | 3.05 |
| 44.00 | 44.50 | −0.67 | 0.06 | −0.81 | −0.72 | −1.26 |
| 46.00 | 46.50 | −7.29 | 0.05 | −7.30 | −7.37 | −5.83 |
| 48.00 | 48.50 | −2.41 | 0.43 | −2.60 | −2.71 | −2.26 |
| 50.00 | 50.50 | −0.70 | 0.55 | −0.91 | −0.66 | −0.46 |
| 52.00 | 52.50 | 0.54 | 0.66 | 0.44 | 0.40 | 0.24 |
| 54.00 | 54.50 | 0.48 | 0.56 | 1.19 | 1.06 | 1.16 |
| 56.00 | 56.50 | 2.42 | 0.98 | 1.47 | 1.51 | 2.11 |
| 58.00 | 58.50 | 1.32 | 0.55 | 1.71 | 1.93 | 2.29 |

The largest correction, 174 per cent, comes from electron pairs that were made at the peak and lost energy to a photon.

### Distributions of the W boson

**Transverse mass of the positron and the neutrino, every third bin: correction in per cent.**

| from, GeV | to | PQCF | error | HORACE | SANC | WGRAD2 |
|---|---|---|---|---|---|---|
| 50.00 | 52.00 | 5.00 | 0.09 | 5.08 | 5.05 | 5.05 |
| 56.00 | 58.00 | 7.56 | 0.10 | 7.53 | 7.44 | 7.57 |
| 62.00 | 64.00 | 7.00 | 0.07 | 6.96 | 6.93 | 6.96 |
| 68.00 | 70.00 | 5.77 | 0.08 | 5.71 | 5.76 | 5.78 |
| 74.00 | 76.00 | 2.93 | 0.04 | 2.88 | 2.88 | 2.79 |
| 80.00 | 82.00 | −10.47 | 0.03 | −10.42 | −10.46 | −10.16 |
| 86.00 | 88.00 | −5.02 | 0.17 | −5.36 | −5.25 | −4.76 |
| 92.00 | 94.00 | −3.40 | 0.21 | −3.40 | −3.55 | −3.26 |
| 98.00 | 100.00 | −2.84 | 0.34 | −2.65 | −2.78 | −2.21 |
| 104.00 | 106.00 | −1.94 | 0.26 | −1.78 | −2.21 | −1.65 |
| 110.00 | 112.00 | −1.77 | 0.33 | −1.92 | −2.30 | −1.86 |
| 116.00 | 118.00 | −1.97 | 0.33 | −1.88 | −1.56 | −1.73 |
| 122.00 | 124.00 | −1.23 | 0.35 | −1.52 | −1.71 | −2.01 |
| 128.00 | 130.00 | −1.45 | 0.47 | −1.43 | −0.91 | −1.11 |
| 134.00 | 136.00 | −1.31 | 0.50 | −1.03 | −0.64 | −0.87 |
| 140.00 | 142.00 | −1.52 | 0.33 | −1.43 | −2.21 | −1.53 |
| 146.00 | 148.00 | −0.89 | 0.56 | −2.50 | −2.19 | −1.54 |

**Transverse mass of the muon and the neutrino, every third bin: correction in per cent.**

| from, GeV | to | PQCF | error | HORACE | SANC | WGRAD2 |
|---|---|---|---|---|---|---|
| 50.00 | 52.00 | 5.45 | 0.05 | 5.45 | 5.40 | 5.42 |
| 56.00 | 58.00 | 6.60 | 0.07 | 6.61 | 6.57 | 6.58 |
| 62.00 | 64.00 | 6.26 | 0.04 | 6.31 | 6.29 | 6.30 |
| 68.00 | 70.00 | 5.67 | 0.05 | 5.68 | 5.69 | 5.67 |
| 74.00 | 76.00 | 4.32 | 0.04 | 4.25 | 4.24 | 4.24 |
| 80.00 | 82.00 | −2.64 | 0.02 | −2.61 | −2.64 | −2.52 |
| 86.00 | 88.00 | −0.19 | 0.12 | −0.20 | −0.11 | 0.04 |
| 92.00 | 94.00 | 0.78 | 0.16 | 0.64 | 0.64 | 0.87 |
| 98.00 | 100.00 | 1.00 | 0.26 | 0.99 | 0.83 | 1.17 |
| 104.00 | 106.00 | 0.79 | 0.22 | 1.51 | 1.33 | 1.32 |
| 110.00 | 112.00 | 1.16 | 0.20 | 1.25 | 0.82 | 1.12 |
| 116.00 | 118.00 | 1.28 | 0.32 | 0.94 | 1.33 | 1.30 |
| 122.00 | 124.00 | 1.80 | 0.23 | 1.26 | 0.96 | 1.35 |
| 128.00 | 130.00 | 0.94 | 0.30 | 1.31 | 1.81 | 1.38 |
| 134.00 | 136.00 | 1.20 | 0.18 | 1.42 | 1.80 | 1.11 |
| 140.00 | 142.00 | 1.11 | 0.25 | 1.22 | 0.34 | 1.00 |
| 146.00 | 148.00 | 0.81 | 0.23 | 0.10 | 0.34 | 0.57 |

**Transverse momentum of the muon, every seventh bin: correction in per cent.**

| from, GeV | to | PQCF | error | HORACE | SANC | WGRAD2 |
|---|---|---|---|---|---|---|
| 20.00 | 20.25 | 7.66 | 0.54 | 6.69 | 6.65 | 6.89 |
| 21.75 | 22.00 | 7.65 | 0.24 | 7.69 | 7.56 | 7.68 |
| 23.50 | 23.75 | 7.76 | 0.16 | 7.36 | 7.39 | 7.40 |
| 25.25 | 25.50 | 7.18 | 0.16 | 7.18 | 7.06 | 7.08 |
| 27.00 | 27.25 | 6.87 | 0.12 | 6.80 | 6.82 | 6.76 |
| 28.75 | 29.00 | 6.29 | 0.18 | 6.39 | 6.31 | 6.36 |
| 30.50 | 30.75 | 5.84 | 0.16 | 6.03 | 6.01 | 5.93 |
| 32.25 | 32.50 | 5.38 | 0.16 | 5.54 | 5.57 | 5.54 |
| 34.00 | 34.25 | 4.89 | 0.14 | 4.97 | 4.95 | 4.95 |
| 35.75 | 36.00 | 4.47 | 0.10 | 4.25 | 4.22 | 4.18 |
| 37.50 | 37.75 | 2.98 | 0.13 | 2.92 | 2.92 | 2.85 |
| 39.25 | 39.50 | −0.65 | 0.04 | −0.71 | −0.72 | −0.75 |
| 41.00 | 41.25 | −2.73 | 0.15 | −3.05 | −3.06 | −2.90 |
| 42.75 | 43.00 | −0.72 | 0.19 | −0.29 | −0.57 | −0.26 |
| 44.50 | 44.75 | 0.47 | 0.27 | 0.74 | 0.46 | 0.80 |
| 46.25 | 46.50 | 0.99 | 0.39 | 1.33 | 1.37 | 1.41 |
| 48.00 | 48.25 | 1.25 | 0.42 | 1.57 | 0.86 | 1.67 |

The stored output has all bins, also for electrons.

## 5. How the calculation is checked

- The lowest order and the corrections agree with numbers of three other groups, as shown above.
- The photons absorbed in the densities do not change the number of quarks, in both schemes; this is a unit test.
- The parts of the calculation have their own tests: a cut between soft and hard photons that drops out, the independence of the quark's mass, and comparisons with other published numbers.
- Lean 4, a proof assistant [15], checks four statements [16]: the greatest angle that the cut on the transverse momentum allows, its value at the least mass, the change of the correction with the scheme of the coupling, and the correction of joined bins. It does not certify the loop diagrams or the integration.

## 6. Limitations

- The errors come from the scatter of 8 random shifts, and can be too small. We tested this for the Z boson and muons with other starts of the random numbers. Three runs with 2 000 000 points give 3.157, 3.155 and 3.157 %, but three with 3 000 000 points give 3.167, 3.160 and 3.146 %, with quoted errors of 0.004 to 0.007. We therefore take 0.01 as the error of 3.157 %. The complete calculation was repeated three times with other starts. For the Z boson and electrons the four runs give 0.508 to 0.519 %, for the W boson 2.007 to 2.018 % (electrons) and 3.795 to 3.800 % (muons). SANC is lower for the W boson in all four runs, by 0.017 to 0.028 points; this is two to four times the error that SANC gives.
- The published curves are read from figures. None of the other programs was run.
- The positions of the bins are inferred from the comparison, not taken from the paper.
- For Z bosons b quarks are treated like light quarks in the loops; their share is small.
- The figures with recombined photons in the workshops are not calculated.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 7. How to reproduce the results

### What you need

A Linux machine with git, curl, Erlang/OTP 27, rebar3 and Rust (cargo); rebar3 compile builds the Rust library. The parton densities are a file from the LHAPDF server [17]; it is not part of our repository.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout 3719200
rebar3 compile
curl -LO https://lhapdfsets.web.cern.ch/current/MRST2004qed_proton.tar.gz
tar xzf MRST2004qed_proton.tar.gz
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**Physical input.**

| quantity | value |
|---|---|
| energy | two protons, 14 TeV in all |
| Fermi constant, fine structure constant | 1.16637/100 000 GeV⁻², 1/137.03599911 |
| W and Z boson, mass | 80.37399 and 91.1876 GeV |
| Z boson, width | 2.4924 GeV |
| Higgs boson and top quark, mass | 115 and 174 GeV |
| other quarks, mass | b 4.6, c 1.2, s 0.15, u 0.06983, d 0.06984 GeV |
| electron and muon, mass | 0.51099892 MeV and 0.105658369 GeV |
| parton densities | MRST2004qed_proton, member 0 |
| scale | mass of the W or Z boson |

**Numerical parameters.**

| quantity | value |
|---|---|
| points for each shift | 2 000 000 |
| random shifts | 8, fixed seed |

### The commands

**All results**

```sh
P=MRST2004qed_proton/MRST2004qed_proton_0000.dat
escript comparison/sanc/sanc_lhc.escript $P
```

This took about 20 minutes on a busy computer with 20 cores. The random numbers have a fixed seed, so the digits are the same in every run. The output is stored in comparison/sanc/results/sanc_lhc.md.

**One part**

```sh
escript comparison/sanc/sanc_lhc.escript $P z
escript comparison/sanc/sanc_lhc.escript $P w 200000
```

The number after the part is that of the points for each shift. A further number, for example 1001, gives other starts of the random numbers; without it the start is 1. Neighbouring numbers share starts and should not be combined. Short runs are only a rough test, and the error that a single one quotes can be too small. For the Z boson and muons, twelve independent runs with 100 000 points scatter by 0.08 percentage points around a mean of 3.18(2) %, and one of three runs with 400 000 points gave 3.03(1) %.

### One result in one command

This is the lowest order for Z bosons, with tables of zeros in place of the loops. It takes a few seconds.

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  N = lists:duplicate(2, lists:duplicate(4, [0.0, 0.0])),
  R = pq_dy_z:run(#{energy => 14000.0, beams => pp, mass => 50.0,
    pdf => "MRST2004qed_proton/MRST2004qed_proton_0000.dat",
    pt => {20.0, 20.0}, eta => {2.5, 2.5}, scale => 91.1876,
    gf => 1.16637e-5, mw => 80.37399, mz => 91.1876, gz => 2.4924,
    alpha0 => 1 / 137.03599911, ml => 0.105658369, factorization => dis,
    points => 100000, tables => {[3.0, 5.0, 7.0, 9.6], N, N}}),
  #{alpha := #{born := {B, E}}} = R,
  io:format("~.2f +- ~.2f pb~n", [B, E]), halt().'
```

This prints

```sh
739.29 +- 0.08 pb
```

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    sanc_lhc.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [18].

## 8. Conclusion

An independent calculation confirms the corrections of SANC for W and Z bosons at the LHC, in total numbers and in all eight distributions. The small differences between the groups that the figures hide can now be assigned: for the Z boson we support SANC against HORACE by 0.1 points, for the W boson HORACE against SANC by about 0.02 points, and the correction of ZGRAD2 near the Z peak agrees with none of the others.

## References

[1] R. Sadykov, A. Arbuzov, D. Bardin and others. SANC system and its applications for LHC. (2013). <https://arxiv.org/abs/1310.3644>

[2] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[3] C. M. Carloni Calame, G. Montagna, O. Nicrosini, A. Vicini. Precision electroweak calculation of the charged current Drell-Yan process. JHEP 0612, 016 (2006). <https://arxiv.org/abs/hep-ph/0609170>

[4] C. M. C. Calame, G. Montagna, O. Nicrosini, A. Vicini. Precision electroweak calculation of the production of a high transverse-momentum lepton pair at hadron colliders. JHEP 0710:109,2007 (2007). <https://arxiv.org/abs/0710.1722>

[5] U. Baur, S. Keller, D. Wackeroth. Electroweak Radiative Corrections to W Boson Production in Hadronic Collisions. Phys.Rev. D59 (1999) 013002 (1998). <https://arxiv.org/abs/hep-ph/9807417>

[6] U. Baur, O. Brein, W. Hollik, C. Schappacher, D. Wackeroth. Electroweak Radiative Corrections to Neutral-Current Drell-Yan Processes at Hadron Colliders. Phys.Rev.D65:033007,2002 (2001). <https://arxiv.org/abs/hep-ph/0108274>

[7] C. E. Gerber, P. Murat, T. M. P. Tait and others. Tevatron-for-LHC Report: Top and Electroweak Physics. (2007). <https://arxiv.org/abs/0705.3251>

[8] C. Buttar, J. D'Hondt, M. Kramer and others. Standard Model Handles and Candles Working Group: Tools and Jets Summary Report (2008). <https://arxiv.org/abs/0803.0678>

[9] N. Davidson, T. Przedzinski, Z. Was. PHOTOS Interface in C++; Technical and Physics Documentation. (2010). <https://arxiv.org/abs/1011.0937>

[10] A. B. Arbuzov, R. R. Sadykov, Z. Was. QED Bremsstrahlung in decays of electroweak bosons. (2012). <https://arxiv.org/abs/1212.6783>

[11] D. Bardin, S. Bondarenko, P. Christova and others. SANC integrator in the progress: QCD and EW contributions. (2012). <https://arxiv.org/abs/1207.4400>

[12] S. G. Bondarenko, A. A. Sapronov. NLO EW and QCD proton-proton cross section calculations with mcsanc-v1.01. Comput.Phys.Commun. 184 (2013) 2343-2350 (2013). <https://arxiv.org/abs/1301.3687>

[13] A. D. Martin, R. G. Roberts, W. J. Stirling, R. S. Thorne. Parton distributions incorporating QED contributions. Eur.Phys.J.C39:155-161,2005 (2004). <https://arxiv.org/abs/hep-ph/0411040>

[14] A. Andonov, A. Arbuzov, D. Bardin and others. Standard SANC Modules. Comput. Phys. Commun. 181, 305 (2010). <https://arxiv.org/abs/0812.4207>

[15] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[16] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[17] A. Buckley, J. Ferrando, S. Lloyd and others. LHAPDF6: parton density access in the LHC precision era. (2014). <https://arxiv.org/abs/1412.7420>

[18] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

