# Additional lepton pairs in Z boson decays: PHOTOS, SANC and KORALW recalculated

Quanterall · 2026-12-29  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

The paper arXiv:1706.05571 compares two programs, PHOTOS and SANC, for an additional lepton pair in Z → l⁻l⁺ at the LHC. They differ by a factor of about 1.5 to 2.2 at the maximum of the correction. We recalculate its formulas, curves and spectra with PQCF. The formula of the paper is the exact integral of its approximate matrix element. It gives the curves of PHOTOS within 0.03 percentage points on average, and 7 to 8 per cent more in the sum below the Z peak. SANC's curves follow from leading logarithms within about 1 per cent in the sum, except the curve for electron pairs from muons, which is a quarter lower and not explained. We also calculate the exact decay of a Z boson into four leptons, with all masses. It agrees with the spectra of KORALW in the paper, mostly within 1 to 3 per cent. Applied to the mass spectrum, the exact matrix element gives a correction close to that of PHOTOS and far from that of SANC. The paper had named such a test as an open task.

**Keywords:** SANC, PHOTOS, KORALW, Drell-Yan, Z boson, lepton pairs, final-state radiation, PQCF, Lean 4, reproduction

## 1. Introduction

When a Z boson decays into two leptons, one of them can radiate a virtual photon that becomes a second lepton pair. The process takes energy from the first pair and changes its mass spectrum by up to about one per cent. The mass of the W boson and the weak mixing angle are measured so precisely that this matters.

The paper [1] adds such pairs to the generator PHOTOS [2] [3] and compares them with SANC [4] [5] and with KORALW [6]. The formulas and the method are explained further in [7]. We recalculate all three.

## 2. What is compared

- **Compared**: the four figures with corrections from PHOTOS and SANC, the paper's own semi-analytic points for two formulas, the two figures for pairs below 1 GeV, and the six figures with spectra from KORALW and PHOTOS. All values are read from the coordinates in the figure files; the paper has no tables.
- **Not compared**: the two figures of the singlet channel, whose normalization is not given, and the four figures with ratios for a narrow peak, which are equal to one within their statistical errors.

## 3. Method

### The correction

Let f(s) be the spectrum of the squared mass of the first pair at the lowest order, and k(s, Q) the probability that a pair of squared mass s radiates and keeps the squared mass Q. Virtual pairs are assumed to restore the total rate, as in the paper. The relative correction is then

δ(Q) = ∑ f(s) k(s, Q) / f(Q) − P(Q),

where the sum stands for the integral over s and P(Q) is the whole probability of a radiation at Q.

The spectrum is that of p p → γ, Z → l⁻l⁺ at 14 TeV up to 200 GeV, the range that the paper prints for its generator PYTHIA [8]. We use the densities NNPDF2.3 [9].

### Three forms of the probability

- **Final state**: the paper's main formula, equation (BFactor) in its source. The matrix element is simplified to a product, the phase space is exact.
- **Initial state**: an older formula, which the paper takes over for comparison. It has the kinematics of a pair that is radiated before the Z boson is made.
- **Leading logarithms**: the formula of SANC, from [10] [11]: for both leptons together l² (2/3 P + R) with l = α (L − 1) / (2π) and L = log(s / m²).

### The exact decay

For Z → l⁻l⁺f⁻f⁺ we calculate the amplitudes of all diagrams with one virtual photon, with all masses: either pair can radiate the other, and for four equal leptons the exchange is included. The event loop is written in Rust. The same loop can use the simplified matrix element, which checks the paper's formula.

## 4. Results

### The formula of the paper

With a Z boson of 91.1876 GeV the formula gives the same total probability as our integration of the simplified matrix element over the exact phase space. The unit tests require agreement within five statistical errors plus 0.1 per cent, for all four combinations of electrons and muons, also with a limit of 1 GeV for the energy of the pair.

### Corrections to the mass spectrum

**Electron pairs in Z → e⁻e⁺, δ in per cent. The columns PHOTOS and SANC are the figures, all others are ours.**

| M, GeV | final state | PHOTOS | initial state | leading logarithms | SANC | exact matrix element |
|---|---|---|---|---|---|---|
| 52.5 | 0.165 | 0.120 | 0.458 | 0.779 | 0.684 | 0.234 |
| 55.5 | 0.252 | 0.214 | 0.616 | 0.908 | 0.831 | 0.330 |
| 60.5 | 0.454 | 0.401 | 0.932 | 1.158 | 1.099 | 0.538 |
| 65.5 | 0.719 | 0.688 | 1.271 | 1.434 | 1.399 | 0.794 |
| 70.5 | 0.988 | 0.906 | 1.526 | 1.675 | 1.683 | 1.036 |
| 75.5 | 1.131 | 1.083 | 1.538 | 1.758 | 1.792 | 1.144 |
| 80.5 | 0.998 | 0.962 | 1.196 | 1.541 | 1.588 | 0.987 |
| 85.5 | 0.529 | 0.515 | 0.538 | 0.916 | 0.947 | 0.513 |
| 88.5 | 0.130 | 0.122 | 0.077 | 0.318 | 0.307 | 0.116 |
| 90.5 | −0.113 | −0.113 | −0.182 | −0.159 | −0.190 | −0.126 |
| 92.5 | −0.171 | −0.171 | −0.241 | −0.324 | – | −0.184 |
| 95.5 | −0.144 | −0.142 | −0.213 | −0.260 | −0.273 | −0.157 |
| 100.5 | −0.116 | −0.119 | −0.181 | −0.201 | −0.211 | −0.129 |
| 110.5 | −0.089 | −0.103 | −0.150 | −0.149 | −0.157 | −0.102 |

**Muon pairs in Z → e⁻e⁺, δ in per cent. The table for Z → μ⁻μ⁺ is almost the same and is in the stored output.**

| M, GeV | final state | PHOTOS | initial state | leading logarithms | SANC | exact matrix element |
|---|---|---|---|---|---|---|
| 52.5 | 0.048 | 0.035 | 0.120 | 0.229 | 0.203 | 0.059 |
| 55.5 | 0.070 | 0.059 | 0.158 | 0.267 | 0.244 | 0.081 |
| 60.5 | 0.120 | 0.102 | 0.231 | 0.339 | 0.321 | 0.129 |
| 65.5 | 0.181 | 0.183 | 0.303 | 0.420 | 0.408 | 0.185 |
| 70.5 | 0.234 | 0.211 | 0.347 | 0.489 | 0.490 | 0.232 |
| 75.5 | 0.249 | 0.238 | 0.328 | 0.513 | 0.527 | 0.242 |
| 80.5 | 0.196 | 0.188 | 0.229 | 0.450 | 0.463 | 0.189 |
| 85.5 | 0.080 | 0.079 | 0.077 | 0.268 | 0.276 | 0.076 |
| 88.5 | 0.005 | 0.006 | −0.008 | 0.093 | 0.089 | 0.003 |
| 90.5 | −0.025 | −0.024 | −0.041 | −0.046 | −0.056 | −0.027 |
| 92.5 | −0.029 | −0.029 | −0.044 | −0.095 | −0.097 | −0.030 |
| 95.5 | −0.026 | −0.025 | −0.042 | −0.076 | −0.080 | −0.028 |
| 100.5 | −0.023 | −0.021 | −0.038 | −0.059 | −0.061 | −0.024 |
| 110.5 | −0.019 | −0.021 | −0.033 | −0.044 | −0.047 | −0.021 |

**Electron pairs in Z → μ⁻μ⁺, δ in per cent.**

| M, GeV | final state | PHOTOS | initial state | leading logarithms | SANC | exact matrix element |
|---|---|---|---|---|---|---|
| 52.5 | 0.123 | 0.106 | 0.375 | 0.779 | 0.519 | 0.186 |
| 55.5 | 0.191 | 0.157 | 0.505 | 0.908 | 0.621 | 0.263 |
| 60.5 | 0.352 | 0.307 | 0.769 | 1.158 | 0.825 | 0.433 |
| 65.5 | 0.570 | 0.553 | 1.058 | 1.434 | 1.052 | 0.647 |
| 70.5 | 0.801 | 0.725 | 1.283 | 1.675 | 1.270 | 0.857 |
| 75.5 | 0.940 | 0.887 | 1.312 | 1.758 | 1.341 | 0.965 |
| 80.5 | 0.856 | 0.810 | 1.043 | 1.541 | 1.201 | 0.854 |
| 85.5 | 0.477 | 0.461 | 0.492 | 0.916 | 0.712 | 0.465 |
| 88.5 | 0.131 | 0.124 | 0.086 | 0.318 | 0.239 | 0.119 |
| 90.5 | −0.094 | −0.096 | −0.154 | −0.159 | −0.136 | −0.105 |
| 92.5 | −0.150 | −0.150 | −0.211 | −0.324 | −0.260 | −0.161 |
| 95.5 | −0.125 | −0.125 | −0.184 | −0.260 | −0.211 | −0.136 |
| 100.5 | −0.099 | −0.117 | −0.156 | −0.201 | −0.165 | −0.111 |
| 110.5 | −0.075 | −0.075 | −0.129 | −0.149 | −0.129 | −0.087 |

**Ours minus published over all bins of 1 GeV from 50 to 120 GeV, in percentage points. The last column divides the sums over the bins from 50 to 88 GeV.**

| emitting | emitted | ours | published | mean difference | mean absolute difference | sum of ours / published, 50 to 88 GeV |
|---|---|---|---|---|---|---|
| e⁻e⁺ | e⁻e⁺ | final state | PHOTOS | 0.0253 | 0.0289 | 1.070 |
| e⁻e⁺ | e⁻e⁺ | exact matrix element | PHOTOS | 0.0414 | 0.0528 | 1.135 |
| e⁻e⁺ | e⁻e⁺ | leading logarithms | SANC | 0.0137 | 0.0309 | 1.013 |
| e⁻e⁺ | e⁻e⁺ | final state | own points | 0.0290 | 0.0290 | 1.050 |
| e⁻e⁺ | e⁻e⁺ | initial state | own points | 0.0311 | 0.0314 | 1.041 |
| e⁻e⁺ | μ⁻μ⁺ | final state | PHOTOS | 0.0056 | 0.0085 | 1.076 |
| e⁻e⁺ | μ⁻μ⁺ | exact matrix element | PHOTOS | 0.0052 | 0.0097 | 1.083 |
| e⁻e⁺ | μ⁻μ⁺ | leading logarithms | SANC | 0.0037 | 0.0089 | 1.011 |
| μ⁻μ⁺ | e⁻e⁺ | final state | PHOTOS | 0.0205 | 0.0259 | 1.074 |
| μ⁻μ⁺ | e⁻e⁺ | exact matrix element | PHOTOS | 0.0391 | 0.0515 | 1.158 |
| μ⁻μ⁺ | e⁻e⁺ | leading logarithms | SANC | 0.1651 | 0.1956 | 1.344 |
| μ⁻μ⁺ | e⁻e⁺ | final state | own points | 0.0313 | 0.0313 | 1.059 |
| μ⁻μ⁺ | e⁻e⁺ | initial state | own points | 0.0282 | 0.0282 | 1.046 |
| μ⁻μ⁺ | μ⁻μ⁺ | final state | PHOTOS | 0.0061 | 0.0083 | 1.077 |
| μ⁻μ⁺ | μ⁻μ⁺ | exact matrix element | PHOTOS | 0.0059 | 0.0097 | 1.086 |
| μ⁻μ⁺ | μ⁻μ⁺ | leading logarithms | SANC | 0.0038 | 0.0089 | 1.012 |

- **PHOTOS**: the paper's formula gives its curves. Ours are 7 to 8 per cent higher in the sum below the peak, and 4 to 6 per cent higher than the paper's own points for the same formulas. The relative difference is greatest at small masses, where the result depends on the spectrum. The paper used events of PYTHIA, whose densities it does not name. With NNPDF4.0 our curve changes by at most 0.013 points, so the densities alone do not explain the difference.
- **SANC**: three of the four curves follow from the leading logarithms within 1.3 per cent in the sum. For this the mass before the radiation must be the scale of the logarithm, as [5] says, and the mass m must be that of the radiated leptons.
- **Electron pairs from muons**: here SANC's curve is 0.75 to 0.82 of its curve for electron pairs from electrons. The printed formula has only one mass. With the electron's mass the two curves would be equal, with the muon's mass the ratio would be about 0.29. We did not find the rule that SANC used.
- **Exact matrix element**: its correction is within about 0.1 points of the paper's formula everywhere and equal to it near the maximum. The curves of SANC and of the formula for the initial state are much higher. This supports PHOTOS for pairs from the final state.

### Pairs below one GeV

**Electron pairs of less than 1 GeV in Z → e⁻e⁺, δ in 0.001 per cent.**

| M, GeV | ours | PHOTOS |
|---|---|---|
| 77.7–79.8 | 3.80 | 3.38 |
| 79.8–81.8 | 5.09 | 4.41 |
| 81.9–83.8 | 6.94 | 8.15 |
| 83.9–85.7 | 9.73 | 10.06 |
| 85.8–87.6 | 14.81 | 14.86 |
| 87.7–89.5 | 25.15 | 25.51 |
| 89.6–91.3 | 9.74 | 8.08 |
| 91.4–93.1 | −17.67 | −17.70 |
| 93.2–94.9 | −14.74 | −14.22 |
| 94.9–96.6 | −10.67 | −10.37 |
| 96.7–99.3 | −7.78 | −8.15 |

**Muon pairs of less than 1 GeV in Z → μ⁻μ⁺, δ in 0.001 per cent.**

| M, GeV | ours | PHOTOS |
|---|---|---|
| 77.7–80.2 | 0.14 | 0.30 |
| 80.2–82.6 | 0.20 | 0.38 |
| 82.7–85.0 | 0.29 | 0.10 |
| 85.0–87.3 | 0.48 | 0.47 |
| 87.3–89.5 | 0.90 | 1.01 |
| 89.6–91.7 | 0.09 | 0.06 |
| 91.7–93.8 | −0.58 | −0.59 |
| 93.9–95.9 | −0.41 | −0.37 |
| 96.0–99.3 | −0.27 | −0.34 |

These two figures, like the six of the next section, draw every bin one width too low: the first bin of the spectra ends at zero. We move the values by one bin. Without this the largest value for electrons, 25.5, would stand where we find 14.8.

### Spectra of the exact decay

**Squared mass of μ⁻μ⁺ in Z → e⁻e⁺μ⁻μ⁺ divided by that of the Z boson: events of one million. Factorized is the sum of the simplified matrix elements for both sources, as in PHOTOS.**

| from | to | exact | KORALW | ratio | factorized | PHOTOS | ratio |
|---|---|---|---|---|---|---|---|
| 0.000 | 0.055 | 120273 | 119865 | 1.003 | 114869 | 115128 | 0.998 |
| 0.055 | 0.100 | 5006 | 4998 | 1.002 | 1400 | 1424 | 0.983 |
| 0.100 | 0.200 | 12342 | 12368 | 0.998 | 4789 | 4822 | 0.993 |
| 0.200 | 0.300 | 15022 | 15095 | 0.995 | 8590 | 8883 | 0.967 |
| 0.300 | 0.400 | 18714 | 18440 | 1.015 | 13608 | 13721 | 0.992 |
| 0.400 | 0.500 | 23883 | 23687 | 1.008 | 20245 | 20535 | 0.986 |
| 0.500 | 0.600 | 31457 | 30813 | 1.021 | 29419 | 29740 | 0.989 |
| 0.600 | 0.699 | 43517 | 43032 | 1.011 | 43255 | 43722 | 0.989 |
| 0.699 | 0.799 | 64805 | 63913 | 1.014 | 66744 | 67046 | 0.996 |
| 0.799 | 0.899 | 113126 | 112200 | 1.008 | 118466 | 118855 | 0.997 |
| 0.899 | 0.999 | 551853 | 558725 | 0.988 | 578615 | 580801 | 0.996 |

**The same for e⁻e⁺. The last column divides our factorized form by PHOTOS.**

| from | to | exact | KORALW | ratio | ratio |
|---|---|---|---|---|---|
| 0.000 | 0.055 | 885828 | 868971 | 1.019 | 0.998 |
| 0.055 | 0.100 | 1765 | 1820 | 0.970 | 0.942 |
| 0.100 | 0.200 | 3890 | 3920 | 0.992 | 0.964 |
| 0.200 | 0.300 | 4629 | 4656 | 0.994 | 1.008 |
| 0.300 | 0.400 | 5663 | 5655 | 1.001 | 1.003 |
| 0.400 | 0.500 | 7033 | 7239 | 0.971 | 0.997 |
| 0.500 | 0.600 | 8883 | 8980 | 0.989 | 1.012 |
| 0.600 | 0.699 | 11504 | 11570 | 0.994 | 0.965 |
| 0.699 | 0.799 | 15498 | 15450 | 1.003 | 0.983 |
| 0.799 | 0.899 | 22510 | 22224 | 1.013 | 0.991 |
| 0.899 | 0.999 | 32798 | 33033 | 0.993 | 0.994 |

**The same for μ⁻μ⁺μ in Z → μ⁻μ⁺μ⁻μ⁺.**

| from | to | exact | KORALW | ratio | ratio |
|---|---|---|---|---|---|
| 0.000 | 0.055 | 251955 | 256601 | 0.982 | 0.995 |
| 0.055 | 0.100 | 54950 | 56206 | 0.978 | 1.002 |
| 0.100 | 0.200 | 69172 | 71200 | 0.972 | 1.002 |
| 0.200 | 0.300 | 43670 | 44769 | 0.975 | 0.993 |
| 0.300 | 0.400 | 34008 | 35079 | 0.969 | 0.976 |
| 0.400 | 0.500 | 31177 | 31790 | 0.981 | 0.987 |
| 0.500 | 0.600 | 32931 | 33958 | 0.970 | 0.975 |
| 0.600 | 0.699 | 40887 | 41724 | 0.980 | 0.995 |
| 0.699 | 0.799 | 58721 | 58411 | 1.005 | 0.997 |
| 0.799 | 0.899 | 102989 | 101452 | 1.015 | 0.995 |
| 0.899 | 0.999 | 279541 | 273252 | 1.023 | 0.993 |

**The same for the two muons of equal charge.**

| from | to | exact | KORALW | ratio | ratio |
|---|---|---|---|---|---|
| 0.000 | 0.055 | 678022 | 678909 | 0.999 | 0.995 |
| 0.055 | 0.100 | 104473 | 105154 | 0.994 | 0.994 |
| 0.100 | 0.200 | 105854 | 106652 | 0.993 | 0.995 |
| 0.200 | 0.300 | 48916 | 48718 | 1.004 | 1.008 |
| 0.300 | 0.400 | 26788 | 27347 | 0.980 | 1.009 |
| 0.400 | 0.500 | 15798 | 16136 | 0.979 | 1.006 |
| 0.500 | 0.600 | 9622 | 9605 | 1.002 | 1.011 |
| 0.600 | 0.699 | 5735 | 5798 | 0.989 | 0.978 |
| 0.699 | 0.799 | 3176 | 3287 | 0.966 | 0.916 |
| 0.799 | 0.899 | 1353 | 1458 | 0.928 | 1.037 |
| 0.899 | 0.999 | 262 | 272 | 0.963 | 0.923 |

- The exact spectra agree with KORALW and the factorized ones with PHOTOS, although the two differ by a factor of up to about 3.6 from each other for μ⁻μ⁺ of small mass.
- For three muons KORALW is 2 to 3 per cent higher than ours below half of the squared Z mass and lower above. The exchange of equal leptons does not explain this. It remains open.
- In the lowest interval for e⁻e⁺ the figure has 1.9 per cent less events than ours; its bins add up to only 0.98 million.

**Probability of the additional pair relative to Z → l⁻l⁺ for a Z boson at rest, in per cent.**

| final state | matrix element | probability |
|---|---|---|
| e⁻e⁺μ⁻μ⁺ | exact | 0.28588 ± 0.00002 |
| μ⁻μ⁺μ⁻μ⁺ | exact | 0.03442 ± 0.00001 |
| μ⁻μ⁺μ⁻μ⁺ | factorized, one source | 0.03133 ± 0.00000 |
| e⁻e⁺μ⁻μ⁺ | exact, electrons radiate | 0.03318 ± 0.00000 |
| e⁻e⁺μ⁻μ⁺ | exact, muons radiate | 0.25295 ± 0.00002 |
| μ⁻μ⁺μ⁻μ⁺ | exact, one source | 0.03309 ± 0.00000 |
| e⁻e⁺e⁻e⁺ | exact, one source | 0.27774 ± 0.00002 |

## 5. How the calculation is checked

- The formulas for the final and the initial state agree for slow pairs, and both agree with the exact matrix element there.
- For different leptons the exact probability does not depend on which pair is called the first, and it is the sum of the two sources with a small interference.
- A correction changes the spectrum but not the total rate; the integral over a resonance vanishes within one per cent of the probability.
- In Rust: the current of the virtual photon is conserved, and the square for four equal leptons does not change when the two antileptons are exchanged.
- Lean 4, a proof assistant [12], checks six statements [13]: the denominators of the lepton, the conservation of the simplified current, the greatest mass of the pair, the limit on its energy, the splitting function, and the sum over the spins of the pair. It does not certify the integration, the spectra or the exact matrix element.

## 6. Limitations

- The published values are read from figures. In the spectra a few bins per figure cannot be seen in the drawn line; they are interpolated from their neighbours.
- The virtual correction is not calculated but fixed by the total rate, for the exact matrix element too. Its ratio to the simplified one is calculated for a Z boson at rest and used for all masses.
- PHOTOS, SANC, KORALW and PYTHIA were not run. The densities of the paper's events are not known to us.
- Parton showers and photons in the same event are not included, as in the paper's setup.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 7. How to reproduce the results

### What you need

A Linux machine with git, curl, Erlang/OTP 27, rebar3 and Rust (cargo); rebar3 compile builds the Rust library. The parton densities are a file from the LHAPDF server [14]; it is not part of our repository.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout 8b94c94
rebar3 compile
curl -LO https://lhapdfsets.web.cern.ch/current/NNPDF23_nlo_as_0119.tar.gz
tar xzf NNPDF23_nlo_as_0119.tar.gz
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**Physical input.**

| quantity | value |
|---|---|
| energy | two protons, 14 TeV in all |
| range of the spectrum | up to 200 GeV |
| fine structure constant | 1/137.035999084 |
| Z boson, mass and width | 91.1876 and 2.4952 GeV |
| sine squared of the weak angle | 0.2312 |
| electron and muon, mass | 0.51099895 MeV and 0.1056583745 GeV |
| parton densities | NNPDF23_nlo_as_0119, member 0, scale: mass of the pair |

**Numerical parameters.**

| quantity | value |
|---|---|
| points for each shift | 200 000 |
| random shifts | 8, seed 1 |
| bins of our spectra | 1000, added up to those of the figures |

### The commands

**All results**

```sh
P=NNPDF23_nlo_as_0119/NNPDF23_nlo_as_0119_0000.dat
escript comparison/sanc/sanc_pairs.escript $P
```

This takes about one minute. The random numbers have a fixed seed, so the digits are the same in every run. The output is stored in comparison/sanc/results/sanc_pairs.md.

**One part**

```sh
escript comparison/sanc/sanc_pairs.escript $P spectrum
escript comparison/sanc/sanc_pairs.escript $P soft
escript comparison/sanc/sanc_pairs.escript $P decay 50000
```

The number after the part is that of the points for each shift.

### One result in one command

This needs no parton densities.

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  E = 0.51099895e-3, M = 0.1056583745,
  #{probability := {P, D}} =
    pq_pair_emission:decay(#{ml => E, mf => M, points => 100000}),
  Q = pq_pair_emission:probability(91.1876, #{ml => E, mf => M})
    + pq_pair_emission:probability(91.1876, #{ml => M, mf => E}),
  io:format("exact ~.4f +- ~.4f %, factorized ~.4f %~n",
    [100 * P, 100 * D, 100 * Q]), halt().'
```

This prints

```sh
exact 0.2859 +- 0.0000 %, factorized 0.2732 %
```

The option matrix takes exact, first (only the first pair radiates), equal (four equal leptons) or a pair of factor and 0 (the simplified form). The option energy is a limit for the energy of the second pair, for the last form and for first.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    sanc_pairs.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [15].

## 8. Conclusion

The difference between PHOTOS and SANC for additional pairs is explained: SANC uses leading logarithms, PHOTOS a simplified matrix element with the exact phase space. The exact matrix element, which reproduces the spectra of KORALW, gives a correction close to that of PHOTOS. Three points stay open: SANC's curve for electron pairs from muons, a difference of 4 to 8 per cent in the sums below the peak, and 2 to 3 per cent in one spectrum of KORALW.

## References

[1] S. Antropov, A. Arbuzov, R. Sadykov, Z. Was. Extra lepton pair emission corrections to Drell-Yan processes in PHOTOS and SANC. Acta Phys.Polon. B48 (2017) 1469 (2017). <https://arxiv.org/abs/1706.05571>

[2] P. Golonka, Z. Was. PHOTOS Monte Carlo: a precision tool for QED corrections in Z and W decays. Eur.Phys.J.C45:97-107,2006 (2005). <https://arxiv.org/abs/hep-ph/0506026>

[3] N. Davidson, T. Przedzinski, Z. Was. PHOTOS Interface in C++; Technical and Physics Documentation. (2010). <https://arxiv.org/abs/1011.0937>

[4] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[5] A. B. Arbuzov, R. R. Sadykov, Z. Was. QED Bremsstrahlung in decays of electroweak bosons. (2012). <https://arxiv.org/abs/1212.6783>

[6] S. Jadach, W. Placzek, M. Skrzypek, B. F. L. Ward, Z. Was. Monte Carlo Program KoralW 1.42 for All Four-Fermion Final States in e+e- Collisions. Comput.Phys.Commun. 119 (1999) 272-311 (1999). <https://arxiv.org/abs/hep-ph/9906277>

[7] S. Antropov. Effect of emission of extra lepton pair for precise measurement of W-boson mass. (2017). <https://arxiv.org/abs/1704.06203>

[8] T. Sjöstrand, S. Mrenna, P. Skands. A Brief Introduction to PYTHIA 8.1. Comput.Phys.Commun.178:852-867,2008 (2007). <https://arxiv.org/abs/0710.3820>

[9] R. D. Ball, V. Bertone, S. Carrazza and others. Parton distributions with LHC data. (2012). <https://arxiv.org/abs/1207.1303>

[10] A. B. Arbuzov. Higher order pair corrections to electron-positron annihilation. JHEP 0107 (2001) 043 (1999). <https://arxiv.org/abs/hep-ph/9907500>

[11] A. B. Arbuzov. Non-singlet splitting functions in QED. Phys.Lett.B470:252-258 (1999). <https://arxiv.org/abs/hep-ph/9908361>

[12] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[13] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[14] A. Buckley, J. Ferrando, S. Lloyd and others. LHAPDF6: parton density access in the LHC precision era. (2014). <https://arxiv.org/abs/1412.7420>

[15] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

