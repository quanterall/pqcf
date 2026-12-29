# W and Z production at the LHC and the Tevatron with electroweak and QCD corrections: ReneSANCe and MCSANC recalculated

Quanterall · 2026-12-29  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

The paper [1] presents the event generator ReneSANCe for collisions of protons and antiprotons and compares it with the integrator MCSANC. We recalculate its tables and most of its curves with a separate program. The lowest-order cross sections agree within about 0.01 %. The complete electroweak corrections for W and Z production, for electrons and muons, at two colliders and in two schemes agree within 0.03 percentage points in all cases. Twenty-two curves read from the figures agree within the statistical errors of the calculations, two of them only if the names of the two leptons in the paper's figures are exchanged. The QCD corrections agree within 0.2 percentage points. The scale of the parton densities, which the paper does not state, must be the mass of the lepton pair. One open point remains: the small part of W production that starts with a photon and a quark is 3 to 4 % different. One entry of the last table is a copying error.

**Keywords:** Drell-Yan process, W boson, Z boson, electroweak corrections, QCD corrections, ReneSANCe, MCSANC, SANC, LHC, Tevatron, parton densities, PQCF, Lean 4, reproduction

## 1. Introduction

Measurements of W and Z bosons at proton colliders have errors below one per cent. The predictions must therefore contain the first order of the electroweak theory, which changes the cross sections by several per cent. Programs for this are complicated, and they are tested against each other [2].

The group of SANC [3, 4, 5] has two such programs: the integrator MCSANC [6, 7] and the event generator ReneSANCe, which the paper [1] extends to hadrons. The paper compares both in detail. They share their formulas for the loop diagrams, so that a third calculation with other formulas is a useful test. This report gives one.

## 2. What is compared

- **Compared**: the lowest order; the complete electroweak correction; the processes that start with photons from the protons; the first order in the strong coupling; and 22 curves over the mass or transverse mass, the transverse momentum, the pseudorapidity and the rapidity. All this for the LHC at 8 TeV and the Tevatron at 1.96 TeV.
- **Not compared**: the curves for the lepton of negative charge and for the neutrino, except one; the rapidity of the W boson; the asymmetries; the curves over pseudorapidity and rapidity at the Tevatron. For the W boson of negative charge at the Tevatron nothing is calculated separately in the electroweak and QCD tables, as its cross section is the same by symmetry.

## 3. Method

### Electroweak corrections

The Z boson: loop diagrams, virtual and soft photons are tabulated in the energy and the angle of the leptons; photons with more energy are generated as events with the complete matrix element, with the masses of quarks and leptons. The parts were tested before in our reports on SANC's neutral current [5]. The W boson: the method of our report on SANC and WINHAC [8].

Photons that are parallel to a quark give a logarithm of the quark's mass. This part belongs to the parton densities and is subtracted in the MS-bar scheme. A photon is never combined with a lepton ("bare" leptons).

The paper uses two schemes. In the scheme α(0) the coupling is 1/137.036; in the scheme Gμ it follows from the Fermi constant. The correction differs between them by the known quantity 2 Δr, 5.88 %.

### Photons in the initial state

A photon and a quark: the method of our report on [9], with the subtraction of [10]. Two photons: the lowest order of the process with two photons and two leptons. The coupling of the additional photon is 1/137.036 in both schemes, because the paper's correction in per cent is the same in both.

### Strong interaction

Gluons couple to quarks like photons with another strength, so that the same event loops are used with the charges changed. To make the result precise, each event with a gluon is combined with a second one without it, which has the opposite weight. The sum of these second events is known in closed form and is added again.

### Scale of the densities

The paper does not give the scale at which the parton densities are taken. The lowest orders decide: with the mass of the lepton pair in each event all twelve agree, and with the fixed mass of the boson the cross section for the Z boson at the LHC is 0.2 % too large. The complete correction needs the same choice. With the W boson's mass as a fixed scale the corrections for W production are 0.05 (muon) and 0.10 (electron) percentage points higher than the paper's; with the mass of the pair after the radiation this difference vanishes.

### Reading the figures

The curves are lines with coordinates in the figure files, one step for each bin. One unit is between 0.0002 and 0.1 percentage points. For curves over pseudorapidity and rapidity we use the mean of both signs.

## 4. Results

### Electroweak corrections

**Z production: lowest order in pb, weak part and complete correction in per cent.**

| collider | process | scheme | lowest order | paper | weak | correction | paper |
|---|---|---|---|---|---|---|---|
| LHC | Z → e | Gμ | 459.75 ± 0.01 | 459.76 | −0.59 | −7.902 ± 0.007 | −7.89 |
| LHC | Z → μ | Gμ | 459.75 ± 0.01 | 459.76 | −0.59 | −4.075 ± 0.005 | −4.08 |
| Tevatron | Z → e | Gμ | 144.19 ± 0.00 | 144.19 | −0.64 | −7.930 ± 0.006 | −7.94 |
| Tevatron | Z → μ | Gμ | 144.19 ± 0.00 | 144.19 | −0.64 | −4.095 ± 0.003 | −4.10 |
| LHC | Z → e | α(0) | 427.77 ± 0.00 | 427.78 | 5.29 | −2.020 ± 0.007 | −2.02 |
| LHC | Z → μ | α(0) | 427.77 ± 0.00 | 427.78 | 5.29 | 1.807 ± 0.005 | 1.80 |
| Tevatron | Z → e | α(0) | 134.16 ± 0.00 | 134.16 | 5.24 | −2.049 ± 0.006 | −2.05 |
| Tevatron | Z → μ | α(0) | 134.16 ± 0.00 | 134.16 | 5.24 | 1.787 ± 0.003 | 1.78 |

**W production: lowest order in pb, weak part and complete correction in per cent.**

| collider | process | scheme | lowest order | paper | weak | correction | paper |
|---|---|---|---|---|---|---|---|
| LHC | W+ → e | Gμ | 3120.78 ± 0.04 | 3120.80 | −0.11 | −5.327 ± 0.005 | −5.31 |
| LHC | W+ → μ | Gμ | 3120.78 ± 0.04 | 3120.80 | −0.11 | −2.814 ± 0.004 | −2.80 |
| LHC | W− → e | Gμ | 2127.43 ± 0.04 | 2127.40 | −0.11 | −4.910 ± 0.005 | −4.91 |
| LHC | W− → μ | Gμ | 2127.43 ± 0.04 | 2127.40 | −0.11 | −2.559 ± 0.004 | −2.54 |
| Tevatron | W+ → e | Gμ | 734.22 ± 0.00 | 734.23 | −0.11 | −4.970 ± 0.004 | −4.98 |
| Tevatron | W+ → μ | Gμ | 734.22 ± 0.00 | 734.23 | −0.11 | −2.597 ± 0.003 | −2.60 |
| LHC | W+ → e | α(0) | 2903.71 ± 0.04 | 2903.70 | 5.77 | 0.555 ± 0.005 | 0.57 |
| LHC | W+ → μ | α(0) | 2903.71 ± 0.04 | 2903.70 | 5.77 | 3.068 ± 0.004 | 3.09 |
| LHC | W− → e | α(0) | 1979.45 ± 0.03 | 1979.50 | 5.77 | 0.971 ± 0.005 | 0.98 |
| LHC | W− → μ | α(0) | 1979.45 ± 0.03 | 1979.50 | 5.77 | 3.323 ± 0.004 | 3.34 |
| Tevatron | W+ → e | α(0) | 683.15 ± 0.00 | 683.15 | 5.78 | 0.911 ± 0.004 | 0.90 |
| Tevatron | W+ → μ | α(0) | 683.15 ± 0.00 | 683.15 | 5.78 | 3.285 ± 0.003 | 3.28 |

The paper gives its corrections with an error of 0.01 for each program. The Z boson agrees within 0.01 in all eight rows. The largest difference for the W boson is 0.02, and it is always below 0.03. It is larger than our statistical errors in a few rows; the small quark mass that remains in our calculation may be the reason, but we have not shown this.

### Curves

**Z production: differences between PQCF and the mean of the paper's two programs, averaged over the bins; our mean error; the mean square of the difference divided by our error; and the mean difference of the two programs from each other. In percentage points, except for the mean square; the scheme is α(0).**

| collider | lepton | curve | bins | mean difference | mean size of it | our error | mean square, in errors | MCSANC to ReneSANCe |
|---|---|---|---|---|---|---|---|---|
| LHC | e | mass, GeV | 150 | 0.049 | 1.123 | 1.142 | 1.89 | 0.795 |
| LHC | e | pT of l+, GeV | 30 | −0.037 | 0.196 | 0.296 | 1.05 | 0.142 |
| LHC | e | pseudorapidity of l+ | 25 | 0.261 | 1.004 | 0.127 | 86.93 | 0.064 |
| LHC | e | pseudorapidity of l+, against the figure for l− | 25 | −0.002 | 0.148 | 0.127 | 2.15 | 0.070 |
| LHC | e | rapidity of the pair | 25 | −0.028 | 0.135 | 0.132 | 1.54 | 0.076 |
| LHC | μ | mass, GeV | 150 | −0.000 | 0.688 | 0.692 | 1.82 | 0.517 |
| LHC | μ | pT of l+, GeV | 30 | −0.056 | 0.137 | 0.157 | 1.43 | 0.050 |
| LHC | μ | pseudorapidity of l+ | 25 | 0.269 | 1.018 | 0.094 | 162.95 | 0.046 |
| LHC | μ | pseudorapidity of l+, against the figure for l− | 25 | 0.004 | 0.123 | 0.094 | 3.96 | 0.032 |
| LHC | μ | rapidity of the pair | 25 | −0.011 | 0.081 | 0.087 | 2.38 | 0.043 |
| Tevatron | e | mass, GeV | 150 | 0.048 | 0.998 | 0.790 | 2.61 | 0.957 |
| Tevatron | e | pT of l+, GeV | 30 | 0.003 | 0.158 | 0.230 | 1.24 | 0.121 |
| Tevatron | μ | mass, GeV | 150 | −0.055 | 0.567 | 0.488 | 2.24 | 0.627 |
| Tevatron | μ | pT of l+, GeV | 30 | 0.025 | 0.098 | 0.138 | 0.83 | 0.057 |

**The same for the W boson of positive charge.**

| collider | lepton | curve | bins | mean difference | mean size of it | our error | mean square, in errors | MCSANC to ReneSANCe |
|---|---|---|---|---|---|---|---|---|
| LHC | e | transverse mass, GeV | 50 | 0.010 | 0.200 | 0.240 | 1.64 | 0.156 |
| LHC | e | pT of l+, GeV | 30 | 0.033 | 0.120 | 0.167 | 1.48 | 0.132 |
| LHC | e | pseudorapidity of l+ | 25 | −0.015 | 0.079 | 0.095 | 1.25 | 0.026 |
| LHC | μ | transverse mass, GeV | 50 | −0.030 | 0.144 | 0.154 | 1.76 | 0.082 |
| LHC | μ | pT of l+, GeV | 30 | −0.033 | 0.112 | 0.122 | 2.35 | 0.057 |
| LHC | μ | pseudorapidity of l+ | 25 | −0.015 | 0.064 | 0.086 | 0.83 | 0.020 |
| Tevatron | e | transverse mass, GeV | 50 | −0.009 | 0.173 | 0.224 | 1.22 | 0.091 |
| Tevatron | e | pT of l+, GeV | 30 | −0.005 | 0.122 | 0.152 | 1.48 | 0.109 |
| Tevatron | μ | transverse mass, GeV | 50 | −0.000 | 0.129 | 0.146 | 1.66 | 0.053 |
| Tevatron | μ | pT of l+, GeV | 30 | −0.022 | 0.124 | 0.117 | 2.46 | 0.050 |

The curves cover large effects. For electrons from Z production the correction reaches 160 % at masses of about 78 GeV, where photons move events from the resonance to lower masses. The mean difference is at most 0.06 percentage points where the labels are clear.

Where the labels are clear, the mean square of the difference in units of our error is between 0.8 and 2.6. The value expected from our errors alone is 1.4 and not 1, because each error is estimated from only eight independent runs. The paper's curves have errors too, which are not given; the two programs differ from each other by amounts of similar size. Single bins differ by up to about five of our errors. We also divided each curve into five regions and averaged the differences in each. The largest deviations in units of our error are in Z production at the LHC for muons: −0.38 ± 0.10 percentage points for transverse momenta of 49 to 55 GeV, and +0.09 ± 0.02 for rapidities of the pair between 1.5 and 2. A second run with other starts of the random numbers gives −0.03 ± 0.14 and −0.04 ± 0.03 in these places. The deviations were statistical.

**Z production at the LHC, muons: correction over the mass of the pair in per cent, every twelfth bin.**

| mass, GeV | PQCF | error | MCSANC | ReneSANCe |
|---|---|---|---|---|
| 54.50 | 3.40 | 0.40 | 3.26 | 3.32 |
| 66.50 | 20.95 | 0.48 | 21.79 | 21.63 |
| 78.50 | 89.33 | 0.57 | 90.22 | 90.00 |
| 90.50 | −4.07 | 0.02 | −4.08 | −4.08 |
| 102.50 | −5.84 | 0.30 | −6.14 | −5.98 |
| 114.50 | −2.28 | 0.54 | −3.32 | −3.10 |
| 126.50 | −3.11 | 0.91 | −1.85 | −2.12 |
| 138.50 | −2.24 | 0.52 | −0.98 | −0.82 |
| 150.50 | −2.25 | 0.96 | −0.43 | 1.03 |
| 162.50 | 0.18 | 1.10 | −0.22 | −0.11 |
| 174.50 | 0.83 | 1.42 | −0.05 | 1.47 |
| 186.50 | −1.14 | 0.87 | 0.16 | −0.87 |
| 198.50 | 1.05 | 1.24 | 0.38 | 2.23 |

**W production at the LHC, electrons: correction over the transverse mass in per cent, every fourth bin.**

| transverse mass, GeV | PQCF | error | MCSANC | ReneSANCe |
|---|---|---|---|---|
| 50.50 | −12.83 | 0.19 | −12.96 | −13.55 |
| 54.50 | 0.36 | 0.11 | 0.33 | 0.06 |
| 58.50 | 3.06 | 0.17 | 3.26 | 3.31 |
| 62.50 | 5.67 | 0.19 | 5.50 | 5.52 |
| 66.50 | 5.93 | 0.17 | 6.08 | 6.09 |
| 70.50 | 5.01 | 0.14 | 5.10 | 5.04 |
| 74.50 | 3.28 | 0.09 | 3.19 | 3.22 |
| 78.50 | −2.74 | 0.06 | −2.72 | −2.66 |
| 82.50 | −8.94 | 0.13 | −8.99 | −9.05 |
| 86.50 | −5.38 | 0.40 | −5.45 | −5.28 |
| 90.50 | −4.00 | 0.41 | −3.97 | −3.93 |
| 94.50 | −2.53 | 0.57 | −3.18 | −3.12 |
| 98.50 | −2.51 | 0.69 | −2.63 | −3.01 |

### The direction of the leptons from the Z boson

The paper has one figure for the positive and one for the negative lepton. Our curve for the positive lepton does not agree with the figure for the positive one: the distance is 1.0 percentage point in the mean. It does agree with the figure for the negative one: the distance is 0.15 for electrons and 0.12 for muons, near our errors of 0.13 and 0.09. The mean square in the table, 4.0 for muons, is larger than for the other curves; in the region from 0.5 to 1 the mean difference is −0.14 ± 0.03. In a second run with other starts of the random numbers the mean square is 1.0 and this difference −0.03 ± 0.04, so it was statistical.

**Our correction for the positive muon and the paper's figure for the negative one, in per cent.**

| pseudorapidity of l+, against the figure for l− | PQCF | error | MCSANC | ReneSANCe |
|---|---|---|---|---|
| 0.05 | 1.26 | 0.07 | 1.00 | 1.02 |
| 0.45 | 1.46 | 0.06 | 1.42 | 1.43 |
| 0.85 | 1.51 | 0.06 | 1.65 | 1.68 |
| 1.25 | 1.84 | 0.10 | 1.87 | 1.91 |
| 1.65 | 2.10 | 0.10 | 2.14 | 2.14 |
| 2.05 | 2.52 | 0.10 | 2.50 | 2.49 |
| 2.45 | 3.13 | 0.18 | 2.94 | 2.76 |

**The same calculation and the paper's figure for the positive muon, in per cent.**

| pseudorapidity of l+ | PQCF | error | MCSANC | ReneSANCe |
|---|---|---|---|---|
| 0.05 | 1.26 | 0.07 | 2.00 | 2.05 |
| 0.45 | 1.46 | 0.06 | 2.29 | 2.30 |
| 0.85 | 1.51 | 0.06 | 2.29 | 2.29 |
| 1.25 | 1.84 | 0.10 | 2.07 | 2.03 |
| 1.65 | 2.10 | 0.10 | 1.59 | 1.73 |
| 2.05 | 2.52 | 0.10 | 0.86 | 0.85 |
| 2.45 | 3.13 | 0.18 | −0.14 | −0.10 |

We think that the labels are exchanged in the paper. Quarks in protons have on average more momentum than antiquarks, and above the resonance the negative lepton prefers the direction of the quark, so the two leptons are distributed differently. We looked for the error in our program first. The curve does not change by more than its error when the limit between soft and hard photons is changed by a factor of 30; this tests the relative sign of the parts that depend on the direction. To test which lepton is which, we calculated the lowest order again with a separate integral over the known angular distributions, for masses above 110 GeV:

**Share of the events in five regions of the pseudorapidity (absolute value), lowest order, LHC.**

| lepton | 0-0.5 | 0.5-1 | 1-1.5 | 1.5-2 | 2-2.5 |
|---|---|---|---|---|---|
| positive, program | 0.2732 | 0.2512 | 0.2102 | 0.1588 | 0.1065 |
| positive, integral | 0.2729 | 0.2517 | 0.2101 | 0.1589 | 0.1064 |
| negative, integral | 0.2197 | 0.2137 | 0.2027 | 0.1899 | 0.1739 |

The program's positive lepton is the positive lepton of the integral. In W production, where the charged lepton cannot be confused with the neutrino, the curves over the pseudorapidity agree with the paper's labels.

### Photons from the protons

**Lowest order with the densities CT14qed, and the contributions of photons, in pb.**

| collider | process | scheme | lowest order | paper | photon and quark | paper | two photons | paper |
|---|---|---|---|---|---|---|---|---|
| LHC | Z | Gμ | 455.20 ± 0.02 | 455.19 | −0.390 ± 0.005 | −0.399 | 0.648 | 0.648 |
| LHC | W+ | Gμ | 3092.51 ± 0.13 | 3092.20 | 1.211 ± 0.001 | 1.180 |  |  |
| LHC | W− | Gμ | 2104.11 ± 0.16 | 2104.00 | 0.891 ± 0.001 | 0.859 |  |  |
| Tevatron | Z | Gμ | 142.92 ± 0.00 | 142.91 | −0.066 ± 0.000 | −0.069 | 0.119 | 0.119 |
| Tevatron | W+ | Gμ | 727.21 ± 0.02 | 727.20 | 0.077 ± 0.000 | 0.080 |  |  |
| Tevatron | W− | Gμ | 727.20 ± 0.03 | 727.20 | 0.077 ± 0.000 | 0.080 |  |  |
| LHC | Z | α(0) | 423.54 ± 0.02 | 423.53 | −0.363 ± 0.004 | −0.372 | 0.648 | 0.648 |
| LHC | W+ | α(0) | 2877.40 ± 0.12 | 2877.20 | 1.127 ± 0.001 | 1.098 |  |  |
| LHC | W− | α(0) | 1957.75 ± 0.15 | 1957.70 | 0.829 ± 0.001 | 0.799 |  |  |
| Tevatron | Z | α(0) | 132.98 ± 0.00 | 132.97 | −0.062 ± 0.000 | −0.065 | 0.119 | 0.119 |
| Tevatron | W+ | α(0) | 676.63 ± 0.02 | 676.62 | 0.072 ± 0.000 | 0.074 |  |  |
| Tevatron | W− | α(0) | 676.61 ± 0.03 | 676.62 | 0.072 ± 0.000 | 0.074 |  |  |

- **Two photons**: agreement in all digits.
- **Photon and quark, Z boson**: the differences are 0.009 pb at the LHC and 0.003 pb at the Tevatron. The first is two of our errors; the second is significant.
- **Photon and quark, W boson**: we find 0.03 pb more at the LHC for both charges and 0.003 pb less at the Tevatron. This is 3 to 4 % of a part that is itself only 0.04 % of the cross section. It does not depend on the quark's mass between 0.07 and 1.7 GeV, on the choice between the pair's mass and the boson's mass as scale, or on the interpolation of the densities.

An earlier paper of the same group [10] has a table in which SANC and Dittmaier and Krämer [11] differ by a similar amount near the resonance: 0.0532 and 0.0567 % of the lowest order for transverse masses above 50 GeV. With that paper's input we find 0.0560 %. The difference may thus be older than the programs compared here.

In the last table of the paper the lowest order of ReneSANCe for muons from W bosons is 734.23 and 734.21 pb. All other numbers in this row are 727.20. The two numbers are also in the table before it, with other densities, and were probably copied from there.

### Strong interaction

**First order in the strong coupling, in per cent of the lowest order.**

| collider | process | gluons in the final state | gluons in the initial state | sum | paper |
|---|---|---|---|---|---|
| LHC | Z | 23.86 ± 0.04 | −17.70 ± 0.01 | 6.16 ± 0.04 | 6.11 |
| LHC | W+ | 19.49 ± 0.05 | −19.71 ± 0.01 | −0.22 ± 0.05 | −0.20 |
| LHC | W− | 22.68 ± 0.07 | −20.92 ± 0.01 | 1.76 ± 0.07 | 1.83 |
| Tevatron | Z | 23.16 ± 0.02 | −8.81 ± 0.00 | 14.35 ± 0.02 | 14.20 |
| Tevatron | W+ | 22.11 ± 0.04 | −11.07 ± 0.00 | 11.04 ± 0.04 | 11.20 |

The parts are large and have opposite signs: for W+ at the LHC, +19.5 and −19.7 % leave −0.2 %. This makes the comparison sensitive. At the LHC all three sums agree with the paper within about one of our errors. At the Tevatron the differences are 0.15 and 0.16 percentage points; the paper gives an error of 0.1 there for each program.

The table for the LHC in the scheme α(0) also has QCD corrections for muons, from ReneSANCe only: 7.25, 0.14 and 2.64 %. For electrons it gives 6.11, −0.20 and 1.83 %. The leptons do not take part in the strong interaction, so that the two sets should be equal at this precision. Our results agree with the electrons' values. The muons' values have no absolute correction in pb beside them; they may be left from a calculation with other settings.

The strong coupling is 0.118 in our calculation, its value at the Z boson's mass in the set of densities. The paper does not give its value.

## 5. How the calculation is checked

- Without cuts and for a narrow resonance the QCD correction agrees with the known formula for the inclusive Drell-Yan process, for gluons in the final and in the initial state. This is a test in our repository.
- The correction at single angles, averaged over the angles, gives the earlier result for all angles.
- The matrix element for a gluon, averaged over the directions of the leptons, is compared with a sum over six directions, which is exact here. This test is part of the Rust library.
- The mass of the quarks drops out of the photons' part.
- Lean 4, a proof assistant [12], checks eight statements, among them the averaged matrix element, its collinear limit and the relation between the two schemes [13]. It does not certify the integration.

One technical point: the part with a gluon in the initial state depends weakly on the small quark mass. For W+ at the LHC it is −19.56, −19.68, −19.73 and −19.75 % for masses of 0.7, 0.3, 0.1 and 0.03 GeV, with errors between 0.01 and 0.03. The change below 0.1 GeV is not significant, and we use this value. Our first calculation used 0.7 GeV and gave a sum of 0.05 ± 0.05 % for W+, which did not agree with the paper; this was the reason for the test.

The file of the densities CT14qed has two small defects: numbers without a space between them in the lines for x = 1, and a first value of x that appears twice. Our reader accepts both; the values are not affected.

## 6. Limitations

- This is a comparison of numbers. Agreement shows that calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- The scale of the densities and the coupling of the additional photon are inferred from the paper's numbers.
- The b quark is treated as a massless d quark also in the loop diagrams, without the top quark. Its share in Z production is a few per cent, and the agreement shows no effect of this.
- The errors come from the scatter of 8 random shifts. In a second run with other starts 1317 numbers moved by 1.13 errors (root of the mean square), as expected. Averages that weight the bins with these errors can still show differences of three to four errors by chance.
- In narrow bins our statistical error is larger than the difference between the paper's programs, for example about 1 percentage point in the mean for the mass of electron pairs.
- The open points have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 7. How to reproduce the results

### What you need

A Linux machine with git, curl, Erlang/OTP 27, rebar3 and Rust (cargo); rebar3 compile builds the Rust library. No SANC program is needed. The parton densities [14, 15] are files in the format of LHAPDF [16] from its server; they are not part of our repository.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout 3719200
rebar3 compile
for s in CT14nlo CT14qed_inc_proton; do
  curl -LO https://lhapdfsets.web.cern.ch/current/$s.tar.gz
  tar xzf $s.tar.gz
done
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**Physical input.**

| quantity | value |
|---|---|
| colliders | proton and proton, 8000 GeV; proton and antiproton, 1960 GeV |
| 1/α(0), Fermi constant | 137.035999084, 1.1663787e-5 / GeV² |
| W boson, mass and width | 80.379 and 2.085 GeV |
| Z boson, mass and width | 91.1876 and 2.4952 GeV |
| Higgs boson, top quark | 125.25 and 172.76 GeV |
| b, c, s quark | 4.78, 1.67 and 0.15 GeV |
| u, d quark | 0.066 GeV |
| electron, muon, tau | 0.51099895 MeV, 0.1056583745 and 1.77686 GeV |
| quark mixing: ud, us, cd, cs | 0.9737, 0.2252, 0.221, 0.987 |
| strong coupling | 0.118 |
| parton densities | CT14nlo; CT14qed_inc_proton for the table with photons; member 0 |
| scale of the densities | mass of the lepton pair |
| cuts, Z | both pT above 25 GeV, both pseudorapidities below 2.5, mass above 50 GeV |
| cuts, W | both pT above 25 GeV, pseudorapidity of the charged lepton below 2.5 |

**Numerical parameters.**

| quantity | value |
|---|---|
| least energy of a hard photon or gluon | 0.0001 of half the energy of the quarks |
| mass of the quarks in the radiation | 0.7 GeV; 0.1 GeV for gluons |
| points for each shift | photons in the initial state 400 000, Z and W 1 500 000 (quarks' photons in W production 600 000), QCD 2 000 000 |
| random shifts | 8, seed 1 |

### The commands

**All results**

```sh
escript comparison/sanc/renesance_pp.escript \
    CT14nlo/CT14nlo_0000.dat \
    CT14qed_inc_proton/CT14qed_inc_proton_0000.dat
```

This takes about 35 minutes on a computer with 20 cores that also does other work. The random numbers have a fixed seed, so the digits are the same in every run. The output is stored in comparison/sanc/results/renesance_pp.md.

**One part**

```sh
escript comparison/sanc/renesance_pp.escript \
    CT14nlo/CT14nlo_0000.dat \
    CT14qed_inc_proton/CT14qed_inc_proton_0000.dat photons
```

The parts are photons, qcd, z and w. A number after the part, for example 1001, gives other starts of the random numbers; without it the start is 1. Neighbouring numbers share starts and should not be combined.

**The names of the leptons**

```sh
escript comparison/sanc/lepton_names.escript CT14nlo/CT14nlo_0000.dat
```

### One result in one command

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  #{born := {B, _}, two_photons := {T, _}} = pq_dy_gq:run(#{
      boson => z, energy => 8000.0, scale => pair,
      pdf => "CT14qed_inc_proton/CT14qed_inc_proton_0000.dat",
      gf => 1.1663787e-5, alpha => 1/137.035999084,
      mw => 80.379, pt => {25.0, 25.0}, mass => 50.0,
      mq => 0.7, points => 100000}),
  io:format("~.1f pb, two photons ~.3f pb~n", [B, B*T]),
  halt().'
```

This prints

```sh
455.3 pb, two photons 0.648 pb
```

These are the first row of the table for photons, with fewer points: 455.19 and 0.648 pb in the paper. The option boson is w or z; beams => ppbar and energy => 1960.0 give the Tevatron; charge => -1 the W boson of negative charge. The complete corrections are the functions pq_dy_z:run, pq_dy_w:run and pq_dy_qcd:run.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    renesance_pp.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [17].

## 8. Conclusion

The electroweak corrections of ReneSANCe and MCSANC for W and Z production are confirmed by a calculation with other formulas, in the totals and as functions of the most important variables. The paper is a good reference for tests of other programs, if one adds what it does not say: the densities are taken at the mass of the lepton pair. The part of W production with a photon and a quark, and the labels of two figures, should be clarified with the authors.

## References

[1] S. Bondarenko, Y. Dydyshka, L. Kalinovskaya, R. Sadykov, V. Yermolchyk. Hadron-hadron collision mode in ReneSANCe-v1.3.0. arXiv preprint (2022). <https://arxiv.org/abs/2207.04332>

[2] S. Alioli, A. B. Arbuzov, D. Y. Bardin and others. Precision Studies of Observables in pp->W->l nu and pp->gamma,Z->l+l- processes at the LHC. (2016). <https://arxiv.org/abs/1606.02330>

[3] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[4] A. Arbuzov, D. Bardin, S. Bondarenko and others. One-loop corrections to the Drell-Yan process in SANC (I). The charged current case. Eur.Phys.J.C46:407-412,2006; Erratum-ibid.C50:505,2007; Erratum-ibid.C50:505-505,2007 (2005). <https://arxiv.org/abs/hep-ph/0506110>

[5] A. Arbuzov, D. Bardin, S. Bondarenko and others. One-loop corrections to the Drell–Yan process in SANC (II). The neutral current case. Eur.Phys.J.C54:451-460,2008 (2007). <https://arxiv.org/abs/0711.0625>

[6] D. Bardin, S. Bondarenko, P. Christova and others. SANC integrator in the progress: QCD and EW contributions. (2012). <https://arxiv.org/abs/1207.4400>

[7] S. G. Bondarenko, A. A. Sapronov. NLO EW and QCD proton-proton cross section calculations with mcsanc-v1.01. Comput.Phys.Commun. 184 (2013) 2343-2350 (2013). <https://arxiv.org/abs/1301.3687>

[8] D. Bardin, S. Bondarenko, S. Jadach, L. Kalinovskaya, W. Placzek. Implementation of SANC EW corrections in WINHAC Monte Carlo generator. Acta Phys.Polon.B40:75-92,2009 (2008). <https://arxiv.org/abs/0806.3822>

[9] P. Richardson, R. R. Sadykov, A. A. Sapronov, M. H. Seymour, P. Z. Skands. QCD parton showers and NLO EW corrections to Drell-Yan. (2010). <https://arxiv.org/abs/1011.5444>

[10] A. B. Arbuzov, R. R. Sadykov. Inverse bremsstrahlung contributions to Drell-Yan like processes. J.Exp.Theor.Phys.106:488-494,2008 (2007). <https://arxiv.org/abs/0707.0423>

[11] S. Dittmaier, M. Kramer. Electroweak radiative corrections to W-boson production at hadron colliders. Phys.Rev.D65:073007,2002 (2001). <https://arxiv.org/abs/hep-ph/0109062>

[12] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[13] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[14] S. Dulat, T. J. Hou, J. Gao and others. New parton distribution functions from a global analysis of quantum chromodynamics. Phys. Rev. D 93, 033006 (2016) (2015). <https://arxiv.org/abs/1506.07443>

[15] C. Schmidt, J. Pumplin, D. Stump, C. P. Yuan. CT14QED PDFs from Isolated Photon Production in Deep Inelastic Scattering. Phys. Rev. D 93, 114015 (2016) (2015). <https://arxiv.org/abs/1509.02905>

[16] A. Buckley, J. Ferrando, S. Lloyd and others. LHAPDF6: parton density access in the LHC precision era. (2014). <https://arxiv.org/abs/1412.7420>

[17] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

