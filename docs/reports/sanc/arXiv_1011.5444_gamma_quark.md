# W and Z production before the parton shower: photons from the protons and the cross sections of SANC recalculated

Quanterall · 2026-12-29  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

The paper [1] connects the generator SANC with the parton showers of Herwig++ and Pythia 8 for W and Z production at 14 TeV. We recalculate its results before the shower: the cross sections with two sets of cuts, the processes that start with a photon from a proton, and the electroweak correction for the W boson. The table for photons in Z production is confirmed, and so is an earlier table of the same group for W production. We also find why the paper's lowest order for Z production differs from that of the group it is compared with: the masses are defined differently. Other results do not agree. The W cross section fits only without the printed cut on the neutrino's direction. The Z cross section with wide cuts is 12 % larger in the paper. The curves for photons in W production are about 0.5 percentage points above ours, and they fit neither the earlier table nor the paper's own curve for the complete correction. The complete correction for the W boson is −2.0 per cent in our calculation and −2.4 in the paper's table, while the paper's own curve gives about −1.5.

**Keywords:** Drell-Yan process, W boson, Z boson, photon-induced processes, electroweak corrections, SANC, parton shower, parton densities, PQCF, Lean 4, reproduction

## 1. Introduction

Protons contain photons. A photon from one proton can meet a quark from the other and produce a W or Z boson and a quark. Such photon-induced processes are part of the electroweak correction at the first order [2, 3, 4]. They are small in the total, but they reach more than 10 % for leptons with a high transverse momentum, because the quark gives the W boson a recoil.

The paper [1] passes events of SANC [5, 6, 7], photon-induced ones included, to the showers of Herwig++ [8] and Pythia 8 [9]. A similar work for the program HORACE is [10]. The input of the shower can be tested separately. This is what we do.

## 2. What is compared

- **Compared**: the lowest-order cross sections for W and Z production with the paper's two sets of cuts; the table of photon-induced corrections for Z production above six masses, with the results of two groups; the four curves of SANC for photon-induced corrections; the complete correction for the W boson with both sets of cuts, and three curves of it for the narrow cuts. We add the table for the W boson from the earlier paper [2], because it is the most precise test.
- **Not compared**: everything after the parton shower, as PQCF has no shower. The complete correction for the Z boson: our program does not yet have it with cuts and parton densities. The curves over the rapidity of the bosons.

## 3. Method

### Photons from the protons

The amplitudes for a photon and a quark are those for a quark, an antiquark and a radiated photon, with one line reversed. We use the amplitudes of our earlier comparisons, with the masses of quarks and leptons and with the boson's width. When the outgoing quark is parallel to the photon, the result contains a logarithm of the quark's mass. The parton densities contain this part already, and it must be subtracted. For the Z boson there is a second such part, in which the quark radiates a photon that produces the lepton pair together with the first one.

The subtraction uses the MS-bar formulas of [2]. The quark's mass then drops out. The coupling of the additional photon is not given in the paper. For its results we use the coupling from the Fermi constant, about 1/132, because it describes the table for Z production better than 1/137.0. The table of [2] fits with 1/137.0.

### The complete correction for the W boson

This is the calculation of our report on SANC and WINHAC [11]: loop diagrams, photons from the lepton and from the interference, and photons from the quarks with densities in the MS-bar scheme. The photon-induced part is added.

### Integration and densities

The events are evenly distributed points with random shifts; the error comes from eight independent shifts. The loops are written in Rust. The densities are MRST2004QED [12], one of the first sets with a photon, from the grid files of LHAPDF [13]. Below x = 0.00001, where the grid ends, the value at the edge is used; this changes the cross sections with wide cuts by less than 0.01 %.

### Reading the figures

The curves of SANC are markers in drawings with coordinates. One unit of the drawing is between 0.001 and 0.04 percentage points.

## 4. Results

### Photons in Z production

**Z production: lowest order in pb. PQCF with the masses of the paper, SANC, PQCF with pole masses, and Dittmaier and Huber (DH).**

| mass above, GeV | lowest order | SANC | pole masses | DH |
|---|---|---|---|---|
| 50 | 739.22 | 739.21 | 738.77 | 738.73 |
| 100 | 32.882 | 32.880 | 32.729 | 32.724 |
| 200 | 1.4876 | 1.4874 | 1.4851 | 1.4848 |
| 500 | 0.081074 | 0.081078 | 0.080948 | 0.080942 |
| 1000 | 0.0068111 | 0.0068107 | 0.0068007 | 0.0067995 |
| 2000 | 0.00030423 | 0.00030423 | 0.00030377 | 0.00030374 |

The two published columns differ by up to 0.5 %. The paper explains this with different schemes. We can reproduce both columns. SANC uses the masses and the width as measured, with a width that depends on the energy in the measurement but not in the calculation. DH convert them to 80.375 GeV for the W boson, 91.1535 GeV for the Z boson and 2.4943 GeV for its width. This conversion is enough to get their numbers.

**Z production: correction from photons in the protons, per cent of the lowest order. The errors of the published numbers are 0.01.**

| mass above, GeV | photons | SANC | DH |
|---|---|---|---|
| 50 | −0.113 ± 0.002 | −0.11 | −0.11 |
| 100 | −0.200 ± 0.004 | −0.21 | −0.21 |
| 200 | 0.448 ± 0.007 | 0.46 | 0.38 |
| 500 | 1.673 ± 0.006 | 1.68 | 1.53 |
| 1000 | 2.046 ± 0.004 | 2.05 | 1.91 |
| 2000 | 2.271 ± 0.003 | 2.26 | 2.34 |

SANC and PQCF agree in all six rows within 0.01 or two of our errors. Dittmaier and Huber differ from both by up to 0.15 percentage points above 200 GeV. We calculated their column only for the lowest order.

### Photons in W production

**W production with the cuts of [0707.0423]: lowest order in pb and correction from photons in per cent; SANC and Dittmaier and Kraemer (DK).**

| pT above, GeV | lowest order | SANC | DK | photons | SANC | DK |
|---|---|---|---|---|---|---|
| 25 | 2112.3 | 2112.2 | 2112.2 | 0.070 ± 0.000 | 0.074 | 0.071 |
| 50 | 13.159 | 13.151 | 13.152 | 5.244 ± 0.003 | 5.240 | 5.240 |
| 100 | 0.94519 | 0.94510 | 0.94520 | 13.114 ± 0.021 | 13.090 | 13.100 |
| 200 | 0.11512 | 0.11511 | 0.11511 | 16.434 ± 0.043 | 16.430 | 16.440 |
| 500 | 0.0054812 | 0.0054813 | 0.0054816 | 14.298 ± 0.087 | 14.300 | 14.300 |
| 1000 | 0.00026216 | 0.00026211 | 0.00026212 | 11.918 ± 0.049 | 11.900 | 11.890 |

All six rows agree with both groups. The jump from 0.07 to 5 % happens where the lepton's transverse momentum passes half the W boson's mass.

### The curves for photons

**Z production: correction from photons over the mass of the pair, for both sets of cuts, in per cent.**

| mass, GeV | cut 2 | error | cut 1 | error | SANC |
|---|---|---|---|---|---|
| 40.8 | −5.78 | 0.57 | −6.11 | 0.82 | −6.26 |
| 47.2 | −3.31 | 0.51 | −5.28 | 0.66 | −4.46 |
| 53.6 | −3.25 | 0.12 | −5.01 | 0.19 | −3.77 |
| 60.0 | −2.12 | 0.34 | −3.57 | 0.26 | −2.78 |
| 66.4 | −1.73 | 0.09 | −2.48 | 0.14 | −3.73 |
| 72.8 | −0.82 | 0.16 | −1.28 | 0.15 | −1.11 |
| 79.2 | −0.43 | 0.02 | −0.42 | 0.08 | −0.47 |
| 85.6 | −0.08 | 0.00 | −0.08 | 0.01 | −0.09 |
| 92.0 | −0.01 | 0.00 | −0.01 | 0.00 | −0.00 |
| 98.4 | −0.08 | 0.00 | −0.08 | 0.01 | −0.08 |
| 104.8 | −0.19 | 0.02 | −0.14 | 0.05 | −0.35 |
| 111.2 | −0.28 | 0.02 | −0.28 | 0.04 | 0.12 |
| 117.6 | −0.34 | 0.03 | −0.35 | 0.08 | 0.51 |

The curve of SANC belongs to the narrow cuts (cut 2). Above 80 GeV it differs from ours by 0.12 percentage points in the mean, below 80 GeV by 0.8. Its points scatter there from one to the next, and our own error reaches 0.6 where one collinear part almost cancels the other. Over the transverse momentum the mean difference is 0.16 below 60 GeV and 1.3 above; the points of SANC jump there between 0.0 and 2.3.

**W production: correction from photons over the lepton's transverse momentum, in per cent.**

| pT, GeV | cut 2 | error | cut 1 | error | SANC |
|---|---|---|---|---|---|
| 20.8 | 0.05 | 0.00 | 0.07 | 0.00 | 0.66 |
| 27.2 | 0.05 | 0.00 | 0.05 | 0.00 | 0.59 |
| 33.6 | 0.03 | 0.00 | 0.03 | 0.00 | 0.55 |
| 40.0 | −0.01 | 0.00 | −0.01 | 0.00 | 0.44 |
| 46.4 | 1.30 | 0.01 | 1.28 | 0.01 | 2.40 |
| 52.8 | 3.28 | 0.02 | 3.41 | 0.02 | 5.91 |
| 59.2 | 5.53 | 0.03 | 6.12 | 0.04 | 9.88 |
| 65.6 | 7.70 | 0.13 | 9.01 | 0.17 | 13.94 |
| 72.0 | 9.15 | 0.15 | 11.36 | 0.18 | 16.46 |
| 78.4 | 10.39 | 0.18 | 14.01 | 0.18 | 19.93 |
| 84.8 | 10.09 | 0.19 | 15.88 | 0.22 | 17.99 |
| 91.2 | 11.21 | 0.14 | 18.17 | 0.17 | 24.95 |
| 97.6 | 11.61 | 0.27 | 20.03 | 0.28 | 24.34 |

Here the paper's curve is higher everywhere, for both sets of cuts. Over the transverse mass it is about 0.6 % at all masses, and ours is 0.0 to 0.1 %, so that the distance is nearly constant, 0.52 percentage points in the mean. At high transverse momentum the paper has 24 % and we have 12 % for the narrow and 20 % for the wide cuts.

A total of 0.6 % does not fit the earlier paper of the same group, which has 0.05 to 0.07 % for a similar selection, as we do. We therefore think that the curve contains something in addition, but we do not know what.

### Cross sections and cuts

**Lowest order with the cuts of the paper, in pb.**

| process | input | cut 1 | cut 2 |
|---|---|---|---|
| W | MW 80.37399, width 2.0836 | 9764.7 ± 0.1 | 5419.1 ± 0.1 |
| W | the same, neutrino inside 2.5 |  | 3799.3 ± 0.1 |
| W | MW 80.425, width 2.124 | 9591.6 ± 0.1 | 5324.6 ± 0.1 |
| W | SANC | 9764.0 ± 1.0 | 5428.0 ± 1.0 |
| Z | MW 80.425, MZ 91.1876 | 2075.2 ± 0.1 | 811.5 ± 0.0 |
| Z | SANC | 2332.0 ± 1.0 | 807.7 ± 0.4 |

- **W boson, wide cuts**: agreement, but only with the mass and width of [11]. The two papers that are cited for the input have a width of 2.124 GeV, which gives 1.8 % less.
- **W boson, narrow cuts**: the paper's table of cuts demands that the neutrino, too, has a pseudorapidity below 2.5. This would give 3799 pb. The printed 5428 pb corresponds to a calculation without this cut, up to 0.16 %.
- **Z boson, wide cuts**: the paper's number is 12 % larger than ours. The same program gives the lowest orders of the table above within 0.03 %, so an error of ours in the amplitude or the densities is unlikely. With the W boson's mass of 80.37399 GeV, with pole masses for the Z boson or without the cut on the transverse momentum it changes by less than 0.2 %. It is sensitive to two other cuts: a pseudorapidity up to 4.0 in the place of 3.5 gives 2396 pb, and a pair's mass above 18 in the place of 20 GeV gives 2363 pb. So a small difference in the cuts would be enough, but we cannot say which one.
- **Z boson, narrow cuts**: 0.5 % larger than the paper's.

### The complete correction for the W boson

**Wide cuts: parts of the correction in per cent.**

| part | PQCF | SANC |
|---|---|---|
| weak, and photons of the lepton and interference | −0.401 ± 0.001 |  |
| of this weak | −0.082 |  |
| photons of the quarks, MS-bar | 0.110 ± 0.001 |  |
| photons from the protons | 0.083 ± 0.000 |  |
| sum | −0.21 ± 0.00 | −0.36 ± 0.01 |

**Narrow cuts: parts of the correction in per cent.**

| part | PQCF | SANC |
|---|---|---|
| weak, and photons of the lepton and interference | −2.088 ± 0.004 |  |
| of this weak | −0.103 |  |
| photons of the quarks, MS-bar | 0.024 ± 0.003 |  |
| photons from the protons | 0.074 ± 0.000 |  |
| sum | −1.99 ± 0.00 | −2.40 ± 0.10 |

The sums do not agree with the paper's table: the distance is 0.15 percentage points for the wide cuts and 0.4 for the narrow ones. The curves help to see where the narrow cuts differ.

Over the transverse mass both curves have the same form, with the fall to −6 or −7 % at the W boson's mass. The paper is higher by 0.65 percentage points in the mean: by 1.3 between 46 and 70 GeV and by 0.3 to 0.4 above 80 GeV.

**Narrow cuts: complete correction over the transverse mass, in per cent.**

| transverse mass, GeV | all | error | of this photons from the protons | SANC |
|---|---|---|---|---|
| 40.8 | −7.79 | 0.16 | −0.01 | −7.84 |
| 45.6 | −1.89 | 0.06 | 0.02 | −0.85 |
| 50.4 | −0.50 | 0.08 | 0.03 | 0.62 |
| 55.2 | 0.43 | 0.07 | 0.04 | 1.90 |
| 60.0 | 0.78 | 0.08 | 0.05 | 2.21 |
| 64.8 | 0.32 | 0.07 | 0.06 | 1.79 |
| 69.6 | −0.23 | 0.04 | 0.07 | 0.83 |
| 74.4 | −1.27 | 0.03 | 0.08 | −0.46 |
| 79.2 | −5.77 | 0.02 | 0.09 | −5.49 |
| 84.0 | −6.94 | 0.09 | 0.09 | −6.98 |
| 88.8 | −5.39 | 0.16 | 0.09 | −5.56 |
| 93.6 | −4.93 | 0.24 | 0.09 | −4.65 |
| 98.4 | −4.99 | 0.28 | 0.09 | −4.97 |
| 103.2 | −4.42 | 0.22 | 0.10 | −4.54 |
| 108.0 | −4.35 | 0.25 | 0.10 | −6.70 |
| 112.8 | −4.54 | 0.34 | 0.12 | −3.87 |
| 117.6 | −4.62 | 0.23 | 0.11 | −4.87 |

**Narrow cuts: complete correction over the lepton's transverse momentum, in per cent.**

| pT, GeV | all | error | of this photons from the protons | SANC |
|---|---|---|---|---|
| 20.8 | 1.75 | 0.09 | 0.05 | 5.49 |
| 25.6 | 1.23 | 0.04 | 0.05 | 3.99 |
| 30.4 | 0.22 | 0.04 | 0.04 | 2.14 |
| 35.2 | −1.30 | 0.03 | 0.03 | −0.11 |
| 40.0 | −8.87 | 0.02 | −0.01 | −8.63 |
| 44.8 | −4.19 | 0.13 | 0.88 | −3.78 |
| 49.6 | −1.87 | 0.20 | 2.28 | −2.43 |
| 54.4 | 0.15 | 0.15 | 3.83 | −1.18 |
| 59.2 | 1.61 | 0.27 | 5.53 | 1.74 |
| 64.0 | 2.61 | 0.24 | 6.98 | 3.49 |
| 68.8 | 4.00 | 0.27 | 8.37 | 7.06 |
| 73.6 | 4.38 | 0.25 | 9.07 | 2.28 |
| 78.4 | 5.15 | 0.27 | 10.39 | 6.63 |
| 83.2 | 5.03 | 0.42 | 10.29 | 8.37 |
| 88.0 | 5.84 | 0.42 | 11.64 | 9.62 |
| 92.8 | 5.03 | 0.38 | 11.01 | −1.22 |
| 97.6 | 5.27 | 0.34 | 11.61 | 6.56 |

Below 38 GeV the paper is higher by 1.5 to 3 percentage points; this is not explained. Above 44 GeV, where most of the correction comes from photons in the protons, the curves agree in the mean within 0.2 to 0.7, although single points of the paper scatter by several per cent. This is a test of the size of the photons' part. With the paper's own curve for this part in the place of ours the sum would be too high by 2 percentage points between 44 and 60 GeV and by 10 above 80 GeV. So the paper's curve for photons does not fit its curve for the complete correction, and ours does.

**Narrow cuts: complete correction over the lepton's pseudorapidity, in per cent. The values of SANC are the mean of both directions.**

| pseudorapidity | all | error | of this photons from the protons | SANC |
|---|---|---|---|---|
| 0.08 | −2.00 | 0.03 | 0.09 | −1.49 |
| 0.25 | −2.00 | 0.03 | 0.09 | −1.61 |
| 0.42 | −1.94 | 0.04 | 0.09 | −1.51 |
| 0.58 | −2.00 | 0.05 | 0.08 | −1.51 |
| 0.75 | −1.92 | 0.04 | 0.08 | −1.41 |
| 0.92 | −1.96 | 0.03 | 0.08 | −1.32 |
| 1.08 | −1.93 | 0.05 | 0.08 | −1.37 |
| 1.25 | −1.96 | 0.06 | 0.08 | −1.62 |
| 1.42 | −2.08 | 0.05 | 0.07 | −1.43 |
| 1.58 | −2.06 | 0.04 | 0.07 | −1.53 |
| 1.75 | −2.07 | 0.03 | 0.07 | −1.41 |
| 1.92 | −2.07 | 0.05 | 0.06 | −1.42 |
| 2.08 | −1.99 | 0.06 | 0.06 | −1.55 |
| 2.25 | −2.00 | 0.03 | 0.06 | −1.70 |
| 2.42 | −1.87 | 0.05 | 0.05 | −1.53 |

Over the pseudorapidity the paper has −1.5 % in the mean, and we have −2.0 %. The paper's table gives −2.4 % for the same cuts. So the table and the curve of the paper do not agree with each other, and our result is between them. We do not know the reason.

## 5. How the calculation is checked

- The correction from photons does not depend on the quark's mass within the errors: 0.07 and 0.7 GeV for the W boson and for the Z boson above 50 and 500 GeV.
- The table of the earlier paper [2] is reproduced, in which two groups agree with each other.
- The lowest order for the W boson agrees with a second method without random points.
- The change of the quark densities is compared with a closed formula for a simple photon density.
- The rate changes by equal steps when the quark's mass is divided by equal factors, as it must for a logarithm. This test is part of the Rust library.
- Lean 4, a proof assistant [14], checks eight statements, among them that the quark's mass drops out after the subtraction and the kinematics of the reversed photon [15]. It does not certify the integration.

Two errors were found on the way. Our first version limited the mass of the lepton pair from below by the cuts on the transverse momenta. This is right only for a pair without recoil, and it removed most of the correction at high transverse momentum; the comparison with [2] showed it. And high transverse momenta were first sampled with too few points.

## 6. Limitations

- This is a comparison of numbers. Agreement shows that calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- The input of the paper is given only by references. The mass and width of the W boson and the coupling of the additional photon are inferred from its numbers.
- The differences that are named above are not explained. For the W boson's curves for photons we can only say that our calculation agrees with the earlier table and, at high transverse momentum, with the paper's complete correction.
- The production of a lepton pair by two photons at the lowest order is not included; the paper does not mention it.
- MRST2004QED is an old set of densities. Newer sets have a much smaller uncertainty of the photon density.
- The open points have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 7. How to reproduce the results

### What you need

A Linux machine with git, curl, Erlang/OTP 27, rebar3 and Rust (cargo); rebar3 compile builds the Rust library. No SANC program is needed. The parton densities are a file from the LHAPDF server; they are not part of our repository.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout d0bc95c
rebar3 compile
curl -LO https://lhapdfsets.web.cern.ch/current/MRST2004qed_proton.tar.gz
tar xzf MRST2004qed_proton.tar.gz
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**Physical input.**

| quantity | value |
|---|---|
| energy of the two protons | 14 000 GeV |
| W production: W boson, mass and width | 80.37399 and 2.0836 GeV |
| W production, table of 0707.0423 | 80.425 and 2.124 GeV, MZ 91.1867 GeV |
| Z production: W boson, mass | 80.425 GeV; 80.403 GeV for the table |
| Z boson, mass and width | 91.1876 and 2.4952 GeV |
| Fermi constant | 1.16637e-5 / GeV² |
| quark mixing, ud and cs, us and cd | 0.975, 0.222 |
| muon, mass | 0.105658369 GeV |
| parton densities, scale | MRST2004QED, member 0, mass of the boson |
| cut 1, W | mass above 20 GeV, pseudorapidity of the lepton below 4 |
| cut 1, Z | mass above 20 GeV, both pT above 2 GeV, both pseudorapidities below 3.5 |
| cut 2 | pT of both leptons above 20 GeV, pseudorapidity below 2.5, for the W boson only of the charged lepton |
| coupling of the additional photon | from the Fermi constant; 1/137.03599911 for the table of 0707.0423 |
| table for Z production | both pT above 25 GeV, both pseudorapidities below 2.5 |
| table for W production | pT of the neutrino above 25 GeV, pseudorapidity of the lepton below 1.2 |

**Numerical parameters.**

| quantity | value |
|---|---|
| mass of the quarks | 0.7 GeV |
| points for each shift, tables | 400 000 |
| points for each shift, curves | Z 1 000 000, W 400 000 |
| points for each shift, complete correction | 2 000 000, quarks' photons 1 000 000 |
| random shifts | 8, seed 1 |

### The commands

**All results**

```sh
escript comparison/sanc/gamma_quark.escript \
    MRST2004qed_proton/MRST2004qed_proton_0000.dat
```

This takes about 15 minutes on a computer with 20 cores that also does other work. The random numbers have a fixed seed, so the digits are the same in every run. The output is stored in comparison/sanc/results/gamma_quark.md.

**One part**

```sh
escript comparison/sanc/gamma_quark.escript \
    MRST2004qed_proton/MRST2004qed_proton_0000.dat charged
```

The parts are lowest, neutral, charged, curves_z, curves_w, w_cut1 and w_cut2.

### One result in one command

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  Grid = "MRST2004qed_proton/MRST2004qed_proton_0000.dat",
  #{born := {B, _}, delta := {D, E}} = pq_dy_gq:run(#{boson => w,
      pdf => Grid, mz => 91.1867, pt => {50.0, 25.0},
      eta => {1.2, 1.0e3}, mq => 0.7, points => 100000}),
  io:format("~.3f pb, photons ~.2f +- ~.2f %~n", [B, 100*D, 100*E]),
  halt().'
```

This prints

```sh
13.137 pb, photons 5.28 +- 0.02 %
```

This is the second row of the table for W production, with fewer points. The option boson is w or z, mass the least mass of the pair, pt and eta are the cuts on the charged lepton and on the other one, mq is the quark's mass, and alpha the coupling of the additional photon.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    gamma_quark.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [16].

## 8. Conclusion

The correction from photons in the protons is confirmed for the Z boson and, with the earlier paper, for the W boson: our calculation agrees with SANC and with a second group in both cases. The lowest orders of the two groups for the Z boson are both right for their definition of the masses. The numbers of the paper for its own cuts are less certain. The cut on the neutrino's direction was not used as printed, one cross section is 12 % larger than ours for the printed cuts, and the correction for the W boson has different values in the paper's table and figure. Whoever uses these numbers as a test of a program should take the tables for the photon-induced processes.

## References

[1] P. Richardson, R. R. Sadykov, A. A. Sapronov, M. H. Seymour, P. Z. Skands. QCD parton showers and NLO EW corrections to Drell-Yan. (2010). <https://arxiv.org/abs/1011.5444>

[2] A. B. Arbuzov, R. R. Sadykov. Inverse bremsstrahlung contributions to Drell-Yan like processes. J.Exp.Theor.Phys.106:488-494,2008 (2007). <https://arxiv.org/abs/0707.0423>

[3] S. Dittmaier, M. Kramer. Electroweak radiative corrections to W-boson production at hadron colliders. Phys.Rev.D65:073007,2002 (2001). <https://arxiv.org/abs/hep-ph/0109062>

[4] S. Dittmaier, M. Huber. Radiative corrections to the neutral-current Drell-Yan process in the Standard Model and its minimal supersymmetric extension. JHEP 1001:060,2010 (2009). <https://arxiv.org/abs/0911.2329>

[5] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[6] A. Arbuzov, D. Bardin, S. Bondarenko and others. One-loop corrections to the Drell-Yan process in SANC (I). The charged current case. Eur.Phys.J.C46:407-412,2006; Erratum-ibid.C50:505,2007; Erratum-ibid.C50:505-505,2007 (2005). <https://arxiv.org/abs/hep-ph/0506110>

[7] A. Arbuzov, D. Bardin, S. Bondarenko and others. One-loop corrections to the Drell–Yan process in SANC (II). The neutral current case. Eur.Phys.J.C54:451-460,2008 (2007). <https://arxiv.org/abs/0711.0625>

[8] M. Bahr, S. Gieseke, M. A. Gigg and others. Herwig++ Physics and Manual. Eur.Phys.J.C58:639-707,2008 (2008). <https://arxiv.org/abs/0803.0883>

[9] T. Sjöstrand, S. Mrenna, P. Skands. A Brief Introduction to PYTHIA 8.1. Comput.Phys.Commun.178:852-867,2008 (2007). <https://arxiv.org/abs/0710.3820>

[10] G. Balossini, C. M. C. Calame, G. Montagna and others. Combination of electroweak and QCD corrections to single W production at the Fermilab Tevatron and the CERN LHC. JHEP 1001:013,2010 (2009). <https://arxiv.org/abs/0907.0276>

[11] D. Bardin, S. Bondarenko, S. Jadach, L. Kalinovskaya, W. Placzek. Implementation of SANC EW corrections in WINHAC Monte Carlo generator. Acta Phys.Polon.B40:75-92,2009 (2008). <https://arxiv.org/abs/0806.3822>

[12] A. D. Martin, R. G. Roberts, W. J. Stirling, R. S. Thorne. Parton distributions incorporating QED contributions. Eur.Phys.J.C39:155-161,2005 (2004). <https://arxiv.org/abs/hep-ph/0411040>

[13] A. Buckley, J. Ferrando, S. Lloyd and others. LHAPDF6: parton density access in the LHC precision era. (2014). <https://arxiv.org/abs/1412.7420>

[14] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[15] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[16] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

