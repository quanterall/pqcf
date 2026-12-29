# Evolution of parton densities with photons: QCDNUM+QED recalculated

Quanterall · 2026-12-29  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

The paper arXiv:1401.1133 adds photons to the evolution of parton densities in the program QCDNUM and compares the result with partonevolution, MRST2004QED and APFEL. We repeat the evolution with a new solver in PQCF, an open library in Erlang and Rust. Without photons it reproduces the benchmark tables of the Les Houches workshop, 330 numbers of five digits, within 0.00007 relative up to x = 0.7. With photons it reproduces the paper's figures within their resolution and most curves of relative differences within 0.1 percentage points. The paper explains a difference of 1 to 2 per cent in the photon density by lepton densities. We find another reason: the printed splitting function of the photon has no colour factor and no leptons, and this alone gives the published curve within 0.01 points. The start of the comparison with APFEL is at 2 GeV², not at 2 GeV as stated.

**Keywords:** SANC, QCDNUM, parton densities, DGLAP evolution, photon density, QED corrections, MRST2004QED, APFEL, PQCF, Lean 4, reproduction

## 1. Introduction

The densities of quarks and gluons in the proton change with the scale of a process. Quantum chromodynamics gives the equations of this evolution. Photons change them by a small amount, and they give the proton a density of photons, which matters for lepton pairs of high mass at the LHC [1].

The paper [2] adds photons at the lowest order to a version of QCDNUM [3]. Its author compares the result with three others: the program partonevolution [4], the densities MRST2004QED [5] and the program APFEL [6]. The densities were meant for the photon processes in SANC [7]. We recalculate all three comparisons.

## 2. What is compared

- **Compared**: the densities in the figures with partonevolution and APFEL, the curves of relative differences for the photon in the first and for all nine combinations of densities with MRST2004QED.
- **Added**: the benchmark tables of [8], which test the part without photons much more sharply than any figure.
- **Not compared**: the differences between QCDNUM+QED and APFEL, because we did not run APFEL, and the grids for the cross section of two photons, for which the paper has no numbers.

## 3. Method

### The equations

For each quark q with the charge e the evolution is

dq / d log μ² = P ⊗ (quarks, gluon) + a e² (P₀ ⊗ q + C (x² + (1 − x)²) ⊗ γ),

where P has the first and second order of the strong coupling, a = α / (2π), and P₀ is the splitting function of a quark without its colour factor. The photon density γ gains e² (1 + (1 − x)²) / x from each quark and antiquark and loses

(2/3) (C ∑ e² + N) γ.

Here C is a colour factor and N the number of charged leptons. Physically C = 3 and N = 3. The paper prints C = 1 and N = 0. Both are options of our solver. Splitting functions of higher order in α are known [9] but not used in the paper.

The kernels of the second order in the strong coupling are those of the scheme MS-bar in the form of [10].

### The solver

The densities are given at nodes in x, and between them they are (1 − x)⁴ times cubic polynomials in log(x / (1 − x)). Each kernel becomes a matrix. The scale is integrated with the method of Runge and Kutta. All flavours are evolved directly, so the nine combinations of the paper are not needed for the solution; we form them at the end:

- Δ: up-type minus down-type quarks, with antiquarks
- Σ: the sum of all quarks and antiquarks
- uv, dv: valence quarks
- Δds, Δuc, Δsb: differences of flavours of equal charge, with antiquarks

The loop is written in Rust. One evolution takes about a second.

## 4. Results

### Benchmark tables without photons

**Four tables of hep-ph/0204316 at a scale of 100 GeV, x from 0.0000001 to 0.9; relative differences in units of 0.00001.**

| order | flavours | αs, PQCF | αs, printed | numbers | mean difference | greatest, x to 0.7 | greatest, x = 0.9 |
|---|---|---|---|---|---|---|---|
| first | 4 | 0.117574 | 0.117374 | 77 | 0.9 | 3.7 | 4.5 |
| first | 3 to 5 | 0.122306 | 0.122306 | 88 | 1.2 | 4.8 | 4.9 |
| second | 4 | 0.110902 | 0.110902 | 77 | 1.6 | 4.5 | 22.6 |
| second | 3 to 5 | 0.116032 | 0.116032 | 88 | 1.4 | 7.0 | 34.3 |

The tables have five digits, so the last digit can account for a difference of up to 5 units. The largest differences at x = 0.9 belong to the density of charm, which is tiny there. The strong coupling agrees to six digits in three cases. In the first one we find 0.117574 where the table's caption has 0.117374. The densities of this table agree with ours, so the caption has a misprint.

**The table for the second order with 3 to 5 flavours: ours and, in brackets, the printed value, both rounded to four digits. The index + is the sum of quark and antiquark.**

| x | x uv | 2x (d̄ + ū) | x c₊ | x b₊ | x g |
|---|---|---|---|---|---|
| 1.0e-7 | 1.093e−4 (1.093e−4) | 1.379e2 (1.379e2) | 6.714e1 (6.714e1) | 6.007e1 (6.007e1) | 1.117e3 (1.117e3) |
| 1.0e-6 | 5.553e−4 (5.553e−4) | 6.916e1 (6.916e1) | 3.315e1 (3.315e1) | 2.886e1 (2.886e1) | 5.229e2 (5.229e2) |
| 1.0e-5 | 2.742e−3 (2.742e−3) | 3.300e1 (3.300e1) | 1.537e1 (1.537e1) | 1.289e1 (1.289e1) | 2.275e2 (2.275e2) |
| 1.0e-4 | 1.304e−2 (1.304e−2) | 1.482e1 (1.482e1) | 6.516e0 (6.516e0) | 5.197e0 (5.197e0) | 8.951e1 (8.951e1) |
| 1.0e-3 | 5.851e−2 (5.851e−2) | 6.177e0 (6.177e0) | 2.395e0 (2.395e0) | 1.780e0 (1.780e0) | 3.025e1 (3.025e1) |
| 1.0e-2 | 2.313e−1 (2.313e−1) | 2.250e0 (2.250e0) | 6.523e−1 (6.523e−1) | 4.389e−1 (4.389e−1) | 7.749e0 (7.749e0) |
| 1.0e-1 | 5.532e−1 (5.532e−1) | 3.910e−1 (3.910e−1) | 6.007e−2 (6.007e−2) | 3.544e−2 (3.544e−2) | 8.559e−1 (8.559e−1) |
| 3.0e-1 | 3.513e−1 (3.513e−1) | 3.546e−2 (3.546e−2) | 3.360e−3 (3.360e−3) | 1.904e−3 (1.904e−3) | 7.962e−2 (7.963e−2) |
| 5.0e-1 | 1.213e−1 (1.213e−1) | 2.377e−3 (2.377e−3) | 1.676e−4 (1.676e−4) | 1.002e−4 (1.002e−4) | 7.727e−3 (7.726e−3) |
| 7.0e-1 | 2.010e−2 (2.010e−2) | 5.260e−5 (5.261e−5) | 2.741e−6 (2.741e−6) | 2.009e−6 (2.009e−6) | 3.757e−4 (3.757e−4) |

### The toy model

**Our density divided by QCDNUM+QED in the figures minus one, in per cent; for Δ the difference in units of 0.001. The second column is one unit of the figure's coordinates.**

| density | one pixel | x = 0.0001 | x = 0.001 | x = 0.01 | x = 0.03 | x = 0.1 | x = 0.3 | x = 0.5 | x = 0.7 |
|---|---|---|---|---|---|---|---|---|---|
| Δ | 2.7 | 0.4 | −0.1 | 2.0 | 0.8 | 0.8 | 0.2 | −0.6 | 0.6 |
| Σ | 3.0 | 0.1 | 0.3 | 0.7 | −1.2 | −0.3 | −0.8 | −0.8 | −5.7 |
| g | 4.2 | −3.3 | −2.5 | −3.9 | −2.0 | −1.4 | −3.7 | −5.2 | −11.9 |
| γ | 3.6 | −0.3 | −1.0 | −1.7 | −3.0 | −1.1 | −2.9 | −3.8 | −8.1 |
| dv | 3.1 | 1.6 | 0.6 | 1.7 | 2.2 | −0.5 | 0.3 | −1.7 | −7.4 |
| uv | 2.4 | −1.7 | −0.5 | −0.9 | 0.0 | −1.5 | −2.4 | −1.9 | −6.4 |
| Δds | 3.1 | 1.3 | 0.1 | 1.6 | 2.2 | −0.5 | 0.3 | −1.7 | −7.4 |
| Δuc | 2.6 | 0.0 | −0.2 | −1.8 | −0.8 | −0.1 | −1.6 | −2.3 | −6.8 |

The figures show the densities on logarithmic axes over many decades, and one unit of their coordinates is 2 to 4 per cent. Most differences are of this size. At x = 0.7 the curves are so steep that one unit along the horizontal axis changes them by about 5 to 10 per cent.

### The photon density and its colour factor

**The photon density for three forms of the photon's loss relative to the one with C = 3 and N = 3, in per cent, and the published difference between QCDNUM+QED and partonevolution.**

| photon's loss | x = 0.0001 | x = 0.001 | x = 0.01 | x = 0.03 | x = 0.1 | x = 0.3 | x = 0.5 | x = 0.7 |
|---|---|---|---|---|---|---|---|---|
| as printed, no colour factor | 1.345 | 1.465 | 1.610 | 1.685 | 1.772 | 1.878 | 1.966 | 2.073 |
| with colour factor, no leptons | 0.771 | 0.839 | 0.922 | 0.964 | 1.013 | 1.074 | 1.124 | 1.185 |
| figure: QCDNUM+QED over partonevolution | 1.338 | 1.461 | 1.604 | 1.685 | 1.767 | 1.890 | 1.971 | 2.074 |

The published curve is the first line, within 0.012 points at all eight values of x. So QCDNUM+QED uses the splitting function as printed, with C = 1 and N = 0, and partonevolution has the colour factor and the leptons. The paper explains the difference by the contribution of lepton densities. In our calculation these densities are left out in all lines, so they are not the reason; only their part in the photon's loss is.

Two arguments show that the factor belongs there. A photon can become a quark pair of each of three colours, and then momentum is conserved only if the loss has the same factor as the gain. And the running coupling of the paper has the coefficient 38/9, which is (2/3)(C ∑ e² + N) for four flavours, C = 3 and N = 3. The printed splitting function gives 20/27.

### MRST2004QED

**The densities of MRST2004QED at 2 GeV, evolved to 100 GeV and divided by the same set at 100 GeV, minus one, in per cent.**

| density | evolution | x = 0.0001 | x = 0.001 | x = 0.01 | x = 0.03 | x = 0.1 | x = 0.3 | x = 0.5 | x = 0.7 |
|---|---|---|---|---|---|---|---|---|---|
| Δ | PQCF, αs = 0.1205 | −0.84 | −0.98 | −1.09 | −1.20 | 0.13 | −0.33 | −0.37 | −0.06 |
| Δ | PQCF, αs = 0.1208 | 0.01 | −0.38 | −0.80 | −1.14 | 0.34 | −0.62 | −0.88 | −0.81 |
| Δ | QCDNUM+QED, figure | 0.07 | −0.23 | −0.56 | −0.83 | 0.05 | −0.68 | −0.95 | −0.87 |
| Σ | PQCF, αs = 0.1205 | −0.02 | −0.07 | −0.13 | −0.14 | −0.13 | −0.07 | −0.08 | −0.16 |
| Σ | PQCF, αs = 0.1208 | 0.83 | 0.54 | 0.18 | −0.01 | −0.23 | −0.42 | −0.62 | −0.92 |
| Σ | QCDNUM+QED, figure | 0.81 | 0.52 | 0.15 | −0.05 | −0.28 | −0.48 | −0.68 | −0.99 |
| g | PQCF, αs = 0.1205 | 0.08 | 0.11 | 0.09 | 0.06 | 0.01 | −0.08 | −0.20 | −1.25 |
| g | PQCF, αs = 0.1208 | 0.73 | 0.54 | 0.24 | 0.03 | −0.26 | −0.71 | −1.15 | −2.58 |
| g | QCDNUM+QED, figure | 0.70 | 0.50 | 0.19 | −0.03 | −0.34 | −0.79 | −1.24 | −2.48 |
| γ | PQCF, αs = 0.1205 | −0.21 | −0.15 | −0.09 | −0.07 | −0.00 | 0.20 | 0.11 | −0.08 |
| γ | PQCF, αs = 0.1208 | 0.20 | 0.05 | −0.07 | −0.09 | −0.05 | 0.14 | 0.06 | −0.12 |
| γ | QCDNUM+QED, figure | 0.28 | 0.07 | −0.07 | −0.09 | −0.11 | −0.09 | −0.30 | −5.67 |
| dv | PQCF, αs = 0.1205 | 1.00 | 0.13 | 0.02 | 0.00 | −0.03 | −0.06 | −0.10 | −0.25 |
| dv | PQCF, αs = 0.1208 | 1.34 | 0.40 | 0.15 | 0.03 | −0.16 | −0.43 | −0.66 | −1.03 |
| dv | QCDNUM+QED, figure | 1.58 | 0.48 | 0.17 | 0.03 | −0.19 | −0.48 | −0.73 | −1.18 |
| uv | PQCF, αs = 0.1205 | 0.64 | 0.18 | 0.04 | 0.01 | −0.02 | −0.05 | −0.08 | −0.03 |
| uv | PQCF, αs = 0.1208 | 0.87 | 0.43 | 0.21 | 0.10 | −0.10 | −0.38 | −0.61 | −0.78 |
| uv | QCDNUM+QED, figure | 1.03 | 0.52 | 0.26 | 0.11 | −0.13 | −0.43 | −0.66 | −0.85 |
| Δds | PQCF, αs = 0.1205 | −0.05 | −0.01 | −0.00 | −0.01 | −0.04 | −0.07 | 0.06 | 0.51 |
| Δds | PQCF, αs = 0.1208 | −0.12 | −0.03 | 0.01 | −0.04 | −0.21 | −0.45 | −0.50 | −0.29 |
| Δds | QCDNUM+QED, figure | −0.13 | −0.03 | 0.01 | −0.05 | −0.23 | −0.50 | −0.58 | −0.48 |
| Δuc | PQCF, αs = 0.1205 | 0.32 | 0.28 | 0.16 | 0.12 | 0.09 | 0.05 | 0.03 | 0.02 |
| Δuc | PQCF, αs = 0.1208 | 0.26 | 0.24 | 0.15 | 0.09 | −0.02 | −0.29 | −0.50 | −0.73 |
| Δuc | QCDNUM+QED, figure | −0.28 | −0.36 | −0.21 | −0.11 | −0.15 | −0.50 | −0.83 | −1.18 |
| Δsb | PQCF, αs = 0.1205 | 4.18 | 3.11 | 2.04 | 1.50 | 0.80 | −2.78 | −23.33 | −80.95 |
| Δsb | PQCF, αs = 0.1208 | 4.74 | 3.50 | 2.22 | 1.54 | 0.64 | −3.19 | −23.83 | −81.17 |
| Δsb | QCDNUM+QED, figure | −0.38 | −0.36 | −0.34 | −0.32 | −0.49 | −3.69 | – | – |

- **Agreement with the set**: with its own coupling, 0.1205 at the mass of the Z boson, our evolution gives back the quark sum, the gluon and the photon mostly within 0.2 per cent.
- **Agreement with the paper**: with 0.1208 our curves follow those of the paper within about 0.1 points for Σ, g, uv, dv and Δds, except at the ends of the range. The paper does not print its coupling.
- **Coupling of the photon**: here it is fixed, 1/137, unlike in the toy model. A running coupling would give 1.5 to 4.6 per cent more photons for x up to 0.1.
- **Open**: Δuc differs from the curve by up to 0.6 points and Δsb by up to 5 points at small x. The latter depends strongly on the scale at which b quarks begin: with 4.15 instead of 4.3 GeV it is 2 points.

**Other assumptions, in per cent, with a strong coupling of 0.1208.**

| density | assumption | x = 0.0001 | x = 0.001 | x = 0.01 | x = 0.03 | x = 0.1 | x = 0.3 | x = 0.5 | x = 0.7 |
|---|---|---|---|---|---|---|---|---|---|
| γ | α fixed, no colour factor | 0.20 | 0.05 | −0.07 | −0.09 | −0.05 | 0.14 | 0.06 | −0.12 |
| γ | α fixed, colour factor | −0.53 | −0.83 | −1.12 | −1.23 | −1.27 | −1.17 | −1.30 | −1.51 |
| γ | α running, no colour factor | 4.63 | 3.70 | 2.56 | 2.03 | 1.54 | 1.15 | 0.71 | 0.23 |
| γ | QCDNUM+QED, figure | 0.28 | 0.07 | −0.07 | −0.09 | −0.11 | −0.09 | −0.30 | −5.67 |
| Δsb | b quark from 4.3 GeV | 4.74 | 3.50 | 2.22 | 1.54 | 0.64 | −3.19 | −23.83 | −81.17 |
| Δsb | b quark from 4.15 GeV | 1.74 | 1.18 | 0.65 | 0.36 | −0.12 | −3.69 | −24.21 | −81.32 |
| Δsb | QCDNUM+QED, figure | −0.38 | −0.36 | −0.34 | −0.32 | −0.49 | −3.69 | – | – |

### The comparison with APFEL

**Our densities divided by QCDNUM+QED in the figures for APFEL, minus one, in per cent; for Δ the difference itself.**

| start | density | x = 0.0001 | x = 0.001 | x = 0.01 | x = 0.1 | x = 0.3 |
|---|---|---|---|---|---|---|
| 2 GeV² | Δ | −0.03 | −0.02 | −0.01 | −0.00 | −0.01 |
| 2 GeV² | Σ | −0.7 | 0.1 | 0.1 | −1.5 | −1.4 |
| 2 GeV² | g | 0.5 | 1.9 | −0.4 | −0.1 | −1.5 |
| 2 GeV² | γ | −1.5 | −2.3 | −0.5 | −1.7 | −2.3 |
| 2 GeV² | dv | 2.7 | 2.1 | 2.5 | −0.0 | −0.1 |
| 2 GeV² | uv | 1.6 | 1.0 | 1.2 | 0.3 | 0.3 |
| 2 GeV² | Δds | 0.2 | 0.4 | 1.1 | 0.7 | −0.6 |
| 2 GeV² | Δuc | −0.9 | −2.2 | −0.6 | −1.5 | −1.6 |
| 2 GeV² | Δsb | 0.9 | 0.4 | −0.1 | −0.8 | −2.0 |
| 2 GeV, αs = 0.35 there | Δ | 0.08 | −0.05 | −0.04 | −0.01 | −0.01 |
| 2 GeV, αs = 0.35 there | Σ | −7.6 | −4.5 | −1.7 | −0.2 | 2.2 |
| 2 GeV, αs = 0.35 there | g | −7.6 | −3.6 | −2.5 | 2.7 | 4.9 |
| 2 GeV, αs = 0.35 there | γ | −13.1 | −12.0 | −8.5 | −8.0 | −7.5 |
| 2 GeV, αs = 0.35 there | dv | −1.7 | −1.2 | 0.7 | 1.1 | 3.8 |
| 2 GeV, αs = 0.35 there | uv | −2.9 | −2.4 | −0.8 | 1.1 | 3.7 |
| 2 GeV, αs = 0.35 there | Δds | 0.5 | 0.6 | 1.2 | 2.2 | 3.4 |
| 2 GeV, αs = 0.35 there | Δuc | −0.6 | −2.0 | −0.5 | −0.4 | 1.8 |
| 2 GeV, αs = 0.35 there | Δsb | −25.7 | −20.5 | −13.9 | −5.8 | −1.7 |

The paper takes the start values from [8] and says that the evolution begins at 2 GeV. In that reference they belong to 2 GeV², which is 1.41 GeV. With this start the curves agree within their resolution. With a start at 2 GeV they do not: Δsb would be 20 per cent lower at x = 0.001.

### The cross section of two photons

The formula of the paper for two photons to a lepton pair, with the flux of both photons, follows from the lowest order: the Jacobian is 2M²/s and the angular part becomes 1 + tanh² z. We confirm it; Lean checks the algebra.

## 5. How the calculation is checked

- In Rust: the splitting functions of both orders conserve the number of quarks and the momentum to eight digits for 3, 4 and 5 flavours, and the matrices agree with direct integration, more closely with more nodes.
- In Erlang: selected numbers of the benchmark tables; quark number and momentum with photons, with and without the colour factor; the loss of a photon that evolves alone.
- Lean 4, a proof assistant [11], checks six statements [12]: the momentum that a photon gives to a quark pair, the loss that follows from it, the coefficients 38/9 and 20/27, the running coupling, the charges in the paper's basis, and the formula for two photons. It does not certify the solver or the kernels of the second order.

## 6. Limitations

- The published values are read from figures. None of the other programs was run.
- The strong coupling of 0.1208 and the fixed coupling of the photon were found by trying values, not taken from the paper.
- That QCDNUM+QED uses the printed splitting function is an inference from the numbers. We have not seen its code.
- Densities of leptons are not evolved. Today the photon density is known much better from another method [13] than from the models of that time [14].
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 7. How to reproduce the results

### What you need

A Linux machine with git, curl, Erlang/OTP 27, rebar3 and Rust (cargo); rebar3 compile builds the Rust library. The densities MRST2004QED are a file from the LHAPDF server [15]; it is not part of our repository.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout XXXXXXX
rebar3 compile
curl -LO https://lhapdfsets.web.cern.ch/current/MRST2004qed_proton.tar.gz
tar xzf MRST2004qed_proton.tar.gz
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**Physical input.**

| part | values |
|---|---|
| benchmark tables | strong coupling 0.35 at 2 GeV², thresholds at 1.41 and 4.5 GeV |
| toy model | four flavours, 2 to 100 GeV, couplings as printed in the paper |
| MRST2004QED | 2 to 100 GeV, thresholds at 1.43 and 4.3 GeV, coupling 0.1205 or 0.1208 at 91.1876 GeV, α = 1/137.035999 |
| comparison with APFEL | as the benchmark tables, with the running α of the toy model |

**Numerical parameters.**

| quantity | value |
|---|---|
| nodes in x | 250 from 0.00001 to 0.999, for the benchmark 300 from 0.0000001 |
| steps | 8 for each unit of log μ² |

### The commands

**All results**

```sh
P=MRST2004qed_proton/MRST2004qed_proton_0000.dat
escript comparison/sanc/sanc_evolution.escript $P
```

This takes less than one minute. There are no random numbers. The output is stored in comparison/sanc/results/sanc_evolution.md.

### One result in one command

This needs no file of densities.

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  X = pq_dglap:grid(1.0e-5, 1.0e-3, 200),
  F = fun(C, L) -> O = #{from => 2.0, to => 100.0, colour => C, leptons => L},
        R = pq_dglap:evolve(pq_dglap:toy(X),
                            maps:merge(pq_dglap:toy_couplings(), O)),
        pq_dglap:at(0.1, X, maps:get(photon, R)) end,
  [A, B] = [F(1, 0), F(3, 3)],
  io:format("~.4e ~.4e ~.3f %~n", [A, B, 100 * (A / B - 1)]), halt().'
```

This prints the photon density x γ of the toy model at x = 0.1 with the printed loss, with colour factor and leptons, and the difference:

```sh
4.251e-3 4.177e-3 1.772 %
```

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    sanc_evolution.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [16].

## 8. Conclusion

The evolution of QCDNUM+QED is reproduced, and a new solver in PQCF is checked against benchmark tables of five digits. A reader of the paper should know two things. The photon density of the toy model is 1.3 to 2.1 per cent too high, because the photon's splitting into quarks lacks the colour factor and that into leptons is missing. And the comparison with APFEL starts at 2 GeV², not at 2 GeV.

## References

[1] S. Dittmaier, M. Huber. Radiative corrections to the neutral-current Drell-Yan process in the Standard Model and its minimal supersymmetric extension. JHEP 1001:060,2010 (2009). <https://arxiv.org/abs/0911.2329>

[2] R. Sadykov. Impact of QED radiative corrections on Parton Distribution Functions. (2014). <https://arxiv.org/abs/1401.1133>

[3] M. Botje. QCDNUM: Fast QCD Evolution and Convolution. Comput.Phys.Commun.182:490-532,2011 (2010). <https://arxiv.org/abs/1005.1481>

[4] S. Weinzierl. Fast evolution of parton distributions. Comput.Phys.Commun. 148 (2002) 314-326 (2002). <https://arxiv.org/abs/hep-ph/0203112>

[5] A. D. Martin, R. G. Roberts, W. J. Stirling, R. S. Thorne. Parton distributions incorporating QED contributions. Eur.Phys.J.C39:155-161,2005 (2004). <https://arxiv.org/abs/hep-ph/0411040>

[6] V. Bertone, S. Carrazza, J. Rojo. APFEL: A PDF Evolution Library with QED corrections. (2013). <https://arxiv.org/abs/1310.1394>

[7] A. Andonov, A. Arbuzov, D. Bardin and others. Standard SANC Modules. Comput. Phys. Commun. 181, 305 (2010). <https://arxiv.org/abs/0812.4207>

[8] S. Alekhin, C. Balazs, R. Ball and others. The QCD/SM Working Group: Summary Report. (2002). <https://arxiv.org/abs/hep-ph/0204316>

[9] D. de Florian, G. F. R. Sborlini, G. Rodrigo. QED corrections to the Altarelli-Parisi splitting functions. Eur. Phys. J. C76 (2016) no.5, 282 (2015). <https://arxiv.org/abs/1512.00612>

[10] R. K. Ellis, W. Vogelsang. The evolution of parton distributions beyond leading order: the singlet case. (1996). <https://arxiv.org/abs/hep-ph/9602356>

[11] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[12] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[13] A. V. Manohar, P. Nason, G. P. Salam, G. Zanderighi. The Photon Content of the Proton. (2017). <https://arxiv.org/abs/1708.01256>

[14] The NNPDF Collaboration, R. D. Ball, V. Bertone and others. Parton distributions with QED corrections. (2013). <https://arxiv.org/abs/1308.0598>

[15] A. Buckley, J. Ferrando, S. Lloyd and others. LHAPDF6: parton density access in the LHC precision era. (2014). <https://arxiv.org/abs/1412.7420>

[16] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

