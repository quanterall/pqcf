# Photons from the leptons of Z and W bosons at the LHC: the curves of SANC recalculated

Quanterall · 2026-12-28  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

The paper [1] compares two programs, SANC and PHOTOS, for photons that are radiated by the leptons from Z and W bosons in proton-proton collisions at 7 TeV. It shows its results as figures only. We read twelve curves of SANC from the drawing coordinates in the paper's files and calculate them with our own program. The curves are the corrections with one photon to the distributions in the mass or transverse mass and in the transverse momentum of the lepton, for muons, for electrons and for electrons combined with near photons. All twelve agree, with a mean difference of 0.05 to 0.16 percentage points for corrections between −34 and +162 per cent. The agreement depends on the energy that separates soft from hard photons. The paper does not give this value for its figures; we infer 0.003 of half the boson's mass for the Z boson, and smaller values for the W boson. The effect of this parameter, which the paper shows in one more figure, is also reproduced. The formula printed for the separation of photons in W decays leaves a correction of −0.34 per cent where the text says zero; the curves correspond to the text.

**Keywords:** final-state radiation, QED bremsstrahlung, Z boson, W boson, Drell-Yan process, PHOTOS, SANC, parton densities, PQCF, Lean 4, reproduction

## 1. Introduction

A lepton from the decay of a Z or W boson radiates photons. This changes the measured mass of the lepton pair and the transverse momentum of the lepton, and it matters for measurements of the W boson's mass. Two kinds of programs describe it. PHOTOS [2, 3, 4, 5] adds photons to events that another generator, here PYTHIA 8 [6], has produced. SANC [7, 8, 9] calculates the complete first order.

The paper [1] compares both. For one photon they agree so well that the difference cannot be seen in most of its figures. A third calculation, which shares no code with either, tests both at once.

## 2. What is compared

- **Compared**: the correction with one photon, δ = (σ with one photon − σ lowest order) / σ lowest order, in 40 bins each. For Z → l⁻l⁺ in the mass of the pair, for W → l ν in the transverse mass, for both in the transverse momentum pT of the lepton. Each for muons, for electrons, and for electrons whose momentum is combined with that of a near photon. Also the figure on the dependence on the energy that separates soft from hard photons.
- **Not compared**: the distributions in the pseudorapidity of the lepton, the corrections with several photons and with additional lepton pairs, the interference of photons from quarks and leptons, and the ratios at lowest order.

## 3. Method

### Reading the figures

The figures are drawings with coordinates. The height of each bin was converted to per cent with the labels of the axis. One unit of the drawing is between 0.006 and 0.2 percentage points; half a unit is added to the error in the comparison. The statistical errors of the paper's curves are not given.

### The calculation

- **Z boson**: the complete amplitude of a quark pair to a lepton pair and a photon, with photon and Z exchange and the lepton's mass, but only with the photon from the leptons. This part is independent of the rest. Virtual and soft photons are fixed by the known total, 3α/4π.
- **W boson**: the photon from the lepton and from the W boson, for the decay of a W boson whose mass is that of all decay products together. The total correction to the decay is zero, as the paper prescribes.
- **Integration**: for each photon the lowest order is subtracted at the same energy, so that the total rate is exact in the mean and large logarithms cancel. The eight-dimensional integral uses evenly distributed points with random shifts; the error comes from eight independent shifts. The loop is written in Rust.
- **Parton densities**: the set CTEQ6L1 [10] from the grid files of LHAPDF [11], read by our own program.

## 4. Results

### All curves

**Agreement of the twelve curves over 40 bins. The first number is the factor between our curve and the paper's. Differences and errors are in percentage points; the last column is the largest difference in units of our error.**

| boson, leptons | curve | PQCF / paper | mean difference | mean error | χ² per bin | largest |
|---|---|---|---|---|---|---|
| Z, muons | mass | 0.9991 | 0.077 | 0.062 | 1.28 | 2.7 |
| Z, muons | pT | 1.0013 | 0.065 | 0.102 | 1.23 | 2.6 |
| Z, electrons | mass | 1.0003 | 0.156 | 0.128 | 1.16 | 2.6 |
| Z, electrons | pT | 1.0004 | 0.087 | 0.141 | 1.37 | 3.6 |
| Z, electrons, combined | mass | 1.0006 | 0.149 | 0.140 | 1.58 | 3.3 |
| Z, electrons, combined | pT | 1.0019 | 0.074 | 0.147 | 1.37 | 3.5 |
| W, muon | mass | 0.9967 | 0.089 | 0.096 | 1.47 | 3.1 |
| W, muon | pT | 0.9977 | 0.049 | 0.073 | 0.93 | 2.7 |
| W, electron | mass | 0.9984 | 0.119 | 0.141 | 0.85 | 1.9 |
| W, electron | pT | 0.9995 | 0.081 | 0.115 | 1.04 | 2.8 |
| W, electron, combined | mass | 0.9941 | 0.128 | 0.170 | 0.87 | 2.4 |
| W, electron, combined | pT | 0.9950 | 0.097 | 0.140 | 0.86 | 2.7 |

All twelve curves agree. The mean difference is about as large as our error, and χ² per bin is between 0.85 and 1.58. A few bins differ by three errors or more; an error from eight shifts is itself uncertain by about a quarter, and the statistical errors of the paper are not known. The factors for combined electrons from the W boson are 0.5 to 0.6 % below one, but the corrections are small there and the difference is within the errors.

### The mass of a muon pair

**Correction to the distribution in the mass of the muon pair, in per cent, near the Z boson's mass.**

| mass, GeV | PQCF | error | paper |
|---|---|---|---|
| 80.5 | 82.58 | 0.07 | 82.42 |
| 81.5 | 78.80 | 0.04 | 78.89 |
| 82.5 | 74.01 | 0.04 | 74.14 |
| 83.5 | 67.92 | 0.04 | 68.08 |
| 84.5 | 60.56 | 0.06 | 60.71 |
| 85.5 | 51.99 | 0.03 | 52.02 |
| 86.5 | 41.93 | 0.02 | 41.92 |
| 87.5 | 30.43 | 0.01 | 30.40 |
| 88.5 | 17.39 | 0.01 | 17.48 |
| 89.5 | 3.12 | 0.01 | 3.13 |
| 90.5 | −10.33 | 0.00 | −10.30 |
| 91.5 | −17.39 | 0.00 | −17.37 |
| 92.5 | −18.25 | 0.00 | −18.28 |
| 93.5 | −17.10 | 0.01 | −17.07 |
| 94.5 | −15.88 | 0.01 | −15.86 |
| 95.5 | −14.86 | 0.02 | −14.85 |
| 96.5 | −13.95 | 0.03 | −13.94 |
| 97.5 | −13.27 | 0.03 | −13.23 |
| 98.5 | −12.57 | 0.03 | −12.63 |
| 99.5 | −12.08 | 0.04 | −12.02 |
| 100.5 | −11.62 | 0.02 | −11.62 |
| 101.5 | −11.09 | 0.05 | −11.21 |

Below the resonance the correction is very large: photons move events from the high peak to lower masses, where there were few. For electrons it is about 160 % at the highest point.

### The transverse momentum of an electron from a W boson

**Correction to the distribution in the transverse momentum of the electron, in per cent, near half the W boson's mass.**

| pT, GeV | PQCF | error | paper |
|---|---|---|---|
| 30.5 | 1.61 | 0.04 | 1.50 |
| 31.5 | 0.96 | 0.04 | 0.95 |
| 32.5 | 0.34 | 0.03 | 0.35 |
| 33.5 | −0.32 | 0.02 | −0.31 |
| 34.5 | −1.13 | 0.03 | −1.11 |
| 35.5 | −1.99 | 0.04 | −2.05 |
| 36.5 | −3.32 | 0.03 | −3.29 |
| 37.5 | −4.98 | 0.02 | −4.99 |
| 38.5 | −7.75 | 0.01 | −7.80 |
| 39.5 | −13.47 | 0.01 | −13.47 |
| 40.5 | −18.93 | 0.01 | −18.95 |
| 41.5 | −16.96 | 0.04 | −16.96 |
| 42.5 | −14.92 | 0.12 | −14.85 |
| 43.5 | −13.48 | 0.15 | −13.55 |
| 44.5 | −12.38 | 0.21 | −12.67 |
| 45.5 | −11.94 | 0.24 | −12.01 |
| 46.5 | −11.81 | 0.23 | −11.52 |
| 47.5 | −11.06 | 0.10 | −11.10 |
| 48.5 | −10.43 | 0.44 | −10.77 |

### The energy that separates soft from hard photons

Photons below this energy are counted, but their effect on the leptons is neglected. We call the energy the cut-off, in units of half the boson's mass. The paper says that its two programs were tuned to the same value, but it does not give it for these figures. We calculated all curves with four values.

**Z boson: χ² per bin in the mass, then in pT, for four values of the cut-off.**

| leptons | 3e-3 | 1e-3 | 1e-4 | 1e-5 |
|---|---|---|---|---|
| muons | 1.3, 1.4 | 9.1, 2.5 | 18.4, 4.8 | 17.8, 3.7 |
| electrons | 0.9, 1.2 | 7.4, 3.4 | 16.0, 5.0 | 16.0, 4.6 |
| electrons, combined | 1.5, 1.3 | 4.3, 1.2 | 8.5, 1.6 | 9.4, 1.6 |

**W boson: χ² per bin in the transverse mass, then in pT.**

| leptons | 3e-3 | 1e-3 | 1e-4 | 1e-5 |
|---|---|---|---|---|
| muons | 7.8, 25.0 | 1.9, 3.1 | 1.0, 1.8 | 1.3, 1.2 |
| electrons | 9.8, 24.3 | 1.0, 1.3 | 1.4, 3.4 | 1.2, 2.4 |
| electrons, combined | 1.8, 5.6 | 0.8, 1.0 | 1.1, 1.3 | 0.8, 0.7 |

- **Z boson**: only 0.003 describes the curves, for all three kinds of leptons.
- **W boson, muons**: 0.0001 or less.
- **W boson, electrons**: 0.001 is best. For combined electrons every value from 0.001 down is possible.

The curves for W bosons therefore do not all seem to have the same cut-off. This is a conclusion from the numbers, not information from the paper. In the table of all curves we use 0.003 for the Z boson, 0.001 for W → e ν and 0.00001 for the other two.

The paper has a figure on this effect for Z → μ μ. We compare the change relative to the cut-off 0.003.

**Change of the mass distribution when the cut-off is lowered from 0.003, in per cent. Our error is at most 0.07 in these bins; each value is followed by the paper's.**

| mass, GeV | cut-off 1e-3 | paper | cut-off 1e-4 | paper | cut-off 1e-5 | paper |
|---|---|---|---|---|---|---|
| 84.5 | 0.13 | 0.07 | 0.20 | 0.11 | 0.17 | 0.14 |
| 85.5 | 0.06 | 0.10 | 0.17 | 0.12 | 0.17 | 0.13 |
| 86.5 | 0.12 | 0.13 | 0.19 | 0.20 | 0.19 | 0.21 |
| 87.5 | 0.17 | 0.18 | 0.24 | 0.28 | 0.27 | 0.26 |
| 88.5 | 0.32 | 0.28 | 0.44 | 0.39 | 0.47 | 0.41 |
| 89.5 | 0.39 | 0.39 | 0.56 | 0.57 | 0.57 | 0.58 |
| 90.5 | 0.33 | 0.32 | 0.48 | 0.46 | 0.49 | 0.48 |
| 91.5 | −0.23 | −0.25 | −0.33 | −0.35 | −0.33 | −0.36 |
| 92.5 | −0.49 | −0.51 | −0.72 | −0.74 | −0.74 | −0.77 |
| 93.5 | −0.43 | −0.45 | −0.63 | −0.65 | −0.65 | −0.67 |
| 94.5 | −0.33 | −0.33 | −0.48 | −0.50 | −0.49 | −0.52 |
| 95.5 | −0.28 | −0.29 | −0.39 | −0.40 | −0.39 | −0.40 |
| 96.5 | −0.21 | −0.25 | −0.32 | −0.36 | −0.36 | −0.38 |
| 97.5 | −0.18 | −0.19 | −0.27 | −0.26 | −0.24 | −0.33 |
| 98.5 | −0.20 | −0.20 | −0.24 | −0.30 | −0.26 | −0.23 |
| 99.5 | −0.12 | −0.15 | −0.19 | −0.20 | −0.22 | −0.38 |

Between 87 and 97 GeV the values agree within 0.06 percentage points. Compared with the smallest cut-off, the value 0.003 makes the distribution too low by up to 0.6 % below the peak and too high by up to 0.7 % above it. This is more than the 0.01 % at which the two programs agree with each other: they agree because they make the same approximation. The paper points out this effect itself, and recommends programs with several photons for practical use.

### Photons in W decays

For the W boson the photon from the lepton alone is not a meaningful quantity. The paper separates it from the rest with a scale μ, and says that μ = MW exp(−11/12) makes the total photon correction to the decay zero. The printed formula has two parts, one with the squared charges of the fermions and one with that of the W boson. The scale makes the first part zero. The second, α/π (11/6 − π²/3), does not contain the scale and is −0.34 %. The averaged difference between our curves, calculated with a total of zero, and the paper's is less than 0.02 percentage points for all six curves. So the curves correspond to the text, and the formula or the scale in the paper is incomplete.

## 5. How the calculation is checked

- For light leptons and without cuts, the mass distribution agrees with the closed formula for the spectrum of the photon [12] within 1 % and the statistical error.
- When every photon is combined with a lepton, the mass of the pair does not change. The program then gives 3α/4π in every bin.
- The rate does not change for the W boson, and the results do not depend on the cut-off when it is small enough. This test is part of the program's Rust library.
- With the photon's momentum in place of its polarisation, the amplitude for the W boson vanishes.
- The momentum fractions of all partons in the grid add up to 0.999.
- Lean 4, a proof assistant [13], checks eight statements: the kinematics, the pole of the spectrum, the cancellation of the W boson's propagator, the subtraction, the interpolation of the grid, and the two parts of the formula for W decays [14]. It does not certify the integration.

One error was found on the way. In four of the published curves neighbouring bins have the same height and are drawn as one line; our first reading was wrong by one bin after this point. The heights are now read at the centre of each bin.

## 6. Limitations

- This is a comparison of numbers. Agreement shows that calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- The cut-off is chosen so that the curves agree, one value for the three curves of the Z boson and two for the W boson. Without this choice the Z boson's curves differ by up to 0.6 percentage points for muons and 1.1 for electrons near the resonance.
- The coupling of the photon, 1/137.036, is inferred. The Fermi constant printed in the paper, 1.6637 × 10⁻⁵, seems to be a misprint for 1.16637 × 10⁻⁵; it cancels in the corrections.
- Bins far from the resonance and at high pT have errors of 0.2 to 0.9 percentage points.
- PHOTOS itself was not run.
- The open points have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 7. How to reproduce the results

### What you need

A Linux machine with git, curl, Erlang/OTP 27, rebar3 and Rust (cargo); rebar3 compile builds the Rust library. No SANC or PHOTOS program is needed. The parton densities are a file of 0.3 MB from the LHAPDF server; they are not part of our repository.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout 80ac5c6
rebar3 compile
curl -LO https://lhapdfsets.web.cern.ch/current/cteq6l1.tar.gz
tar xzf cteq6l1.tar.gz
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**Physical input. All values except the coupling are from the paper.**

| quantity | value |
|---|---|
| energy of the two protons | 7000 GeV |
| W boson, mass and width | 80.403 and 2.091 GeV |
| Z boson, mass and width | 91.1876 and 2.4952 GeV |
| dependence of the widths | proportional to the squared mass of the pair |
| quark mixing, ud, us, cd, cs | 0.9738, 0.2272, 0.2271, 0.9730 |
| electron and muon, mass | 0.511 MeV, 0.10566 GeV |
| coupling of the photon | 1/137.03599911 |
| parton densities, scale | CTEQ6L1, mass of the lepton pair and photon |
| Z boson, cuts | both pT above 15 GeV, mass 70 to 110 GeV |
| W boson, cuts | both pT above 0.1 GeV |
| combined electrons | photon within ΔR = 0.1 |

The cuts of the paper on the pseudorapidity, 10, are so wide that they are left out.

**Numerical parameters.**

| quantity | value |
|---|---|
| cut-off, Z boson | 0.003 |
| cut-off, W → e ν | 0.001 |
| cut-off, W → μ ν and combined electrons | 0.00001 |
| points for each shift, Z and W boson | 2 000 000 and 3 000 000 |
| points for each shift, tables of χ² | 1 000 000 |
| random shifts | 8, seed 1 |
| mass before radiation, Z boson | 65 to 1000 GeV |
| mass before radiation, W boson | 20 to 1000 GeV |

### The commands

**All results**

```sh
escript comparison/sanc/photos.escript cteq6l1/cteq6l1_0000.dat
```

This takes five to ten minutes on a computer with 20 cores. The random numbers have a fixed seed, so the digits are the same in every run. The output is stored in comparison/sanc/results/photos.md.

**One part**

```sh
escript comparison/sanc/photos.escript cteq6l1/cteq6l1_0000.dat z_mu
```

The parts are z_mu, z_el, z_calo, w_mu, w_el, w_calo, cutoff, scan_z and scan_w. The word calo stands for combined electrons.

### One result in one command

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  #{mass := M} = pq_dy_fsr:corrections(#{boson => z, ml => 0.10566,
      cut => 3.0e-3, bins => 8, pdf => "cteq6l1/cteq6l1_0000.dat"}),
  [io:format("~.1f GeV: ~.2f %~n", [X, 100 * D]) || {X, D, _} <- M],
  halt().'
```

This prints

```sh
72.5 GeV: 76.47 %
77.5 GeV: 85.89 %
82.5 GeV: 70.48 %
87.5 GeV: 16.81 %
92.5 GeV: -15.25 %
97.5 GeV: -13.78 %
102.5 GeV: -10.92 %
107.5 GeV: -9.48 %
```

This is the correction for Z → μ μ in eight bins of the mass. The option boson is z or w, ml the mass of the lepton in GeV, cone the distance for combined electrons, cut the cut-off, and transverse in place of mass in the result gives the distribution in pT.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    photos.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [15].

## 8. Conclusion

The corrections with one photon in the paper are confirmed for both bosons, for muons and for electrons, by a calculation that is independent of SANC and PHOTOS. Whoever repeats them needs the cut-off for soft photons, which changes the distributions near the resonance by up to 0.7 %; the values are inferred here. The formula for the photon correction to the W decay does not give zero with the printed scale, although the curves were made with zero.

## References

[1] A. B. Arbuzov, R. R. Sadykov, Z. Was. QED Bremsstrahlung in decays of electroweak bosons. (2012). <https://arxiv.org/abs/1212.6783>

[2] P. Golonka, Z. Was. PHOTOS Monte Carlo: a precision tool for QED corrections in Z and W decays. Eur.Phys.J.C45:97-107,2006 (2005). <https://arxiv.org/abs/hep-ph/0506026>

[3] P. Golonka, Z. Was. Next to Leading Logarithms and the PHOTOS Monte Carlo. Eur.Phys.J.C50:53-62,2007 (2006). <https://arxiv.org/abs/hep-ph/0604232>

[4] G. Nanava, Z. Was. Scalar QED, NLO and PHOTOS Monte Carlo. Eur.Phys.J.C51:569-583,2007 (2006). <https://arxiv.org/abs/hep-ph/0607019>

[5] N. Davidson, T. Przedzinski, Z. Was. PHOTOS Interface in C++; Technical and Physics Documentation. (2010). <https://arxiv.org/abs/1011.0937>

[6] T. Sjöstrand, S. Mrenna, P. Skands. A Brief Introduction to PYTHIA 8.1. Comput.Phys.Commun.178:852-867,2008 (2007). <https://arxiv.org/abs/0710.3820>

[7] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[8] A. Arbuzov, D. Bardin, S. Bondarenko and others. One-loop corrections to the Drell-Yan process in SANC (I). The charged current case. Eur.Phys.J.C46:407-412,2006; Erratum-ibid.C50:505,2007; Erratum-ibid.C50:505-505,2007 (2005). <https://arxiv.org/abs/hep-ph/0506110>

[9] A. Arbuzov, D. Bardin, S. Bondarenko and others. One-loop corrections to the Drell–Yan process in SANC (II). The neutral current case. Eur.Phys.J.C54:451-460,2008 (2007). <https://arxiv.org/abs/0711.0625>

[10] J. Pumplin, D. R. Stump, J. Huston, H. L. Lai, P. Nadolsky, W. K. Tung. New Generation of Parton Distributions with Uncertainties from Global QCD Analysis. JHEP 0207:012,2002 (2002). <https://arxiv.org/abs/hep-ph/0201195>

[11] A. Buckley, J. Ferrando, S. Lloyd and others. LHAPDF6: parton density access in the LHC precision era. (2014). <https://arxiv.org/abs/1412.7420>

[12] A. B. Arbuzov. Non-singlet splitting functions in QED. Phys.Lett.B470:252-258 (1999). <https://arxiv.org/abs/hep-ph/9908361>

[13] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[14] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[15] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

