# Improving PHOTOS for leptonic W decays with SANC: the correction weight recalculated

Quanterall · 2026-12-29  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

A paper of 2003 finds which part of the amplitude for a photon in the decay of a W boson is missing in the program PHOTOS, and gives a simple weight that corrects it. We recalculate all its curves with PQCF, an open library in Erlang and Rust. The printed amplitude is right, and the part that the paper drops can be dropped without breaking gauge invariance. All six curves that compare simplified forms of the SANC calculation with the complete one agree with ours within the errors. The five curves with PHOTOS agree in shape, but PHOTOS gave about 2.4 per cent more photons than our reconstruction of its weight. We also give the missing part in closed form for a massless lepton.

**Keywords:** bremsstrahlung, W decay, SANC, PHOTOS, gauge invariance, PQCF, Lean 4, reproduction

## 1. Introduction

The program PHOTOS [1, 2] adds photons to simulated decays with an approximate weight. In W decays it differs from the complete calculation of SANC [3, 4] by up to 40 per cent in some regions. The paper [5] explains this by a part of the coupling between the W boson and the photon. It gives a correcting weight for PHOTOS, which was used together with programs for the production of W pairs [6]. A calculation with many photons is in [7].

## 2. What is compared

- **Compared**: the printed amplitude and its three parts, the correction weight, and all eleven curves.
- **Not compared**: distributions themselves, because the paper shows only ratios.

## 3. Method

### The three parts of the amplitude

The paper writes the amplitude with spinors [8] in three parts: (a) contains the soft photons, (b) the photons along the lepton, and (c) the rest, which comes from the charge of the W boson. The truncated form is (a) and (b). The corrected form is the truncated one times 1 + δ, where δ is a short function of the energies and the angle. We calculate the same parts with Dirac matrices.

### The complete calculation

PQCF adds the squares of the amplitudes over all spins, with all masses, and integrates over the energy of the photon and its angle to the muon on a fixed grid. The loop is written in Rust. No random numbers are used, so our curves have no statistical error. Doubling the grid changes no number in the tables by more than 0.0004.

### Reading the figures

The figures are drawings, and the positions of their points and error bars can be read exactly from the drawing commands. An error is called small if the bar is hidden by the point. The bins that also contain the decays without a photon are calculated with them. They are left out of the sums of squares, and so are bins with an error below 0.001.

### The weight of PHOTOS

PHOTOS [1, 2] multiplies the rate without a photon by a weight. We did not run the program; we use the weight as printed later in [9], for one charged particle, and for two with the printed interference factor. To use it for muons we had to change three things:

- **A factor 1/z²**, with z = 2k/M and k the energy of the photon, is missing in the printed "old" weight. Without it the weight vanishes for soft photons; the exact weight printed beside it has the factor.
- **The velocity of the charged particle** has the factor 1 − x below the line; it must stand above. Only then is it the velocity in the frame of the pair, which Lean 4 confirms for a massless partner.
- **The factor for scalar particles**, 2(1 − x)/(1 + (1 − x)²), multiplies the whole weight. For fermions we put it on the mass term alone. This follows from the known rate of photons along a fermion.

The first two may be misprints of that paper; the program itself may be right. The third is our conclusion and not a statement of the authors.

## 4. Results

### Overview

**Sum of (difference/error)² over the bins. The factor is the mean ratio of the figure to PQCF, and the last column the sum when PQCF is multiplied by it. "Above" and "below" are the two parts of a figure. A dash means that fewer than two bins have an error that can be read.**

| figure | variable | bins | sum of squares | factor | sum with factor |
|---|---|---|---|---|---|
| 0303260, figure 2 left | cos(muon, partner) | 9 | 13.2 | 1.0382 | 4.7 |
| 0303260, figure 2 right | cos(muon, partner) | 9 | 4.1 | – | – |
| 0303260, figure 3 | cos(muon, partner) | 9 | 0.6 | – | – |
| 0303260, figure 4 left, above | photon energy | 0 | – | 1.0246 | – |
| 0303260, figure 4 left, below | photon energy | 6 | 0.1 | – | – |
| 0303260, figure 4 right, above | muon energy | 0 | – | 1.0241 | – |
| 0303260, figure 4 right, below | muon energy | 6 | 0.1 | – | – |
| 0303260, figure 5 left, above | cos(photon, muon) | 1 | – | 1.0242 | – |
| 0303260, figure 5 left, below | cos(photon, muon) | 8 | 0.0 | – | – |
| 0303260, figure 5 right, above | cos(muon, partner) | 4 | 24.1 | 1.0235 | 1.3 |
| 0303260, figure 5 right, below | cos(muon, partner) | 9 | 0.5 | – | – |

In the lower parts of the figures the sums are much smaller than the number of bins. The two results there probably come from the same simulated events, so their ratio varies less than the error bars say.

### The amplitude

The printed amplitude agrees with the known closed formula for a massless lepton, within the small effect of the mass. The amplitude and also the truncated form do not change when the momentum of the photon is added to its polarization. So each is gauge invariant, as the paper says. This was tested at twelve points with a separate short program that is not in our repository.

For a massless lepton we find a closed formula for the truncated form too. Let z = 2k/M, y = k·p/(kM) with p the momentum of the lepton, and x₁ and x₂ the energies of lepton and neutrino over M/2. The complete rate is proportional to x₁² + x₂². In the truncated form this is larger by

y z²/(1 − y) · (5/2 − 5y + 3y² − z (1/2 − y + y²)).

This formula was found from numbers and not derived; it is tested against the complete program. Lean 4 proves that the bracket is never negative, so the truncated form is never too small. For a massless lepton the correction weight of the paper is simply δ = −y z².

### The truncated form

Dropping part (c) changes the rate by up to 40 per cent when muon and neutrino fly in the same direction. This agrees with the paper.

**Truncated over complete form for the cosine of the angle between muon and neutrino.**

| bin centre | figure | error | PQCF | difference |
|---|---|---|---|---|
| −0.900 | 1.0071 | 0.0006 | 0.9997 | +0.0074 |
| −0.700 | 1.1163 | 0.0156 | 1.1070 | +0.0093 |
| −0.500 | 1.1813 | 0.0221 | 1.1639 | +0.0174 |
| −0.300 | 1.2008 | 0.0286 | 1.2117 | −0.0109 |
| −0.100 | 1.2606 | 0.0325 | 1.2541 | +0.0065 |
| 0.100 | 1.3087 | 0.0370 | 1.2925 | +0.0162 |
| 0.300 | 1.3412 | 0.0422 | 1.3278 | +0.0134 |
| 0.500 | 1.3776 | 0.0461 | 1.3607 | +0.0169 |
| 0.700 | 1.4647 | 0.0468 | 1.3914 | +0.0733 |
| 0.900 | 1.4361 | 0.0552 | 1.4204 | +0.0157 |

### The corrected form

**Truncated and corrected over complete form, for the same angle.**

| bin centre | figure | error | PQCF | difference |
|---|---|---|---|---|
| −0.900 | 1.0045 | small | 0.9999 | +0.0046 |
| −0.700 | 1.0279 | 0.0172 | 1.0254 | +0.0025 |
| −0.500 | 1.0454 | 0.0256 | 1.0376 | +0.0078 |
| −0.300 | 1.0410 | 0.0340 | 1.0466 | −0.0056 |
| −0.100 | 1.0571 | 0.0406 | 1.0536 | +0.0035 |
| 0.100 | 1.0666 | 0.0475 | 1.0592 | +0.0074 |
| 0.300 | 1.0900 | 0.0545 | 1.0635 | +0.0265 |
| 0.500 | 1.0388 | 0.0651 | 1.0669 | −0.0281 |
| 0.700 | 1.0827 | 0.0680 | 1.0696 | +0.0131 |
| 0.900 | 1.0739 | 0.0790 | 1.0716 | +0.0023 |

**The same ratio for the cosine of the angle between photon and muon.**

| bin centre | figure | error | PQCF | difference |
|---|---|---|---|---|
| −0.900 | 1.0030 | 0.0370 | 1.0014 | +0.0016 |
| −0.700 | 1.0117 | 0.0267 | 1.0125 | −0.0008 |
| −0.500 | 1.0133 | 0.0211 | 1.0132 | +0.0001 |
| −0.300 | 1.0101 | 0.0175 | 1.0124 | −0.0023 |
| −0.100 | 1.0101 | 0.0147 | 1.0109 | −0.0008 |
| 0.100 | 1.0085 | 0.0123 | 1.0091 | −0.0006 |
| 0.300 | 1.0069 | 0.0104 | 1.0071 | −0.0002 |
| 0.500 | 1.0046 | 0.0084 | 1.0051 | −0.0005 |
| 0.700 | 1.0022 | 0.0004 | 1.0030 | −0.0008 |
| 0.900 | 0.9998 | small | 1.0002 | −0.0004 |

The weight reduces the difference from 40 to 7 per cent in the angle between muon and neutrino, and to 1 to 2 per cent in the other variables. This also agrees with the paper.

### PHOTOS

In all bins of the photon's energy with photons only, the figure is 2.2 to 2.7 per cent higher than our calculation. In the other variables the mean is also 2.4 per cent. Without the correction (left part of figure 2) it is 3.8 per cent, with errors of 2 to 12 per cent in each bin. The first bin of the energy, which is mostly filled by decays without a photon, does not show it. So the shape is explained by the weight, and what remains is one common factor of about 1.024 for all photons. The paper sees the remaining difference as a limit of the method. Our calculation says that the correction weight itself leaves less than this in the energies: at most 2 per cent at the end of the spectrum, and much less elsewhere.

**Corrected PHOTOS over the complete form for the energy of the photon in GeV.**

| bin centre | figure | error | PQCF | difference |
|---|---|---|---|---|
| 2.100 | 0.9990 | small | 0.9999 | −0.0009 |
| 6.300 | 1.0240 | small | 0.9998 | +0.0242 |
| 10.500 | 1.0246 | small | 0.9996 | +0.0250 |
| 14.700 | 1.0246 | small | 0.9997 | +0.0249 |
| 18.900 | 1.0240 | small | 1.0004 | +0.0236 |
| 23.100 | 1.0280 | small | 1.0020 | +0.0260 |
| 27.300 | 1.0280 | small | 1.0047 | +0.0233 |
| 31.500 | 1.0337 | small | 1.0084 | +0.0253 |
| 35.700 | 1.0360 | small | 1.0133 | +0.0227 |
| 39.900 | 1.0474 | small | 1.0200 | +0.0274 |

**Corrected PHOTOS over the complete form for the cosine of the angle between muon and neutrino.**

| bin centre | figure | error | PQCF | difference |
|---|---|---|---|---|
| −0.900 | 0.9986 | small | 1.0000 | −0.0014 |
| −0.700 | 1.0365 | small | 1.0129 | +0.0236 |
| −0.500 | 1.0478 | small | 1.0238 | +0.0240 |
| −0.300 | 1.0509 | small | 1.0335 | +0.0174 |
| −0.100 | 1.0662 | small | 1.0420 | +0.0242 |
| 0.100 | 1.0785 | 0.0005 | 1.0495 | +0.0290 |
| 0.300 | 1.0775 | 0.0092 | 1.0559 | +0.0216 |
| 0.500 | 1.0980 | 0.0108 | 1.0615 | +0.0365 |
| 0.700 | 1.0887 | 0.0113 | 1.0664 | +0.0223 |
| 0.900 | 1.0939 | 0.0128 | 1.0707 | +0.0232 |

## 5. How the calculation is checked

- For Z → μμ our photons and the known formula for soft and virtual photons add up to 1.001749 for the smallest limit; the expected total is 1.001742.
- For a nearly massless lepton the W decay agrees with a closed formula within 0.2 per cent in the tested bin, which is the accuracy of the test's grid. This is a unit test.
- For soft photons all forms of the amplitude agree; also a unit test.
- Lean 4, a proof assistant [10], checks seven statements [11], among them the identity for the Higgs boson and the velocity in the weight. The amplitudes with masses and the integrals are numerical and not certified.

## 6. Limitations

- PHOTOS and KORALZ were not run. The weight of PHOTOS is our reconstruction from a formula printed in a later paper.
- The factor of about 1.024 for W decays is found from the figures, and we do not know its origin.
- The papers do not print the masses that they used.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 7. How to reproduce the results

### What you need

A Linux machine with git, Erlang/OTP 27, rebar3 and Rust (cargo); rebar3 compile builds the Rust library, which this comparison needs. SANC, KORALZ and PHOTOS are not needed.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout 6f1d146
rebar3 compile
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**Input. The papers do not print the masses; these are our choice.**

| quantity | value |
|---|---|
| mass of the Z, W and Higgs boson | 91.1867 GeV, 80.45 GeV, 120 GeV |
| mass of the muon | 0.10566 GeV |
| fine-structure constant | 1/137.035999 |
| least photon energy | 0.005 of the mass of the boson, as in the papers |
| upper end of the energy axes | 46 GeV (Z), 60 GeV (Higgs), 42 GeV (W), read from the figures |
| bins | 10 for each variable, as in the papers |
| grid | 3000 photon energies, 1500 angles |

### The commands

**All results of this report and of the report on the other paper**

```sh
escript comparison/sanc/decay_photon.escript
```

This takes some seconds. No random numbers are used. The stored output is the file results/decay_photon.md in the folder of the script.

### One result in one command

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  [begin
     #{hard := {Complete, _, _, Photos, _}} = pq_decay_photon:spectra(B,
         #{mass => M, fermion => 0.10566, cut => 0.005}),
     io:format("~s ~.5f ~.5f~n", [B, Complete, Photos])
   end || {B, M} <- [{h, 120.0}, {w, 80.45}]], halt().'
```

This prints

```sh
h 0.23116 0.23116
w 0.09903 0.09942
```

For the Higgs boson and the W boson these are the photons above the limit over the rate without a photon, from the complete calculation and from the weight of PHOTOS. Other options of the function are partner (mass of the second fermion), couplings (left and right, for the Z boson), alpha, energy_max, bins and grid.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    decay_photon.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the values read from the figures and the stored output are in the folder comparison/sanc [12].

## 8. Conclusion

The analysis of the paper is confirmed: the difference between PHOTOS and the complete calculation in W decays comes from the part (c) of the amplitude, and the printed weight removes most of it. The remaining difference to PHOTOS is mostly one common factor of about 1.024. Its origin is not known to us, and the authors may be able to explain it.

## References

[1] N. Davidson, T. Przedzinski, Z. Was. PHOTOS Interface in C++; Technical and Physics Documentation. (2010). <https://arxiv.org/abs/1011.0937>

[2] P. Golonka, Z. Was. PHOTOS Monte Carlo: a precision tool for QED corrections in Z and W decays. Eur.Phys.J.C45:97-107,2006 (2005). <https://arxiv.org/abs/hep-ph/0506026>

[3] A. Andonov, S. Jadach, G. Nanava, Z. Was. Comparison of SANC with KORALZ and PHOTOS. Acta Phys.Polon. B34 (2003) 2665-2672 (2002). <https://arxiv.org/abs/hep-ph/0212209>

[4] A. Andonov, D. Bardin, S. Bondarenko and others. Project SANC (former CalcPHEP): Support of Analytic and Numeric calculations for experiments at Colliders. (2002). <https://arxiv.org/abs/hep-ph/0209297>

[5] G. Nanava, Z. Was. How to use SANC to improve the PHOTOS Monte Carlo simulation of bremsstrahlung in leptonic W-Boson decays. Acta Phys.Polon. B34 (2003) 4561-4570 (2003). <https://arxiv.org/abs/hep-ph/0303260>

[6] S. Jadach, W. Placzek, M. Skrzypek, B. F. L. Ward, Z. Was. The Monte Carlo Program KoralW version 1.51 and The Concurrent Monte Carlo KoralW&YFSWW3 with All Background Graphs and First Order Corrections to W-Pair Production. Comput.Phys.Commun. 140 (2001) 475-512 (2001). <https://arxiv.org/abs/hep-ph/0104049>

[7] W. Placzek, S. Jadach. Multiphoton Radiation in Leptonic W-Boson Decays. Eur.Phys.J.C29:325-339,2003 (2003). <https://arxiv.org/abs/hep-ph/0302065>

[8] S. Jadach, B. F. L. Ward, Z. Was. Global Positioning of Spin GPS Scheme for Half-Spin Massive Spinors. Eur.Phys.J.C22:423-430,2001 (1999). <https://arxiv.org/abs/hep-ph/9905452>

[9] G. Nanava, Z. Was. Scalar QED, NLO and PHOTOS Monte Carlo. Eur.Phys.J.C51:569-583,2007 (2006). <https://arxiv.org/abs/hep-ph/0607019>

[10] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[11] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[12] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

