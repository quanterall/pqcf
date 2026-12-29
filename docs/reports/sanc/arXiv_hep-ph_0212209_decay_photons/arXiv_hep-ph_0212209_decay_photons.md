# Photons in Z, Higgs and W decays: the comparison of SANC with KORALZ and PHOTOS recalculated

Quanterall · 2026-12-29  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

A paper of 2002 compares the emission of one photon in the decays of Z, Higgs and W bosons to muons, calculated with SANC, with the programs KORALZ and PHOTOS. We recalculate its twelve figures with PQCF, an open library in Erlang and Rust. For the Z boson the ratio of SANC to KORALZ is 1 within the errors, as it must be if both are complete. For the Higgs boson the paper found that PHOTOS works much better than expected. We can explain this: for massless fermions the weight of PHOTOS is equal to the complete result, which is proved with Lean 4. For the W boson we reproduce the shape of all four curves, but PHOTOS gave about 2 to 3 per cent more photons than our reconstruction of its weight, by one common factor that we cannot explain.

**Keywords:** bremsstrahlung, Z decay, Higgs decay, W decay, SANC, KORALZ, PHOTOS, PQCF, Lean 4, reproduction

## 1. Introduction

A charged particle from the decay of a heavy boson often emits a photon. The program PHOTOS [1, 2] adds such photons to simulated decays with an approximate weight. The paper [3] tests it with the complete calculation of the SANC system [4, 5]. SANC itself is first tested with KORALZ [6] in Z decays. A second paper [7] improves PHOTOS for W decays; it has its own report. A later test with electrons and calorimeters is in [8].

## 2. What is compared

- **Compared**: all twelve figures, each with ten bins, and the total rate of Z decays with photons.
- **Variables**: the energy of the photon, the energy of the muon, the angle between photon and muon, and the angle between the muon and its partner.
- **Not compared**: distributions themselves, because the paper shows only ratios.

## 3. Method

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

**Sum of (difference/error)² over the bins. The factor is the mean ratio of the figure to PQCF, and the last column the sum when PQCF is multiplied by it. The first column gives the number of the paper and the figure.**

| figure | variable | bins | sum of squares | factor | sum with factor |
|---|---|---|---|---|---|
| 0212209, figure 1a | photon energy | 9 | 11.2 | – | – |
| 0212209, figure 1b | muon energy | 9 | 11.7 | – | – |
| 0212209, figure 2c | cos(photon, muon) | 8 | 7.6 | – | – |
| 0212209, figure 2d | cos(muon, partner) | 9 | 10.9 | – | – |
| 0212209, figure 3a | photon energy | 9 | 5.0 | – | – |
| 0212209, figure 3b | muon energy | 9 | 10.6 | – | – |
| 0212209, figure 4c | cos(photon, muon) | 10 | 6.0 | – | – |
| 0212209, figure 4d | cos(muon, partner) | 9 | 8.2 | – | – |
| 0212209, figure 5a | photon energy | 8 | 76.8 | 0.9758 | 6.4 |
| 0212209, figure 5b | muon energy | 8 | 116.4 | 0.9761 | 10.9 |
| 0212209, figure 6c | cos(photon, muon) | 9 | 38.3 | 0.9822 | 10.1 |
| 0212209, figure 6d | cos(muon, partner) | 9 | 9.2 | 0.9702 | 4.1 |

A sum about as large as the number of bins means agreement within the errors. This is so for the Z and the Higgs boson, and for the W boson after one factor.

### Z decays: SANC and KORALZ

Both programs contain the complete first order, so the ratio must be 1. The figures agree with 1 within the errors. This is a test of SANC and KORALZ; PQCF adds the total rate.

**Rate of Z → μμ with photons over the rate without. The photons above the limit are from PQCF, the rest from a known formula that leaves out terms of the size of the limit.**

| limit, photon energy over M/2 | photons above | soft and virtual | total |
|---|---|---|---|
| 0.01 | 0.220134 | −0.217765 | 1.002369 |
| 0.001 | 0.353506 | −0.351701 | 1.001805 |
| 0.0001 | 0.487385 | −0.485636 | 1.001749 |
| expected, 1 + 3 alpha/(4 pi) |  |  | 1.001742 |
| printed |  |  | 1.001743 |
| printed, SANC's events |  |  | 1.001733 |

The total from SANC's events, 1.001733 with an error of 0.000028, agrees with the expected value.

### Higgs decays: SANC and PHOTOS

**Higgs decay: SANC over PHOTOS for the cosine of the angle between photon and muon.**

| bin centre | figure | error | PQCF | difference |
|---|---|---|---|---|
| −0.900 | 1.0017 | 0.0015 | 1.0000 | +0.0017 |
| −0.700 | 1.0007 | 0.0057 | 1.0000 | +0.0007 |
| −0.500 | 0.9986 | 0.0069 | 1.0000 | −0.0014 |
| −0.300 | 1.0130 | 0.0077 | 1.0000 | +0.0130 |
| −0.100 | 1.0032 | 0.0080 | 1.0000 | +0.0032 |
| 0.100 | 0.9961 | 0.0079 | 1.0000 | −0.0039 |
| 0.300 | 0.9996 | 0.0076 | 1.0000 | −0.0004 |
| 0.500 | 0.9998 | 0.0069 | 1.0000 | −0.0002 |
| 0.700 | 1.0065 | 0.0057 | 1.0000 | +0.0065 |
| 0.900 | 0.9996 | 0.0016 | 1.0000 | −0.0004 |

The paper notes that PHOTOS "works much better than could be expected from its design principles" for the Higgs boson. The reason is an identity. For massless fermions the weights of the two muons, with the interference factor, add up exactly to the complete rate. With the mass of the muon the difference in the stored results is at most 0.001.

### W decays: SANC and PHOTOS

**W decay: SANC over PHOTOS for the energy of the photon in GeV.**

| bin centre | figure | error | PQCF | difference |
|---|---|---|---|---|
| 2.100 | 1.0054 | small | 1.0004 | +0.0050 |
| 6.300 | 0.9703 | small | 0.9992 | −0.0289 |
| 10.500 | 0.9691 | 0.0046 | 0.9974 | −0.0283 |
| 14.700 | 0.9740 | 0.0062 | 0.9943 | −0.0203 |
| 18.900 | 0.9746 | 0.0071 | 0.9895 | −0.0149 |
| 23.100 | 0.9629 | 0.0086 | 0.9827 | −0.0198 |
| 27.300 | 0.9592 | 0.0095 | 0.9737 | −0.0145 |
| 31.500 | 0.9315 | 0.0105 | 0.9623 | −0.0308 |
| 35.700 | 0.9340 | 0.0114 | 0.9474 | −0.0134 |
| 39.900 | 0.8848 | 0.0163 | 0.9256 | −0.0408 |

**W decay: SANC over PHOTOS for the cosine of the angle between muon and neutrino.**

| bin centre | figure | error | PQCF | difference |
|---|---|---|---|---|
| −0.900 | 1.0042 | small | 1.0002 | +0.0040 |
| −0.700 | 0.8899 | 0.0151 | 0.9163 | −0.0264 |
| −0.500 | 0.8730 | 0.0225 | 0.8732 | −0.0002 |
| −0.300 | 0.8022 | 0.0269 | 0.8384 | −0.0362 |
| −0.100 | 0.8081 | 0.0332 | 0.8088 | −0.0007 |
| 0.100 | 0.7676 | 0.0369 | 0.7832 | −0.0156 |
| 0.300 | 0.7307 | 0.0409 | 0.7605 | −0.0298 |
| 0.500 | 0.6725 | 0.0413 | 0.7402 | −0.0677 |
| 0.700 | 0.7373 | 0.0512 | 0.7218 | +0.0155 |
| 0.900 | 0.6585 | 0.0512 | 0.7048 | −0.0463 |

The W boson itself is charged and emits photons, and PHOTOS leaves out a part of this. The effect is largest when muon and neutrino fly in the same direction, where a hard photon must go the other way. The shapes agree with our calculation. In the bins that contain only decays with a photon, the figures lie below our curves by 2.4 per cent on average for both energies, and by 1.8 and 3.0 per cent for the two angles. So PHOTOS gave more photons than our weight, by one factor of about 1.024. The Higgs boson does not need such a factor. The figures of the second paper show the same 2.4 per cent.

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

The twelve figures of the paper are confirmed. SANC and KORALZ agree, as two complete calculations must. The good quality of PHOTOS for the Higgs boson is not a coincidence but an identity for massless fermions. For the W boson the missing part of the amplitude explains the shape of the differences; the origin of a common factor of about 1.024 is open, and the authors may be able to explain it.

## References

[1] N. Davidson, T. Przedzinski, Z. Was. PHOTOS Interface in C++; Technical and Physics Documentation. (2010). <https://arxiv.org/abs/1011.0937>

[2] P. Golonka, Z. Was. PHOTOS Monte Carlo: a precision tool for QED corrections in Z and W decays. Eur.Phys.J.C45:97-107,2006 (2005). <https://arxiv.org/abs/hep-ph/0506026>

[3] A. Andonov, S. Jadach, G. Nanava, Z. Was. Comparison of SANC with KORALZ and PHOTOS. Acta Phys.Polon. B34 (2003) 2665-2672 (2002). <https://arxiv.org/abs/hep-ph/0212209>

[4] A. Andonov, D. Bardin, S. Bondarenko and others. Project SANC (former CalcPHEP): Support of Analytic and Numeric calculations for experiments at Colliders. (2002). <https://arxiv.org/abs/hep-ph/0209297>

[5] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[6] S. Jadach, B. F. L. Ward, Z. Was. The Monte Carlo Program KORALZ, for the Lepton or Quark Pair Production at LEP/SLC Energies – From version 4.0 to version 4.04. Comput.Phys.Commun. 124 (2000) 233-237 (1999). <https://arxiv.org/abs/hep-ph/9905205>

[7] G. Nanava, Z. Was. How to use SANC to improve the PHOTOS Monte Carlo simulation of bremsstrahlung in leptonic W-Boson decays. Acta Phys.Polon. B34 (2003) 4561-4570 (2003). <https://arxiv.org/abs/hep-ph/0303260>

[8] A. B. Arbuzov, R. R. Sadykov, Z. Was. QED Bremsstrahlung in decays of electroweak bosons. (2012). <https://arxiv.org/abs/1212.6783>

[9] G. Nanava, Z. Was. Scalar QED, NLO and PHOTOS Monte Carlo. Eur.Phys.J.C51:569-583,2007 (2006). <https://arxiv.org/abs/hep-ph/0607019>

[10] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[11] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[12] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

