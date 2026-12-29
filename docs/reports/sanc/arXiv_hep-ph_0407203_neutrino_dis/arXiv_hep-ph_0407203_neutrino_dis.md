# Radiative corrections to neutrino deep inelastic scattering recalculated: the formulas of arXiv:hep-ph/0407203

Quanterall · 2026-12-28  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

The paper [1] gives closed formulas for the one-loop electroweak corrections to neutrino scattering on quarks, made for the NOMAD experiment with the SANC system. We check all of them. Its four final formulas are right: PQCF finds the same numbers from diagrams and simulated photons, without using the formulas. Two intermediate results are misprinted. The virtual correction for antineutrinos must contain 4(2 − Q)²ζ(2), not 4(4 − Q + Q²)ζ(2), as the printed parts otherwise do not add up to the printed sum. The second-order logarithm for antineutrinos lacks a term of at most 0.01 % of the cross section. The couplings of the neutral current agree to 0.0001 at low momentum transfer, and both figures are reproduced to about 0.03 %. In table 1 the change to another input scheme has the opposite sign to that in an independent paper and in PQCF. The table's absolute values need parton distributions that we did not have, and are not checked.

**Keywords:** neutrino, deep inelastic scattering, electroweak corrections, leading logarithms, weak mixing angle, NuTeV, SANC, PQCF, Lean 4, reproduction

## 1. Introduction

Neutrinos that scatter on quarks measure the weak mixing angle, from the ratio of events without and with a muon. The NuTeV experiment found a value that differs from other measurements [2]. This made the radiative corrections important, which reach several per cent.

The paper [1] calculates them in the SANC system [3, 4]. It gives short analytical results that an experiment can use directly. They follow an older unpublished work by one of the authors. A second group had recalculated the corrections shortly before [5, 6].

Closed formulas can be checked much more sharply than tables. Here they are compared with each other, with numerical convolutions, and with a calculation that starts from Feynman diagrams.

## 2. What is compared

- **Compared**: the virtual, soft and hard parts and the sums for all four processes, with a charged current (a muon in the final state) or a neutral one, for neutrinos and antineutrinos; the first and second-order logarithms of the muon mass; the subtraction in the MS-bar scheme; the form factors ρ and κ; the curves of both figures; and the scheme dependence in table 1.
- **Not compared**: the absolute values of table 1. They need the parton distributions CTEQ4L [7], which we did not have. We only check that the table's columns fit together, and compare the change between two of its rows.
- **Not compared**: table 2 with its estimates of uncertainties, and the comparison with an earlier paper for which no numbers are printed.

## 3. Method

**Diagrams**: vertices, self-energies, and boxes with a photon or a Z between the two fermion lines are calculated in the on-shell scheme [8]. They are the routines used for the reports on [9] and [10], now for two pairs of light fermions with any charges. The Fermi constant enters by subtracting 2Δr.

**Photons**: soft photons are integrated in the rest frame of the final quark. Hard photons come from the complete amplitude with all masses, summed over a lattice of points in Rust. The variable y is held fixed. It is defined by the hadrons together with the photon, as in the paper.

**Kinematics**: the paper leaves out terms of order αQ²/M_W² and all powers of quark masses. PQCF's calculation is therefore made at a low energy, s = 0.001 M_W², with equal masses of 10⁻⁴ M_W for all charged particles.

**Neutral current**: photon and Z self-energies, their mixing, the vertices of neutrino and quark, the coupling of a photon to a neutrino by a loop, and boxes with two W or two Z bosons.

## 4. Results

### The sums are right

**Correction of the charged current for equal masses, in units of α/π, against the paper's equations for the sum.**

|  | Q₁ | y | PQCF | paper | difference |
|---|---|---|---|---|---|
| ν d → μ⁻ u | −1/3 | 0.1 | −7.872 | −7.873 | 0.001 |
| ν d → μ⁻ u | −1/3 | 0.3 | 4.925 | 4.925 | 0.000 |
| ν d → μ⁻ u | −1/3 | 0.5 | 10.948 | 10.949 | −0.001 |
| ν d → μ⁻ u | −1/3 | 0.7 | 15.667 | 15.668 | −0.001 |
| ν d → μ⁻ u | −1/3 | 0.9 | 21.366 | 21.360 | 0.005 |
| anti-ν u → μ⁺ d | 2/3 | 0.1 | −8.516 | −8.514 | −0.002 |
| anti-ν u → μ⁺ d | 2/3 | 0.3 | 10.284 | 10.283 | 0.001 |
| anti-ν u → μ⁺ d | 2/3 | 0.5 | 25.929 | 25.921 | 0.008 |
| anti-ν u → μ⁺ d | 2/3 | 0.7 | 54.019 | 53.985 | 0.034 |
| anti-ν u → μ⁺ d | 2/3 | 0.9 | 252.122 | 251.786 | 0.336 |
| ν q → μ⁻ q′ | 0 | 0.1 | −2.062 | −2.060 | −0.002 |
| ν q → μ⁻ q′ | 0 | 0.3 | 10.615 | 10.617 | −0.002 |
| ν q → μ⁻ q′ | 0 | 0.5 | 16.495 | 16.499 | −0.004 |
| ν q → μ⁻ q′ | 0 | 0.7 | 21.057 | 21.063 | −0.006 |
| ν q → μ⁻ q′ | 0 | 0.9 | 26.562 | 26.571 | −0.009 |
| anti-ν q → μ⁺ q′ | 0 | 0.1 | −11.910 | −11.903 | −0.007 |
| anti-ν q → μ⁺ q′ | 0 | 0.3 | 6.826 | 6.830 | −0.003 |
| anti-ν q → μ⁺ q′ | 0 | 0.5 | 22.499 | 22.493 | 0.005 |
| anti-ν q → μ⁺ q′ | 0 | 0.7 | 51.551 | 51.516 | 0.035 |
| anti-ν q → μ⁺ q′ | 0 | 0.9 | 264.863 | 264.496 | 0.368 |

One unit is 0.23 %. Up to y = 0.5 the largest difference is 0.008, or 0.002 % of the cross section. For antineutrinos the difference grows towards y = 1, where the lowest order has the small factor (1 − y)². Terms that the paper leaves out on purpose are then enlarged. At y = 0.9 we changed energy and mass to see this:

**Antineutrinos at y = 0.9, in units of α/π.**

| s / M_W² | m² / s | PQCF minus paper |
|---|---|---|
| 0.003 | 3 · 10⁻⁶ | 0.847(61) |
| 0.001 | 10⁻⁵ | 0.299(49) |
| 0.001 | 10⁻⁴ | 0.635(31) |
| 0.0002 | 10⁻⁵ | 0.114(49) |

The difference grows with s and with the masses, and becomes small towards the limit that the formulas are made for. This is the behaviour expected of the omitted terms.

**Photonic correction of the neutral current for one chirality of an up quark, in units of α/π.**

| quark | y | PQCF | paper | difference |
|---|---|---|---|---|
| left-handed | 0.1 | −3.3352 | −3.3364 | 0.0012 |
| left-handed | 0.5 | −3.8812 | −3.8829 | 0.0017 |
| left-handed | 0.9 | −4.1170 | −4.1208 | 0.0037 |
| right-handed | 0.1 | −3.2961 | −3.2973 | 0.0012 |
| right-handed | 0.5 | −3.5895 | −3.5913 | 0.0018 |
| right-handed | 0.9 | −0.7965 | −0.8025 | 0.0059 |

### A misprint in the virtual part for antineutrinos

The paper also prints virtual, soft and hard parts separately. Their sum must give the final formula.

**Sum of the three printed parts minus the printed sum, in units of α/π. Second column: with our correction for antineutrinos.**

|  | largest difference for 0 &lt; y &lt; 1, −1 ≤ Q₁ ≤ 1 | with the virtual part as printed |
|---|---|---|
| ν, charged current | 3.4e-13 | the same |
| anti-ν, charged current | 3.4e-13 | 3 ζ₂ Q₁ = π² Q₁ / 2 |
| ν, neutral current | 1.4e-13 | the same |
| anti-ν, neutral current | 1.5e-13 | the same |

For antineutrinos the parts as printed are too large by 3ζ(2)Q, where Q is the charge of the incoming quark and ζ(2) = π²/6. For a u quark this is 3.29 units, or 0.76 % of the cross section. The diagrams show which part is wrong:

**PQCF minus the paper's printed parts, in units of α/π.**

|  | Q₁ | y | virtual | soft | hard | 3 ζ₂ Q₁ |
|---|---|---|---|---|---|---|
| ν d → μ⁻ u | −1/3 | 0.1 | 0.000 | −0.000 | 0.000 | — |
| ν d → μ⁻ u | −1/3 | 0.3 | −0.005 | 0.000 | 0.005 | — |
| ν d → μ⁻ u | −1/3 | 0.5 | −0.008 | 0.000 | 0.007 | — |
| ν d → μ⁻ u | −1/3 | 0.7 | −0.010 | 0.000 | 0.009 | — |
| ν d → μ⁻ u | −1/3 | 0.9 | −0.004 | 0.001 | 0.008 | — |
| anti-ν u → μ⁺ d | 2/3 | 0.1 | −3.292 | −0.000 | 0.001 | 3.290 |
| anti-ν u → μ⁺ d | 2/3 | 0.3 | −3.297 | −0.000 | 0.008 | 3.290 |
| anti-ν u → μ⁺ d | 2/3 | 0.5 | −3.299 | 0.000 | 0.017 | 3.290 |
| anti-ν u → μ⁺ d | 2/3 | 0.7 | −3.299 | 0.000 | 0.042 | 3.290 |
| anti-ν u → μ⁺ d | 2/3 | 0.9 | −3.284 | 0.001 | 0.328 | 3.290 |

Soft and hard photons agree. The virtual part differs by the missing amount, to within 0.01. The term must read

```sh
printed:    4 (4 - Q1 + Q1^2) zeta(2)
correct:    4 (2 - Q1)^2 zeta(2)  =  4 (4 - 4 Q1 + Q1^2) zeta(2)
neutrinos:  4 (2 + Q1)^2 zeta(2)
```

The correct term is that for neutrinos with the other sign of the charge, as it should be: exchanging particles and antiparticles does this. A lost factor 4 is the likely reason. The paper's final formula does not have the error. Only someone who programs the separate parts would be affected.

### The logarithms of the muon mass

A muon that emits photons along its direction loses energy. The paper derives the leading effects from a splitting function. The integrals are of a known type [11, 12]. The first order agrees with the logarithm in the complete result, for both processes. For the second order we evaluated the convolution numerically:

**Coefficient of (αL/2π)², L = ln(s/m²), relative to the lowest order.**

| y | ν | paper | anti-ν | paper | −2 ln y ln(1−y) |
|---|---|---|---|---|---|
| 0.1 | 0.670909 | 0.670909 | −1.342367 | −0.857163 | −0.485203 |
| 0.3 | −2.713262 | −2.713262 | −6.158647 | −5.299793 | −0.858854 |
| 0.5 | −2.462331 | −2.462331 | −5.260352 | −4.299446 | −0.960906 |
| 0.7 | −1.403598 | −1.403598 | 2.177806 | 3.036660 | −0.858854 |
| 0.9 | 0.965141 | 0.965141 | 98.863503 | 99.348706 | −0.485203 |

For neutrinos all digits agree. For antineutrinos the paper's formula lacks a term. In its square bracket this must be added:

```sh
- 4 (1 - y)^2 ln(y) ln(1 - y)
```

At 80 GeV this changes the cross section by 0.01 % at most, much less than the paper's estimate of uncertainties.

### The logarithms of the quark mass

A photon emitted along the incoming quark leaves a logarithm of its mass, which belongs to the parton distributions [13, 14]. The paper subtracts it in the MS-bar scheme. Its integral, −(4/3) ln(Q²/m²) − 17/9 in units of Q₁² α/2π, is right, and the logarithm is the one in all four sums.

### The couplings of the neutral current

**The form factors at three momentum transfers. PQCF: from diagrams, with the correction to each coupling linearised.**

| quark | Q², GeV² | ρ − 1, PQCF | paper | κ − 1, PQCF | paper |
|---|---|---|---|---|---|
| u | 2 | 0.00307 | 0.00316 | 0.04568 | 0.04574 |
| u | 10 | 0.00303 | 0.00316 | 0.04455 | 0.04460 |
| u | 50 | 0.00289 | 0.00316 | 0.04271 | 0.04285 |
| d | 2 | 0.01426 | 0.01435 | 0.03560 | 0.03566 |
| d | 10 | 0.01424 | 0.01435 | 0.03447 | 0.03452 |
| d | 50 | 0.01414 | 0.01435 | 0.03258 | 0.03277 |

At 2 GeV² the results agree to 0.0001. At 50 GeV² the difference reaches 0.0003 for ρ; there the paper's omission of terms with Q²/M_W² begins to matter. ρ and κ need three remarks for a reader who wants to use the formulas:

- The formulas give the corrections without a common factor. The form factors are 1 + α/(4π sin²θ) times the printed expressions.
- The symbol c with index f is described as the colour factor. In the terms of ρ and κ with sin²θ it must be the charge of the quark. Only then is the combination that of the boxes with two Z bosons, 2I(g_L² + g_R²). In the sum over fermions the same symbol is the colour factor.
- The lepton in the term B_f is the muon, the partner of the neutrino.

## 5. The figures

**Complete correction to ν d → μ u for a neutrino of 80 GeV, in per cent. Published: read from the figure's file.**

| y | x = 0.1 | paper | x = 0.5 | paper | x = 0.9 | paper |
|---|---|---|---|---|---|---|
| 0.1594 | 0.54 | 0.52 | −0.27 | −0.29 | −0.57 | −0.59 |
| 0.2637 | 1.39 | 1.37 | 0.78 | 0.75 | 0.56 | 0.53 |
| 0.4715 | 2.37 | 2.35 | 2.00 | 1.99 | 1.87 | 1.86 |
| 0.6796 | 3.04 | 3.04 | 2.88 | 2.88 | 2.82 | 2.82 |
| 0.8876 | 3.72 | 3.73 | 3.83 | 3.85 | 3.87 | 3.90 |
| 0.9830 | 4.01 | 4.01 | 4.53 | 4.53 | 4.71 | 4.71 |

**Complete correction to ν u → ν u for a neutrino of 80 GeV, in per cent.**

| y | x = 0.1 | paper | x = 0.5 | paper | x = 0.9 | paper |
|---|---|---|---|---|---|---|
| 0.1595 | −1.83 | −1.86 | −1.77 | −1.80 | −1.74 | −1.76 |
| 0.2636 | −2.14 | −2.17 | −2.05 | −2.08 | −2.01 | −2.04 |
| 0.4717 | −2.66 | −2.69 | −2.55 | −2.57 | −2.50 | −2.52 |
| 0.6796 | −3.04 | −3.06 | −2.90 | −2.92 | −2.84 | −2.85 |
| 0.8875 | −3.24 | −3.26 | −3.08 | −3.10 | −3.01 | −3.03 |
| 0.9830 | −3.26 | −3.29 | −3.10 | −3.12 | −3.03 | −3.05 |

PQCF's columns use the formulas above with the parameters of [5], to which the paper refers. All 36 points agree within 0.03 %. This fixes a detail that the paper does not state. The coupling α of the corrections is the one from the Fermi constant, 1/132.5. With 1/137 the curves would be lower by 3 % of their values, which can be seen in the figure's data.

## 6. The input scheme

Table 1 gives the corrections for two schemes: with the Fermi constant and with α(0) as input. The relative corrections must differ by 2Δr, where Δr is the correction to the decay of the muon.

**Relative correction in the α(0) scheme minus that with the Fermi constant.**

|  | neutral current | charged current |
|---|---|---|
| paper, table 1 | −0.0589 | −0.0606 |
| hep-ph/0310364, table 1, the same cut | 0.0578 | 0.0570 |
| PQCF, 2 Δr | 0.0579 | 0.0579 |

PQCF's Δr agrees with the independent paper [5]. The table of [1] has a shift of the same size with the opposite sign. With α(0) as input the lowest order is too low, so the correction must be larger, not smaller. We cannot tell whether this is an error of the table or another definition that the paper does not explain. The ratio of the two cross sections, and with it the mixing angle, is hardly changed: the shift is common to both.

**The table's ratio and its shifts of the mixing angle, calculated from its other columns.**

|  | R from the two corrections | paper | Δ sin²θ from R | paper | Δ⁻ sin²θ from R⁻ | paper |
|---|---|---|---|---|---|---|
| (0,1), Fermi constant | 0.31006 | 0.31006 | −0.01130 | −0.01130 | −0.00737 | −0.00737 |
| (1,1), Fermi constant | 0.31064 | 0.31063 | −0.01045 | −0.01044 | −0.00636 | −0.00636 |
| (1,2), Fermi constant | 0.31067 | 0.31067 | −0.01039 | −0.01039 | −0.00635 | −0.00637 |
| (1,2), α(0) | 0.31080 | 0.31080 | −0.01020 | −0.01020 | −0.00622 | −0.00623 |

The columns of the table fit together within one or two units of the last digit.

## 7. How the calculation is checked

- The ultraviolet poles cancel, for the charged current, for the photonic corrections of the neutral current, and for the left- and the right-handed coupling separately.
- The result does not depend on the photon's mass or on the cut between soft and hard photons; a test changes both.
- The constants of the boxes with two heavy bosons, 4 and −1, were compared with the complete box diagrams of W and Z at low energy, which give 4.01 and −1.00.
- The convolution reproduces the known first order to nine digits.
- Lean 4, a proof assistant [15], checks the algebra: the sums of the constants for neutrinos and antineutrinos, that the printed parts contradict the printed sum for every charged quark, the logarithm, the constant of the subtraction, and the combination of couplings in ρ [16]. It does not certify the diagrams, the integrals or the numbers in the tables.

## 8. Limitations

- This is a comparison of numbers and formulas. Agreement shows that two calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- The differences raised here have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.
- The numbers in brackets are statistical errors of the photon loop, from eight shifted copies of the lattice.
- The corrections are for free quarks. There is no prediction here for an experiment, which also needs parton distributions, cuts and the detector's treatment of photons. The second group found that this treatment changes the result noticeably [5].

## 9. How to reproduce the results

### What you need

A Linux machine with git, Erlang/OTP 27, rebar3 and Rust (cargo). Rust is required here: rebar3 compile builds PQCF's library with it, and both the diagrams and the photon loop use this library. If cargo is missing, a warning is printed and the commands below stop with the error nif_not_loaded. No SANC program is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout cc3b622
rebar3 compile
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**Physical input, used for the couplings, the figures and Δr; from hep-ph/0310364.**

| quantity | value |
|---|---|
| W, Z and Higgs boson | 80.423, 91.1876 and 115 GeV |
| Fermi constant | 1.16639 · 10⁻⁵ GeV⁻² |
| fine structure constant α(0) | 1/137.03599976 |
| top, bottom, charm and strange quark | 174.3, 4.3, 1.2 and 0.15 GeV |
| up and down quark | 0.066 GeV |
| leptons | 0.510998902 MeV, 0.105658357 and 1.77699 GeV |
| nucleon mass, neutrino energy | 0.938271998 GeV, 80 GeV |

**Numerical parameters of the calculation from diagrams.**

| quantity | value |
|---|---|
| s | 0.001 of the W mass squared |
| mass of quarks and muon | 10⁻⁴ of the W mass |
| photon mass squared | 10⁻¹⁹ of the W mass squared |
| cut | mass squared of quark and photon above m²(1 + 10⁻⁴) |
| points of the photon loop | 400,000 for each of 8 copies (2 million at y = 0.9 in table 2) |

### The commands

**All tables**

```sh
escript comparison/sanc/nu_dis.escript
```

This takes about two minutes with Rust on 20 processors. The same command gives the same digits. The output is stored in comparison/sanc/results/nu_dis.md.

**One part**

```sh
escript comparison/sanc/nu_dis.escript sums
```

The parts are photons, powers, sums, logs, couplings, figures and scheme. A second argument multiplies the number of points of the photon loop.

### The misprint in one command

The antineutrino process at y = 0.4 for a u quark, from diagrams and from the formulas:

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  Par = #{y => 0.4, q => 2/3},
  #{total := T, error := E, par := P} =
      pq_nu_dis:diagrams({cc, antinu}, Par, #{points => 1000000}),
  {V, S, H} = pq_nu_dis:parts({cc, antinu}, P),
  io:format("diagrams and photons ~.2f, error ~.2f~n", [T, E]),
  io:format("formulas, sum of the parts ~.2f~n", [V + S + H]),
  io:format("with the printed virtual part ~.2f~n",
            [V + S + H + pq_nu_dis:misprint(2/3)]),
  halt().'
```

This prints:

```sh
diagrams and photons 17.70, error 0.00
formulas, sum of the parts 17.69
with the printed virtual part 20.98
```

The first argument is {cc, nu}, {cc, antinu}, {nc, nu} or {nc, antinu}. Further options in the last argument are s, mass, cut, la (the photon's mass squared), copies and seed. pq_nu_dis:closed/3 is the paper's sum, pq_nu_dis:percent/3 the complete correction as in the figures.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    nu_dis.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [17].

## 10. Conclusion

The paper's final formulas can be used as they are. Two intermediate formulas need a correction: the ζ(2) term of the virtual part for antineutrinos, and the second-order logarithm for antineutrinos. The row of table 1 for the α(0) scheme should be checked by the authors. All corrections found here are given explicitly, so that they can be verified by hand.

## References

[1] A. B. Arbuzov, D. Y. Bardin, L. V. Kalinovskaya. Radiative Corrections to Neutrino Deep Inelastic Scattering Revisited. JHEP 0506, 078 (2005). <https://arxiv.org/abs/hep-ph/0407203>

[2] NuTeV Collaboration, G. P. Zeller, K. S. McFarland and others. A Precise Determination of Electroweak Parameters in Neutrino-Nucleon Scattering. Phys.Rev.Lett.88:091802,2002; Erratum-ibid.90:239902,2003 (2001). <https://arxiv.org/abs/hep-ex/0110059>

[3] A. Andonov, D. Bardin, S. Bondarenko and others. Project SANC (former CalcPHEP): Support of Analytic and Numeric calculations for experiments at Colliders. (2002). <https://arxiv.org/abs/hep-ph/0209297>

[4] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[5] K. P. O. Diener, S. Dittmaier, W. Hollik. Electroweak radiative corrections to deep-inelastic neutrino scattering - implications for NuTeV ?. Phys.Rev. D69 (2004) 073005 (2003). <https://arxiv.org/abs/hep-ph/0310364>

[6] K. P. O. Diener. New Predictions for Electroweak O(α) Corrections to Neutrino–Nucleon Scattering. Eur.Phys.J.C33:s662-s664,2004 (2003). <https://arxiv.org/abs/hep-ph/0311122>

[7] H. L. Lai, J. Huston, S. Kuhlmann and others. Improved Parton Distributions from Global Analysis of Recent Deep Inelastic Scattering and Inclusive Jet Data. Phys.Rev.D55:1280-1296,1997 (1996). <https://arxiv.org/abs/hep-ph/9606399>

[8] A. Denner. Techniques for the calculation of electroweak radiative corrections at the one-loop level and results for W-physics at LEP200. Fortschr. Phys. 41, 307 (1993). <https://arxiv.org/abs/0709.1075>

[9] D. Bardin, S. Bondarenko, P. Christova, L. Kalinovskaya, V. Kolesnikov, W. von Schlippe. SANCnews: top decays in QCD and EW sectors. Phys. Part. Nucl. Lett. 7, 72 (2010). <https://arxiv.org/abs/0903.1533>

[10] D. Bardin, S. Bondarenko, L. Kalinovskaya, V. Kolesnikov, W. von Schlippe. Electroweak Radiative Corrections to Single-top Production. Eur. Phys. J. C 71, 1533 (2011). <https://arxiv.org/abs/1008.1859>

[11] A. B. Arbuzov. Tables of convolution integrals. (2003). <https://arxiv.org/abs/hep-ph/0304063>

[12] A. Arbuzov, K. Melnikov. O(α² ln(m_μ/m_e)) Corrections to Electron Energy Spectrum in Muon Decay. Phys.Rev.D66:093003,2002 (2002). <https://arxiv.org/abs/hep-ph/0205172>

[13] H. Spiesberger. QED Radiative Corrections for Parton Distributions. Phys.Rev.D52:4936-4940,1995 (1994). <https://arxiv.org/abs/hep-ph/9412286>

[14] M. Roth, S. Weinzierl. QED corrections to the evolution of parton distributions. Phys.Lett.B590:190-198,2004 (2004). <https://arxiv.org/abs/hep-ph/0403200>

[15] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[16] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[17] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

