# The neutral-current Drell-Yan process with one-loop corrections recalculated: the tables of arXiv:0711.0625

Quanterall · 2026-12-28  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

The paper [1] gives one-loop electroweak corrections to the production of a muon pair by a free quark and its antiquark, calculated with the SANC system. We recalculate its three tables from Feynman diagrams, for eight energies from 70 GeV to 14 TeV and two input schemes. All 48 cross sections of the lowest order agree within one or two units of the last digit, with a Z boson of 91.1876 GeV and not the printed 91.1867 GeV. The corrections agree within 0.2 % with the Fermi constant as input. With α(0) they differ by up to 0.44 % for the printed masses. The pattern of these differences is that of another Higgs mass: with 80 GeV, not the printed 150 GeV, both schemes agree within 0.06 % from 90 GeV to 2 TeV. A top quark of 179 GeV does nearly as well, so that the tables do not tell which input was used. The hard photons are confirmed by a separate simulation.

**Keywords:** Drell-Yan process, neutral current, electroweak corrections, muon pairs, Z resonance, initial-final interference, SANC, PQCF, Lean 4, reproduction

## 1. Introduction

In the Drell-Yan process, a quark and an antiquark annihilate to a photon or a Z boson, which becomes a pair of leptons. It is used at hadron colliders to measure the mass of the W boson and the weak mixing angle, and to search for new heavy bosons. Its electroweak corrections have been calculated by several groups [2, 3, 4].

The paper [1] describes the calculation with the SANC system [5, 6]. It follows a paper on the charged current [7], which PQCF has already been compared with. Its tables are for free quarks. This is convenient for a comparison, because no parton distributions are needed.

## 2. What is compared

- **Compared**: the lowest order for u and d quarks in three input schemes, and the correction in the schemes with α(0) and with the Fermi constant, for all eight energies.
- **Not compared**: the correction in the third scheme, called G_F' in the paper. It uses 1/132.544 as coupling of the photon, and the paper does not say what is subtracted from the correction for this. The paper itself calls the scheme unsatisfactory. The figures for proton collisions are not compared either.

## 3. Method

The correction has four parts:

- **Photons of the quarks**: soft and virtual photons in closed form, hard ones as an integral over the mass of the muon pair. The logarithm of the quark mass is subtracted in the MS-bar scheme at the mass of the Z boson, as in the paper.
- **Photons of the muons**: the same without subtraction. The mass of the pair must be at least 50 GeV.
- **Interference of the two**: box diagrams with a photon and a photon or Z boson, soft photons, and hard ones.
- **Weak part**: self-energies, vertices with W and Z bosons, and boxes with two W or two Z bosons, in the on-shell scheme [8].

The boxes are new in PQCF. Traces are reduced to scalar integrals with exact arithmetic. The integrals with two massive bosons are calculated from their imaginary part by a dispersion relation.

**Width of the Z boson**: it is constant, and stands in the propagator. The box with a photon and a Z boson is calculated without it; its resonance and its logarithm then get the width.

**Scheme with the Fermi constant**: only the couplings of the Z boson are taken from the Fermi constant. The photon keeps α(0). The paper does not say this, but its lowest order follows from it.

## 4. Results

### Lowest order

**Cross section in pb for u quarks.**

| energy, GeV | α(0) | paper | G_F | paper | G_F' | paper |
|---|---|---|---|---|---|---|
| 70 | 4.312 | 4.312 | 4.434 | 4.434 | 4.608 | 4.608 |
| 90 | 369.6 | 369.6 | 394.9 | 394.9 | 395.0 | 395.0 |
| 110 | 4.995 | 4.995 | 5.259 | 5.259 | 5.338 | 5.338 |
| 500 | 7.324e-2 | 7.324e-2 | 7.464e-2 | 7.464e-2 | 7.828e-2 | 7.826e-2 |
| 1000 | 1.806e-2 | 1.806e-2 | 1.839e-2 | 1.839e-2 | 1.930e-2 | 1.929e-2 |
| 2000 | 4.499e-3 | 4.499e-3 | 4.581e-3 | 4.581e-3 | 4.808e-3 | 4.807e-3 |
| 5000 | 7.191e-4 | 7.191e-4 | 7.323e-4 | 7.323e-4 | 7.686e-4 | 7.685e-4 |
| 14000 | 9.171e-5 | 9.171e-5 | 9.338e-5 | 9.338e-5 | 9.802e-5 | 9.800e-5 |

**Cross section in pb for d quarks.**

| energy, GeV | α(0) | paper | G_F | paper | G_F' | paper |
|---|---|---|---|---|---|---|
| 70 | 2.896 | 2.895 | 3.055 | 3.055 | 3.094 | 3.094 |
| 90 | 472.9 | 472.9 | 505.3 | 505.3 | 505.3 | 505.3 |
| 110 | 5.237 | 5.237 | 5.573 | 5.573 | 5.596 | 5.596 |
| 500 | 3.968e-2 | 3.968e-2 | 4.144e-2 | 4.144e-2 | 4.241e-2 | 4.240e-2 |
| 1000 | 9.601e-3 | 9.601e-3 | 1.002e-2 | 1.002e-2 | 1.026e-2 | 1.026e-2 |
| 2000 | 2.381e-3 | 2.381e-3 | 2.485e-3 | 2.485e-3 | 2.545e-3 | 2.545e-3 |
| 5000 | 3.802e-4 | 3.802e-4 | 3.966e-4 | 3.966e-4 | 4.063e-4 | 4.062e-4 |
| 14000 | 4.847e-5 | 4.847e-5 | 5.057e-5 | 5.057e-5 | 5.180e-5 | 5.180e-5 |

All 48 values agree within two units of the last digit, and 46 of them within one. For this, the mass of the Z boson has to be 91.1876 GeV. The paper prints 91.1867 GeV. The table shows the ratio to the paper at 90 GeV, where the mass matters most:

**PQCF over the paper at 90 GeV, first three numbers with the printed mass.**

| quark | α(0) | G_F | G_F' | with 91.1876 GeV: α(0) | G_F | G_F' |
|---|---|---|---|---|---|---|
| u anti-u | 1.00086 | 1.00073 | 1.00063 | 0.99999 | 1.00000 | 0.99990 |
| d anti-d | 1.00079 | 1.00079 | 1.00076 | 0.99993 | 1.00007 | 1.00004 |

### The correction with the printed input

**Correction in per cent for u quarks, by parts and in two schemes.**

| energy, GeV | quarks' photons | leptons' photons | interference | weak | sum, α(0) | paper | G_F | paper |
|---|---|---|---|---|---|---|---|---|
| 70 | 0.54 | −1.75 | 0.46 | 10.05 | 9.30 | 9.30 | 6.72 | 6.88 |
| 90 | 3.81 | −0.75 | 0.04 | 4.82 | 7.92 | 7.48 | 2.06 | 2.02 |
| 110 | −8.55 | −0.39 | −0.41 | 4.51 | −4.84 | −5.26 | −9.60 | −9.72 |
| 500 | 11.35 | 0.15 | −0.96 | 4.32 | 14.86 | 14.74 | 13.23 | 13.25 |
| 1000 | 16.83 | 0.17 | −1.23 | 0.95 | 16.72 | 16.61 | 15.20 | 15.23 |
| 2000 | 22.65 | 0.17 | −1.50 | −4.38 | 16.95 | 16.84 | 15.44 | 15.47 |
| 5000 | 30.95 | 0.17 | −1.86 | −14.17 | 15.10 | 14.99 | 13.51 | 13.53 |
| 14000 | 41.10 | 0.17 | −2.27 | −28.80 | 10.20 | 10.09 | 8.45 | 8.44 |

**Correction in per cent for d quarks.**

| energy, GeV | quarks' photons | leptons' photons | interference | weak | sum, α(0) | paper | G_F | paper |
|---|---|---|---|---|---|---|---|---|
| 70 | 0.27 | −1.75 | −0.18 | 8.16 | 6.50 | 6.33 | 1.64 | 1.78 |
| 90 | 0.96 | −0.75 | −0.01 | 5.38 | 5.58 | 5.17 | −0.29 | −0.31 |
| 110 | −2.61 | −0.39 | 0.11 | 4.87 | 1.98 | 1.55 | −3.53 | −3.59 |
| 500 | 6.18 | 0.15 | 0.52 | 5.34 | 12.18 | 11.88 | 8.27 | 8.27 |
| 1000 | 9.09 | 0.17 | 0.68 | 3.90 | 13.84 | 13.53 | 9.98 | 9.99 |
| 2000 | 12.01 | 0.17 | 0.83 | 0.33 | 13.35 | 13.04 | 9.46 | 9.51 |
| 5000 | 15.99 | 0.17 | 1.04 | −7.76 | 9.45 | 9.14 | 5.45 | 5.55 |
| 14000 | 20.65 | 0.17 | 1.28 | −21.48 | 0.62 | 0.32 | −3.58 | −3.41 |

With the Fermi constant the two calculations agree within 0.17 %, and mostly much better. With α(0) PQCF is higher, by up to 0.44 %.

### The mass of the Higgs boson

The difference in the α(0) scheme is largest near the resonance and smaller at high energy, where the photon contributes more. So it belongs to the exchange of the Z boson. The scheme with the Fermi constant does not show it. This is typical of the masses of the Higgs boson and the top quark: they change the strength of the Z boson's coupling with α(0) as input, but nearly drop out if the Fermi constant is used. We therefore varied them:

**Difference of PQCF and the paper over all 32 corrections, in per cent.**

| masses | mean square root | largest |
|---|---|---|
| printed: 150 and 174.17 | 0.209 | 0.44 |
| 120 and 174.17 | 0.139 | 0.27 |
| 80 and 174.17 | 0.061 | 0.18 |
| 60 and 174.17 | 0.107 | 0.23 |
| 150 and 179 | 0.103 | 0.28 |

**Difference for a Higgs boson of 80 GeV, in per cent; the first line gives the energy in GeV.**

| quark, scheme | 70 | 90 | 110 | 500 | 1000 | 2000 | 5000 | 14000 |
|---|---|---|---|---|---|---|---|---|
| u anti-u, α(0) | −0.12 | −0.01 | 0.01 | −0.01 | −0.02 | −0.02 | −0.03 | −0.02 |
| u anti-u, G_F | −0.12 | −0.01 | 0.02 | −0.04 | −0.06 | −0.06 | −0.04 | −0.02 |
| d anti-d, α(0) | −0.10 | −0.02 | −0.02 | 0.06 | 0.05 | 0.05 | 0.04 | 0.04 |
| d anti-d, G_F | −0.09 | −0.01 | −0.02 | 0.02 | −0.01 | −0.05 | −0.10 | −0.18 |

With 80 GeV the differences nearly vanish in both schemes. We conclude that the tables were not calculated with the printed masses. We cannot say which ones were used: a top quark of 179 GeV with the printed Higgs mass does nearly as well, and other combinations are possible.

Two differences remain:

- **70 GeV**: PQCF is lower by about 0.1 % for both quarks and both schemes. At this energy the lower limit of 50 GeV for the muon pair cuts off many photons. We do not know the cause.
- **d quarks at 5 and 14 TeV with the Fermi constant**: PQCF is lower by 0.10 and 0.18 %. Here the weak part is large, and it is not defined whether its own coupling is α(0) or that of the Fermi constant. The second is higher by 3.4 %, which can change a weak part of −21 % by up to 0.7 %. So the choice may explain the difference.

### Misprints in table 3

- d quarks at 14 TeV: the deviation of the α(0) scheme is printed as −0.045 %. The printed cross sections give −0.45 %.
- u quarks at 5 TeV in the third scheme: the corrected cross section is printed with the power 10⁻³. It should be 10⁻⁴.

## 5. How the calculation is checked

- **Hard photons**: a Monte Carlo loop in Rust with the complete amplitude and all masses, without the closed formulas:

**Loop over closed formula, with the statistical error of the last digits.**

| quark, energy | quarks' photons | leptons' photons | interference |
|---|---|---|---|
| u anti-u, 90 | 1.0001(1) | 1.0000(1) | 0.9892(83) |
| u anti-u, 1000 | 1.0001(1) | 1.0001(1) | 0.9996(13) |
| d anti-d, 110 | 1.0001(1) | 1.0000(1) | 0.9996(11) |
| d anti-d, 14000 | 1.0001(1) | 1.0001(1) | 0.9995(23) |

- **The paper's formula** for the interference of hard photons is confirmed by this loop.
- **Boxes with a photon** agree to six digits with those of PQCF for the charged current, which use other integrals and another regularisation.
- **Boxes with two massive bosons**: the integral with four propagators agrees with a direct numerical integration below and above the threshold. At low energy the boxes give the known constants −1 and 4.
- The ultraviolet poles cancel for each combination of helicities. The mass of the photon and the cut between soft and hard photons drop out.
- Lean 4, a proof assistant [9], checks the soft part of the photon spectra, the cancellation of the cut in the interference, and the arithmetic of the two misprints [10]. It does not certify the diagrams, the integrals or the photon loop.

## 6. Limitations

- This is a comparison of numbers. Agreement shows that calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- The mass of 80 GeV is an inference from the numbers. We do not have the program or the input file of the paper.
- The constant width in the propagator is an approximation. A consistent treatment in all parts needs a complex mass [11], which was not used here.
- The differences raised here have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 7. How to reproduce the results

### What you need

A Linux machine with git, Erlang/OTP 27, rebar3 and Rust (cargo). Rust is required here: rebar3 compile builds PQCF's library with it, and both the diagrams and the photon loop use this library. If cargo is missing, a warning is printed and the commands below stop with the error nif_not_loaded. No SANC program is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout c6b4cfe
rebar3 compile
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**Physical input, as in the paper but for the mass of the Z boson.**

| quantity | value |
|---|---|
| W boson, mass | 80.425 GeV |
| Z boson, mass and width | 91.1876 and 2.4952 GeV |
| Higgs boson | 150 GeV; varied |
| Fermi constant | 1.16637 · 10⁻⁵ GeV⁻² |
| fine structure constant α(0) | 1/137.03599911 |
| top, bottom, charm and strange quark | 174.17, 4.5, 1.55 and 0.15 GeV |
| up and down quark | 66 MeV |
| leptons | 0.51099892 MeV, 0.105658369 and 1.77699 GeV |
| least mass of the muon pair | 50 GeV |
| factorisation scale | mass of the Z boson |

**Numerical parameters.**

| quantity | value |
|---|---|
| cut on the photon energy | 10⁻⁵ of half the energy; drops out |
| angles for the boxes | 12 |
| photon mass squared in the boxes | 10⁻⁸ of the W mass squared; drops out |
| points of the photon loop | 100,000 for each of 8 copies |

### The commands

**All tables**

```sh
escript comparison/sanc/dy_nc.escript
```

This takes about two to four minutes with Rust on 20 processors. The same command gives the same digits. The output is stored in comparison/sanc/results/dy_nc.md.

**One part**

```sh
escript comparison/sanc/dy_nc.escript higgs
```

The parts are born, correction, higgs and photons.

### One correction in one command

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  R = pq_dy_nc:correction(#{quark => up, rs => 1000}),
  [io:format("~p ~.5g~n", [K, V]) || {K, V} <- lists:sort(maps:to_list(R))],
  halt().'
```

This prints the four parts of the correction and their sum delta relative to the lowest order, and the cross sections in pb:

```sh
born 1.8055e-2
corrected 2.1075e-2
delta 0.16723
interference -1.2260e-2
leptons 1.6821e-3
quarks 0.16832
weak 9.4873e-3
```

The paper's value for delta is 16.61 %. Other options are quark => down, scheme => gf, mh, mt, mz, pair (least mass of the pair) and mu_f (factorisation scale).

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    dy_nc.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [12].

## 8. Conclusion

The paper's calculation is confirmed, but not its list of input parameters. Whoever wants to reproduce the tables should use a Z boson of 91.1876 GeV, and in the α(0) scheme a Higgs boson of about 80 GeV. The results with the Fermi constant, which the paper recommends, hardly depend on this.

## References

[1] A. Arbuzov, D. Bardin, S. Bondarenko and others. One-loop corrections to the Drell–Yan process in SANC (II). The neutral current case. Eur.Phys.J.C54:451-460,2008 (2007). <https://arxiv.org/abs/0711.0625>

[2] U. Baur, O. Brein, W. Hollik, C. Schappacher, D. Wackeroth. Electroweak Radiative Corrections to Neutral-Current Drell-Yan Processes at Hadron Colliders. Phys.Rev.D65:033007,2002 (2001). <https://arxiv.org/abs/hep-ph/0108274>

[3] C. M. C. Calame, G. Montagna, O. Nicrosini, A. Vicini. Precision electroweak calculation of the production of a high transverse-momentum lepton pair at hadron colliders. JHEP 0710:109,2007 (2007). <https://arxiv.org/abs/0710.1722>

[4] S. Dittmaier, M. Huber. Radiative corrections to the neutral-current Drell-Yan process in the Standard Model and its minimal supersymmetric extension. JHEP 1001:060,2010 (2009). <https://arxiv.org/abs/0911.2329>

[5] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[6] A. Andonov, D. Bardin, S. Bondarenko and others. Project SANC (former CalcPHEP): Support of Analytic and Numeric calculations for experiments at Colliders. (2002). <https://arxiv.org/abs/hep-ph/0209297>

[7] A. Arbuzov, D. Bardin, S. Bondarenko and others. One-loop corrections to the Drell-Yan process in SANC (I). The charged current case. Eur.Phys.J.C46:407-412,2006; Erratum-ibid.C50:505,2007; Erratum-ibid.C50:505-505,2007 (2005). <https://arxiv.org/abs/hep-ph/0506110>

[8] A. Denner. Techniques for the calculation of electroweak radiative corrections at the one-loop level and results for W-physics at LEP200. Fortschr. Phys. 41, 307 (1993). <https://arxiv.org/abs/0709.1075>

[9] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[10] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[11] A. Denner, S. Dittmaier. The complex-mass scheme for perturbative calculations with unstable particles. Nucl. Phys. B Proc. Suppl. 160, 22 (2006). <https://arxiv.org/abs/hep-ph/0605312>

[12] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

