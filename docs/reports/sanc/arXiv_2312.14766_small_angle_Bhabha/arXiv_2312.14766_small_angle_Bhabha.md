# Small-angle Bhabha scattering for luminosity monitors recalculated: the first-order results of arXiv:2312.14766

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the first-order cross sections of small-angle Bhabha scattering published by the SANC group [1], which test the programs ReneSANCe and MCSANC. For the two event selections of the 1996 LEP workshop, PQCF agrees with BHLUMI within 1.4 of its errors in all ten cases. ReneSANCe's values for the selection without calorimeter are 0.03 to 0.05 % lower than PQCF's, more than their printed error. For the paper's own selections the photonic corrections agree within 0.005 % at 240 GeV and within 0.02 % at the Z pole. We confirm the paper's main point: 1.3 per mille of the accepted events have a lepton below the monitor's edge at 30 mrad, and 0.65·10⁻⁴ one below 10 mrad. One difference stays open: at 91.18 GeV the published lowest order is 0.015 % higher than ours.

**Keywords:** Bhabha scattering, luminosity, small angles, radiative corrections, ReneSANCe, BHLUMI, PQCF, reproduction

## 1. Introduction

Electron-positron colliders measure their luminosity by counting Bhabha scattering at small angles, where the cross section is large and dominated by the exchange of a photon. The precision of the calculated cross section limits many measurements, for instance the number of light neutrinos at LEP [2]. Future machines such as CEPC [3] and FCC-ee need a precision of 10⁻⁴ [4, 5].

The programs for LEP were compared in a workshop in 1996 [6], among them BHLUMI. Analytical results were given in [7, 8], and a parton-shower calculation for larger angles in [9]. The SANC group's paper applies the generator ReneSANCe [10] to these angles. It asks how often a lepton escapes below the monitor while a photon is counted in its place, which programs with a smallest scattering angle would miss.

## 2. What is compared

- **Compared**: the first-order cross sections for the workshop's selections BARE1 and CALO1 at 92.3 GeV; at 91.18 and 240 GeV the lowest order, the vacuum polarisation, the photonic correction for three selections, and the fractions of events with a lepton below 30 and below 10 mrad.
- **Not compared**: the weak and the higher-order corrections of the paper (0.009 % and 0.14 % at the Z pole), and the angular distributions as curves. PQCF does not have these for Bhabha scattering.

## 3. Method

The photonic correction is calculated for the exchange of a photon in t, with radiation from each lepton line separately. Interference of the two lines, the annihilation channel and the Z boson are left out. This is the workshop's setup for BARE1 and CALO1. For the paper's own selections it is an approximation, since the paper includes them; they are small at these angles.

Virtual and soft photons are included by a formula, and hard photons are integrated by a quasi-Monte Carlo method with the electron's mass kept where it matters. The inner loop is written in Rust; an Erlang version of the same formulas gives the same digits.

The selections are:

- **BARE1**: both leptons between 24 and 58 mrad from their beams, and the squared mass of the lepton pair above z_min s.
- **CALO1**: the same angles, but a photon within 10 mrad of a lepton is added to its energy, and the product of the two energies must exceed z_min times the beam energy squared.
- **Bare**: both leptons between 30 mrad and 10 degrees, with at least half the beam energy each.
- **Calo**: on each side any particle, lepton or photon, in this range with at least half the beam energy. The leptons may have any angle, or are both required to be above 30 mrad.

## 4. The selections of the LEP workshop

The errors of the last digits are in brackets. The values of OLDBIS are from table 13 of the workshop's report.

**BARE1 at 92.3 GeV, cross section in nb for five values of z_min.**

| z_min | 0.1 | 0.3 | 0.5 | 0.7 | 0.9 |
|---|---|---|---|---|---|
| ReneSANCe | 166.01(1) | 164.71(1) | 162.19(1) | 155.41(1) | 134.36(2) |
| BHLUMI | 166.05(2) | 164.74(2) | 162.24(2) | 155.43(2) | 134.39(2) |
| OLDBIS, 1996 | 166.079(13) | 164.772(13) | 162.277(13) | 155.465(13) | 134.417(12) |
| PQCF | 166.0714(25) | 164.7658(26) | 162.2662(23) | 155.4565(32) | 134.4040(26) |

**CALO1 at 92.3 GeV, cross section in nb for five values of z_min.**

| z_min | 0.1 | 0.3 | 0.5 | 0.7 | 0.9 |
|---|---|---|---|---|---|
| ReneSANCe | 166.33(1) | 166.05(1) | 165.26(1) | 161.77(1) | 149.91(1) |
| BHLUMI | 166.33(2) | 166.05(2) | 165.29(2) | 161.79(2) | 149.93(2) |
| PQCF | 166.3534(25) | 166.0736(25) | 165.3109(24) | 161.8168(26) | 149.9362(26) |

PQCF agrees with BHLUMI within 1.4 of BHLUMI's errors and with OLDBIS within 1.1. ReneSANCe is lower than PQCF in all ten cases: by 0.044 to 0.076 nb for BARE1 and by 0.023 to 0.051 nb for CALO1, with printed errors of 0.01 to 0.02 nb. The paper calls the agreement with BHLUMI good within the numerical precision. The more precise values here suggest that ReneSANCe's errors are underestimated, or that a small effect of up to 0.05 % remains in its setup.

## 5. The selections of the paper

**Lowest order, corrections in % of it, and the fraction of events with a lepton below 30 and below 10 mrad, all for a monitor from 30 mrad to 10 degrees.**

| energy, program | lowest order, pb | vacuum polarisation, % | QED, bare, % | QED, calo above 30 mrad, % | QED, calo, % | below 30 mrad, 10⁻³ | below 10 mrad, 10⁻⁴ |
|---|---|---|---|---|---|---|---|
| 91.18 GeV, paper | 135008.970(1) | 4.6527(1) | −6.296(1) | −3.618(1) | −3.488(1) | 1.30(1) | 0.65 |
| 91.18 GeV, PQCF | 134989.312 | 4.6570 | −6.2801(32) | −3.6043(31) | −3.4730(31) | 1.313 | 0.651 |
| 240.0 GeV, paper | 19473.550(1) | 6.1866(1) | −7.002(1) | −3.986(1) | −3.854(1) | 1.32(1) | below 1 |
| 240.0 GeV, PQCF | 19473.536 | 6.1883 | −6.9993(37) | −3.9816(37) | −3.8492(37) | 1.324 | 0.666 |

- **Upper edge**: the paper gives it as 174.5 mrad and as 10 degrees, 174.533 mrad. The lowest order at 240 GeV decides for 10 degrees: with it the values agree within 0.02 pb, with 174.5 mrad they differ by 0.23 pb.
- **Lowest order at the Z pole**: the published value is 19.7 pb (0.015 %) higher than PQCF's. A Z width in the t channel, a width that runs with s, and a change of the Z mass to its pole value do not remove the difference. We do not know its cause.
- **Photonic correction**: at 240 GeV the three values agree within 1.3 of our errors. At the Z pole ours are 0.014 to 0.016 % smaller in size, about five of our errors. The paper's calculation includes the Z boson in the annihilation channel and ours does not, which may explain it; we have not tested this.
- **Vacuum polarisation**: the differences are 0.004 % and 0.002 % of the lowest order.

## 6. Leptons that escape below the monitor

The fractions of events with a lepton below 30 mrad are 1.31 and 1.32 per mille, with the paper's 1.30(1) and 1.32(1). Below 10 mrad PQCF finds 0.65·10⁻⁴ at the Z pole. The paper's text has the same number, and its figure 0.654·10⁻⁴.

About 0.09·10⁻⁴ of this comes from a rare configuration. One lepton keeps its direction almost exactly and emits a nearly real photon; the other lepton scatters on it, and this lepton and the final photon are found on exchanged sides. This makes the peak at zero angle in the paper's figure. A calculation that looks for each lepton only on its own side gives 0.57·10⁻⁴, as our first version did.

We therefore confirm the paper's conclusion: a generator may leave out scattering angles somewhat below 10 mrad if a precision of 10⁻⁴ is sufficient.

## 7. How the calculation is checked

- The result does not depend on the photon energy that separates soft and hard photons, between 10⁻³ and 10⁻⁵ of the beam energy.
- The Rust and the Erlang version agree to 10⁻⁹ or better at the same points.
- For a soft photon the squared amplitude becomes the lowest order times the radiation factor.
- Lean 4, a proof assistant [11], checks the algebra on which the program relies, for all values of the variables: the recoiling mass, the limits of the collinear variable, the soft limit, the factor of the lowest order, and the photon flux at the smallest momentum transfer [12]. It does not certify the numbers in the tables, which are double-precision or Monte Carlo results.

## 8. Limitations

- This is a comparison of numbers. Agreement shows that two calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- The differences and questions raised here have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.
- The errors are estimated from eight shifted copies of the sampling lattice. The values for different selections use the same points, so their errors are correlated.
- The interference of the two lepton lines and the Z boson are not in our photonic correction, as described above.

## 9. How to reproduce the results

### What you need

A Linux machine with git, Erlang/OTP 27 and rebar3. Rust (cargo) is recommended: if it is installed, rebar3 compile also builds the fast library. Without it a warning is printed, the digits are the same, and the runs are much slower. No SANC program or BHLUMI is needed. The commands below were run in a new clone at the commit given.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout d07a73e
rebar3 compile
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**The input of the calculation, from the paper.**

| quantity | value |
|---|---|
| fine structure constant α(0) | 1/137.035999084 |
| W mass | 80.379 GeV |
| Z mass; Z width | 91.1876 GeV; 2.4952 GeV |
| e; μ; τ mass | 0.51099895 MeV; 105.6583745 MeV; 1.77686 GeV |
| quarks u, d, s | 0.062, 0.083, 0.215 GeV |
| quarks c, b, t | 1.5, 4.7, 172.76 GeV |
| workshop's selections | 92.3 GeV; 24 to 58 mrad; cluster radius 10 mrad |
| paper's selections | 91.18 and 240 GeV; 30 mrad to 10 degrees; half the beam energy |

### The commands

**All tables**

```sh
escript comparison/sanc/sabs.escript
```

This takes about half a minute with Rust on 20 processors. The optional argument is the number of points in millions for each of 8 copies of the sampling lattice; the tables were made with the default, 32. The same command gives the same digits. The output is stored in comparison/sanc/results/sabs.md. Without Rust the argument 2 takes about half a minute; its errors are larger, and the last two columns are then less reliable.

### Another energy, selection or parameter

A monitor from 64 to 86 mrad at 91.2 GeV, with the calorimetric selection and with a cut of 0.5 on the lepton pair's squared mass. A selection is its kind, the two angles in rad and the energy cut. The kinds are bare (BARE1), calo (CALO1), arms_bare, arms_calo, and a pair of arms_calo and the smallest angle allowed for the leptons.

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
Sel = [{arms_calo, 0.064, 0.086, 0.5}, {bare, 0.064, 0.086, 0.5}],
{B, L} = pq_ee_sabs:cross_sections(91.2, Sel, #{points => 200000}),
io:format("lowest order ~.2f pb~n", [B]),
[io:format("first order ~.1f(~.1f) pb~n", [B + X, D]) || {X, D} <- L],
halt().'
```

This prints:

```sh
lowest order 13631.77 pb
first order 11789.9(5.1) pb
first order 11452.7(5.3) pb
```

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    ee_sabs.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [13].

## 10. Conclusion

The paper's first-order results are confirmed: BHLUMI's values within their errors, ReneSANCe's within 0.05 %, and the fraction of events with leptons below the monitor. Open are the lowest order at the Z pole, where 0.015 % is not explained, and ReneSANCe's slightly low values for BARE1.

## References

[1] A. B. Arbuzov, S. G. Bondarenko, I. R. Boyko and others. SANC Monte Carlo programs for small-angle Bhabha scattering. arXiv preprint (2023). <https://arxiv.org/abs/2312.14766>

[2] P. Janot, S. Jadach. Improved Bhabha cross section at LEP and the number of light neutrino species. Phys. Lett. B 803, 135319 (2020). <https://arxiv.org/abs/1912.02067>

[3] The CEPC Study Group. CEPC Conceptual Design Report: Volume 2 - Physics & Detector. arXiv preprint (2018). <https://arxiv.org/abs/1811.10545>

[4] S. Jadach, W. Płaczek, M. Skrzypek, B. F. L. Ward, S. A. Yost. The Path to 0.01% Theoretical Luminosity Precision for the FCC-ee. arXiv preprint (2018). <https://arxiv.org/abs/1812.01004>

[5] A. Blondel, J. Gluza, S. Jadach and others. Theory for the FCC-ee: Report on the 11th FCC-ee Workshop. CERN Yellow Reports: Monographs, CERN-2020-003 (2019). <https://arxiv.org/abs/1905.05078>

[6] S. Jadach, O. Nicrosini, H. Anlauf and others. Event Generators for Bhabha Scattering. CERN Yellow Report 96-01, vol. 2 (1996). <https://arxiv.org/abs/hep-ph/9602393>

[7] A. Arbuzov, V. Fadin, E. Kuraev, L. Lipatov, N. Merenkov, L. Trentadue. Small Angle Bhabha Scattering for LEP. arXiv preprint (1995). <https://arxiv.org/abs/hep-ph/9506323>

[8] A. B. Arbuzov, V. S. Fadin, E. A. Kuraev, L. N. Lipatov, N. P. Merenkov, L. G. Trentadue. Small-Angle Electron-Positron Scattering with a Per Mille Accuracy. Nucl. Phys. B485, 457 (1997). <https://arxiv.org/abs/hep-ph/9512344>

[9] C. M. Carloni Calame, C. Lunardini, G. Montagna, O. Nicrosini, F. Piccinini. Large-angle Bhabha scattering and luminosity at flavour factories. Nucl. Phys. B584, 459 (2000). <https://arxiv.org/abs/hep-ph/0003268>

[10] R. Sadykov, V. Yermolchyk. Polarized NLO EW e⁺e⁻ cross section calculations with ReneSANCe-v1.0.0. arXiv preprint (2020). <https://arxiv.org/abs/2001.10755>

[11] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[12] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[13] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

