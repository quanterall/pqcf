# Light-by-light scattering at a photon collider recalculated: the total cross sections of arXiv:2201.04350

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate all 33 total cross sections of γγ → γγ, γγ → γZ and γγ → ZZ at a photon collider published with the Monte Carlo program SANCphot [1]. For γγ → γγ all 12 agree within two published errors. For γγ → ZZ eight of 9 agree within about one error and the ninth to 2·10⁻⁴. For γγ → γZ the six values with circular and mixed polarisation at 500 GeV and above agree to 10⁻⁴, those at 250 GeV to 0.15 %, but the four with linear polarisation are 3 to 20 % above ours. We give arguments that the latter are inconsistent with the other published values. We also report a sign misprint in the older amplitudes for γγ → γZ on which PQCF's calculation rests.

**Keywords:** light-by-light scattering, photon collider, polarised photons, SANC, SANCphot, PQCF, reproduction

## 1. Introduction

Light scatters on light through loops of charged particles only. A photon collider, made from an electron collider by scattering laser light off its beams, could measure this at hundreds of GeV and be sensitive to new charged particles. SANCphot simulates the three processes with photon, Z and photon, and Z pair in the final state for polarised beams [1]. We recalculate its published totals without Monte Carlo methods.

Light-by-light scattering itself has been seen in collisions of lead nuclei at the LHC, by ATLAS [2] and CMS [3]. The photon collider was worked out in detail for the TESLA project [4], and the scattering of photons at such a machine was calculated early on by Jikia and Tkabladze [5]. The SANC system [6] has its own amplitudes for this family of processes [7, 8]. The loop integrals are treated in [9] and [10], numerical programs for them in [11], and electroweak corrections in general in [12].

## 2. What is compared

- **Compared**: all values of the paper's three tables of integrated cross sections, 12 for γγ → γγ, 12 for γγ → γZ and 9 for γγ → ZZ.
- **Not compared**: the distributions, which are given as figures.

## 3. Method

**The photon beams** (pq_compton). Laser light of 1.26 eV scatters back from the electron beams, one laser photon per electron, with the known spectrum and polarisation [13].

**The amplitudes** are those of Gounaris, Porfyriadis, Renard and Layssac for γγ → γγ [14], γZ [15] and ZZ [16], with loops of W bosons and all charged fermions (modules pq_lbl, pq_lbl_z and pq_lbl_zz).

**The loop integrals** (pq_loop64) are closed forms in double precision, written so that they stay accurate for light particles in the loop, and tested against PQCF's integration at arbitrary precision.

**The convolution** integrates over both photon energies and the angle with fixed quadrature. Its error is below 10⁻⁴ fb for γγ → γγ.

Circular: electrons of polarisation 0.8 and laser helicity −1 in both beams. Linear: unpolarised electrons and linearly polarised lasers at the azimuth π/2. Mixed: one beam of each kind.

**The angular cut.** The paper states 30° &lt; θ &lt; 150° without naming the frame. The published totals come out when both final particles pass the cut in the laboratory. The same cut in the photons' centre of mass gives about twice as much for γγ → γγ.

## 4. Results

**Cross sections of γγ → γγ. The last column is in units of the published error.**

| √s, GeV | polarisation | published, fb | PQCF, fb | difference / error |
|---|---|---|---|---|
| 250 | circular | 22.524(1) | 22.5238 | −0.2 |
| 500 | circular | 9.4433(5) | 9.4429 | −0.7 |
| 1000 | circular | 6.9403(3) | 6.9408 | 1.6 |
| 2000 | circular | 4.3932(2) | 4.3933 | 0.5 |
| 250 | linear | 24.426(1) | 24.4245 | −1.5 |
| 500 | linear | 8.0456(4) | 8.0458 | 0.5 |
| 1000 | linear | 6.8598(3) | 6.8600 | 0.8 |
| 2000 | linear | 4.6406(2) | 4.6410 | 1.9 |
| 250 | mixed | 22.320(1) | 22.3194 | −0.6 |
| 500 | mixed | 8.0139(4) | 8.0140 | 0.3 |
| 1000 | mixed | 6.7968(4) | 6.7967 | −0.3 |
| 2000 | mixed | 4.4459(2) | 4.4460 | 0.6 |

**Cross sections of γγ → γZ.**

| √s, GeV | polarisation | published, fb | PQCF, fb | PQCF / published - 1 |
|---|---|---|---|---|
| 250 | circular | 0.54590(3) | 0.54522 | −1.2e-3 |
| 500 | circular | 21.528(1) | 21.5275 | −2.5e-5 |
| 1000 | circular | 35.157(2) | 35.1575 | 1.4e-5 |
| 2000 | circular | 26.526(1) | 26.5282 | 8.3e-5 |
| 250 | mixed | 0.52999(3) | 0.52917 | −1.5e-3 |
| 500 | mixed | 17.016(1) | 17.0145 | −8.8e-5 |
| 1000 | mixed | 34.528(2) | 34.5282 | 4.5e-6 |
| 2000 | mixed | 26.571(1) | 26.5715 | 1.9e-5 |
| 250 | linear | 0.51248(3) | 0.41910 | **-18 %** |
| 500 | linear | 19.374(1) | 15.5807 | **-20 %** |
| 1000 | linear | 38.279(2) | 34.9690 | **-8.6 %** |
| 2000 | linear | 28.887(1) | 27.8950 | **-3.4 %** |

**Cross sections of γγ → ZZ.**

| √s, GeV | polarisation | published, fb | PQCF, fb | PQCF / published - 1 |
|---|---|---|---|---|
| 500 | circular | 32.335(2) | 32.3358 | 2.4e-5 |
| 1000 | circular | 59.678(3) | 59.6786 | 1.0e-5 |
| 2000 | circular | 45.900(2) | 45.9011 | 2.4e-5 |
| 500 | linear | 21.808(1) | 21.8125 | 2.1e-4 |
| 1000 | linear | 58.945(3) | 58.9427 | −4.0e-5 |
| 2000 | linear | 48.723(2) | 48.7247 | 3.4e-5 |
| 500 | mixed | 24.319(1) | 24.3201 | 4.5e-5 |
| 1000 | mixed | 58.378(3) | 58.3794 | 2.4e-5 |
| 2000 | mixed | 46.381(2) | 46.3809 | −3.3e-6 |

For ZZ the linear value at 500 GeV is 2.1·10⁻⁴ higher in PQCF, four to five published errors, on every integration grid tried. For γZ at 250 GeV, just above the Z threshold, PQCF is 0.12 to 0.15 % lower; about half of this goes away without the cut on the invariant mass, the rest is not explained.

## 5. The linear totals of γγ → γZ

**The linear γZ totals beside PQCF's total for unpolarised beams.**

| √s, GeV | published, fb | PQCF, fb | difference | PQCF unpolarised, fb |
|---|---|---|---|---|
| 250 | 0.51248(3) | 0.4191 | −18 % | 0.3564 |
| 500 | 19.374(1) | 15.581 | −20 % | 15.355 |
| 1000 | 38.279(2) | 34.969 | −8.6 % | 34.926 |
| 2000 | 28.887(1) | 27.895 | −3.4 % | 27.891 |

The published linear values are hard to reconcile with the published mixed ones:

- For linear beams the cross section is the unpolarised one plus terms with the linear polarisation of one beam and of both beams. In PQCF all these terms add 0.23 fb at 500 GeV, at the azimuth where they add most. The published total needs 4.0 fb.
- The mixed set has the same linear beam on one side. It agrees with PQCF, so the terms with one polarised beam are right, and by the symmetry between the photons those of the other beam too.
- What is left are the terms with both beams polarised. They cannot exceed 0.6 fb, because their cross section is bounded by the unpolarised one.
- Other cuts do not give the published values, and the same convolution gives the published linear totals for γγ and ZZ.

Older papers plot the linear components of γγ → γZ [15], and PQCF agrees with them. The cause of the difference is not known.

## 6. A misprint in the amplitudes of γγ → γZ

In appendix A of the older paper [15] the W boson's contribution to the amplitude with a longitudinal Z contains the sum C₀(t) + C₀(u). The sign of C₀(u) should be minus:

- A loop of a very heavy particle must become small like 1/m⁴. The other amplitudes do. This one tends to a constant with the plus, and falls like 1/m⁴ with the minus.
- Lean 4 confirms the leading term: it is exactly zero with the minus, and not zero with the plus, for any kinematics [17].
- The published SANCphot totals agree with the minus. With the plus the mixed total at 250 GeV would be 0.519 fb, where 0.52999(3) is published and the minus gives 0.529.

## 7. How the calculation is checked

- The loop integrals agree with PQCF's arbitrary-precision ones below and above the thresholds, to between 4 and 14 digits depending on the integral.
- The amplitudes of a heavy loop fall like 1/m⁴; for a massless Z those of γZ and ZZ go over to those of γγ; at low energy the Euler-Heisenberg result comes out.
- The distributions in mass, transverse momentum and angle each integrate back to the total.
- Lean 4, a proof assistant, checks the algebra: that the photon spectrum has norm 1 for every energy and polarisation, the symmetry of the amplitudes, the stable form of the integrals, and the geometry of the cut [17]. It does not certify the numbers in the tables.

## 8. Limitations

- This is a comparison of numbers. Agreement shows that two calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- Where the two differ, this report says which checks PQCF's value has passed. The differences have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.
- The amplitudes are taken from the literature, not derived anew. SANC derived its own.
- Hard photons lost to e⁺e⁻ pairs in the laser beam, which happens above 250 GeV per beam, are not included in either calculation.

## 9. How to reproduce the results

### What you need

A Linux machine with git, Erlang/OTP 27 and rebar3. Nothing else is needed for the numbers: no SANC, CalcHEP, WHIZARD or CAIN, no Python and no Rust. (Without Rust the build prints that it skips the native library, which these calculations do not use.) The commands below were run in a new clone at the commit given.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout d7487ac
rebar3 compile
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**The input of the calculation.**

| quantity | value |
|---|---|
| laser photon energy | 1.26120984 eV |
| fine structure constant α | 1/137.035990996 |
| W, Z, Higgs mass | 80.45149, 91.1867, 125 GeV |
| top, bottom, charm quark | 173.8, 4.7, 1.5 GeV |
| u, d, s quark | 0.062, 0.083, 0.215 GeV |
| e, μ, τ | 0.51099907 MeV, 0.105658389 GeV, 1.77705 GeV |
| cut on the angles | 30° &lt; θ &lt; 150° in the laboratory, both particles |
| circular | Pe = 0.8, laser helicity −1, both beams |
| linear | Pe = 0, linear laser polarisation 1 at φ = π/2, both beams |
| mixed | one circular and one linear beam |
| invariant mass of the pair | above 20 (γγ), 100 (γZ), 200 GeV (ZZ) |

### The commands

**Table 1, γγ → γγ**

```sh
escript comparison/lbl/totals.escript aa
```

The script takes the process as its only argument: aa for γγ → γγ, az for γγ → γZ, zz for γγ → ZZ. The integration has a fixed number of nodes and no random numbers, so every run gives the same digits. It takes about half a minute of processor time. Each line gives the energy, the polarisation set, the published value with its error, PQCF's value and the relative difference.

**Table 2, γγ → γZ**

```sh
escript comparison/lbl/totals.escript az
```

A few minutes of processor time, spread over the cores.

**Table 3, γγ → ZZ**

```sh
escript comparison/lbl/totals.escript zz
```

Likewise.

**Table 4, linear and unpolarised beams**

```sh
escript comparison/lbl/totals.escript az-linear
```

The last column is the total for the same beams without polarisation.

### Another energy, polarisation or parameter

Every number can be computed alone. pq_compton:beam describes one photon beam: the electron's energy in GeV, the laser's in eV, the electron's polarisation pe, the laser's helicity pg, or its linear polarisation pt and azimuth phi. pq_lbl:total takes both beams, the electron-electron energy in GeV and the options final (aa, az or zz) and nodes (the integration nodes). For example, γγ → γγ at 500 GeV with circular polarisation:

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
B = pq_compton:beam(#{energy => 250, laser => 1.26120984, electron_mass => 0.51099907, pe => 0.8, pg => -1}),
X = pq_lbl:total(B, B, 500, #{final => aa, nodes => 48}),
io:format("~.4f fb~n", [X]),
halt().'
```

This prints 9.4429 fb, where 9.4433(5) is published.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    light_by_light.lean light_by_light_z.lean light_by_light_zz.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 3 of 3 certificates valid".

The published values are in the same folder [18].

## 10. Conclusion

The published totals are confirmed for γγ → γγ and γγ → ZZ, and for γγ → γZ with circular and mixed polarisation. The four totals of γγ → γZ with linear polarisation should be checked by the authors: they exceed what the paper's own mixed values allow.

## References

[1] S. Bondarenko, L. Kalinovskaya, A. Sapronov. Monte-Carlo tool SANCphot for polarized γγ collision simulation (2022). <https://arxiv.org/abs/2201.04350>

[2] ATLAS Collaboration. Observation of light-by-light scattering in ultraperipheral Pb+Pb collisions with the ATLAS detector. Phys. Rev. Lett. 123, 052001 (2019). <https://arxiv.org/abs/1904.03536>

[3] CMS Collaboration. Evidence for light-by-light scattering and searches for axion-like particles in ultraperipheral PbPb collisions at 5.02 TeV. Phys. Lett. B 797 134826 (2019). <https://arxiv.org/abs/1810.04602>

[4] B. Badelek, C. Blochinger, J. Blumlein and others. TESLA Technical Design Report, Part VI, Chapter 1: The Photon Collider at TESLA. Int.J.Mod.Phys.A19:5097-5186 (2004). <https://arxiv.org/abs/hep-ex/0108012>

[5] G. Jikia, A. Tkabladze. Photon-Photon Scattering at the Photon Linear Collider. Phys.Lett. B323 453-458 (1994). <https://arxiv.org/abs/hep-ph/9312228>

[6] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[7] D. Bardin, L. Kalinovskaya, V. Kolesnikov, E. Uglov. Light-by-light scattering in SANC. arXiv preprint (2006). <https://arxiv.org/abs/hep-ph/0611188>

[8] D. Bardin, L. Kalinovskaya, E. Uglov. Standard Model light-by-light scattering in SANC: analytic and numeric evaluation. Phys.Atom.Nucl.73:1878-1888 (2010). <https://arxiv.org/abs/0911.5634>

[9] A. I. Davydychev. Standard and hypergeometric representations for loop diagrams and the photon-photon scattering. arXiv preprint (1993). <https://arxiv.org/abs/hep-ph/9307323>

[10] A. Denner, S. Dittmaier. Scalar one-loop 4-point integrals. Nucl.Phys.B844:199-242 (2011). <https://arxiv.org/abs/1005.2076>

[11] T. Hahn, M. Perez-Victoria. Automatized One-Loop Calculations in 4 and D dimensions. Comput.Phys.Commun.118:153-165 (1999). <https://arxiv.org/abs/hep-ph/9807565>

[12] A. Denner, S. Dittmaier. Electroweak Radiative Corrections for Collider Physics. arXiv preprint (2019). <https://arxiv.org/abs/1912.06823>

[13] I. F. Ginzburg, G. L. Kotkin, S. L. Panfil, V. G. Serbo, V. I. Telnov. Nucl. Instrum. Meth. A 219, 5 (1984). <https://doi.org/10.1016/0167-5087(84)90128-5>

[14] G. J. Gounaris, P. I. Porfyriadis, F. M. Renard. The γγ → γγ process in the Standard and SUSY models at high energies. Eur. Phys. J. C 9, 673 (1999). <https://arxiv.org/abs/hep-ph/9902230>

[15] G. J. Gounaris, J. Layssac, P. I. Porfyriadis, F. M. Renard. The γγ → γZ process at high energies and the search for virtual SUSY effects. Eur. Phys. J. C 10, 499 (1999). <https://arxiv.org/abs/hep-ph/9904450>

[16] G. J. Gounaris, J. Layssac, P. I. Porfyriadis, F. M. Renard. The γγ → ZZ process and the search for virtual SUSY effects at a γγ collider. Eur. Phys. J. C 13, 79 (2000). <https://arxiv.org/abs/hep-ph/9909243>

[17] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[18] Quanterall. PQCF's comparison with SANCphot and earlier papers on light-by-light scattering: all tables, scripts and input. <https://github.com/quanterall/pqcf/blob/main/comparison/lbl/README.md>

