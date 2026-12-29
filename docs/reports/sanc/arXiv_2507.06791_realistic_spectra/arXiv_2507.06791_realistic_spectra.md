# SANCphot with realistic photon spectra examined: the analytic totals of arXiv:2507.06791 and a separate simulation of the photon beams

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We examine the SANCphot results for photon colliders with realistic photon spectra [1]. Of the 12 cross sections with the analytic spectrum, nine agree with PQCF to 10⁻⁴, one to 2·10⁻⁴, and the two for γγ → γZ with linear polarisation do not agree, as in the group's earlier paper. The first table of the paper contradicts its second and third. For the realistic spectra the authors use the program CAIN; PQCF's own simulation gives the same picture, with an rms difference of 11 %, because the paper leaves some settings open. While testing against CAIN itself we found two errors in its linear mode.

**Keywords:** light-by-light scattering, photon collider, polarised photons, SANC, SANCphot, PQCF, reproduction, CAIN, Compton scattering

## 1. Introduction

The usual calculation of a photon collider assumes that each electron scatters once on one laser photon. In a strong, focused laser an electron scatters several times and can absorb several laser photons at once. The SANC group has extended SANCphot to photon spectra from the program CAIN, which simulates this [1], and finds large effects on the cross sections. We recalculate the results with the analytic spectrum, and simulate the photon beams with a program of our own.

Light-by-light scattering itself has been seen in collisions of lead nuclei at the LHC, by ATLAS [2] and CMS [3]. The photon collider was worked out in detail for the TESLA project [4], and the scattering of photons at such a machine was calculated early on by Jikia and Tkabladze [5]. The SANC system [6] has its own amplitudes for this family of processes [7, 8]. The loop integrals are treated in [9] and [10], numerical programs for them in [11], and electroweak corrections in general in [12].

## 2. What is compared

- **Compared**: the 12 SANCphot values with the analytic spectrum in the paper's tables 2 and 3, its table 1, and those rows with CAIN's spectra for which the laser's treatment is known. The photon beam itself is compared with CAIN 2.4.2.
- **Not compared**: the distributions, and the rows for a linearly polarised laser with one or two absorbed photons, since CAIN's nonlinear mode has circularly polarised lasers only and the paper does not say what was used.

## 3. Method

**The cross sections** are PQCF's for γγ → γγ, γZ and ZZ, described in our report on the group's earlier paper [13]: published amplitudes, closed forms for the loop integrals, and integration without Monte Carlo methods.

**The photon beam** (pq_photon_collider) is simulated electron by electron: a bunch crosses a focused laser pulse, and each electron may scatter several times and absorb several laser photons, with the rates of Tsai [14]. There are no time steps. The photons, weighted with the density of the other beam where they arrive, become a table over which the cross section is integrated. No parameter is fitted.

## 4. Results with the analytic spectrum

**Cross sections with the analytic spectrum, tables 2 and 3 of the paper.**

| process | √s, GeV | laser | published, fb | PQCF, fb | PQCF / published − 1 |
|---|---|---|---|---|---|
| γγ → γγ | 500 | circular | 9.4432(5) | 9.4429 | −3·10⁻⁵ |
| γγ → γγ | 1000 | circular | 6.9403(3) | 6.9408 | 7·10⁻⁵ |
| γγ → γγ | 500 | linear | 8.0457(4) | 8.0458 | 1·10⁻⁵ |
| γγ → γγ | 1000 | linear | 6.8598(3) | 6.8600 | 3·10⁻⁵ |
| γγ → γZ | 500 | circular | 21.528(1) | 21.5275 | −3·10⁻⁵ |
| γγ → γZ | 1000 | circular | 35.158(2) | 35.1575 | −1·10⁻⁵ |
| γγ → γZ | 500 | linear | 19.3739(1) | 15.5807 | −20 % |
| γγ → γZ | 1000 | linear | 38.279(2) | 34.9690 | −8.6 % |
| γγ → ZZ | 500 | circular | 32.335(2) | 32.3358 | 2·10⁻⁵ |
| γγ → ZZ | 1000 | circular | 59.679(3) | 59.6786 | −1·10⁻⁵ |
| γγ → ZZ | 500 | linear | 21.809(1) | 21.8125 | 2·10⁻⁴ |
| γγ → ZZ | 1000 | linear | 58.945(3) | 58.9427 | −4·10⁻⁵ |

The two linear values of γγ → γZ repeat those of the earlier paper. Our report on it explains why they are hard to reconcile with its other values.

## 5. Table 1 contradicts tables 2 and 3

Table 1 gives 8.2019(4) fb for linear and 8.8809(4) fb for circular polarisation, for γγ → γγ at 500 GeV with the analytic spectrum. Tables 2 and 3 give 8.0457(4) and 9.4432(5) fb for the same description. PQCF agrees with the latter. Changing the cut on the mass, the laser's energy, and the size, sign and azimuth of the polarisations did not lead to the first pair. A setting that differs in table 1 is probably not stated.

## 6. Results with simulated beams

**Cross sections in fb with simulated photon beams; n is the largest number of laser photons absorbed at once, 0 for the linear mode.**

| √s, GeV | laser | n | γγ paper | γγ PQCF | γZ paper | γZ PQCF | ZZ paper | ZZ PQCF |
|---|---|---|---|---|---|---|---|---|
| 500 | circular | 0 | 16.29 | 19.38 | 8.29 | 7.57 | 12.01 | 10.87 |
| 500 | circular | 1 | 17.09 | 18.71 | 9.03 | 8.33 | 12.47 | 11.79 |
| 500 | circular | 2 | 16.43 | 18.89 | 8.51 | 8.05 | 11.85 | 11.48 |
| 1000 | circular | 0 | 13.20 | 12.82 | 13.60 | 14.92 | 22.62 | 24.88 |
| 1000 | circular | 1 | 10.70 | 11.46 | 18.27 | 17.25 | 30.06 | 28.67 |
| 1000 | circular | 2 | 11.65 | 11.97 | 16.15 | 15.64 | 26.68 | 26.02 |
| 500 | linear | 0 | 13.85 | 16.09 | 8.72 | 6.08 | 9.24 | 8.06 |
| 1000 | linear | 0 | 10.38 | 9.78 | 17.37 | 17.00 | 25.64 | 27.89 |

The rms difference is 11 %, the largest 30 %. The paper's main effects come out: light-by-light scattering grows by a factor of 1.7 to 2 at 500 GeV, and the processes with a Z fall to between a quarter and a half. The remaining differences cannot be judged, because two settings matter that the paper leaves open:

- **The distance from the conversion to the collision.** The rms difference is 11 % at 0 and 0.2 mm, 25 % at 0.5 mm, and grows beyond.
- **The laser's peak intensity.** We used ξ² = 0.287, near the paper's stated 0.3. A Gaussian pulse with the stated energy, length and focus has 0.23, for which the rms difference is 13 %.

The paper gives 4.1 and 5.6 photons per electron at 500 GeV and 1 TeV. Compton scattering with this laser gives about 1.1 and 0.7 to 0.8, in CAIN and in PQCF. Photons of another origin may be counted there.

## 7. Two errors in CAIN's linear mode

CAIN [15] is used here as published by its maintainers. Its nonlinear mode agrees with PQCF. Its linear mode (NPH = 0) does not, for two reasons:

- **The helicity part of the total cross section** (routine WINT1, equation 5.103 of the manual) is not the integral of the program's own spectrum. The number of photons is wrong by 10 to 15 % when electrons and laser are both polarised. Lean 4 proves that the correct form is the integral, and that the two forms are equal at a single energy only [16].
- **A sum is used without being set to zero** (file lsrgeo.f). What happens depends on the compiler; with gfortran the electrons lose energy that nobody receives.

With both corrected, the two programs agree in the number of photons, their energies and helicities [17]. Whether these errors are in the paper's rows with n = 0 cannot be told from its tables.

## 8. How the calculation is checked

- The simulated beam reproduces the closed formula for a weak laser and single scattering, and CAIN's photon energies in 13 focused-laser cases.
- Lean 4 checks the limit of the nonlinear rates for a weak laser and the two statements on CAIN's formula [16]. It does not certify the numbers in the tables.

## 9. Limitations

- This is a comparison of numbers. Agreement shows that two calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- Where the two differ, this report says which checks PQCF's value has passed. The differences have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.
- PQCF's simulation stops at the conversion: no e⁺e⁻ pairs made by photons in the laser beam, no fields of the bunches, no low-energy background from the collision.

## 10. How to reproduce the results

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
| invariant mass of the pair | above 20 (γγ), 100 (γZ), 200 GeV (ZZ) |
| peak laser strength ξ² | 0.287 |
| laser | 0.3 mm rms length, 0.1 mm Rayleigh length, 14 mrad crossing angle |
| distance to the collision | 0 mm |

### The commands

**Table 1, the analytic spectrum**

```sh
escript comparison/lbl/totals.escript aa
escript comparison/lbl/totals.escript az
escript comparison/lbl/totals.escript zz
```

The argument is the process: aa for γγ → γγ, az for γγ → γZ, zz for γγ → ZZ. The rows for 500 and 1000 GeV, circular and linear, are those of Table 1. There are no random numbers. (The published column printed is that of the earlier paper [13], which differs in the last digit only.)

**Table 2, simulated beams**

```sh
escript comparison/cain/beams.escript 0 0.287
```

The arguments are DISTANCE_MM, from the conversion to the collision, and XI2, the laser's strength at its peak. For the other cases in the text use 0.2 or 0.5 as the first, or 0.23 as the second. The last line gives the rms and the largest relative difference. The random numbers start from fixed seeds.

**The photon beam against CAIN**

```sh
escript comparison/cain/compare.escript 400000
```

The argument is the number of simulated electrons per case; "bins" after it prints every energy bin. CAIN's numbers are stored in comparison/cain/results.config, so CAIN itself is not needed. How they were made, with CAIN's input files, is described beside them [17].

### Another energy, polarisation or parameter

Every number can be computed alone. pq_compton:beam describes one photon beam: the electron's energy in GeV, the laser's in eV, the electron's polarisation pe, the laser's helicity pg, or its linear polarisation pt and azimuth phi. pq_lbl:total takes both beams, the electron-electron energy in GeV and the options final (aa, az or zz) and nodes (the integration nodes). For example, γγ → ZZ at 1 TeV with circular polarisation:

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
B = pq_compton:beam(#{energy => 500, laser => 1.26120984, electron_mass => 0.51099907, pe => 0.8, pg => -1}),
X = pq_lbl:total(B, B, 1000, #{final => zz, nodes => 32}),
io:format("~.4f fb~n", [X]),
halt().'
```

This prints 59.6786 fb, where 59.679(3) is published.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    light_by_light.lean photon_collider.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 2 of 2 certificates valid".

The published values with their inputs, and the points and seeds of the Monte Carlo runs, are in the same folder [17].

## 11. Conclusion

The analytic results are confirmed apart from the linear γγ → γZ values and table 1. The large effects of realistic beams are confirmed in size, but the published numbers cannot be reproduced precisely until the distance to the collision point, the laser's intensity and the origin of the photons are stated. Users of CAIN's linear mode should apply the two corrections.

## References

[1] S. G. Bondarenko, A. Issadykov, L. V. Kalinovskaya, A. A. Sapronov. A realistic photon spectra in polarized γγ processes in SANCphot. Eur. Phys. J. C 85, 1165 (2025). <https://arxiv.org/abs/2507.06791>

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

[13] S. Bondarenko, L. Kalinovskaya, A. Sapronov. Monte-Carlo tool SANCphot for polarized γγ collision simulation (2022). <https://arxiv.org/abs/2201.04350>

[14] Y. S. Tsai. Phys. Rev. D 48, 96 (1993). <https://doi.org/10.1103/PhysRevD.48.96>

[15] K. Yokoya and others. CAIN, a Monte Carlo program for beam-beam interactions; source, version 2.4.2. <https://github.com/slaclab/cain>

[16] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[17] Quanterall. PQCF's comparison with CAIN: all tables, scripts and input. <https://github.com/quanterall/pqcf/blob/main/comparison/cain/README.md>

