# The photon beam against CAIN

A photon collider makes its photons by scattering laser light off the electron beams. The papers compared in
[comparison/lbl](../lbl/README.md) take the photons' spectrum either from a closed formula or from
[CAIN](https://github.com/slaclab/cain), a Monte Carlo program by K. Yokoya and others at KEK
([manual](https://indico.cern.ch/event/1100734/contributions/4663580/attachments/2371403/4050070/Cain244manual.pdf)). Here
PQCF is compared with CAIN 2.4.2 itself: `pq_compton`, the closed formula, for single scattering, and `pq_photon_collider`,
PQCF's own simulation, for repeated scattering and several laser photons at once.

**Result.** PQCF and CAIN agree in the number of photons, their energies and their helicities, once two errors in CAIN's
*linear* mode (`NPH=0`) are corrected. CAIN's nonlinear mode agrees as published.

## Two errors in CAIN's linear mode

Both are in the source at [slaclab/cain](https://github.com/slaclab/cain) and in the copy
[cfruhling2/CAIN](https://github.com/cfruhling2/CAIN), as of December 2026.

1. **The total cross section's helicity part** (`src/lncpgn.f`, `WINT1`; equation 5.103 of the manual). With a = 4 E ω₀/m², L = log(1 + a)
   the program has

       WINT1 = (-(1 + 2/a) L + 2 + 1/(2 (1 + a)²)) / (2 L)

   but the integral of the program's own spectrum is

       WINT1 = (-(1 + 2/a) L + 5/2 - 1/(1 + a) + 1/(2 (1 + a)²)) / (2 L).

   The two are equal only at a = 1 (Lean 4: `cain_difference`, `cain_equal_iff`; that the second form is the integral is
   `spectrum_norm` in `light_by_light.lean`). Below a = 0.1 the program uses a series, which belongs to the second form.
   The energies' distribution is not affected, the number of photons is, when electrons and laser are both polarised:

   | electrons 0.8, laser | energy | published | corrected | closed formula |
   | --- | --- | --- | --- | --- |
   | +1 | 250 GeV | 0.2455(3) | 0.2203(3) | 0.2197 |
   | -1 | 250 GeV | 0.1681(3) | 0.1956(3) | 0.1957 |
   | +1 | 500 GeV | 0.1826(3) | 0.1659(3) | 0.1657 |
   | -1 | 500 GeV | 0.1088(2) | 0.1272(3) | 0.1272 |

   (scattered electrons per electron, in a weak and wide laser pulse; unpolarised electrons: 0.2083(3) and 0.1468(3) against
   0.2079 and 0.1468, without a correction.)

2. **A sum that is not set to zero** (`src/lsrgeo.f`, "Polarization basis vector"): `SUM=SUM+EV(I,1)**2` without `SUM=0` before
   it. What happens depends on the compiler. Built with gfortran and the repository's makefile, the basis vector is not a unit
   vector, and the scattered electron's momentum is wrong: in the focused laser below 8 % of the beam's energy disappears. With
   `SUM=0` the energy is conserved to 1e-11. The later scatterings start from these electrons, so their photons are wrong too.

The nonlinear mode (`CIRCULARPOL`, `NPH` ≥ 1) uses neither piece.

## A single scattering

2,000,000 electrons in each CAIN run, a weak laser (ξ² = 0.035, linear mode), photons of an electron's first scattering only. χ²
compares the photon energies in bins of 1/20 of the electron's energy; the last columns are the largest differences of the mean
helicity ξ₂ and linear polarisation ξ₃ in a bin.

| electrons, laser | energy | χ² / bins | ξ₂ | ξ₃ |
| --- | --- | --- | --- | --- |
| 0.8, +1 | 250 GeV | 7.5 / 17 | 0.007 | 0.002 |
| 0.8, -1 | 250 GeV | 17.6 / 17 | 0.004 | 0.004 |
| 0, linear | 250 GeV | 24.7 / 17 | 0.000 | 0.009 |
| 0.8, +1 | 500 GeV | 27.1 / 19 | 0.011 | 0.001 |
| 0.8, -1 | 500 GeV | 24.2 / 19 | 0.008 | 0.007 |
| 0, linear | 500 GeV | 14.1 / 19 | 0.000 | 0.017 |

## A focused laser

The beam and laser sizes of [arXiv:2507.06791](https://arxiv.org/abs/2507.06791): 1.26 eV, 8·10²¹ W/m² at the peak (ξ² = 0.28;
the paper states about 0.3), 0.3 mm rms length, 0.1 mm Rayleigh length, 14 mrad crossing angle, electrons of 0.8. n is the largest number of laser
photons absorbed at once, 0 the linear mode, which ignores ξ². CAIN: 200,000 electrons, 400 time steps; PQCF: 400,000 electrons. The
statistical error of a photon number is about 0.003. k is the number of photons per electron, k₁ those from the first scattering, k₄
from the fourth; E the electrons' mean energy afterwards, over the initial one.

| laser, energy | n | k CAIN | k PQCF | k₁ CAIN | k₁ PQCF | k₄ CAIN | k₄ PQCF | E CAIN | E PQCF | χ² / bins |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| +1, 250 GeV | 0 | 1.169 | 1.174 | 0.637 | 0.636 | 0.053 | 0.054 | 0.647 | 0.646 | 17.4 / 17 |
| +1, 250 GeV | 1 | 0.965 | 0.967 | 0.580 | 0.578 | 0.029 | 0.030 | 0.708 | 0.709 | 19.8 / 17 |
| +1, 250 GeV | 2 | 1.085 | 1.087 | 0.614 | 0.612 | 0.043 | 0.044 | 0.671 | 0.671 | 36.5 / 18 |
| -1, 250 GeV | 0 | 1.131 | 1.138 | 0.589 | 0.588 | 0.061 | 0.063 | 0.631 | 0.631 | 26.8 / 17 |
| -1, 250 GeV | 1 | 0.946 | 0.951 | 0.544 | 0.544 | 0.037 | 0.038 | 0.683 | 0.682 | 20.7 / 17 |
| -1, 250 GeV | 2 | 1.062 | 1.067 | 0.574 | 0.573 | 0.051 | 0.052 | 0.649 | 0.649 | 21.0 / 18 |
| linear, 250 GeV, electrons 0 | 0 | 1.149 | 1.151 | 0.615 | 0.612 | 0.056 | 0.058 | 0.637 | 0.638 | 19.4 / 17 |
| +1, 500 GeV | 0 | 0.889 | 0.889 | 0.523 | 0.521 | 0.032 | 0.034 | 0.674 | 0.674 | 17.4 / 19 |
| +1, 500 GeV | 1 | 0.737 | 0.741 | 0.473 | 0.474 | 0.018 | 0.019 | 0.726 | 0.725 | 26.1 / 18 |
| +1, 500 GeV | 2 | 0.823 | 0.819 | 0.501 | 0.499 | 0.027 | 0.027 | 0.697 | 0.698 | 22.4 / 19 |
| -1, 500 GeV | 0 | 0.748 | 0.752 | 0.424 | 0.426 | 0.034 | 0.034 | 0.714 | 0.713 | 30.8 / 19 |
| -1, 500 GeV | 1 | 0.631 | 0.631 | 0.392 | 0.390 | 0.020 | 0.021 | 0.750 | 0.750 | 17.3 / 19 |
| -1, 500 GeV | 2 | 0.699 | 0.704 | 0.412 | 0.412 | 0.028 | 0.029 | 0.727 | 0.727 | 28.5 / 19 |
| +1, 250 GeV, CAIN as published | 0 | 1.366 | 1.174 | 0.680 | 0.636 | 0.080 | 0.054 | 0.549 | 0.646 | 8826 / 17 |
| -1, 250 GeV, CAIN as published | 0 | 1.070 | 1.138 | 0.525 | 0.588 | 0.071 | 0.063 | 0.638 | 0.631 | 4028 / 17 |

The mean helicities agree within 0.025 in every bin with more than 400 photons. CAIN is lower in the late scatterings by 2 to 4 %: that is
its time step. With 1600 steps instead of 400, CAIN's linear mode gives k = 1.173 and 1.137 at 250 GeV, PQCF, which has no steps, 1.174 and
1.138. The largest χ², 36.5 for 18 bins, has a probability of 0.6 %, not unusual enough among 13 cases to be a difference.

## The cross sections with simulated beams

arXiv:2507.06791 puts CAIN's photon spectra into the cross sections of γγ → γγ, γZ and ZZ (tables 2 and 3). `beams.escript` does the
same with `pq_photon_collider`: the photons, weighted with the density of the other beam where they arrive, become a table
(`pq_compton:tabulated/2`) that `pq_lbl` integrates over. No parameter is fitted. The conversion is at the collision point, which the
paper says of its analytic spectra; it does not say it of the simulated ones. In fb, n = `NPH`:

| √s, GeV | laser | n | γγ paper | γγ PQCF | γZ paper | γZ PQCF | ZZ paper | ZZ PQCF |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 500 | circular | 0 | 16.29 | 19.38 | 8.29 | 7.57 | 12.01 | 10.87 |
| 500 | circular | 1 | 17.09 | 18.71 | 9.03 | 8.33 | 12.47 | 11.79 |
| 500 | circular | 2 | 16.43 | 18.89 | 8.51 | 8.05 | 11.85 | 11.48 |
| 1000 | circular | 0 | 13.20 | 12.82 | 13.60 | 14.92 | 22.62 | 24.88 |
| 1000 | circular | 1 | 10.70 | 11.46 | 18.27 | 17.25 | 30.06 | 28.67 |
| 1000 | circular | 2 | 11.65 | 11.97 | 16.15 | 15.64 | 26.68 | 26.02 |
| 500 | linear | 0 | 13.85 | 16.09 | 8.72 | 6.08 | 9.24 | 8.06 |
| 1000 | linear | 0 | 10.38 | 9.78 | 17.37 | 17.00 | 25.64 | 27.89 |

The rms difference is 11 %, the largest 30 % (γZ, linear, 500 GeV). The paper's main effects come out: against the closed formula
(9.44 fb for γγ, 32.3 fb for ZZ at 500 GeV, circular) light-by-light scattering grows by a factor of 1.7 to 2 and the processes with a Z
fall to between a quarter and a half. This is not a reproduction at the precision of the other tables, because two settings matter that the
paper leaves open:

- **The distance from the conversion to the collision.** The rms difference is 11 % at 0 and 0.2 mm, 25 % at 0.5 mm, and grows beyond.
- **The laser's peak intensity.** The table uses ξ² = 0.287. A Gaussian pulse of the stated 0.8 J, 1 ps and 0.1 mm Rayleigh length has
  ξ² = 0.23, for which the rms difference is 13 %.

The linear rows with n = 1 and 2 are left out: CAIN's nonlinear mode has circular lasers only, and the paper does not say what was used.

Also open:

- **The number of photons per electron.** The paper gives 4.1 at 500 GeV and 5.6 at 1 TeV; Compton scattering with this laser gives
  about 1.1 and 0.7 to 0.8, in CAIN and in PQCF. Photons of another origin, such as beamstrahlung, may be counted.
- **Whether CAIN's two errors are in the n = 0 rows.** The ratio of the rows n = 0 and n = 1 depends little on the geometry. For
  neither energy does it single out the published or the corrected program, so this cannot be told from the tables.

## What is not modelled

`pq_photon_collider` stops at the conversion: no e⁺e⁻ pairs from photons on the laser beam, no fields of the bunches, no
transverse electron spin, no low-energy
background from the collision; the two photon beams meet only through the densities above. The nonlinear rates are for a circularly polarised laser.

## Reproduce it

With Erlang/OTP 27 and rebar3, without CAIN:

```sh
git clone https://github.com/quanterall/pqcf.git && cd pqcf
rebar3 compile
escript comparison/cain/compare.escript          # both tables, about a minute of CPU time
escript comparison/cain/compare.escript bins     # every bin
escript comparison/cain/beams.escript            # the cross sections; distance in mm and ξ² as options
```

CAIN's numbers are in `results.config`. To make them again: build CAIN from its repository (gfortran and make), run
`cain.exe < input/NAME.i` for the files in `input/`, and sum up the particles it writes with
`escript comparison/cain/summary.escript 200000 250 NAME.dat` (the number of electrons, 2000000 for the files without n0, n1, n2; the
energy in GeV). The entries marked `published_` are from the unchanged source, the others have the two corrections above; the
nonlinear runs had the first one, which they do not use. CAIN has no licence statement, so none of its code is here.
