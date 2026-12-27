# Light-by-light scattering at a photon collider against SANCphot

γγ → γγ, γγ → γZ and γγ → ZZ at one loop in the Standard Model, with both photons made by scattering laser light off polarised electron
beams: PQCF's `pq_compton` (the photon beams), `pq_lbl` (γγ → γγ, and the
convolution), `pq_lbl_z` (γγ → γZ), `pq_lbl_zz` (γγ → ZZ) and `pq_loop64` (the loop integrals) against the
published totals of SANCphot, a Fortran and C++ Monte Carlo program. A report on each paper, with the commands to reproduce it:
[docs/reports](../../docs/reports/README.md).

- S. G. Bondarenko, L. V. Kalinovskaya, A. A. Sapronov, *Monte-Carlo tool SANCphot for polarized γγ collision
  simulation*, [arXiv:2201.04350](https://arxiv.org/abs/2201.04350): tables 1, 2 and 3, all three polarisation sets.
- S. G. Bondarenko, A. Issadykov, L. V. Kalinovskaya, A. A. Sapronov, *A realistic photon spectra in polarized γγ
  processes in SANCphot*, [arXiv:2507.06791](https://arxiv.org/abs/2507.06791): the SANCphot rows for γγ → γγ,
  γγ → γZ and γγ → ZZ in tables 2 and 3, the same setup at 500 and 1000 GeV.
- The amplitudes: G. J. Gounaris, P. I. Porfyriadis, F. M. Renard,
  [arXiv:hep-ph/9902230](https://arxiv.org/abs/hep-ph/9902230) (γγ → γγ), and with J. Layssac,
  [arXiv:hep-ph/9904450](https://arxiv.org/abs/hep-ph/9904450) (γγ → γZ); and
  [arXiv:hep-ph/9909243](https://arxiv.org/abs/hep-ph/9909243) (γγ → ZZ).

## Result for γγ → γγ

| √s, GeV | polarisation | published, fb | PQCF, fb | difference / error |
| --- | --- | --- | --- | --- |
| 250 | circular | 22.524(1) | 22.5238 | -0.2 |
| 500 | circular | 9.4433(5) | 9.4429 | -0.7 |
| 1000 | circular | 6.9403(3) | 6.9408 | 1.6 |
| 2000 | circular | 4.3932(2) | 4.3933 | 0.5 |
| 250 | linear | 24.426(1) | 24.4245 | -1.5 |
| 500 | linear | 8.0456(4) | 8.0458 | 0.5 |
| 1000 | linear | 6.8598(3) | 6.8600 | 0.8 |
| 2000 | linear | 4.6406(2) | 4.6410 | 1.9 |
| 250 | mixed | 22.320(1) | 22.3194 | -0.6 |
| 500 | mixed | 8.0139(4) | 8.0140 | 0.3 |
| 1000 | mixed | 6.7968(4) | 6.7967 | -0.3 |
| 2000 | mixed | 4.4459(2) | 4.4460 | 0.6 |

Circular: Pe = 0.8, Pγ = -1 for both beams; linear: unpolarised electrons, Pt = 1 at φ = π/2; mixed: one of each. The
last column is in units of the published Monte Carlo error. PQCF's own integration error is below 1e-4 fb here.

## Result for γγ → γZ

| √s, GeV | polarisation | published, fb | PQCF, fb | PQCF / published - 1 |
| --- | --- | --- | --- | --- |
| 250 | circular | 0.54590(3) | 0.54522 | -1.2e-3 |
| 500 | circular | 21.528(1) | 21.5275 | -2.5e-5 |
| 1000 | circular | 35.157(2) | 35.1575 | 1.4e-5 |
| 2000 | circular | 26.526(1) | 26.5282 | 8.3e-5 |
| 250 | mixed | 0.52999(3) | 0.52917 | -1.5e-3 |
| 500 | mixed | 17.016(1) | 17.0145 | -8.8e-5 |
| 1000 | mixed | 34.528(2) | 34.5282 | 4.5e-6 |
| 2000 | mixed | 26.571(1) | 26.5715 | 1.9e-5 |
| 250 | linear | 0.51248(3) | 0.41910 | **-18 %** |
| 500 | linear | 19.374(1) | 15.5807 | **-20 %** |
| 1000 | linear | 38.279(2) | 34.9690 | **-8.6 %** |
| 2000 | linear | 28.887(1) | 27.8950 | **-3.4 %** |

- **Circular and mixed, 500 GeV and up**: agreement to 1e-4 or better.
- **250 GeV**: PQCF is 0.12 to 0.15 % lower, twenty published errors or more. The region is just above the Z threshold; without
  the 100 GeV cut on the invariant mass about half of the difference goes away. The rest is not explained.
- **Linear**: not reproduced; see the next section.

### The linear γγ → γZ totals

Both beams have P_t = 1 at φ = π/2 (set 2 of arXiv:2201.04350). The last column is PQCF's total for the same beams
without polarisation.

| √s, GeV | published, fb | PQCF, fb | difference | PQCF unpolarised, fb |
| --- | --- | --- | --- | --- |
| 250 | 0.51248(3) | 0.4191 | -18 % | 0.3564 |
| 500 | 19.374(1) | 15.581 | -20 % | 15.355 |
| 1000 | 38.279(2) | 34.969 | -8.6 % | 34.926 |
| 2000 | 28.887(1) | 27.895 | -3.4 % | 27.891 |

The published numbers are hard to reconcile with the published mixed ones:

- The linear cross section is σ₀ + ⟨ξ₃⟩σ₃ + ⟨ξ₃′⟩σ₃′ + ⟨ξ₃ξ₃′⟩(σ₃₃ + σ₃₃′), with signs from φ. In PQCF everything after σ₀
  adds 0.23 fb at 500 GeV, and φ = π/2 is the azimuth where it adds most. The published total needs 4.0 fb.
- The mixed set agrees. It has the same linear beam and tests σ₀ and σ₃′, and Bose symmetry makes σ₃ the mirror image
  of σ₃′. That leaves ⟨ξ₃ξ₃′⟩(σ₃₃ + σ₃₃′), which cannot exceed 0.6 fb, since |σ₃₃ + σ₃₃′| ≤ σ₀.
- Other cuts (no cut on the Z, none on the photon, the cut on θ*) do not give the published values.
- The same convolution gives the published linear totals for γγ → γγ and, to 2.1e-4 or better, for γγ → ZZ.

The cause is not known.

## Result for γγ → ZZ

| √s, GeV | polarisation | published, fb | PQCF, fb | PQCF / published - 1 |
| --- | --- | --- | --- | --- |
| 500 | circular | 32.335(2) | 32.3358 | 2.4e-5 |
| 1000 | circular | 59.678(3) | 59.6786 | 1.0e-5 |
| 2000 | circular | 45.900(2) | 45.9011 | 2.4e-5 |
| 500 | linear | 21.808(1) | 21.8125 | 2.1e-4 |
| 1000 | linear | 58.945(3) | 58.9427 | -4.0e-5 |
| 2000 | linear | 48.723(2) | 48.7247 | 3.4e-5 |
| 500 | mixed | 24.319(1) | 24.3201 | 4.5e-5 |
| 1000 | mixed | 58.378(3) | 58.3794 | 2.4e-5 |
| 2000 | mixed | 46.381(2) | 46.3809 | -3.3e-6 |

Eight of the nine agree within about one published error. The linear one at 500 GeV is 2.1e-4 higher, four to five of
its errors (arXiv:2507.06791 gives 21.809(1) for it), on every grid tried. The Higgs mass is 125 GeV, as published; its
width is left out, since ZZ is produced far above the pole. No misprint was found in the ZZ amplitudes.

## The two-loop corrections to γγ → γγ

[arXiv:2409.09640](https://arxiv.org/abs/2409.09640) adds to SANCphot a photon (QED) or gluon (QCD) exchanged inside the
fermion loops, with the massless amplitudes of Bern et al.,
[hep-ph/0109079](https://arxiv.org/abs/hep-ph/0109079). The corrections to the totals, in per cent:

| √s, GeV | polarisation | QED published | QED PQCF | QCD published | QCD PQCF |
| --- | --- | --- | --- | --- | --- |
| 250 | circular | 0.017(6) | -0.0171 | 0.184(6) | -0.1822 |
| 500 | circular | -0.039(3) | 0.0389 | -0.415(3) | 0.4149 |
| 1000 | circular | -0.062(3) | 0.0620 | -0.662(3) | 0.6621 |
| 250 | linear | -0.038(6) | 0.0380 | -0.406(6) | 0.4057 |
| 500 | linear | -0.099(2) | 0.0985 | -1.052(2) | 1.0518 |
| 1000 | linear | -0.087(3) | 0.0868 | -0.927(2) | 0.9266 |
| 250 | mixed | -0.042(6) | 0.0416 | -0.444(6) | 0.4444 |
| 500 | mixed | -0.103(2) | 0.1032 | -1.101(2) | 1.1014 |
| 1000 | mixed | -0.084(2) | 0.0843 | -0.900(2) | 0.9003 |

- **Size**: all 18 agree within 0.3 published errors, with every fermion massless in the two-loop part, the top quark too.
- **α_s**: the QCD column needs α_s = 0.1176(1), fitted to the nine values. The paper prints 0.176, which would give 1.5
  times as much; probably a digit was lost.
- **Sign**: all 18 are opposite. PQCF's sign follows from hep-ph/0109079: for one light lepton and 30° < θ < 150° that paper
  states a 0.07 % decrease for photons of equal helicity and a 0.35 % increase for opposite ones, and PQCF gives -0.070 %
  and +0.352 %. The one-loop amplitudes, whose W and fermion parts interfere, are fixed by the totals above. This points
  to a relative sign between the one-loop and the two-loop amplitudes in the published numbers.
- **The massless top** is the published choice, not a good approximation: at 250 GeV every photon
  pair is below 2 m_t = 348 GeV (the most is 207 GeV), and at 500 GeV none is above 414 GeV. Without the top the QCD corrections are about two thirds of those in the table.

## The components at fixed photon energy

The totals above mix all polarisation components. Older papers plot them one by one, at a fixed photon-photon energy and
for 30° < θ* < 150°. The points were read from the coordinates in the figures' EPS files
([curves.config](curves.config)); `components.escript` recomputes them. Largest difference anywhere on the curve, relative
to the curve's maximum:

| published | curves | largest difference |
| --- | --- | --- |
| SANC, [arXiv:1212.3105](https://arxiv.org/abs/1212.3105), γγ → γZ | 11: ++ and +-; W loop, fermion loops, sum; transverse and longitudinal Z | 0.2 to 1.2 % (drawn in steps of 0.3 %) |
| SANC, [arXiv:1709.05978](https://arxiv.org/abs/1709.05978), γγ → ZZ | σ₀, σ₃₃; σ₂₂; σ₃ | 0.05 %; 0.2 %; 1.2 % |
| Gounaris et al., [hep-ph/9904450](https://arxiv.org/abs/hep-ph/9904450), γγ → γZ | σ₀, σ₂₂, σ₂₃, σ₃, σ₃₃′ | 2 to 3 %, nearly all of it one common factor |
| the same | σ₃₃ | 16 %, from the longitudinal Z |
| Gounaris et al., [hep-ph/9909243](https://arxiv.org/abs/hep-ph/9909243), γγ → ZZ | σ₀, σ₃₃; σ₃, σ₂₂; σ₂₃ | 0.2 %; 1 %; 2.4 % |
| the same | σ₃₃′ | 19 %, below 400 GeV |

- **Input**: arXiv:1212.3105 states its own. arXiv:1709.05978 does not; the same input (M_W = 80.22, m_t = 120 GeV,
  α = 1/128) with M_H = 125 GeV gives its curves. For the other two papers α = 1/128 and M_W = 80.22 are assumed.
- **The linear components of γγ → γZ are confirmed by an independent calculation.** σ₃, σ₂₃ and σ₃₃′ agree with
  hep-ph/9904450, and so does σ₃₃ for a transverse Z. They are between -2.1 and 2.5 fb where σ₀ is 15 to 78 fb. This is why
  the linear totals above, 20 % over PQCF's at 500 GeV, cannot come from the standard-model components as plotted there.
- **The longitudinal Z in hep-ph/9904450** (figs. 5a to 5c) is lower than PQCF's: σ₀(Z_L) at 200 GeV is 0.54 fb there and
  0.88 fb here with the assumed input. SANC's curve for the same quantity agrees with PQCF to 0.4 %. The misprint described
  below does not explain it: with the plus sign the value is still far above 0.54 fb.
- **σ₃₃′ of γγ → ZZ** near 300 GeV is 1.29 fb in hep-ph/9909243 and 1.53 fb here; no top or Higgs mass tried gives the
  published value. SANC does not plot it. Not explained.
- arXiv:1709.05978 prints the ZZ cross sections with the flux factors of γZ, β = 1 - M_Z²/s and 1/(64πs). Its curves
  follow √(1 - 4M_Z²/s) and 1/(128πs), as PQCF does.

## The exact massless limit

[hep-ph/0611188](https://arxiv.org/abs/hep-ph/0611188) gives the QED amplitudes for a massless fermion and the total cross
section in closed form,

σ = α⁴/(2πω²) · (108/5 + 13π²/2 - 8π²ζ(3) + 148π⁴/225 - 24ζ(5)),

written there with e⁸ for α⁴ (e² = α). PQCF's amplitudes for a light fermion tend to the published ones (the difference
falls like m²), and the integral of the squared amplitudes is the closed form. The 15 angular integrals in its appendix
are right to 9 digits or more, over 0 < x < 1; the limits -1 and +1 printed there do not fit the integrands.

## A misprint in the γγ → γZ amplitudes

In [arXiv:hep-ph/9904450](https://arxiv.org/abs/hep-ph/9904450), appendix A, the W contribution to F₊₋₊₀ contains
(2 M_W²/s₁)[C₀(t) + C₀(u) - …]. The sign of C₀(u) should be **minus**:

- A loop of a very heavy particle must drop out like 1/m⁴. The other amplitudes do as published; F₊₋₊₀ tends to a
  constant with the plus, and falls like 1/m⁴ with the minus.
- Lean 4 confirms the leading term: it is exactly zero with the minus and -2/(s - M_Z²) with the plus, for any
  kinematics ([light_by_light_z.lean](../../examples/lean/certificates/light_by_light_z.lean)).
- The published SANCphot totals agree with the minus: with the plus the mixed total at 250 GeV would be 0.519 fb,
  where 0.52999(3) is published and the minus gives 0.529.

The square root √(2ts/u) in the fermion's F₊₋₊₀ has to be read as √2 p_T s/u, which is negative: only then does the
spurious pole at M_Z² = 6m² cancel (also in the certificate).

## The setup, and what had to be inferred

The laser is 1.26120984 eV, so x₀ = 4.83 at 250 GeV per beam; the invariant mass is above 20 GeV for γγ, 100 GeV for
γZ and 200 GeV for ZZ; masses and α as in the papers (`pq_lbl:parameters/0`), sin²θ_W = 1 - M_W²/M_Z². The papers state the angular cut
as 30° < θ < 150° without naming the frame. The published totals come out when **both final particles pass the cut in the
laboratory**, the centre of mass of the electrons; the same cut on the angle in the photons' centre of mass gives about
twice as much for γγ.

## What is not reproduced

- **Table 1 of arXiv:2507.06791** gives 8.2019(4) fb (linear) and 8.8809(4) fb (circular) for γγ → γγ with the analytic
  spectrum at 500 GeV, where tables 2 and 3 of the same paper, and table 1 of the earlier one, give 8.0457(4) and
  9.4432(5). PQCF agrees with the latter pair. Changing the mass cut, the laser's energy, or the polarisations' size,
  sign and azimuth did not lead to the first pair, so a setting that differs there is probably not stated.
- **The linear γγ → γZ totals**, as above.
- **The rows and curves made with CAIN** (beam geometry, repeated and nonlinear Compton scattering) are not reproduced to their
  precision: the papers do not state all of CAIN's settings. With PQCF's own simulation, `pq_photon_collider`, they come out
  within 11 % rms ([comparison/cain](../cain/README.md)). Above x₀ = 4.83 hard photons are also lost to e⁺e⁻ pairs, which neither calculation in the tables
  includes (`pq_compton:pair_threshold/1`).

## Reproduce it

Erlang/OTP 27 and rebar3, or PQCF's development image; no other program is needed.

```sh
git clone https://github.com/quanterall/pqcf.git && cd pqcf
rebar3 compile
escript comparison/lbl/totals.escript aa     # γγ → γγ, half a minute of CPU time
escript comparison/lbl/totals.escript az     # γγ → γZ, a few minutes of CPU time, spread over the cores
escript comparison/lbl/totals.escript az-linear    # the linear γZ totals beside the unpolarised ones
escript comparison/lbl/totals.escript zz     # γγ → ZZ, likewise
escript comparison/lbl/totals.escript aa-two-loop    # the two-loop corrections, a minute of CPU time
escript comparison/lbl/components.escript    # the components at fixed energy, seconds; "points" lists every point
rebar3 eunit --module=pq_lbl_tests,pq_lbl_z_tests,pq_lbl_zz_tests,pq_loop64_tests,pq_compton_tests    # the checks below
```

`escript comparison/lbl/totals.escript box` recomputes nine of the box integrals that the tests hold as constants with
`pq_oneloop:d0/11`, at arbitrary precision (a minute or so each).

## How it is checked

- **Loop integrals**: the closed-form box equals `pq_oneloop`'s below and above threshold, for two negative invariants,
  and with a massive leg below and above its own threshold (nine points, 8 to 14 digits); B0 and C0 likewise to 1e-13;
  for a light loop (4m²/s = 1e-11) the box equals its asymptotic form.
- **Loop integrals with two massive legs**: against `pq_oneloop` at two points each for the triangle and the box with
  opposite legs (9 to 12 digits), and for the box with adjacent legs at three points above threshold (4 to 5 digits,
  since more takes long) and against a two-dimensional quadrature below threshold (1e-13), and in its massless limit.
- **Amplitudes, γγ → γγ**: the Euler-Heisenberg limit of all five, and the coefficient 139 of its cross section.
- **Amplitudes, γγ → γZ**: for M_Z → 0 the transverse ones are those of γγ → γγ, for the W and for a fermion; all twelve
  of a heavy loop fall like 1/m⁴.
- **Amplitudes, γγ → ZZ**: all 18 of a heavy scalar and of a heavy vector-coupled fermion fall like 1/m⁴; for M_Z → 0 the
  W's and a fermion's are those of γγ → γγ; for a light fermion the vector and axial parts are equal. The axial part's
  mass terms and the Higgs pole have no such limit here and are tested by the totals only.
- **Convolution**: the distributions in mass, transverse momentum and cos θ each integrate back to the total.
- **Lean 4**: [light_by_light.lean](../../examples/lean/certificates/light_by_light.lean) (the spectrum's norm is 1 for
  every x₀ and polarisation, its Stokes parameters are physical for unpolarised electrons, the amplitudes are Bose
  symmetric and free of the divergence, the laboratory cut is |y*| + |η| < Y, and the 139) and
  [light_by_light_z.lean](../../examples/lean/certificates/light_by_light_z.lean) (the fermion loops without the spurious
  pole, the misprint, the box's stable differences, the cut on a massive particle), and
  [light_by_light_zz.lean](../../examples/lean/certificates/light_by_light_zz.lean) (the algebra of the two-mass boxes:
  stable differences, the factorisation, both discriminants; the cut on two equal masses), and
  [light_by_light_massless.lean](../../examples/lean/certificates/light_by_light_massless.lean) (three of the 15 exact angular
  integrals of the massless limit, those without zeta values), and
  [light_by_light_two_loop.lean](../../examples/lean/certificates/light_by_light_two_loop.lean) (the interference, the
  couplings, one two-loop amplitude at 90° in closed form). The cross sections themselves are
  numerical: Lean certifies none of the numbers in the tables.
