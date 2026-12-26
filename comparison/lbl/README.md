# Light-by-light scattering at a photon collider against SANCphot

γγ → γγ at one loop in the Standard Model, with both photons made by scattering laser light off polarised electron
beams: PQCF's `pq_compton` (the photon beams) and `pq_lbl` (amplitudes, cross sections, the convolution) against the
published totals of SANCphot, a Fortran and C++ Monte Carlo program.

- S. G. Bondarenko, L. V. Kalinovskaya, A. A. Sapronov, *Monte-Carlo tool SANCphot for polarized γγ collision
  simulation*, [arXiv:2201.04350](https://arxiv.org/abs/2201.04350): table 1, all three polarisation sets.
- S. G. Bondarenko, A. Issadykov, L. V. Kalinovskaya, A. A. Sapronov, *A realistic photon spectra in polarized γγ
  processes in SANCphot*, [arXiv:2507.06791](https://arxiv.org/abs/2507.06791): the SANCphot rows for γγ → γγ in
  tables 2 and 3, the same setup at 500 and 1000 GeV.
- The amplitudes: G. J. Gounaris, P. I. Porfyriadis, F. M. Renard,
  [arXiv:hep-ph/9902230](https://arxiv.org/abs/hep-ph/9902230).

## Result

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

## The setup, and what had to be inferred

The laser is 1.26120984 eV, so x₀ = 4.83 at 250 GeV per beam; the invariant mass is above 20 GeV; masses and α as in
the papers (`pq_lbl:parameters/0`). The papers state the angular cut as 30° < θ < 150° without naming the frame. The
published totals come out when **both photons pass the cut in the laboratory**, the centre of mass of the electrons; the
same cut on the angle in the photons' centre of mass gives about twice as much.

## What is not reproduced

- **Table 1 of arXiv:2507.06791** gives 8.2019(4) fb (linear) and 8.8809(4) fb (circular) for the analytic spectrum at
  500 GeV, where tables 2 and 3 of the same paper, and table 1 of the earlier one, give 8.0457(4) and 9.4432(5). PQCF
  agrees with the latter pair. Changing the mass cut, the laser's energy, or the polarisations' size, sign and azimuth
  did not lead to the first pair, so a setting that differs there is probably not stated.
- **The rows and curves made with CAIN** (beam geometry, repeated and nonlinear Compton scattering) need that program's
  photon spectra. Above x₀ = 4.83 hard photons are also lost to e⁺e⁻ pairs, which neither calculation in the table
  includes (`pq_compton:pair_threshold/1`).
- **γγ → γZ and γγ → ZZ** are not implemented.

## Reproduce it

Erlang/OTP 27 and rebar3, or PQCF's development image; no other program is needed.

```sh
git clone https://github.com/quanterall/pqcf.git && cd pqcf
rebar3 compile
escript comparison/lbl/totals.escript                  # the table above, about half a minute on one core
rebar3 eunit --module=pq_lbl_tests,pq_compton_tests    # the checks below
```

`escript comparison/lbl/totals.escript box` recomputes the four box integrals that the tests hold as constants with
`pq_oneloop:d0/11`, at arbitrary precision (up to a minute or so each).

## How it is checked

- **Loop integrals**: the closed-form box equals `pq_oneloop`'s to 14 digits below and above threshold and for two
  negative invariants (8 digits at a fourth point); B0 and C0 likewise to 1e-13; for a light loop (4m²/s = 1e-11) the
  box equals its asymptotic form.
- **Amplitudes**: the Euler-Heisenberg limit of all five, and the coefficient 139 of its cross section.
- **Convolution**: the distributions in mass, transverse momentum and cos θ each integrate back to the total.
- **Lean 4**, [light_by_light.lean](../../examples/lean/certificates/light_by_light.lean): the spectrum's norm is 1 for
  every x₀ and polarisation, its Stokes parameters are physical, the amplitudes are Bose symmetric and free of the
  divergence, the laboratory cut is |y*| + |η| < Y, and the 139. The cross sections themselves are numerical: Lean
  certifies none of the numbers in the table.
