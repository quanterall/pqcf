# The process γγ → γZ in SANC recalculated: the helicity cross sections of arXiv:1212.3105

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the cross sections of γγ → γZ for photons of equal and opposite helicity published by the SANC group [1]. The paper gives them as curves. We read the 11 curves, for transverse and longitudinal Z bosons and for the W, the fermion loops and their sum, from the figures' files and compare them at 7 to 12 energies each. The largest difference is 0.2 to 1.2 % of a curve's maximum, close to the figures' resolution. The decay Z → γγγ, also treated in the paper, is not recalculated.

**Keywords:** light-by-light scattering, photon collider, polarised photons, SANC, SANCphot, PQCF, reproduction, Z boson

## 1. Introduction

A photon pair can turn into a photon and a Z boson only through a loop of charged particles. The SANC group has implemented this process and the related decay Z → γγγ [1]. Unlike the later results for photon colliders, the paper shows the cross sections separately for the two helicity states and for the kinds of particle in the loop. This makes it a more detailed test of the amplitudes.

Light-by-light scattering itself has been seen in collisions of lead nuclei at the LHC, by ATLAS [2] and CMS [3]. The photon collider was worked out in detail for the TESLA project [4], and the scattering of photons at such a machine was calculated early on by Jikia and Tkabladze [5]. The SANC system [6] has its own amplitudes for this family of processes [7, 8]. The loop integrals are treated in [9] and [10], numerical programs for them in [11], and electroweak corrections in general in [12].

## 2. What is compared

- **Compared**: the cross sections in figures 4 and 5 for photon helicities ++ and +−, at a fixed photon-photon energy and for angles from 30° to 150°.
- **Not compared**: the decay width of Z → γγγ, which the paper gives as a figure of its stability.

## 3. Method

**The amplitudes** (pq_lbl_z) are those of Gounaris, Layssac, Porfyriadis and Renard [13], with one sign corrected: in the W boson's part for a longitudinal Z, C₀(t) + C₀(u) must read C₀(t) − C₀(u), since otherwise a heavy particle in the loop would not decouple.

**The loop integrals** (pq_loop64) are closed forms in double precision, written so that they stay accurate for light particles in the loop, and tested against PQCF's integration at arbitrary precision.

**The input** is the paper's: MW = 80.22 GeV, MZ = 91.173 GeV, a top quark of 120 GeV, a bottom quark of 5 GeV, and 0.1 GeV for the other fermions.

**The published values** were read from the coordinates in the figures' EPS files, not from the printed picture. The curves are drawn in steps of about 0.3 % of the maximum.

## 4. Results

**The 11 curves. The difference is the largest at any point, in per cent of the curve's maximum; the ratio is the mean over the points.**

| helicities | in the loop | Z boson | points | largest difference | mean ratio |
|---|---|---|---|---|---|
| ++ | fermions | longitudinal | 7 | 0.91 % | 0.993 |
| ++ | sum | longitudinal | 7 | 0.98 % | 0.991 |
| ++ | fermions | transverse | 12 | 0.41 % | 0.999 |
| ++ | W | transverse | 12 | 0.49 % | 0.997 |
| ++ | sum | transverse | 12 | 0.47 % | 0.997 |
| +− | fermions | longitudinal | 8 | 0.35 % | 1.001 |
| +− | W | longitudinal | 12 | 0.49 % | 0.997 |
| +− | sum | longitudinal | 12 | 0.41 % | 0.996 |
| +− | fermions | transverse | 12 | 0.19 % | 0.999 |
| +− | W | transverse | 12 | 0.80 % | 1.000 |
| +− | sum | transverse | 12 | 1.15 % | 1.002 |

No curve shows a systematic difference larger than 1 %.

## 5. What the agreement decides

The longitudinal Z tests the corrected sign. SANC derived its amplitudes anew, so its curves are independent of the misprint in the older paper. For photons of opposite helicity their sum agrees with PQCF's corrected amplitude to 0.4 %.

The older paper's own curves for the longitudinal Z are lower: 0.54 fb for the unpolarised cross section at 200 GeV, where PQCF has 0.88 fb with the input assumed for that paper. SANC's curve supports the higher value. The sign misprint does not explain the difference, so it remains open.

## 6. How the calculation is checked

- The loop integrals agree with PQCF's arbitrary-precision ones.
- For a massless Z the transverse amplitudes are those of γγ → γγ, and all amplitudes of a heavy loop fall like 1/m⁴.
- Lean 4, a proof assistant, proves that the leading term of a heavy loop vanishes with the corrected sign and not with the printed one, and that a pole in the fermion part, which cannot be physical, cancels [14]. It does not certify the numbers in the table.

## 7. Limitations

- This is a comparison of numbers. Agreement shows that two calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- Where the two differ, this report says which checks PQCF's value has passed. The differences have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.
- Values read from figures limit the test to about 0.5 to 1 %.

## 8. How to reproduce the results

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
| α | 1/128 |
| W, Z mass | 80.22, 91.173 GeV |
| top, bottom quark | 120, 5 GeV |
| all other fermions | 0.1 GeV |
| angles | 30° &lt; θ &lt; 150° in the photons' centre of mass |
| integration | 16 Gauss-Legendre nodes |

### The commands

**Table 1**

```sh
escript comparison/lbl/components.escript | grep sanc_az
escript comparison/lbl/components.escript points | grep sanc_az
```

The first command prints one line per curve: its name, the number of points, the largest difference in per cent of the curve's maximum, and the mean ratio of PQCF to the published values. The word "points" prints every point. There are no random numbers, and it takes seconds. In the names, pp and pm are the photon helicities ++ and +−, w, fermion and sum the particles in the loop, long and trans the Z boson's polarisation. The values read from the figures are in comparison/lbl/curves.config.

### Another energy, polarisation or parameter

The cross section at one angle, for unpolarised photons and with all loops, is given by pq_lbl_z:cross_sections; its arguments are the squared energy in GeV², the cosine of the angle, and the parameters. At 300 GeV and 90°:

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
L = 0.1, U = 2 / 3, D = 1 / 3,
F = [{L,1,1.0}, {L,1,1.0}, {L,1,1.0}, {L,3,U}, {L,3,D}, {L,3,U}, {L,3,D}, {120.0,3,U}, {5.0,3,D}],
P = #{alpha => 1 / 128, mw => 80.22, mz => 91.173, mh => 125.0, fermions => F},
X = maps:get(s0, pq_lbl_z:cross_sections(300 * 300, 0.0, P)),
io:format("~.4f fb~n", [X]),
halt().'
```

This prints 19.6287 fb for the derivative with respect to the cosine.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    light_by_light_z.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The published values are in the same folder [15].

## 9. Conclusion

SANC's cross sections of γγ → γZ are confirmed for each helicity, each kind of loop particle and both kinds of Z boson, to the accuracy of the figures. Together with the sign correction they settle the amplitude for the longitudinal Z.

## References

[1] D. Bardin, L. Kalinovskaya, E. Uglov. Zγγγ → 0 processes in SANC (2012). <https://arxiv.org/abs/1212.3105>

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

[13] G. J. Gounaris, J. Layssac, P. I. Porfyriadis, F. M. Renard. The γγ → γZ process at high energies and the search for virtual SUSY effects. Eur. Phys. J. C 10, 499 (1999). <https://arxiv.org/abs/hep-ph/9904450>

[14] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[15] Quanterall. PQCF's comparison with SANCphot and earlier papers on light-by-light scattering: all tables, scripts and input. <https://github.com/quanterall/pqcf/blob/main/comparison/lbl/README.md>

