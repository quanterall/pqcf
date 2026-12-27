# The process γγ → ZZ in SANC recalculated: the cross-section components of arXiv:1709.05978

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the cross section of γγ → ZZ and its polarisation components published by the SANC group [1]. The paper gives four components as curves, which we read from the figures' files and compare at 12 energies each. Two agree to 0.05 % of the curve's maximum, one to 0.2 % and one to 1.2 %. The formulas printed for the cross sections have the flux factors of γγ → γZ, not those of γγ → ZZ; the curves follow the right ones.

**Keywords:** light-by-light scattering, photon collider, polarised photons, SANC, SANCphot, PQCF, reproduction, Z pairs, Higgs boson

## 1. Introduction

A photon pair can turn into two Z bosons through loops of W bosons and charged fermions, and through a Higgs boson that such a loop produces. The SANC group has implemented the process with its own amplitudes [1] and compared it with the older calculation of Gounaris, Layssac, Porfyriadis and Renard [2]. PQCF uses the amplitudes of the latter, so the present comparison tests both.

Light-by-light scattering itself has been seen in collisions of lead nuclei at the LHC, by ATLAS [3] and CMS [4]. The photon collider was worked out in detail for the TESLA project [5], and the scattering of photons at such a machine was calculated early on by Jikia and Tkabladze [6]. The SANC system [7] has its own amplitudes for this family of processes [8, 9]. The loop integrals are treated in [10] and [11], numerical programs for them in [12], and electroweak corrections in general in [13].

## 2. What is compared

- **Compared**: the components σ₀, σ₂₂, σ₃₃ and σ₃ in figures 1 to 4, at a fixed photon-photon energy and for angles from 30° to 150°. σ₀ is the unpolarised cross section; σ₂₂ belongs to the circular polarisation of both photons, σ₃ to the linear polarisation of one, and σ₃₃ to that of both.
- **Not compared**: the analytical expressions for the form factors and helicity amplitudes, term by term.

## 3. Method

**The amplitudes** (pq_lbl_zz) are those of Gounaris, Layssac, Porfyriadis and Renard [2]. No misprint was found in them.

**The loop integrals** (pq_loop64) are closed forms in double precision, written so that they stay accurate for light particles in the loop, and tested against PQCF's integration at arbitrary precision.

**The input** is not stated in the paper. With that of the group's earlier paper on γγ → γZ [14], MW = 80.22 GeV, a top quark of 120 GeV and α = 1/128, and a Higgs mass of 125 GeV, PQCF gives the curves.

**The published values** were read from the coordinates in the figures' EPS files, not from the printed picture.

## 4. Results

**The four components. The difference is the largest at any point, in per cent of the curve's maximum; the ratio is the mean over the points.**

| component | points | largest difference | mean ratio PQCF / published |
|---|---|---|---|
| σ₀ | 12 | 0.05 % | 0.9999 |
| σ₂₂ | 12 | 0.18 % | 0.9998 |
| σ₃₃ | 12 | 0.05 % | 1.0001 |
| σ₃ | 12 | 1.23 % | 1.0074 |

## 5. The printed flux factors

The paper prints the cross sections with β = 1 − MZ²/s and the factor 1/(64πs). These belong to γγ → γZ, with one massive and two different final particles. For two Z bosons they are β = √(1 − 4MZ²/s) and 1/(128πs), the latter for equal particles. The curves follow the second pair, as PQCF does. The text, not the calculation, needs the correction.

## 6. The older calculation

PQCF also compares the six components plotted in the older paper [2]. Five agree to 0.2 to 2.4 %. The sixth, σ₃₃′, differs by up to 19 % below 400 GeV: near 300 GeV it is 1.29 fb there and 1.53 fb here. No mass of the top quark or the Higgs boson that we tried gives the published value. SANC does not plot this component. A value from SANC would decide the question.

## 7. How the calculation is checked

- The loop integrals with two massive legs agree with PQCF's arbitrary-precision ones.
- All 18 amplitudes of a heavy scalar and of a heavy vector-coupled fermion fall like 1/m⁴. For a massless Z the W's and the fermions' amplitudes are those of γγ → γγ.
- The same amplitudes give the totals of SANCphot for a photon collider [15], eight of nine within about one published error.
- Lean 4, a proof assistant, checks the algebra of the loop integrals with two masses [16]. It does not certify the numbers in the table.

## 8. Limitations

- This is a comparison of numbers. Agreement shows that two calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- Where the two differ, this report says which checks PQCF's value has passed. The differences have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.
- The input of the paper is inferred, not known. That one choice gives all four curves supports it.
- Values read from figures limit the test.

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
| α | 1/128 |
| W, Z mass | 80.22, 91.173 GeV |
| top, bottom quark | 120, 5 GeV |
| all other fermions | 0.1 GeV |
| Higgs mass | 125 GeV |
| angles | 30° &lt; θ &lt; 150° in the photons' centre of mass |
| integration | 16 Gauss-Legendre nodes |

### The commands

**Table 1**

```sh
escript comparison/lbl/components.escript | grep sanc_zz
escript comparison/lbl/components.escript points | grep sanc_zz
```

The first command prints one line per curve: its name, the number of points, the largest difference in per cent of the curve's maximum, and the mean ratio of PQCF to the published values. The word "points" prints every point. There are no random numbers, and it takes seconds. In the names, s0, s22, s33 and s3 are the components. The curves of the older paper are those named gounaris_zz. The values read from the figures are in comparison/lbl/curves.config.

### Another energy, polarisation or parameter

The components at one angle are given by pq_lbl_zz:cross_sections; its arguments are the squared energy in GeV², the cosine of the angle, and the parameters. At 300 GeV and 90°:

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
L = 0.1, U = 2 / 3, D = 1 / 3,
F = [{L,1,1.0}, {L,1,1.0}, {L,1,1.0}, {L,3,U}, {L,3,D}, {L,3,U}, {L,3,D}, {120.0,3,U}, {5.0,3,D}],
P = #{alpha => 1 / 128, mw => 80.22, mz => 91.173, mh => 125.0, fermions => F},
X = maps:get(s0, pq_lbl_zz:cross_sections(300 * 300, 0.0, P)),
io:format("~.4f fb~n", [X]),
halt().'
```

This prints 28.2594 fb for the derivative with respect to the cosine.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    light_by_light_zz.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The published values are in the same folder [17].

## 10. Conclusion

SANC's components of γγ → ZZ are confirmed, and with them the older amplitudes that PQCF uses. The printed flux factors should be corrected, and a value for σ₃₃′ would settle an open difference with the older paper.

## References

[1] D. Bardin, S. Bondarenko, P. Christova, L. Kalinovskaya, W. von Schlippe, E. Uglov. SANC: the process γγ → ZZ (2017). <https://arxiv.org/abs/1709.05978>

[2] G. J. Gounaris, J. Layssac, P. I. Porfyriadis, F. M. Renard. The γγ → ZZ process and the search for virtual SUSY effects at a γγ collider. Eur. Phys. J. C 13, 79 (2000). <https://arxiv.org/abs/hep-ph/9909243>

[3] ATLAS Collaboration. Observation of light-by-light scattering in ultraperipheral Pb+Pb collisions with the ATLAS detector. Phys. Rev. Lett. 123, 052001 (2019). <https://arxiv.org/abs/1904.03536>

[4] CMS Collaboration. Evidence for light-by-light scattering and searches for axion-like particles in ultraperipheral PbPb collisions at 5.02 TeV. Phys. Lett. B 797 134826 (2019). <https://arxiv.org/abs/1810.04602>

[5] B. Badelek, C. Blochinger, J. Blumlein and others. TESLA Technical Design Report, Part VI, Chapter 1: The Photon Collider at TESLA. Int.J.Mod.Phys.A19:5097-5186 (2004). <https://arxiv.org/abs/hep-ex/0108012>

[6] G. Jikia, A. Tkabladze. Photon-Photon Scattering at the Photon Linear Collider. Phys.Lett. B323 453-458 (1994). <https://arxiv.org/abs/hep-ph/9312228>

[7] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[8] D. Bardin, L. Kalinovskaya, V. Kolesnikov, E. Uglov. Light-by-light scattering in SANC. arXiv preprint (2006). <https://arxiv.org/abs/hep-ph/0611188>

[9] D. Bardin, L. Kalinovskaya, E. Uglov. Standard Model light-by-light scattering in SANC: analytic and numeric evaluation. Phys.Atom.Nucl.73:1878-1888 (2010). <https://arxiv.org/abs/0911.5634>

[10] A. I. Davydychev. Standard and hypergeometric representations for loop diagrams and the photon-photon scattering. arXiv preprint (1993). <https://arxiv.org/abs/hep-ph/9307323>

[11] A. Denner, S. Dittmaier. Scalar one-loop 4-point integrals. Nucl.Phys.B844:199-242 (2011). <https://arxiv.org/abs/1005.2076>

[12] T. Hahn, M. Perez-Victoria. Automatized One-Loop Calculations in 4 and D dimensions. Comput.Phys.Commun.118:153-165 (1999). <https://arxiv.org/abs/hep-ph/9807565>

[13] A. Denner, S. Dittmaier. Electroweak Radiative Corrections for Collider Physics. arXiv preprint (2019). <https://arxiv.org/abs/1912.06823>

[14] D. Bardin, L. Kalinovskaya, E. Uglov. Zγγγ → 0 processes in SANC (2012). <https://arxiv.org/abs/1212.3105>

[15] S. Bondarenko, L. Kalinovskaya, A. Sapronov. Monte-Carlo tool SANCphot for polarized γγ collision simulation (2022). <https://arxiv.org/abs/2201.04350>

[16] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[17] Quanterall. PQCF's comparison with SANCphot and earlier papers on light-by-light scattering: all tables, scripts and input. <https://github.com/quanterall/pqcf/blob/main/comparison/lbl/README.md>

