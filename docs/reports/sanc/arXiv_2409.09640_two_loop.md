# Two-loop QED and QCD corrections to light-by-light scattering recalculated: the sign and size of the results of arXiv:2409.09640

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the two-loop QED and QCD corrections to γγ → γγ at a photon collider published with SANCphot [1]. All 18 published corrections agree with ours in size, within 0.3 published errors, and all 18 have the opposite sign. Our sign follows from the statement in the original paper on the two-loop amplitudes about its own result, which PQCF reproduces. The QCD values need a strong coupling of 0.1176, not the printed 0.176. The calculation treats the top quark as massless, which is not a good approximation at these energies.

**Keywords:** light-by-light scattering, photon collider, polarised photons, SANC, SANCphot, PQCF, reproduction, two-loop corrections, QCD

## 1. Introduction

At one loop, light scatters on light through W bosons and charged fermions. At two loops a photon or a gluon is exchanged inside the fermion loop. These amplitudes are known for massless fermions [2]. The SANC group has added them to its program SANCphot and published the corrections to the total cross sections [1].

Light-by-light scattering itself has been seen in collisions of lead nuclei at the LHC, by ATLAS [3] and CMS [4]. The photon collider was worked out in detail for the TESLA project [5], and the scattering of photons at such a machine was calculated early on by Jikia and Tkabladze [6]. The SANC system [7] has its own amplitudes for this family of processes [8, 9]. The loop integrals are treated in [10] and [11], numerical programs for them in [12], and electroweak corrections in general in [13].

## 2. What is compared

- **Compared**: the QED and QCD corrections to the total cross section at 250, 500 and 1000 GeV for three polarisation setups, 18 values. The one-loop totals beside them are those of an earlier paper [14] and are confirmed in our report on it.
- **Not compared**: the distributions.

## 3. Method

**The photon beams** (pq_compton). Laser light of 1.26 eV scatters back from the electron beams, one laser photon per electron, with the known spectrum and polarisation [15].

**The one-loop amplitudes** are those of Gounaris, Porfyriadis and Renard [16], with W bosons and all charged fermions with their masses.

**The two-loop amplitudes** are the massless ones of Bern and others [2], for all charged fermions, the top quark included, as in the paper. They interfere with the one-loop amplitudes, and the correction is this interference relative to the one-loop cross section.

Circular: electrons of polarisation 0.8 and laser helicity −1 in both beams. Linear: unpolarised electrons and linearly polarised lasers at the azimuth π/2. Mixed: one beam of each kind. Both final photons pass 30° &lt; θ &lt; 150° in the laboratory.

## 4. Results

**The two-loop corrections in per cent of the one-loop cross section, with αs = 0.1176 in PQCF.**

| √s, GeV | polarisation | QED published | QED PQCF | QCD published | QCD PQCF |
|---|---|---|---|---|---|
| 250 | circular | 0.017(6) | −0.0171 | 0.184(6) | −0.1822 |
| 500 | circular | −0.039(3) | 0.0389 | −0.415(3) | 0.4149 |
| 1000 | circular | −0.062(3) | 0.0620 | −0.662(3) | 0.6621 |
| 250 | linear | −0.038(6) | 0.0380 | −0.406(6) | 0.4057 |
| 500 | linear | −0.099(2) | 0.0985 | −1.052(2) | 1.0518 |
| 1000 | linear | −0.087(3) | 0.0868 | −0.927(2) | 0.9266 |
| 250 | mixed | −0.042(6) | 0.0416 | −0.444(6) | 0.4444 |
| 500 | mixed | −0.103(2) | 0.1032 | −1.101(2) | 1.1014 |
| 1000 | mixed | −0.084(2) | 0.0843 | −0.900(2) | 0.9003 |

## 5. The size and the strong coupling

Apart from the sign, all 18 values agree within 0.3 published errors. The nine QCD values determine the strong coupling that was used: αs = 0.1176(1). The paper prints 0.176, which would give corrections 1.5 times as large. A digit was probably lost.

## 6. The sign

All 18 signs are opposite. Three facts speak for PQCF's sign:

- The original paper on the two-loop amplitudes [2] states the effect for one light lepton and angles from 30° to 150°: a decrease of 0.07 % for photons of equal helicity and an increase of 0.35 % for opposite ones. PQCF gives −0.070 % and +0.352 %.
- The one-loop amplitudes, in which the W and the fermions interfere, are fixed by the one-loop totals, which agree.
- The difference is the same for QED and QCD and for all polarisations, as a wrong relative sign between the one-loop and the two-loop amplitudes would make it.

## 7. The massless top quark

The published calculation, and ours for the comparison, take the top quark as massless in the two-loop part. At 250 GeV every photon pair has less than 207 GeV, and at 500 GeV less than 414 GeV, while the threshold for top pairs is 348 GeV. The approximation is therefore not justified. Without the top quark the QCD corrections are about two thirds of those in the table. The true value needs the two-loop amplitudes with the quark's mass.

## 8. How the calculation is checked

- The result for one light lepton agrees with the original paper, as above.
- Lean 4, a proof assistant, checks the interference formula, the couplings, and one two-loop amplitude at 90° in closed form [17]. It does not certify the numbers in the table.

## 9. Limitations

- This is a comparison of numbers. Agreement shows that two calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- Where the two differ, this report says which checks PQCF's value has passed. The differences have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.
- The two-loop amplitudes are taken from the literature, by SANC and by PQCF. An error in them would not show in this comparison.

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
| strong coupling αs | 0.1176 (the paper prints 0.176) |
| fermion masses in the two-loop part | 0, the top quark too |
| circular | Pe = 0.8, laser helicity −1, both beams |
| linear | Pe = 0, linear laser polarisation 1 at φ = π/2, both beams |
| mixed | one circular and one linear beam |
| invariant mass of the pair | above 20 GeV |

### The commands

**Table 1**

```sh
escript comparison/lbl/totals.escript aa-two-loop
```

The script takes no other arguments; it needs about a minute of processor time. There are no random numbers. Each line gives the energy, the polarisation set, and the published value beside PQCF's for the QED and the QCD correction in per cent.

### Another energy, polarisation or parameter

The two-loop part is switched on by the parameter two_loop of pq_lbl: alpha_s is the strong coupling, alpha_v the electromagnetic one, fermions the particles in the loop. The correction is the change of the total. For example, the QCD correction at 500 GeV with circular polarisation:

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
B = pq_compton:beam(#{energy => 250, laser => 1.26120984, electron_mass => 0.51099907, pe => 0.8, pg => -1}),
P = pq_lbl:parameters(), F = maps:get(fermions, P),
T = fun(Q) -> pq_lbl:total(B, B, 500, #{nodes => 32, parameters => Q}) end,
C = T(P#{two_loop => #{alpha_s => 0.1176, alpha_v => 0.0, fermions => F}}) / T(P) - 1,
io:format("~.4f %~n", [100 * C]),
halt().'
```

This prints 0.4149 %, where −0.415(3) is published. With alpha_s => 0.176 one sees the effect of the printed coupling.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    light_by_light.lean light_by_light_two_loop.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 2 of 2 certificates valid".

The published values are in the same folder [18].

## 11. Conclusion

The size of the published corrections is confirmed, with αs = 0.1176. Their sign appears to be wrong, and with it the statement whether the corrections raise or lower the cross section. The authors can test this quickly against the numbers for one light lepton in the original paper.

## References

[1] S. Bondarenko, A. Issadykov, L. Kalinovskaya, A. Sapronov, D. Seitova. Two-loop QED/QCD corrections for polarized γγ → γγ process in SANCphot (2024). <https://arxiv.org/abs/2409.09640>

[2] Z. Bern, A. De Freitas, L. Dixon, A. Ghinculov, H. L. Wong. QCD and QED corrections to light-by-light scattering. JHEP 0111, 031 (2001). <https://arxiv.org/abs/hep-ph/0109079>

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

[14] S. Bondarenko, L. Kalinovskaya, A. Sapronov. Monte-Carlo tool SANCphot for polarized γγ collision simulation (2022). <https://arxiv.org/abs/2201.04350>

[15] I. F. Ginzburg, G. L. Kotkin, S. L. Panfil, V. G. Serbo, V. I. Telnov. Nucl. Instrum. Meth. A 219, 5 (1984). <https://doi.org/10.1016/0167-5087(84)90128-5>

[16] G. J. Gounaris, P. I. Porfyriadis, F. M. Renard. The γγ → γγ process in the Standard and SUSY models at high energies. Eur. Phys. J. C 9, 673 (1999). <https://arxiv.org/abs/hep-ph/9902230>

[17] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[18] Quanterall. PQCF's comparison with SANCphot and earlier papers on light-by-light scattering: all tables, scripts and input. <https://github.com/quanterall/pqcf/blob/main/comparison/lbl/README.md>

