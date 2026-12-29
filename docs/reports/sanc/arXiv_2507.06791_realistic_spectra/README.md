# arXiv:2507.06791

S. G. Bondarenko, A. Issadykov, L. V. Kalinovskaya, A. A. Sapronov. A realistic photon spectra in polarized γγ processes in SANCphot. Eur. Phys. J. C 85, 1165 (2025). [arXiv:2507.06791](https://arxiv.org/abs/2507.06791)

Compared: realistic photon beams.

| file | content |
| --- | --- |
| [arXiv_2507.06791_realistic_spectra.pdf](arXiv_2507.06791_realistic_spectra.pdf) | the report; also as [Markdown](arXiv_2507.06791_realistic_spectra.md) and [LaTeX](arXiv_2507.06791_realistic_spectra.tex), built from [the source](arXiv_2507.06791_realistic_spectra.src) |
| [cain/README.md](../../../../comparison/cain/README.md) | the comparison in detail, with the numbers |
| [totals.escript](../../../../comparison/lbl/totals.escript) | the program |
| [beams.escript](../../../../comparison/cain/beams.escript) | the program |
| [compare.escript](../../../../comparison/cain/compare.escript) | the program |
| [results.config](../../../../comparison/cain/results.config) | the published values |
| [light_by_light.lean](../../../../examples/lean/certificates/light_by_light.lean) | Lean 4 certificate |
| [photon_collider.lean](../../../../examples/lean/certificates/photon_collider.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit d7487ac:

```sh
rebar3 compile
escript comparison/lbl/totals.escript aa
escript comparison/lbl/totals.escript az
escript comparison/lbl/totals.escript zz
escript comparison/cain/beams.escript 0 0.287
escript comparison/cain/compare.escript 400000
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh light_by_light.lean photon_collider.lean
```

Result: analytic spectrum: 10 of 12 agree; simulated beams: 11 % rms.

The report has the details, in the section "How to reproduce the results".
