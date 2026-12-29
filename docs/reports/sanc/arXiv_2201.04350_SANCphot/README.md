# arXiv:2201.04350

S. Bondarenko, L. Kalinovskaya, A. Sapronov. Monte-Carlo tool SANCphot for polarized γγ collision simulation (2022). [arXiv:2201.04350](https://arxiv.org/abs/2201.04350)

Compared: γγ → γγ, γZ, ZZ.

| file | content |
| --- | --- |
| [arXiv_2201.04350_SANCphot.pdf](arXiv_2201.04350_SANCphot.pdf) | the report; also as [Markdown](arXiv_2201.04350_SANCphot.md) and [LaTeX](arXiv_2201.04350_SANCphot.tex), built from [the source](arXiv_2201.04350_SANCphot.src) |
| [lbl/README.md](../../../../comparison/lbl/README.md) | the comparison in detail, with the numbers |
| [totals.escript](../../../../comparison/lbl/totals.escript) | the program |
| [light_by_light.lean](../../../../examples/lean/certificates/light_by_light.lean) | Lean 4 certificate |
| [light_by_light_z.lean](../../../../examples/lean/certificates/light_by_light_z.lean) | Lean 4 certificate |
| [light_by_light_zz.lean](../../../../examples/lean/certificates/light_by_light_zz.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit d7487ac:

```sh
rebar3 compile
escript comparison/lbl/totals.escript aa
escript comparison/lbl/totals.escript az
escript comparison/lbl/totals.escript zz
escript comparison/lbl/totals.escript az-linear
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh light_by_light.lean light_by_light_z.lean light_by_light_zz.lean
```

Result: 29 of 33 totals agree to 0.15 % or better; the 4 for γZ with linear polarisation do not.

The report has the details, in the section "How to reproduce the results".
