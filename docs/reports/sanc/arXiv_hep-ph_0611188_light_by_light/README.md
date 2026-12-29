# arXiv:hep-ph/0611188

D. Bardin, L. Kalinovskaya, V. Kolesnikov, E. Uglov. Light-by-light scattering in SANC. arXiv preprint (2006). [arXiv:hep-ph/0611188](https://arxiv.org/abs/hep-ph/0611188)

Compared: light-by-light scattering through a loop of fermions.

| file | content |
| --- | --- |
| [arXiv_hep-ph_0611188_light_by_light.pdf](arXiv_hep-ph_0611188_light_by_light.pdf) | the report; also as [Markdown](arXiv_hep-ph_0611188_light_by_light.md) and [LaTeX](arXiv_hep-ph_0611188_light_by_light.tex), built from [the source](arXiv_hep-ph_0611188_light_by_light.src) |
| [lbl_sanc.md](lbl_sanc.md) | the output of the program; a copy of [comparison/sanc/results/lbl_sanc.md](../../../../comparison/sanc/results/lbl_sanc.md) |
| [lbl_sanc.escript](../../../../comparison/sanc/lbl_sanc.escript) | the program |
| [lbl_sanc_published.erl](../../../../comparison/sanc/lbl_sanc_published.erl) | the published values |
| [lbl_sanc.lean](../../../../examples/lean/certificates/lbl_sanc.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit a4ff167:

```sh
rebar3 compile
escript comparison/sanc/lbl_sanc.escript
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh lbl_sanc.lean
```

Result: form factors, amplitudes, 15 integrals and the total cross section are correct; the limits of the integrals are 0 and 1, not −1 and 1.

The report has the details, in the section "How to reproduce the results".
