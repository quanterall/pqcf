# arXiv:0911.5634

D. Bardin, L. Kalinovskaya, E. Uglov. Standard Model light-by-light scattering in SANC: analytic and numeric evaluation. Phys.Atom.Nucl.73:1878-1888 (2010). [arXiv:0911.5634](https://arxiv.org/abs/0911.5634)

Compared: light-by-light scattering in the Standard Model, 0.1 MeV to 2 TeV.

| file | content |
| --- | --- |
| [arXiv_0911.5634_light_by_light_sm.pdf](arXiv_0911.5634_light_by_light_sm.pdf) | the report; also as [Markdown](arXiv_0911.5634_light_by_light_sm.md) and [LaTeX](arXiv_0911.5634_light_by_light_sm.tex), built from [the source](arXiv_0911.5634_light_by_light_sm.src) |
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

Result: all amplitudes and the curves agree; three labels of the figures and two formulas of the appendix need a correction.

The report has the details, in the section "How to reproduce the results".
