# arXiv:hep-ph/0209297

A. Andonov, D. Bardin, S. Bondarenko and others. Project SANC (former CalcPHEP): Support of Analytic and Numeric calculations for experiments at Colliders. (2002). [arXiv:hep-ph/0209297](https://arxiv.org/abs/hep-ph/0209297)

Compared: the SANC project in 2002: method.

| file | content |
| --- | --- |
| [arXiv_hep-ph_0209297_sanc_project.pdf](arXiv_hep-ph_0209297_sanc_project.pdf) | the report; also as [Markdown](arXiv_hep-ph_0209297_sanc_project.md) and [LaTeX](arXiv_hep-ph_0209297_sanc_project.tex), built from [the source](arXiv_hep-ph_0209297_sanc_project.src) |
| [sanc_project.md](sanc_project.md) | the output of the program; a copy of [comparison/sanc/results/sanc_project.md](../../../../comparison/sanc/results/sanc_project.md) |
| [sanc_project.escript](../../../../comparison/sanc/sanc_project.escript) | the program |
| [sanc_project.lean](../../../../examples/lean/certificates/sanc_project.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit b906ea1:

```sh
rebar3 compile
escript comparison/sanc/sanc_project.escript
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh sanc_project.lean
```

Result: propagators, the amplitudes of Z → f f̄ and the numbers of independent amplitudes are right; the paper has no numbers for processes.

The report has the details, in the section "How to reproduce the results".
