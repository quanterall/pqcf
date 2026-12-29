# arXiv:1110.3622

D. Bardin, S. Bondarenko, P. Christova and others. Standard SANC modules for NLO QCD Radiative Corrections to Single-top Production. arXiv preprint (2011). [arXiv:1110.3622](https://arxiv.org/abs/1110.3622)

Compared: top quark decays, single-top production.

| file | content |
| --- | --- |
| [arXiv_1110.3622_top_quarks.pdf](arXiv_1110.3622_top_quarks.pdf) | the report; also as [Markdown](arXiv_1110.3622_top_quarks.md) and [LaTeX](arXiv_1110.3622_top_quarks.tex), built from [the source](arXiv_1110.3622_top_quarks.src) |
| [top_gluon.md](top_gluon.md) | the output of the program; a copy of [comparison/sanc/results/top_gluon.md](../../../../comparison/sanc/results/top_gluon.md) |
| [top_gluon.escript](../../../../comparison/sanc/top_gluon.escript) | the program |
| [top_gluon.lean](../../../../examples/lean/certificates/top_gluon.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit f45f0ad:

```sh
rebar3 compile
escript comparison/sanc/top_gluon.escript
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh top_gluon.lean
```

Result: corrections agree, except t → b u d̄: −5.0 % instead of −19.9 %; hard gluons: SANC confirmed against CompHEP.

The report has the details, in the section "How to reproduce the results".
