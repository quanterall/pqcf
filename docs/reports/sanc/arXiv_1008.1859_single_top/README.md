# arXiv:1008.1859

D. Bardin, S. Bondarenko, L. Kalinovskaya, V. Kolesnikov, W. von Schlippe. Electroweak Radiative Corrections to Single-top Production. Eur. Phys. J. C 71, 1533 (2011). [arXiv:1008.1859](https://arxiv.org/abs/1008.1859)

Compared: single-top production, electroweak corrections.

| file | content |
| --- | --- |
| [arXiv_1008.1859_single_top.pdf](arXiv_1008.1859_single_top.pdf) | the report; also as [Markdown](arXiv_1008.1859_single_top.md) and [LaTeX](arXiv_1008.1859_single_top.tex), built from [the source](arXiv_1008.1859_single_top.src) |
| [single_top.md](single_top.md) | the output of the program; a copy of [comparison/sanc/results/single_top.md](../../../../comparison/sanc/results/single_top.md) |
| [single_top.escript](../../../../comparison/sanc/single_top.escript) | the program |
| [single_top.lean](../../../../examples/lean/certificates/single_top.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit 8ae313a:

```sh
rebar3 compile
escript comparison/sanc/single_top.escript
escript comparison/sanc/single_top.escript bu
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh single_top.lean
```

Result: s channel, hard photons and all width effects agree; complete corrections of the t channel do not: 0.8 % instead of 9.0 % at 1 TeV.

The report has the details, in the section "How to reproduce the results".
