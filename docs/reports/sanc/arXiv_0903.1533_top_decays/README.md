# arXiv:0903.1533

D. Bardin, S. Bondarenko, P. Christova, L. Kalinovskaya, V. Kolesnikov, W. von Schlippe. SANCnews: top decays in QCD and EW sectors. Phys. Part. Nucl. Lett. 7, 72 (2010). [arXiv:0903.1533](https://arxiv.org/abs/0903.1533)

Compared: top quark decays, electroweak corrections.

| file | content |
| --- | --- |
| [arXiv_0903.1533_top_decays.pdf](arXiv_0903.1533_top_decays.pdf) | the report; also as [Markdown](arXiv_0903.1533_top_decays.md) and [LaTeX](arXiv_0903.1533_top_decays.tex), built from [the source](arXiv_0903.1533_top_decays.src) |
| [top_weak.md](top_weak.md) | the output of the program; a copy of [comparison/sanc/results/top_weak.md](../../../../comparison/sanc/results/top_weak.md) |
| [top_weak.escript](../../../../comparison/sanc/top_weak.escript) | the program |
| [top_weak.lean](../../../../examples/lean/certificates/top_weak.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit 630493f:

```sh
rebar3 compile
escript comparison/sanc/top_weak.escript
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh top_weak.lean
```

Result: t → W b, W → e ν and t → b l ν agree; t → b u d̄: 7.012 % instead of 7.182 %, confirmed by the limit of a narrow W.

The report has the details, in the section "How to reproduce the results".
