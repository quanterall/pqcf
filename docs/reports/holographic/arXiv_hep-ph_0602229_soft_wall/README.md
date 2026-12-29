# arXiv:hep-ph/0602229

A. Karch, E. Katz, D. T. Son, M. A. Stephanov. Linear confinement and AdS/QCD (2006). [arXiv:hep-ph/0602229](https://arxiv.org/abs/hep-ph/0602229)

Compared: the soft wall: mesons with linear trajectories.

| file | content |
| --- | --- |
| [arXiv_hep-ph_0602229_soft_wall.pdf](arXiv_hep-ph_0602229_soft_wall.pdf) | the report; also as [Markdown](arXiv_hep-ph_0602229_soft_wall.md) and [LaTeX](arXiv_hep-ph_0602229_soft_wall.tex), built from [the source](arXiv_hep-ph_0602229_soft_wall.src) |
| [mesons.escript](../../../../comparison/holographic/mesons.escript) | the program |
| [mesons_soft.md](../../../../comparison/holographic/results/mesons_soft.md) | its output |
| [holographic_mesons.lean](../../../../examples/lean/certificates/holographic_mesons.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
rebar3 compile
escript comparison/holographic/mesons.escript soft
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh holographic_mesons.lean
```

The report has the details, in the section "How to reproduce the results".
