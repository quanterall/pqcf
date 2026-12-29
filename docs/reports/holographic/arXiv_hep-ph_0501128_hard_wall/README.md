# arXiv:hep-ph/0501128

J. Erlich, E. Katz, D. T. Son, M. A. Stephanov. QCD and a holographic model of hadrons (2005). [arXiv:hep-ph/0501128](https://arxiv.org/abs/hep-ph/0501128)

Compared: the hard wall: seven observables of the lightest mesons.

| file | content |
| --- | --- |
| [arXiv_hep-ph_0501128_hard_wall.pdf](arXiv_hep-ph_0501128_hard_wall.pdf) | the report; also as [Markdown](arXiv_hep-ph_0501128_hard_wall.md) and [LaTeX](arXiv_hep-ph_0501128_hard_wall.tex), built from [the source](arXiv_hep-ph_0501128_hard_wall.src) |
| [mesons.escript](../../../../comparison/holographic/mesons.escript) | the program |
| [mesons_hard.md](../../../../comparison/holographic/results/mesons_hard.md) | its output |
| [mesons_fit.md](../../../../comparison/holographic/results/mesons_fit.md) | its output |
| [holographic_mesons.lean](../../../../examples/lean/certificates/holographic_mesons.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
rebar3 compile
escript comparison/holographic/mesons.escript hard
escript comparison/holographic/mesons.escript fit
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh holographic_mesons.lean
```

The report has the details, in the section "How to reproduce the results".
