# arXiv:2206.09469

A. Arbuzov, S. Bondarenko, Y. Dydyshka and others. Effects of electroweak radiative corrections in polarized low-energy electron-positron annihilation into lepton pairs. arXiv preprint (2022). [arXiv:2206.09469](https://arxiv.org/abs/2206.09469)

Compared: e⁺e⁻ → μ⁺μ⁻, τ⁺τ⁻ at 5 and 7 GeV.

| file | content |
| --- | --- |
| [arXiv_2206.09469_tau_factory.pdf](arXiv_2206.09469_tau_factory.pdf) | the report; also as [Markdown](arXiv_2206.09469_tau_factory.md) and [LaTeX](arXiv_2206.09469_tau_factory.tex), built from [the source](arXiv_2206.09469_tau_factory.src) |
| [tau_factory.md](tau_factory.md) | the output of the program; a copy of [comparison/sanc/results/tau_factory.md](../../../../comparison/sanc/results/tau_factory.md) |
| [tau_factory.escript](../../../../comparison/sanc/tau_factory.escript) | the program |
| [ee_born.lean](../../../../examples/lean/certificates/ee_born.lean) | Lean 4 certificate |
| [ee_ll.lean](../../../../examples/lean/certificates/ee_ll.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit 072097c:

```sh
rebar3 compile
escript comparison/sanc/tau_factory.escript
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh ee_born.lean ee_ll.lean
```

Result: lowest order, vacuum polarisation and radiation logarithms agree; they were calculated with the coefficient −1/9 questioned in 2105.11708.

The report has the details, in the section "How to reproduce the results".
