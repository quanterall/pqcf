# arXiv:hep-ph/0506110

A. Arbuzov, D. Bardin, S. Bondarenko and others. One-loop corrections to the Drell-Yan process in SANC (I). The charged current case. Eur.Phys.J.C46:407-412,2006; Erratum-ibid.C50:505,2007; Erratum-ibid.C50:505-505,2007 (2005). [arXiv:hep-ph/0506110](https://arxiv.org/abs/hep-ph/0506110)

Compared: charged-current Drell-Yan process, free quarks.

| file | content |
| --- | --- |
| [arXiv_hep-ph_0506110_drell_yan_cc.pdf](arXiv_hep-ph_0506110_drell_yan_cc.pdf) | the report; also as [Markdown](arXiv_hep-ph_0506110_drell_yan_cc.md) and [LaTeX](arXiv_hep-ph_0506110_drell_yan_cc.tex), built from [the source](arXiv_hep-ph_0506110_drell_yan_cc.src) |
| [dy_cc.md](dy_cc.md) | the output of the program; a copy of [comparison/sanc/results/dy_cc.md](../../../../comparison/sanc/results/dy_cc.md) |
| [dy_cc.escript](../../../../comparison/sanc/dy_cc.escript) | the program |
| [dy_cc.lean](../../../../examples/lean/certificates/dy_cc.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit 81a43e4:

```sh
rebar3 compile
escript comparison/sanc/dy_cc.escript
escript comparison/sanc/dy_cc.escript resonance
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh dy_cc.lean
```

Result: agrees at six of seven energies; at 80 GeV 2.41 % instead of 2.48 %; α(0) results belong to 66 MeV quark masses.

The report has the details, in the section "How to reproduce the results".
