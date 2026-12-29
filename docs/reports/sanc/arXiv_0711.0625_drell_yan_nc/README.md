# arXiv:0711.0625

A. Arbuzov, D. Bardin, S. Bondarenko and others. One-loop corrections to the Drell–Yan process in SANC (II). The neutral current case. Eur.Phys.J.C54:451-460,2008 (2007). [arXiv:0711.0625](https://arxiv.org/abs/0711.0625)

Compared: q q̄ → μ⁻μ⁺.

| file | content |
| --- | --- |
| [arXiv_0711.0625_drell_yan_nc.pdf](arXiv_0711.0625_drell_yan_nc.pdf) | the report; also as [Markdown](arXiv_0711.0625_drell_yan_nc.md) and [LaTeX](arXiv_0711.0625_drell_yan_nc.tex), built from [the source](arXiv_0711.0625_drell_yan_nc.src) |
| [dy_nc.md](dy_nc.md) | the output of the program; a copy of [comparison/sanc/results/dy_nc.md](../../../../comparison/sanc/results/dy_nc.md) |
| [dy_nc.escript](../../../../comparison/sanc/dy_nc.escript) | the program |
| [dy_nc.lean](../../../../examples/lean/certificates/dy_nc.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit c6b4cfe:

```sh
rebar3 compile
escript comparison/sanc/dy_nc.escript
escript comparison/sanc/dy_nc.escript higgs
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh dy_nc.lean
```

Result: all lowest orders agree with a Z of 91.1876 GeV; the corrections agree with a Higgs boson of about 80 GeV, not with the printed 150 GeV.

The report has the details, in the section "How to reproduce the results".
