# arXiv:1301.3687

S. G. Bondarenko, A. A. Sapronov. NLO EW and QCD proton-proton cross section calculations with mcsanc-v1.01. Comput.Phys.Commun. 184 (2013) 2343-2350 (2013). [arXiv:1301.3687](https://arxiv.org/abs/1301.3687)

Compared: the program mcsanc 1.01: the same tables, and curves of Z production over the mass and the transverse momentum.

| file | content |
| --- | --- |
| [arXiv_1301.3687_mcsanc.pdf](arXiv_1301.3687_mcsanc.pdf) | the report; also as [Markdown](arXiv_1301.3687_mcsanc.md) and [LaTeX](arXiv_1301.3687_mcsanc.tex), built from [the source](arXiv_1301.3687_mcsanc.src) |
| [mcsanc.md](mcsanc.md) | the output of the program; a copy of [comparison/sanc/results/mcsanc.md](../../../../comparison/sanc/results/mcsanc.md) |
| [mcsanc.escript](../../../../comparison/sanc/mcsanc.escript) | the program |
| [mcsanc_published.erl](../../../../comparison/sanc/mcsanc_published.erl) | the published values |
| [mcsanc.lean](../../../../examples/lean/certificates/mcsanc.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit adddef8:

```sh
rebar3 compile
curl -LO https://lhapdfsets.web.cern.ch/current/CT10.tar.gz
tar xzf CT10.tar.gz CT10/CT10_0000.dat CT10/CT10.info
escript comparison/sanc/mcsanc.escript CT10
escript comparison/sanc/mcsanc.escript CT10 totals
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh mcsanc.lean
```

Result: the curves agree, those over the transverse momentum if the paper's bins begin 0.14 GeV higher than the axis says.

The report has the details, in the section "How to reproduce the results".
