# arXiv:0901.2785

A. Andonov, A. Arbuzov, S. B. P. Christova, V. Kolesnikov, G. Nanava, R. Sadykov. NLO QCD corrections to Drell-Yan processes in the SANC framework. Phys.Atom.Nucl.73:1761-1769,2010 (2009). [arXiv:0901.2785](https://arxiv.org/abs/0901.2785)

Compared: W and Z production with QCD corrections, SANC and MCFM.

| file | content |
| --- | --- |
| [arXiv_0901.2785_dy_qcd.pdf](arXiv_0901.2785_dy_qcd.pdf) | the report; also as [Markdown](arXiv_0901.2785_dy_qcd.md) and [LaTeX](arXiv_0901.2785_dy_qcd.tex), built from [the source](arXiv_0901.2785_dy_qcd.src) |
| [dy_qcd.md](dy_qcd.md) | the output of the program; a copy of [comparison/sanc/results/dy_qcd.md](../../../../comparison/sanc/results/dy_qcd.md) |
| [dy_qcd.escript](../../../../comparison/sanc/dy_qcd.escript) | the program |
| [dy_qcd_published.erl](../../../../comparison/sanc/dy_qcd_published.erl) | the published values |
| [dy_qcd.lean](../../../../examples/lean/certificates/dy_qcd.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit 79c2323:

```sh
rebar3 compile
curl -LO https://lhapdfsets.web.cern.ch/current/cteq6l1.tar.gz
tar xzf cteq6l1.tar.gz cteq6l1/cteq6l1_0000.dat
escript comparison/sanc/dy_qcd.escript cteq6l1/cteq6l1_0000.dat
escript comparison/sanc/dy_qcd.escript cteq6l1/cteq6l1_0000.dat constant
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh dy_qcd.lean
```

Result: Z: all three agree; W: within 0.3 %, near the cut SANC is confirmed; one printed constant lacks π²/2.

The report has the details, in the section "How to reproduce the results".
