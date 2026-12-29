# arXiv:hep-ph/0610268

A. Andonov, A. Arbuzov, S. Bondarenko, P. Christova, V. Kolesnikov, R. Sadykov. QCD branch in SANC. (2006). [arXiv:hep-ph/0610268](https://arxiv.org/abs/hep-ph/0610268)

Compared: gluon corrections: W, Z, H and t decays, Drell-Yan.

| file | content |
| --- | --- |
| [arXiv_hep-ph_0610268_qcd.pdf](arXiv_hep-ph_0610268_qcd.pdf) | the report; also as [Markdown](arXiv_hep-ph_0610268_qcd.md) and [LaTeX](arXiv_hep-ph_0610268_qcd.tex), built from [the source](arXiv_hep-ph_0610268_qcd.src) |
| [qcd.md](qcd.md) | the output of the program; a copy of [comparison/sanc/results/qcd.md](../../../../comparison/sanc/results/qcd.md) |
| [qcd.escript](../../../../comparison/sanc/qcd.escript) | the program |
| [qcd_pair.lean](../../../../examples/lean/certificates/qcd_pair.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit ec63cb2:

```sh
rebar3 compile
escript comparison/sanc/qcd.escript
escript comparison/sanc/qcd.escript printed
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh qcd_pair.lean
```

Result: W and Z decays agree; t → bW should be −8.46 % instead of −7.32 %, a term is missing in the printed formula; the Drell-Yan formulas for virtual and soft gluons lack π²/2; figures not compared.

The report has the details, in the section "How to reproduce the results".
