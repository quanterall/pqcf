# arXiv:1207.4400

D. Bardin, S. Bondarenko, P. Christova and others. SANC integrator in the progress: QCD and EW contributions. (2012). [arXiv:1207.4400](https://arxiv.org/abs/1207.4400)

Compared: the integrator MCSANC for the LHC: Z, W, H Z, H W and single top quarks.

| file | content |
| --- | --- |
| [arXiv_1207.4400_sanc_integrator.pdf](arXiv_1207.4400_sanc_integrator.pdf) | the report; also as [Markdown](arXiv_1207.4400_sanc_integrator.md) and [LaTeX](arXiv_1207.4400_sanc_integrator.tex), built from [the source](arXiv_1207.4400_sanc_integrator.src) |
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

Result: all lowest orders and nine of ten QCD corrections agree, one of these percentages is a misprint; for Z production PQCF agrees with MCFM; electroweak corrections agree for Z and the s channel and differ for W and the t channel.

The report has the details, in the section "How to reproduce the results".
