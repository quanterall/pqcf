# arXiv:2212.05292

A. Arbuzov, S. Bondarenko, Y. Dydyshka and others. Electroweak Effects in Neutral Current Drell-Yan Processes within SANC System. (2022). [arXiv:2212.05292](https://arxiv.org/abs/2212.05292)

Compared: Z production by polarized protons at 500 GeV, SANC (also 2211.03561).

| file | content |
| --- | --- |
| [arXiv_2212.05292_sanc_polarized.pdf](arXiv_2212.05292_sanc_polarized.pdf) | the report; also as [Markdown](arXiv_2212.05292_sanc_polarized.md) and [LaTeX](arXiv_2212.05292_sanc_polarized.tex), built from [the source](arXiv_2212.05292_sanc_polarized.src) |
| [sanc_polarized.md](sanc_polarized.md) | the output of the program; a copy of [comparison/sanc/results/sanc_polarized.md](../../../../comparison/sanc/results/sanc_polarized.md) |
| [sanc_polarized.escript](../../../../comparison/sanc/sanc_polarized.escript) | the program |
| [sanc_polarized.lean](../../../../examples/lean/certificates/sanc_polarized.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit dc94b45:

```sh
rebar3 compile
P=NNPDF23_nlo_as_0119/NNPDF23_nlo_as_0119_0000.dat
Q=NNPDFpol11_100/NNPDFpol11_100_0000.dat
escript comparison/sanc/sanc_polarized.escript $P $Q
escript comparison/sanc/sanc_polarized.escript $P $Q lowest
escript comparison/sanc/sanc_polarized.escript $P $Q correction 100000
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh sanc_polarized.lean
```

Result: lowest orders and asymmetries agree, the corrections within about 0.04 points; the figures belong to the scheme Gμ, not α(0), have the opposite sign of A_L and exchanged names of the leptons.

The report has the details, in the section "How to reproduce the results".
