# arXiv:1401.1133

R. Sadykov. Impact of QED radiative corrections on Parton Distribution Functions. (2014). [arXiv:1401.1133](https://arxiv.org/abs/1401.1133)

Compared: evolution of parton densities with photons, QCDNUM+QED.

| file | content |
| --- | --- |
| [arXiv_1401.1133_sanc_evolution.pdf](arXiv_1401.1133_sanc_evolution.pdf) | the report; also as [Markdown](arXiv_1401.1133_sanc_evolution.md) and [LaTeX](arXiv_1401.1133_sanc_evolution.tex), built from [the source](arXiv_1401.1133_sanc_evolution.src) |
| [sanc_evolution.md](sanc_evolution.md) | the output of the program; a copy of [comparison/sanc/results/sanc_evolution.md](../../../../comparison/sanc/results/sanc_evolution.md) |
| [sanc_evolution.escript](../../../../comparison/sanc/sanc_evolution.escript) | the program |
| [sanc_evolution_published.erl](../../../../comparison/sanc/sanc_evolution_published.erl) | the published values |
| [sanc_evolution.lean](../../../../examples/lean/certificates/sanc_evolution.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit XXXXXXX:

```sh
rebar3 compile
curl -LO https://lhapdfsets.web.cern.ch/current/MRST2004qed_proton.tar.gz
tar xzf MRST2004qed_proton.tar.gz
P=MRST2004qed_proton/MRST2004qed_proton_0000.dat
escript comparison/sanc/sanc_evolution.escript $P
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh sanc_evolution.lean
```

Result: benchmark tables reproduced to five digits; the photon difference to partonevolution comes from a missing colour factor and missing leptons in the photon's splitting, not from lepton densities.

The report has the details, in the section "How to reproduce the results".
