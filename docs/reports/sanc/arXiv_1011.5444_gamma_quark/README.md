# arXiv:1011.5444

P. Richardson, R. R. Sadykov, A. A. Sapronov, M. H. Seymour, P. Z. Skands. QCD parton showers and NLO EW corrections to Drell-Yan. (2010). [arXiv:1011.5444](https://arxiv.org/abs/1011.5444)

Compared: W and Z production before the parton shower, photons from the protons, SANC.

| file | content |
| --- | --- |
| [arXiv_1011.5444_gamma_quark.pdf](arXiv_1011.5444_gamma_quark.pdf) | the report; also as [Markdown](arXiv_1011.5444_gamma_quark.md) and [LaTeX](arXiv_1011.5444_gamma_quark.tex), built from [the source](arXiv_1011.5444_gamma_quark.src) |
| [gamma_quark.md](gamma_quark.md) | the output of the program; a copy of [comparison/sanc/results/gamma_quark.md](../../../../comparison/sanc/results/gamma_quark.md) |
| [gamma_quark.escript](../../../../comparison/sanc/gamma_quark.escript) | the program |
| [gamma_quark_published.erl](../../../../comparison/sanc/gamma_quark_published.erl) | the published values |
| [gamma_quark.lean](../../../../examples/lean/certificates/gamma_quark.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit d0bc95c:

```sh
rebar3 compile
curl -LO https://lhapdfsets.web.cern.ch/current/MRST2004qed_proton.tar.gz
tar xzf MRST2004qed_proton.tar.gz
escript comparison/sanc/gamma_quark.escript \
    MRST2004qed_proton/MRST2004qed_proton_0000.dat
    MRST2004qed_proton/MRST2004qed_proton_0000.dat charged
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh gamma_quark.lean
```

Result: the table for Z production agrees in all six rows, an earlier table for W production (0707.0423) too; the W cross section fits only without the printed neutrino cut, one Z cross section is 12 % higher than ours, and the paper's W correction differs between its table and its curves.

The report has the details, in the section "How to reproduce the results".
