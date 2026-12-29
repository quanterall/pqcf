# arXiv:0812.4207

A. Andonov, A. Arbuzov, D. Bardin and others. Standard SANC Modules. Comput. Phys. Commun. 181, 305 (2010). [arXiv:0812.4207](https://arxiv.org/abs/0812.4207)

Compared: SANC's modules: W production at 14 TeV.

| file | content |
| --- | --- |
| [arXiv_0812.4207_sanc_modules.pdf](arXiv_0812.4207_sanc_modules.pdf) | the report; also as [Markdown](arXiv_0812.4207_sanc_modules.md) and [LaTeX](arXiv_0812.4207_sanc_modules.tex), built from [the source](arXiv_0812.4207_sanc_modules.src) |
| [sanc_modules.md](sanc_modules.md) | the output of the program; a copy of [comparison/sanc/results/sanc_modules.md](../../../../comparison/sanc/results/sanc_modules.md) |
| [sanc_modules.escript](../../../../comparison/sanc/sanc_modules.escript) | the program |
| [sanc_modules_published.erl](../../../../comparison/sanc/sanc_modules_published.erl) | the published values |
| [sanc_modules.lean](../../../../examples/lean/certificates/sanc_modules.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit b906ea1:

```sh
rebar3 compile
curl -LO https://lhapdfsets.web.cern.ch/current/MRST2004qed_proton.tar.gz
tar xzf MRST2004qed_proton.tar.gz
escript comparison/sanc/sanc_modules.escript \
    MRST2004qed_proton/MRST2004qed_proton_0000.dat
    MRST2004qed_proton/MRST2004qed_proton_0000.dat lowest
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh sanc_modules.lean
```

Result: the unprinted setup is that of the TeV4LHC workshop; the corrections agree with the curves within the errors with the DIS scheme for the quarks' photons.

The report has the details, in the section "How to reproduce the results".
