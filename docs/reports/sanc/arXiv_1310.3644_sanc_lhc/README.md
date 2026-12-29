# arXiv:1310.3644

R. Sadykov, A. Arbuzov, D. Bardin and others. SANC system and its applications for LHC. (2013). [arXiv:1310.3644](https://arxiv.org/abs/1310.3644)

Compared: W and Z production at the LHC: SANC, HORACE, WGRAD2, ZGRAD2.

| file | content |
| --- | --- |
| [arXiv_1310.3644_sanc_lhc.pdf](arXiv_1310.3644_sanc_lhc.pdf) | the report; also as [Markdown](arXiv_1310.3644_sanc_lhc.md) and [LaTeX](arXiv_1310.3644_sanc_lhc.tex), built from [the source](arXiv_1310.3644_sanc_lhc.src) |
| [sanc_lhc.md](sanc_lhc.md) | the output of the program; a copy of [comparison/sanc/results/sanc_lhc.md](../../../../comparison/sanc/results/sanc_lhc.md) |
| [sanc_lhc.escript](../../../../comparison/sanc/sanc_lhc.escript) | the program |
| [sanc_lhc_published.erl](../../../../comparison/sanc/sanc_lhc_published.erl) | the published values |
| [sanc_modules_published.erl](../../../../comparison/sanc/sanc_modules_published.erl) | the published values |
| [sanc_lhc.lean](../../../../examples/lean/certificates/sanc_lhc.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit XXXXXXX:

```sh
rebar3 compile
curl -LO https://lhapdfsets.web.cern.ch/current/MRST2004qed_proton.tar.gz
tar xzf MRST2004qed_proton.tar.gz
P=MRST2004qed_proton/MRST2004qed_proton_0000.dat
escript comparison/sanc/sanc_lhc.escript $P
escript comparison/sanc/sanc_lhc.escript $P z
escript comparison/sanc/sanc_lhc.escript $P w 200000
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh sanc_lhc.lean
```

Result: all eight distributions and the totals recalculated; SANC's curves agree within 0.05 percentage points on average; ZGRAD2 differs by up to 4 points near the Z peak.

The report has the details, in the section "How to reproduce the results".
