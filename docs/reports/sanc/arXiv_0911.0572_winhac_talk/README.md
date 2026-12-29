# arXiv:0911.0572

W. Placzek. WINHAC - the Monte Carlo event generator for single W-boson production in hadronic collisions. PoS EPS-HEP2009:340,2009 (2009). [arXiv:0911.0572](https://arxiv.org/abs/0911.0572)

Compared: a talk on the event generator WINHAC: three statements in numbers, and the papers behind them.

| file | content |
| --- | --- |
| [arXiv_0911.0572_winhac_talk.pdf](arXiv_0911.0572_winhac_talk.pdf) | the report; also as [Markdown](arXiv_0911.0572_winhac_talk.md) and [LaTeX](arXiv_0911.0572_winhac_talk.tex), built from [the source](arXiv_0911.0572_winhac_talk.src) |
| [winhac_talk.md](winhac_talk.md) | the output of the program; a copy of [comparison/sanc/results/winhac_talk.md](../../../../comparison/sanc/results/winhac_talk.md) |
| [winhac_talk.escript](../../../../comparison/sanc/winhac_talk.escript) | the program |
| [winhac_talk.lean](../../../../examples/lean/certificates/winhac_talk.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit 57b5530:

```sh
rebar3 compile
curl -LO https://lhapdfsets.web.cern.ch/current/MRST2004qed_proton.tar.gz
tar xzf MRST2004qed_proton.tar.gz
P=MRST2004qed_proton/MRST2004qed_proton_0000.dat
escript comparison/sanc/winhac_talk.escript $P
escript comparison/sanc/winhac_talk.escript $P shift
escript comparison/sanc/winhac_talk.escript $P large 100000
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh winhac_talk.lean
```

Result: photons of higher order move the W boson's mass by 6 to 10 MeV, HORACE has 9.4 MeV; corrections at large transverse momentum agree within 0.2 percentage points with the coupling of the Fermi constant; the scheme for photons from the quarks matters little for the total rate, but 1.3 to 1.7 % above 50 GeV.

The report has the details, in the section "How to reproduce the results".
