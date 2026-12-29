# arXiv:1310.5994

W. Placzek, S. Jadach, M. W. Krasny. Drell-Yan processes with WINHAC. (2013). [arXiv:1310.5994](https://arxiv.org/abs/1310.5994)

Compared: W production with the event generator WINHAC above six values of the muon's transverse momentum.

| file | content |
| --- | --- |
| [arXiv_1310.5994_winhac.pdf](arXiv_1310.5994_winhac.pdf) | the report; also as [Markdown](arXiv_1310.5994_winhac.md) and [LaTeX](arXiv_1310.5994_winhac.tex), built from [the source](arXiv_1310.5994_winhac.src) |
| [winhac_lhc.md](winhac_lhc.md) | the output of the program; a copy of [comparison/sanc/results/winhac_lhc.md](../../../../comparison/sanc/results/winhac_lhc.md) |
| [winhac_lhc.escript](../../../../comparison/sanc/winhac_lhc.escript) | the program |
| [winhac_lhc_published.erl](../../../../comparison/sanc/winhac_lhc_published.erl) | the published values |
| [winhac_lhc.lean](../../../../examples/lean/certificates/winhac_lhc.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit bf59f9c:

```sh
rebar3 compile
curl -LO https://lhapdfsets.web.cern.ch/current/MSTW2008nlo68cl.tar.gz
tar xzf MSTW2008nlo68cl.tar.gz \
escript comparison/sanc/winhac_lhc.escript \
    MSTW2008nlo68cl/MSTW2008nlo68cl_0000.dat
    MSTW2008nlo68cl/MSTW2008nlo68cl_0000.dat lowest
escript comparison/sanc/winhac_lhc.escript densities \
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh winhac_lhc.lean
```

Result: the electroweak corrections agree if the weak part multiplies the photons and a second photon is added; the weak part differs by 1 to 2 per cent of itself; the results with a parton shower are not compared.

The report has the details, in the section "How to reproduce the results".
