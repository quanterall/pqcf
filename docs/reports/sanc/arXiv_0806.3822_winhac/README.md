# arXiv:0806.3822

D. Bardin, S. Bondarenko, S. Jadach, L. Kalinovskaya, W. Placzek. Implementation of SANC EW corrections in WINHAC Monte Carlo generator. Acta Phys.Polon.B40:75-92,2009 (2008). [arXiv:0806.3822](https://arxiv.org/abs/0806.3822)

Compared: p p → W⁺ → l⁺ν with electroweak corrections, SANC and WINHAC.

| file | content |
| --- | --- |
| [arXiv_0806.3822_winhac.pdf](arXiv_0806.3822_winhac.pdf) | the report; also as [Markdown](arXiv_0806.3822_winhac.md) and [LaTeX](arXiv_0806.3822_winhac.tex), built from [the source](arXiv_0806.3822_winhac.src) |
| [winhac.md](winhac.md) | the output of the program; a copy of [comparison/sanc/results/winhac.md](../../../../comparison/sanc/results/winhac.md) |
| [winhac.escript](../../../../comparison/sanc/winhac.escript) | the program |
| [winhac_published.erl](../../../../comparison/sanc/winhac_published.erl) | the published values |
| [winhac.lean](../../../../examples/lean/certificates/winhac.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit b5c6fbc:

```sh
rebar3 compile
curl -LO https://lhapdfsets.web.cern.ch/current/MRST2004qed_proton.tar.gz
tar xzf MRST2004qed_proton.tar.gz
escript comparison/sanc/winhac.escript \
    MRST2004qed_proton/MRST2004qed_proton_0000.dat
    MRST2004qed_proton/MRST2004qed_proton_0000.dat lowest
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh winhac.lean
```

Result: lowest order within 0.01 pb of 5419 with the interpolation of the older density programs; photon part within 0.002 percentage points of SANC; weak part 0.015 higher than printed, open; a wrong charge in the printed interference formula.

The report has the details, in the section "How to reproduce the results".
