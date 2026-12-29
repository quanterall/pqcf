# arXiv:1801.00125

D. Bardin, Ya. Dydyshka, L. Kalinovskaya, L. Rumyantsev, A. Arbuzov, R. Sadykov, S. Bondarenko. One-loop electroweak radiative corrections to polarized Bhabha scattering. Phys. Rev. D 98, 013001 (2018). [arXiv:1801.00125](https://arxiv.org/abs/1801.00125)

Compared: e⁺e⁻ → e⁺e⁻.

| file | content |
| --- | --- |
| [arXiv_1801.00125_bhabha.pdf](arXiv_1801.00125_bhabha.pdf) | the report; also as [Markdown](arXiv_1801.00125_bhabha.md) and [LaTeX](arXiv_1801.00125_bhabha.tex), built from [the source](arXiv_1801.00125_bhabha.src) |
| [hard_bhabha.txt](hard_bhabha.txt) | the output of the program; a copy of [docs/reports/sanc/data/hard_bhabha.txt](../../../../docs/reports/sanc/data/hard_bhabha.txt) |
| [born.escript](../../../../comparison/ee/born.escript) | the program |
| [born.config](../../../../comparison/ee/born.config) | the published values |
| [hard.escript](../../../../comparison/ee/hard.escript) | the program |
| [ee_born.lean](../../../../examples/lean/certificates/ee_born.lean) | Lean 4 certificate |
| [ee_hard.lean](../../../../examples/lean/certificates/ee_hard.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit d7487ac:

```sh
rebar3 compile
escript comparison/ee/born.escript all | grep 1801.00125
escript comparison/ee/hard.escript bhabha 500000 1
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh ee_born.lean ee_hard.lean
```

Result: lowest order and hard photons agree, with M_Z = 91.1867 GeV instead of the printed 91.1876.

The report has the details, in the section "How to reproduce the results".
