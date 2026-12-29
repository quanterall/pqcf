# arXiv:2005.04748

S. Bondarenko, Ya. Dydyshka, L. Kalinovskaya, R. Sadykov, V. Yermolchyk. One-loop electroweak radiative corrections to lepton pair production in polarized electron-positron collisions. Phys. Rev. D 102, 033004 (2020). [arXiv:2005.04748](https://arxiv.org/abs/2005.04748)

Compared: e⁺e⁻ → μ⁺μ⁻.

| file | content |
| --- | --- |
| [arXiv_2005.04748_lepton_pairs.pdf](arXiv_2005.04748_lepton_pairs.pdf) | the report; also as [Markdown](arXiv_2005.04748_lepton_pairs.md) and [LaTeX](arXiv_2005.04748_lepton_pairs.tex), built from [the source](arXiv_2005.04748_lepton_pairs.src) |
| [hard_muon.txt](hard_muon.txt) | the output of the program; a copy of [docs/reports/sanc/data/hard_muon.txt](../../../../docs/reports/sanc/data/hard_muon.txt) |
| [born.escript](../../../../comparison/ee/born.escript) | the program |
| [born.config](../../../../comparison/ee/born.config) | the published values |
| [hard.escript](../../../../comparison/ee/hard.escript) | the program |
| [ee_born.lean](../../../../examples/lean/certificates/ee_born.lean) | Lean 4 certificate |
| [ee_hard.lean](../../../../examples/lean/certificates/ee_hard.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit d7487ac:

```sh
rebar3 compile
escript comparison/ee/born.escript all | grep 2005.04748
escript comparison/ee/hard.escript muon 400000 1
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh ee_born.lean ee_hard.lean
```

Result: lowest order and hard photons agree; supports SANC where three programs differ.

The report has the details, in the section "How to reproduce the results".
