# arXiv:2203.10538

S. G. Bondarenko, L. V. Kalinovskaya, L. A. Rumyantsev, V. L. Yermolchyk. One-loop electroweak radiative corrections to polarized Møller scattering (2022). [arXiv:2203.10538](https://arxiv.org/abs/2203.10538)

Compared: e⁻e⁻, μ⁺μ⁺.

| file | content |
| --- | --- |
| [arXiv_2203.10538_moller.pdf](arXiv_2203.10538_moller.pdf) | the report; also as [Markdown](arXiv_2203.10538_moller.md) and [LaTeX](arXiv_2203.10538_moller.tex), built from [the source](arXiv_2203.10538_moller.src) |
| [hard_moller.txt](hard_moller.txt) | the output of the program; a copy of [docs/reports/sanc/data/hard_moller.txt](../../../../docs/reports/sanc/data/hard_moller.txt) |
| [born.escript](../../../../comparison/ee/born.escript) | the program |
| [born.config](../../../../comparison/ee/born.config) | the published values |
| [hard.escript](../../../../comparison/ee/hard.escript) | the program |
| [ee_born.lean](../../../../examples/lean/certificates/ee_born.lean) | Lean 4 certificate |
| [ee_hard.lean](../../../../examples/lean/certificates/ee_hard.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit d7487ac:

```sh
rebar3 compile
escript comparison/ee/born.escript all | grep 2203.10538
escript comparison/ee/hard.escript moller 400000 1
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh ee_born.lean ee_hard.lean
```

Result: lowest order and hard photons agree; the sign of the μ⁺ polarisation needs a definition.

The report has the details, in the section "How to reproduce the results".
