# arXiv:2112.09361

A. B. Arbuzov, S. G. Bondarenko, L. V. Kalinovskaya, L. A. Rumyantsev, V. L. Yermolchyk. Electroweak effects in polarized muon-electron scattering. arXiv preprint (2021). [arXiv:2112.09361](https://arxiv.org/abs/2112.09361)

Compared: μ⁻e⁻, μ⁺e⁻.

| file | content |
| --- | --- |
| [arXiv_2112.09361_muon_electron.pdf](arXiv_2112.09361_muon_electron.pdf) | the report; also as [Markdown](arXiv_2112.09361_muon_electron.md) and [LaTeX](arXiv_2112.09361_muon_electron.tex), built from [the source](arXiv_2112.09361_muon_electron.src) |
| [mue.md](mue.md) | the output of the program; a copy of [comparison/sanc/results/mue.md](../../../../comparison/sanc/results/mue.md) |
| [mue.escript](../../../../comparison/sanc/mue.escript) | the program |
| [ee_born.lean](../../../../examples/lean/certificates/ee_born.lean) | Lean 4 certificate |
| [ee_hard.lean](../../../../examples/lean/certificates/ee_hard.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit 717b422:

```sh
rebar3 compile
escript comparison/sanc/mue.escript 8
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh ee_born.lean ee_hard.lean
```

Result: hard photons, lowest order and vacuum polarisation agree.

The report has the details, in the section "How to reproduce the results".
