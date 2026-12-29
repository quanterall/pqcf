# arXiv:1812.10965

S. Bondarenko, Ya. Dydyshka, L. Kalinovskaya, L. Rumyantsev, R. Sadykov, V. Yermolchyk. One-loop electroweak radiative corrections to polarized e⁺e⁻ → ZH. Phys. Rev. D 100, 073002 (2019). [arXiv:1812.10965](https://arxiv.org/abs/1812.10965)

Compared: e⁺e⁻ → ZH.

| file | content |
| --- | --- |
| [arXiv_1812.10965_ZH.pdf](arXiv_1812.10965_ZH.pdf) | the report; also as [Markdown](arXiv_1812.10965_ZH.md) and [LaTeX](arXiv_1812.10965_ZH.tex), built from [the source](arXiv_1812.10965_ZH.src) |
| [hard_higgs_z.txt](hard_higgs_z.txt) | the output of the program; a copy of [docs/reports/sanc/data/hard_higgs_z.txt](../../../../docs/reports/sanc/data/hard_higgs_z.txt) |
| [ee/README.md](../../../../comparison/ee/README.md) | the comparison in detail, with the numbers |
| [born.escript](../../../../comparison/ee/born.escript) | the program |
| [born.config](../../../../comparison/ee/born.config) | the published values |
| [hard.escript](../../../../comparison/ee/hard.escript) | the program |
| [weak.escript](../../../../comparison/ee/weak.escript) | the program |
| [ee_born.lean](../../../../examples/lean/certificates/ee_born.lean) | Lean 4 certificate |
| [ee_hard.lean](../../../../examples/lean/certificates/ee_hard.lean) | Lean 4 certificate |
| [ee_qed.lean](../../../../examples/lean/certificates/ee_qed.lean) | Lean 4 certificate |
| [ee_weak_zh.lean](../../../../examples/lean/certificates/ee_weak_zh.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit d7487ac:

```sh
rebar3 compile
escript comparison/ee/born.escript all | grep 1812.10965
escript comparison/ee/hard.escript higgs_z 40000 1
escript comparison/ee/weak.escript | grep -A 4 "Z H"
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh ee_born.lean ee_hard.lean ee_qed.lean ee_weak_zh.lean
```

Result: agrees at 250 GeV; at 1 TeV 0.15 to 0.18 % lower, where the group's later paper agrees with PQCF; one misprint.

The report has the details, in the section "How to reproduce the results".
