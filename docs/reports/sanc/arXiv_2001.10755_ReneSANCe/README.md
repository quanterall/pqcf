# arXiv:2001.10755

R. Sadykov, V. Yermolchyk. Polarized NLO EW e⁺e⁻ cross section calculations with ReneSANCe-v1.0.0. arXiv preprint (2020). [arXiv:2001.10755](https://arxiv.org/abs/2001.10755)

Compared: e⁺e⁻ → e⁺e⁻, ZH, polarised.

| file | content |
| --- | --- |
| [arXiv_2001.10755_ReneSANCe.pdf](arXiv_2001.10755_ReneSANCe.pdf) | the report; also as [Markdown](arXiv_2001.10755_ReneSANCe.md) and [LaTeX](arXiv_2001.10755_ReneSANCe.tex), built from [the source](arXiv_2001.10755_ReneSANCe.src) |
| [renesance_zh.md](renesance_zh.md) | the output of the program; a copy of [comparison/sanc/results/renesance_zh.md](../../../../comparison/sanc/results/renesance_zh.md) |
| [renesance_bhabha.md](renesance_bhabha.md) | the output of the program; a copy of [comparison/sanc/results/renesance_bhabha.md](../../../../comparison/sanc/results/renesance_bhabha.md) |
| [renesance.escript](../../../../comparison/sanc/renesance.escript) | the program |
| [ee_born.lean](../../../../examples/lean/certificates/ee_born.lean) | Lean 4 certificate |
| [ee_hard.lean](../../../../examples/lean/certificates/ee_hard.lean) | Lean 4 certificate |
| [ee_qed.lean](../../../../examples/lean/certificates/ee_qed.lean) | Lean 4 certificate |
| [ee_weak_zh.lean](../../../../examples/lean/certificates/ee_weak_zh.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit 4af9dd6:

```sh
rebar3 compile
escript comparison/sanc/renesance.escript zh 8
escript comparison/sanc/renesance.escript zh 0.1 250
escript comparison/sanc/renesance.escript bhabha 8
escript comparison/sanc/renesance.escript bhabha 2 1000
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh ee_born.lean ee_hard.lean ee_qed.lean ee_weak_zh.lean
```

Result: all ZH values agree at all energies; Bhabha lowest order and hard photons agree; one misprint.

The report has the details, in the section "How to reproduce the results".
