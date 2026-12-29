# arXiv:2105.11708

A. Arbuzov, S. Bondarenko, L. Kalinovskaya, R. Sadykov, V. Yermolchyk. Electroweak effects in e⁺ e⁻ → Z H process. arXiv preprint (2021). [arXiv:2105.11708](https://arxiv.org/abs/2105.11708)

Compared: e⁺e⁻ → ZH beyond one loop.

| file | content |
| --- | --- |
| [arXiv_2105.11708_ZH_ISR.pdf](arXiv_2105.11708_ZH_ISR.pdf) | the report; also as [Markdown](arXiv_2105.11708_ZH_ISR.md) and [LaTeX](arXiv_2105.11708_ZH_ISR.tex), built from [the source](arXiv_2105.11708_ZH_ISR.src) |
| [zh.md](zh.md) | the output of the program; a copy of [comparison/sanc/results/zh.md](../../../../comparison/sanc/results/zh.md) |
| [zh.escript](../../../../comparison/sanc/zh.escript) | the program |
| [ee_ll.lean](../../../../examples/lean/certificates/ee_ll.lean) | Lean 4 certificate |
| [ee_weak_zh.lean](../../../../examples/lean/certificates/ee_weak_zh.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit 4af9dd6:

```sh
rebar3 compile
escript comparison/sanc/zh.escript
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh ee_ll.lean ee_weak_zh.lean
```

Result: photon and pair logarithms and three schemes agree; one coefficient and the muon pairs' logarithm are questioned.

The report has the details, in the section "How to reproduce the results".
