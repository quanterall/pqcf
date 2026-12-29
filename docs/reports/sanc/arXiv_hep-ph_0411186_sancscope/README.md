# arXiv:hep-ph/0411186

A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. [arXiv:hep-ph/0411186](https://arxiv.org/abs/hep-ph/0411186)

Compared: SANCscope: Z → b b̄, u d̄ → e⁺ν over the angle.

| file | content |
| --- | --- |
| [arXiv_hep-ph_0411186_sancscope.pdf](arXiv_hep-ph_0411186_sancscope.pdf) | the report; also as [Markdown](arXiv_hep-ph_0411186_sancscope.md) and [LaTeX](arXiv_hep-ph_0411186_sancscope.tex), built from [the source](arXiv_hep-ph_0411186_sancscope.src) |
| [sancscope.md](sancscope.md) | the output of the program; a copy of [comparison/sanc/results/sancscope.md](../../../../comparison/sanc/results/sancscope.md) |
| [sancscope.escript](../../../../comparison/sanc/sancscope.escript) | the program |
| [sancscope.lean](../../../../examples/lean/certificates/sancscope.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit b860ccf:

```sh
rebar3 compile
escript comparison/sanc/sancscope.escript
escript comparison/sanc/sancscope.escript width
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh sancscope.lean
```

Result: the three widths agree in all six figures; the angular distribution within 0.02 % of the lowest order at 40 and 120 GeV except at cos θ = 0.9; 0.08 % lower at 80 GeV; the two tables use different, unprinted input.

The report has the details, in the section "How to reproduce the results".
