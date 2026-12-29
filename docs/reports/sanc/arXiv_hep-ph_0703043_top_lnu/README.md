# arXiv:hep-ph/0703043

A. Arbuzov, D. Bardin, S. Bondarenko and others. SANCnews: Sector 4f, Charged Current. Eur.Phys.J.C51:585-591,2007 (2007). [arXiv:hep-ph/0703043](https://arxiv.org/abs/hep-ph/0703043)

Compared: t → b l ν.

| file | content |
| --- | --- |
| [arXiv_hep-ph_0703043_top_lnu.pdf](arXiv_hep-ph_0703043_top_lnu.pdf) | the report; also as [Markdown](arXiv_hep-ph_0703043_top_lnu.md) and [LaTeX](arXiv_hep-ph_0703043_top_lnu.tex), built from [the source](arXiv_hep-ph_0703043_top_lnu.src) |
| [top_lnu.md](top_lnu.md) | the output of the program; a copy of [comparison/sanc/results/top_lnu.md](../../../../comparison/sanc/results/top_lnu.md) |
| [top_lnu.escript](../../../../comparison/sanc/top_lnu.escript) | the program |
| [top_lnu.lean](../../../../examples/lean/certificates/top_lnu.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit 6f1b8c9:

```sh
rebar3 compile
escript comparison/sanc/top_lnu.escript
escript comparison/sanc/top_lnu.escript hard
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh top_lnu.lean
```

Result: lowest order and single decays agree; complete correction 7.00 % instead of 7.47 %, as in the later 0903.1533; hard photons are for a tau lepton.

The report has the details, in the section "How to reproduce the results".
