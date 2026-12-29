# arXiv:1712.04816

C. Ahn, P. Bozhilov. Some semiclassical structure constants for AdS₄ × CP³ (2017). [arXiv:1712.04816](https://arxiv.org/abs/1712.04816)

Compared: structure constants of giant magnons in AdS₄ × CP³.

| file | content |
| --- | --- |
| [arXiv_1712.04816_HHL.pdf](arXiv_1712.04816_HHL.pdf) | the report; also as [Markdown](arXiv_1712.04816_HHL.md) and [LaTeX](arXiv_1712.04816_HHL.tex), built from [the source](arXiv_1712.04816_HHL.src) |
| [hhl.escript](../../../../comparison/hhl/hhl.escript) | the program, with its formulas |
| [results](../../../../comparison/hhl/results) | its output |
| [hhl_appell.lean](../../../../examples/lean/certificates/hhl_appell.lean) | Lean 4 certificate |
| [hhl_background.lean](../../../../examples/lean/certificates/hhl_background.lean) | Lean 4 certificate |
| [hhl_expansions.lean](../../../../examples/lean/certificates/hhl_expansions.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/hhl/run.sh > out.txt
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh hhl_appell.lean hhl_background.lean hhl_expansions.lean
```

The report has the details, in the section "How to reproduce the results".
