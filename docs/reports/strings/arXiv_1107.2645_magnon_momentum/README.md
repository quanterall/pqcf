# arXiv:1107.2645

P. Bozhilov. More three-point correlators of giant magnons with finite size. JHEP 1108, 121 (2011). [arXiv:1107.2645](https://arxiv.org/abs/1107.2645)

Compared: dilatons and primary scalars of momentum j.

| file | content |
| --- | --- |
| [arXiv_1107.2645_magnon_momentum.pdf](arXiv_1107.2645_magnon_momentum.pdf) | the report; also as [Markdown](arXiv_1107.2645_magnon_momentum.md) and [LaTeX](arXiv_1107.2645_magnon_momentum.tex), built from [the source](arXiv_1107.2645_magnon_momentum.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [hhl_ads5.erl](../../../../comparison/bozhilov/hhl_ads5.erl) | the program |
| [rules/hhl_ads5.py](../../../../comparison/bozhilov/rules/hhl_ads5.py) | where each formula stands in the LaTeX source |
| [magnon_algebra.lean](../../../../examples/lean/certificates/magnon_algebra.lean) | Lean 4 certificate |
| [magnon_primary1.lean](../../../../examples/lean/certificates/magnon_primary1.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1107.2645 > out.txt
diff out.txt docs/reports/strings/arXiv_1107.2645_magnon_momentum/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh magnon_algebra.lean magnon_primary1.lean
```

Result: 24 comparisons; printed form agrees in 24, differs in 0; of 0 corrected forms 0 agree.

The report has the details, in the section "How to reproduce the results".
