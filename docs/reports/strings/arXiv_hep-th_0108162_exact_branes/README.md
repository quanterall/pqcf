# arXiv:hep-th/0108162

P. Bozhilov. Exact Brane Solutions in Curved Backgrounds (2001). [arXiv:hep-th/0108162](https://arxiv.org/abs/hep-th/0108162)

Compared: null branes and strings in Kasner and Kerr metrics.

| file | content |
| --- | --- |
| [arXiv_hep-th_0108162_exact_branes.pdf](arXiv_hep-th_0108162_exact_branes.pdf) | the report; also as [Markdown](arXiv_hep-th_0108162_exact_branes.md) and [LaTeX](arXiv_hep-th_0108162_exact_branes.tex), built from [the source](arXiv_hep-th_0108162_exact_branes.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [null_branes.erl](../../../../comparison/bozhilov/null_branes.erl) | the program |
| [rules/null_branes.py](../../../../comparison/bozhilov/rules/null_branes.py) | where each formula stands in the LaTeX source |
| [null_branes.lean](../../../../examples/lean/certificates/null_branes.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0108162 > out.txt
diff out.txt docs/reports/strings/arXiv_hep-th_0108162_exact_branes/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh null_branes.lean
```

Result: 74 comparisons; printed form agrees in 68, differs in 6; of 5 corrected forms 5 agree.

The report has the details, in the section "How to reproduce the results".
