# arXiv:1507.06762

P. Bozhilov. P-Branes Dynamics, AdS/CFT and Correlation Functions (2015). [arXiv:1507.06762](https://arxiv.org/abs/1507.06762)

Compared: the thesis on p-branes, AdS/CFT and correlation functions.

| file | content |
| --- | --- |
| [arXiv_1507.06762_thesis.pdf](arXiv_1507.06762_thesis.pdf) | the report; also as [Markdown](arXiv_1507.06762_thesis.md) and [LaTeX](arXiv_1507.06762_thesis.tex), built from [the source](arXiv_1507.06762_thesis.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [thesis.erl](../../../../comparison/bozhilov/thesis.erl) | the program |
| [rules/thesis.py](../../../../comparison/bozhilov/rules/thesis.py) | where each formula stands in the LaTeX source |
| [thesis.lean](../../../../examples/lean/certificates/thesis.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1507.06762 > out.txt
diff out.txt docs/reports/strings/arXiv_1507.06762_thesis/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh thesis.lean
```

Result: 975 comparisons; printed form agrees in 854, differs in 121; of 101 corrected forms 101 agree.

The report has the details, in the section "How to reproduce the results".
