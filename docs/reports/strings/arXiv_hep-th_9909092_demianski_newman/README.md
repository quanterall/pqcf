# arXiv:hep-th/9909092

P. Bozhilov, B. Dimitrov. Null Strings and Membranes in Demianski-Newman Background. Phys.Lett. B472 (2000) 54-58. [arXiv:hep-th/9909092](https://arxiv.org/abs/hep-th/9909092)

Compared: null strings and membranes in the Demianski-Newman metric.

| file | content |
| --- | --- |
| [arXiv_hep-th_9909092_demianski_newman.pdf](arXiv_hep-th_9909092_demianski_newman.pdf) | the report; also as [Markdown](arXiv_hep-th_9909092_demianski_newman.md) and [LaTeX](arXiv_hep-th_9909092_demianski_newman.tex), built from [the source](arXiv_hep-th_9909092_demianski_newman.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [null_branes.erl](../../../../comparison/bozhilov/null_branes.erl) | the program |
| [rules/null_branes.py](../../../../comparison/bozhilov/rules/null_branes.py) | where each formula stands in the LaTeX source |
| [null_branes.lean](../../../../examples/lean/certificates/null_branes.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/9909092 > out.txt
diff out.txt docs/reports/strings/arXiv_hep-th_9909092_demianski_newman/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh null_branes.lean
```

Result: 37 comparisons; printed form agrees in 33, differs in 4; of 2 corrected forms 2 agree.

The report has the details, in the section "How to reproduce the results".
