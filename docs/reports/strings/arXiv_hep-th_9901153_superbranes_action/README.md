# arXiv:hep-th/9901153

P. Bozhilov. N=1, D=10 Tensionless Superbranes II. Phys.Lett. B454 (1999) 27-30. [arXiv:hep-th/9901153](https://arxiv.org/abs/hep-th/9901153)

Compared: action, κ-symmetry and solutions of tensionless superbranes.

| file | content |
| --- | --- |
| [arXiv_hep-th_9901153_superbranes_action.pdf](arXiv_hep-th_9901153_superbranes_action.pdf) | the report; also as [Markdown](arXiv_hep-th_9901153_superbranes_action.md) and [LaTeX](arXiv_hep-th_9901153_superbranes_action.tex), built from [the source](arXiv_hep-th_9901153_superbranes_action.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [superbranes.erl](../../../../comparison/bozhilov/superbranes.erl) | the program |
| [rules/superbranes.py](../../../../comparison/bozhilov/rules/superbranes.py) | where each formula stands in the LaTeX source |
| [superbranes.lean](../../../../examples/lean/certificates/superbranes.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/9901153 > out.txt
diff out.txt docs/reports/strings/arXiv_hep-th_9901153_superbranes_action/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh superbranes.lean
```

Result: 39 comparisons; printed form agrees in 39, differs in 0; of 0 corrected forms 0 agree.

The report has the details, in the section "How to reproduce the results".
