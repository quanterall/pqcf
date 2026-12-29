# arXiv:hep-th/0612175

P. Bozhilov. A note on two-spin magnon-like energy-charge relations from M-theory viewpoint (2006). [arXiv:hep-th/0612175](https://arxiv.org/abs/hep-th/0612175)

Compared: membranes with two-spin magnon-like relations.

| file | content |
| --- | --- |
| [arXiv_hep-th_0612175_two_spin_membranes.pdf](arXiv_hep-th_0612175_two_spin_membranes.pdf) | the report; also as [Markdown](arXiv_hep-th_0612175_two_spin_membranes.md) and [LaTeX](arXiv_hep-th_0612175_two_spin_membranes.tex), built from [the source](arXiv_hep-th_0612175_two_spin_membranes.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [membranes.erl](../../../../comparison/bozhilov/membranes.erl) | the program |
| [rules/membranes.py](../../../../comparison/bozhilov/rules/membranes.py) | where each formula stands in the LaTeX source |
| [membranes.lean](../../../../examples/lean/certificates/membranes.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0612175 > out.txt
diff out.txt docs/reports/strings/arXiv_hep-th_0612175_two_spin_membranes/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh membranes.lean
```

Result: 19 comparisons; printed form agrees in 19, differs in 0; of 0 corrected forms 0 agree.

The report has the details, in the section "How to reproduce the results".
