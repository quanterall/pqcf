# arXiv:hep-th/0011032

P. Bozhilov. Null p-Branes (2000). [arXiv:hep-th/0011032](https://arxiv.org/abs/hep-th/0011032)

Compared: the review of null p-branes.

| file | content |
| --- | --- |
| [arXiv_hep-th_0011032_null_branes_review.pdf](arXiv_hep-th_0011032_null_branes_review.pdf) | the report; also as [Markdown](arXiv_hep-th_0011032_null_branes_review.md) and [LaTeX](arXiv_hep-th_0011032_null_branes_review.tex), built from [the source](arXiv_hep-th_0011032_null_branes_review.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [review_branes.erl](../../../../comparison/bozhilov/review_branes.erl) | the program |
| [rules/review_branes.py](../../../../comparison/bozhilov/rules/review_branes.py) | where each formula stands in the LaTeX source |
| [review_branes.lean](../../../../examples/lean/certificates/review_branes.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0011032 > out.txt
diff out.txt docs/reports/strings/arXiv_hep-th_0011032_null_branes_review/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh review_branes.lean
```

Result: 323 comparisons; printed form agrees in 282, differs in 41; of 51 corrected forms 51 agree.

The report has the details, in the section "How to reproduce the results".
