# arXiv:1204.1322

P. Bozhilov, P. Furlan, V. B. Petkova, M. Stanishkov. On the semiclassical 3-point function in AdS₃ (2012). [arXiv:1204.1322](https://arxiv.org/abs/1204.1322)

Compared: 3-point function in Euclidean AdS₃ from the KZ equation.

| file | content |
| --- | --- |
| [arXiv_1204.1322_three_point_AdS3.pdf](arXiv_1204.1322_three_point_AdS3.pdf) | the report; also as [Markdown](arXiv_1204.1322_three_point_AdS3.md) and [LaTeX](arXiv_1204.1322_three_point_AdS3.tex), built from [the source](arXiv_1204.1322_three_point_AdS3.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [wzw.erl](../../../../comparison/bozhilov/wzw.erl) | the program |
| [rules/wzw.py](../../../../comparison/bozhilov/rules/wzw.py) | where each formula stands in the LaTeX source |
| [wzw_strings.lean](../../../../examples/lean/certificates/wzw_strings.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1204.1322 > out.txt
diff out.txt docs/reports/strings/arXiv_1204.1322_three_point_AdS3/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh wzw_strings.lean
```

Result: 53 comparisons; printed form agrees in 49, differs in 4; of 4 corrected forms 4 agree.

The report has the details, in the section "How to reproduce the results".
