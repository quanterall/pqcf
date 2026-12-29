# arXiv:hep-th/9911210

P. Bozhilov. Null Branes in String Theory Backgrounds. Phys.Rev. D62 (2000) 105001. [arXiv:hep-th/9911210](https://arxiv.org/abs/hep-th/9911210)

Compared: null branes in string theory backgrounds.

| file | content |
| --- | --- |
| [arXiv_hep-th_9911210_null_branes_strings.pdf](arXiv_hep-th_9911210_null_branes_strings.pdf) | the report; also as [Markdown](arXiv_hep-th_9911210_null_branes_strings.md) and [LaTeX](arXiv_hep-th_9911210_null_branes_strings.tex), built from [the source](arXiv_hep-th_9911210_null_branes_strings.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [null_branes.erl](../../../../comparison/bozhilov/null_branes.erl) | the program |
| [rules/null_branes.py](../../../../comparison/bozhilov/rules/null_branes.py) | where each formula stands in the LaTeX source |
| [null_branes.lean](../../../../examples/lean/certificates/null_branes.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/9911210 > out.txt
diff out.txt docs/reports/strings/arXiv_hep-th_9911210_null_branes_strings/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh null_branes.lean
```

Result: 40 comparisons; printed form agrees in 36, differs in 4; of 3 corrected forms 3 agree.

The report has the details, in the section "How to reproduce the results".
