# arXiv:hep-th/0312093

P. Bozhilov. On the Open String Ending on D-brane (2003). [arXiv:hep-th/0312093](https://arxiv.org/abs/hep-th/0312093)

Compared: the same, with the Lagrangian of the extended constraints.

| file | content |
| --- | --- |
| [arXiv_hep-th_0312093_open_string_dbrane.pdf](arXiv_hep-th_0312093_open_string_dbrane.pdf) | the report; also as [Markdown](arXiv_hep-th_0312093_open_string_dbrane.md) and [LaTeX](arXiv_hep-th_0312093_open_string_dbrane.tex), built from [the source](arXiv_hep-th_0312093_open_string_dbrane.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [open_strings.erl](../../../../comparison/bozhilov/open_strings.erl) | the program |
| [rules/open_strings.py](../../../../comparison/bozhilov/rules/open_strings.py) | where each formula stands in the LaTeX source |
| [open_strings.lean](../../../../examples/lean/certificates/open_strings.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0312093 > out.txt
diff out.txt docs/reports/strings/arXiv_hep-th_0312093_open_string_dbrane/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh open_strings.lean
```

Result: 131 comparisons; printed form agrees in 116, differs in 15; of 14 corrected forms 14 agree.

The report has the details, in the section "How to reproduce the results".
