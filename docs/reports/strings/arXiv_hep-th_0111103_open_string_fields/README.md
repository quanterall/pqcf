# arXiv:hep-th/0111103

P. Bozhilov. Exact String Solutions and the Open String - D-Brane System in Non-Constant Background Fields I (2001). [arXiv:hep-th/0111103](https://arxiv.org/abs/hep-th/0111103)

Compared: open string on a D-brane in non-constant fields: solutions and brackets.

| file | content |
| --- | --- |
| [arXiv_hep-th_0111103_open_string_fields.pdf](arXiv_hep-th_0111103_open_string_fields.pdf) | the report; also as [Markdown](arXiv_hep-th_0111103_open_string_fields.md) and [LaTeX](arXiv_hep-th_0111103_open_string_fields.tex), built from [the source](arXiv_hep-th_0111103_open_string_fields.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [open_strings.erl](../../../../comparison/bozhilov/open_strings.erl) | the program |
| [rules/open_strings.py](../../../../comparison/bozhilov/rules/open_strings.py) | where each formula stands in the LaTeX source |
| [open_strings.lean](../../../../examples/lean/certificates/open_strings.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0111103 > out.txt
diff out.txt docs/reports/strings/arXiv_hep-th_0111103_open_string_fields/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh open_strings.lean
```

Result: 96 comparisons; printed form agrees in 90, differs in 6; of 6 corrected forms 6 agree.

The report has the details, in the section "How to reproduce the results".
