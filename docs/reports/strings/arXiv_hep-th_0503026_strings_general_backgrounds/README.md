# arXiv:hep-th/0503026

P. Bozhilov. String Solutions in General Backgrounds (2005). [arXiv:hep-th/0503026](https://arxiv.org/abs/hep-th/0503026)

Compared: strings in backgrounds with a 2-form field.

| file | content |
| --- | --- |
| [arXiv_hep-th_0503026_strings_general_backgrounds.pdf](arXiv_hep-th_0503026_strings_general_backgrounds.pdf) | the report; also as [Markdown](arXiv_hep-th_0503026_strings_general_backgrounds.md) and [LaTeX](arXiv_hep-th_0503026_strings_general_backgrounds.tex), built from [the source](arXiv_hep-th_0503026_strings_general_backgrounds.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [strings_b.erl](../../../../comparison/bozhilov/strings_b.erl) | the program |
| [rules/strings_b.py](../../../../comparison/bozhilov/rules/strings_b.py) | where each formula stands in the LaTeX source |
| [bfield_strings.lean](../../../../examples/lean/certificates/bfield_strings.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0503026 > out.txt
diff out.txt docs/reports/strings/arXiv_hep-th_0503026_strings_general_backgrounds/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh bfield_strings.lean
```

Result: 132 comparisons; printed form agrees in 130, differs in 2; of 2 corrected forms 2 agree.

The report has the details, in the section "How to reproduce the results".
