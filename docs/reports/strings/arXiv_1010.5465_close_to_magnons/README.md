# arXiv:1010.5465

P. Bozhilov. Close to the Giant Magnons (2010). [arXiv:1010.5465](https://arxiv.org/abs/1010.5465)

Compared: finite-size strings on R × S³ to the subleading order.

| file | content |
| --- | --- |
| [arXiv_1010.5465_close_to_magnons.pdf](arXiv_1010.5465_close_to_magnons.pdf) | the report; also as [Markdown](arXiv_1010.5465_close_to_magnons.md) and [LaTeX](arXiv_1010.5465_close_to_magnons.tex), built from [the source](arXiv_1010.5465_close_to_magnons.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [nr_strings.erl](../../../../comparison/bozhilov/nr_strings.erl) | the program |
| [rules/nr_strings.py](../../../../comparison/bozhilov/rules/nr_strings.py) | where each formula stands in the LaTeX source |
| [string_reductions.lean](../../../../examples/lean/certificates/string_reductions.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1010.5465 > out.txt
diff out.txt docs/reports/strings/arXiv_1010.5465_close_to_magnons/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh string_reductions.lean
```

Result: 154 comparisons; printed form agrees in 138, differs in 16; of 16 corrected forms 16 agree.

The report has the details, in the section "How to reproduce the results".
