# arXiv:hep-th/9711136

P. Bozhilov. Tensionless branes and the null string critical dimension. Mod. Phys. Lett. A13, 2571 (1998). [arXiv:hep-th/9711136](https://arxiv.org/abs/hep-th/9711136)

Compared: tensionless branes and the critical dimension of the null string.

| file | content |
| --- | --- |
| [arXiv_hep-th_9711136_null_string_dimension.pdf](arXiv_hep-th_9711136_null_string_dimension.pdf) | the report; also as [Markdown](arXiv_hep-th_9711136_null_string_dimension.md) and [LaTeX](arXiv_hep-th_9711136_null_string_dimension.tex), built from [the source](arXiv_hep-th_9711136_null_string_dimension.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [nullquant.erl](../../../../comparison/bozhilov/nullquant.erl) | the program |
| [rules/superbranes.py](../../../../comparison/bozhilov/rules/superbranes.py) | where each formula stands in the LaTeX source |
| [superbranes.lean](../../../../examples/lean/certificates/superbranes.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/9711136 > out.txt
diff out.txt docs/reports/strings/arXiv_hep-th_9711136_null_string_dimension/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh superbranes.lean
```

Result: 58 comparisons; printed form agrees in 54, differs in 4; of 3 corrected forms 3 agree.

The report has the details, in the section "How to reproduce the results".
