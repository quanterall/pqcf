# arXiv:hep-th/9806134

P. Bozhilov. N=1, D=10 Tensionless Superbranes I. Phys.Lett. B440 (1998) 35-42. [arXiv:hep-th/9806134](https://arxiv.org/abs/hep-th/9806134)

Compared: constraints and BRST charge of tensionless superbranes.

| file | content |
| --- | --- |
| [arXiv_hep-th_9806134_superbranes_BRST.pdf](arXiv_hep-th_9806134_superbranes_BRST.pdf) | the report; also as [Markdown](arXiv_hep-th_9806134_superbranes_BRST.md) and [LaTeX](arXiv_hep-th_9806134_superbranes_BRST.tex), built from [the source](arXiv_hep-th_9806134_superbranes_BRST.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [superbranes.erl](../../../../comparison/bozhilov/superbranes.erl) | the program |
| [rules/superbranes.py](../../../../comparison/bozhilov/rules/superbranes.py) | where each formula stands in the LaTeX source |
| [superbranes.lean](../../../../examples/lean/certificates/superbranes.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/9806134 > out.txt
diff out.txt docs/reports/strings/arXiv_hep-th_9806134_superbranes_BRST/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh superbranes.lean
```

Result: 70 comparisons; printed form agrees in 61, differs in 9; of 20 corrected forms 20 agree.

The report has the details, in the section "How to reproduce the results".
