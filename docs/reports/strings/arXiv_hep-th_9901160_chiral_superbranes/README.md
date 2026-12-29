# arXiv:hep-th/9901160

P. Bozhilov. D=10 Chiral Tensionless Super p-Branes. Mod.Phys.Lett. A14 (1999) 1335-1347. [arXiv:hep-th/9901160](https://arxiv.org/abs/hep-th/9901160)

Compared: tensionless superbranes with several supersymmetries.

| file | content |
| --- | --- |
| [arXiv_hep-th_9901160_chiral_superbranes.pdf](arXiv_hep-th_9901160_chiral_superbranes.pdf) | the report; also as [Markdown](arXiv_hep-th_9901160_chiral_superbranes.md) and [LaTeX](arXiv_hep-th_9901160_chiral_superbranes.tex), built from [the source](arXiv_hep-th_9901160_chiral_superbranes.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [superbranes.erl](../../../../comparison/bozhilov/superbranes.erl) | the program |
| [rules/superbranes.py](../../../../comparison/bozhilov/rules/superbranes.py) | where each formula stands in the LaTeX source |
| [superbranes.lean](../../../../examples/lean/certificates/superbranes.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/9901160 > out.txt
diff out.txt docs/reports/strings/arXiv_hep-th_9901160_chiral_superbranes/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh superbranes.lean
```

Result: 104 comparisons; printed form agrees in 95, differs in 9; of 20 corrected forms 20 agree.

The report has the details, in the section "How to reproduce the results".
