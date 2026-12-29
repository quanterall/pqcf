# arXiv:hep-th/0607116

P. Bozhilov, R. C. Rashkov. Magnon-Like Dispersion Relation from M-Theory. Nucl. Phys. B768, 193 (2007). [arXiv:hep-th/0607116](https://arxiv.org/abs/hep-th/0607116)

Compared: a membrane with the dispersion relation of a giant magnon.

| file | content |
| --- | --- |
| [arXiv_hep-th_0607116_magnon_M_theory.pdf](arXiv_hep-th_0607116_magnon_M_theory.pdf) | the report; also as [Markdown](arXiv_hep-th_0607116_magnon_M_theory.md) and [LaTeX](arXiv_hep-th_0607116_magnon_M_theory.tex), built from [the source](arXiv_hep-th_0607116_magnon_M_theory.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [membranes.erl](../../../../comparison/bozhilov/membranes.erl) | the program |
| [rules/membranes.py](../../../../comparison/bozhilov/rules/membranes.py) | where each formula stands in the LaTeX source |
| [membranes.lean](../../../../examples/lean/certificates/membranes.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0607116 > out.txt
diff out.txt docs/reports/strings/arXiv_hep-th_0607116_magnon_M_theory/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh membranes.lean
```

Result: 56 comparisons; printed form agrees in 39, differs in 17; of 16 corrected forms 16 agree.

The report has the details, in the section "How to reproduce the results".
