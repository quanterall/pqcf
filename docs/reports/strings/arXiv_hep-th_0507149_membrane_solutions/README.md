# arXiv:hep-th/0507149

P. Bozhilov. Membrane solutions in M-theory. JHEP 0508 (2005) 087. [arXiv:hep-th/0507149](https://arxiv.org/abs/hep-th/0507149)

Compared: membranes in a generic background and on AdS₄ × S⁷.

| file | content |
| --- | --- |
| [arXiv_hep-th_0507149_membrane_solutions.pdf](arXiv_hep-th_0507149_membrane_solutions.pdf) | the report; also as [Markdown](arXiv_hep-th_0507149_membrane_solutions.md) and [LaTeX](arXiv_hep-th_0507149_membrane_solutions.tex), built from [the source](arXiv_hep-th_0507149_membrane_solutions.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [m2_branes.erl](../../../../comparison/bozhilov/m2_branes.erl) | the program |
| [rules/m2.py](../../../../comparison/bozhilov/rules/m2.py) | where each formula stands in the LaTeX source |
| [m2_branes.lean](../../../../examples/lean/certificates/m2_branes.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0507149 > out.txt
diff out.txt docs/reports/strings/arXiv_hep-th_0507149_membrane_solutions/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh m2_branes.lean
```

Result: 57 comparisons; printed form agrees in 51, differs in 6; of 6 corrected forms 6 agree.

The report has the details, in the section "How to reproduce the results".
