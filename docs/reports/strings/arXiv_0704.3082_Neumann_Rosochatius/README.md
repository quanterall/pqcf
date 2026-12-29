# arXiv:0704.3082

P. Bozhilov. Neumann and Neumann-Rosochatius integrable systems from membranes on AdS₄ × S⁷. JHEP 0708, 073 (2007). [arXiv:0704.3082](https://arxiv.org/abs/0704.3082)

Compared: Neumann and Neumann-Rosochatius systems from membranes on AdS₄ × S⁷.

| file | content |
| --- | --- |
| [arXiv_0704.3082_Neumann_Rosochatius.pdf](arXiv_0704.3082_Neumann_Rosochatius.pdf) | the report; also as [Markdown](arXiv_0704.3082_Neumann_Rosochatius.md) and [LaTeX](arXiv_0704.3082_Neumann_Rosochatius.tex), built from [the source](arXiv_0704.3082_Neumann_Rosochatius.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [membranes.erl](../../../../comparison/bozhilov/membranes.erl) | the program |
| [rules/membranes.py](../../../../comparison/bozhilov/rules/membranes.py) | where each formula stands in the LaTeX source |
| [membranes.lean](../../../../examples/lean/certificates/membranes.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 0704.3082 > out.txt
diff out.txt docs/reports/strings/arXiv_0704.3082_Neumann_Rosochatius/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh membranes.lean
```

Result: 35 comparisons; printed form agrees in 34, differs in 1; of 1 corrected forms 1 agree.

The report has the details, in the section "How to reproduce the results".
