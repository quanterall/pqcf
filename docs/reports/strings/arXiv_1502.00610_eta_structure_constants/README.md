# arXiv:1502.00610

P. Bozhilov. Some three-point correlation functions in the η-deformed AdS₅ × S⁵. Int. J. Mod. Phys. A30, 1550224 (2016). [arXiv:1502.00610](https://arxiv.org/abs/1502.00610)

Compared: dilatons, primary scalars and string levels, η-deformed.

| file | content |
| --- | --- |
| [arXiv_1502.00610_eta_structure_constants.pdf](arXiv_1502.00610_eta_structure_constants.pdf) | the report; also as [Markdown](arXiv_1502.00610_eta_structure_constants.md) and [LaTeX](arXiv_1502.00610_eta_structure_constants.tex), built from [the source](arXiv_1502.00610_eta_structure_constants.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [eta_magnons.erl](../../../../comparison/bozhilov/eta_magnons.erl) | the program |
| [rules/eta_magnons.py](../../../../comparison/bozhilov/rules/eta_magnons.py) | where each formula stands in the LaTeX source |
| [magnon_eta.lean](../../../../examples/lean/certificates/magnon_eta.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1502.00610 > out.txt
diff out.txt docs/reports/strings/arXiv_1502.00610_eta_structure_constants/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh magnon_eta.lean
```

Result: 31 comparisons; printed form agrees in 28, differs in 3; of 3 corrected forms 3 agree.

The report has the details, in the section "How to reproduce the results".
