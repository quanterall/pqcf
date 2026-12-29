# arXiv:1412.6668

C. Ahn, P. Bozhilov. A HHL 3-point correlation function in the η-deformed AdS₅ × S⁵ (2014). [arXiv:1412.6668](https://arxiv.org/abs/1412.6668)

Compared: the dilaton, η-deformed.

| file | content |
| --- | --- |
| [arXiv_1412.6668_eta_dilaton.pdf](arXiv_1412.6668_eta_dilaton.pdf) | the report; also as [Markdown](arXiv_1412.6668_eta_dilaton.md) and [LaTeX](arXiv_1412.6668_eta_dilaton.tex), built from [the source](arXiv_1412.6668_eta_dilaton.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [eta_magnons.erl](../../../../comparison/bozhilov/eta_magnons.erl) | the program |
| [rules/eta_magnons.py](../../../../comparison/bozhilov/rules/eta_magnons.py) | where each formula stands in the LaTeX source |
| [magnon_eta.lean](../../../../examples/lean/certificates/magnon_eta.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1412.6668 > out.txt
diff out.txt docs/reports/strings/arXiv_1412.6668_eta_dilaton/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh magnon_eta.lean
```

Result: 25 comparisons; printed form agrees in 24, differs in 1; of 1 corrected forms 1 agree.

The report has the details, in the section "How to reproduce the results".
