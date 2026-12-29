# arXiv:1601.00127

P. Bozhilov. Semiclassical structure constants in the η-deformed AdS₅ × S⁵: Leading finite-size corrections (2016). [arXiv:1601.00127](https://arxiv.org/abs/1601.00127)

Compared: leading finite-size corrections, η-deformed.

| file | content |
| --- | --- |
| [arXiv_1601.00127_eta_finite_size.pdf](arXiv_1601.00127_eta_finite_size.pdf) | the report; also as [Markdown](arXiv_1601.00127_eta_finite_size.md) and [LaTeX](arXiv_1601.00127_eta_finite_size.tex), built from [the source](arXiv_1601.00127_eta_finite_size.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [eta_magnons.erl](../../../../comparison/bozhilov/eta_magnons.erl) | the program |
| [rules/eta_magnons.py](../../../../comparison/bozhilov/rules/eta_magnons.py) | where each formula stands in the LaTeX source |
| [magnon_eta.lean](../../../../examples/lean/certificates/magnon_eta.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1601.00127 > out.txt
diff out.txt docs/reports/strings/arXiv_1601.00127_eta_finite_size/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh magnon_eta.lean
```

Result: 61 comparisons; printed form agrees in 51, differs in 10; of 10 corrected forms 10 agree.

The report has the details, in the section "How to reproduce the results".
