# arXiv:1212.3485

P. Bozhilov. Leading finite-size effects on some three-point correlators in AdS₅ × S⁵ (2012). [arXiv:1212.3485](https://arxiv.org/abs/1212.3485)

Compared: leading finite-size corrections, AdS₅ × S⁵.

| file | content |
| --- | --- |
| [arXiv_1212.3485_magnon_finite_size.pdf](arXiv_1212.3485_magnon_finite_size.pdf) | the report; also as [Markdown](arXiv_1212.3485_magnon_finite_size.md) and [LaTeX](arXiv_1212.3485_magnon_finite_size.tex), built from [the source](arXiv_1212.3485_magnon_finite_size.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [hhl_ads5.erl](../../../../comparison/bozhilov/hhl_ads5.erl) | the program |
| [rules/hhl_ads5.py](../../../../comparison/bozhilov/rules/hhl_ads5.py) | where each formula stands in the LaTeX source |
| [magnon_levels.lean](../../../../examples/lean/certificates/magnon_levels.lean) | Lean 4 certificate |
| [magnon_primary1.lean](../../../../examples/lean/certificates/magnon_primary1.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1212.3485 > out.txt
diff out.txt docs/reports/strings/arXiv_1212.3485_magnon_finite_size/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh magnon_levels.lean magnon_primary1.lean
```

Result: 59 comparisons; printed form agrees in 37, differs in 22; of 22 corrected forms 22 agree.

The report has the details, in the section "How to reproduce the results".
