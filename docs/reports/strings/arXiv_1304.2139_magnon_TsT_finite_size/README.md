# arXiv:1304.2139

P. Bozhilov. Leading finite-size effects on some three-point correlators in TsT-deformed AdS₅ × S⁵ (2013). [arXiv:1304.2139](https://arxiv.org/abs/1304.2139)

Compared: leading finite-size corrections, TsT-deformed.

| file | content |
| --- | --- |
| [arXiv_1304.2139_magnon_TsT_finite_size.pdf](arXiv_1304.2139_magnon_TsT_finite_size.pdf) | the report; also as [Markdown](arXiv_1304.2139_magnon_TsT_finite_size.md) and [LaTeX](arXiv_1304.2139_magnon_TsT_finite_size.tex), built from [the source](arXiv_1304.2139_magnon_TsT_finite_size.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [hhl_ads5.erl](../../../../comparison/bozhilov/hhl_ads5.erl) | the program |
| [rules/hhl_ads5.py](../../../../comparison/bozhilov/rules/hhl_ads5.py) | where each formula stands in the LaTeX source |
| [magnon_algebra.lean](../../../../examples/lean/certificates/magnon_algebra.lean) | Lean 4 certificate |
| [magnon_levels.lean](../../../../examples/lean/certificates/magnon_levels.lean) | Lean 4 certificate |
| [magnon_primary1.lean](../../../../examples/lean/certificates/magnon_primary1.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1304.2139 > out.txt
diff out.txt docs/reports/strings/arXiv_1304.2139_magnon_TsT_finite_size/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh magnon_algebra.lean magnon_levels.lean magnon_primary1.lean
```

Result: 51 comparisons; printed form agrees in 32, differs in 19; of 19 corrected forms 19 agree.

The report has the details, in the section "How to reproduce the results".
