# arXiv:1105.3084

C. Ahn, P. Bozhilov. Three-point Correlation functions of Giant magnons with finite size. Phys. Lett. B702, 286 (2011). [arXiv:1105.3084](https://arxiv.org/abs/1105.3084)

Compared: finite-size giant magnons and the dilaton, AdS₅ × S⁵.

| file | content |
| --- | --- |
| [arXiv_1105.3084_magnon_dilaton.pdf](arXiv_1105.3084_magnon_dilaton.pdf) | the report; also as [Markdown](arXiv_1105.3084_magnon_dilaton.md) and [LaTeX](arXiv_1105.3084_magnon_dilaton.tex), built from [the source](arXiv_1105.3084_magnon_dilaton.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [hhl_ads5.erl](../../../../comparison/bozhilov/hhl_ads5.erl) | the program |
| [rules/hhl_ads5.py](../../../../comparison/bozhilov/rules/hhl_ads5.py) | where each formula stands in the LaTeX source |
| [magnon_algebra.lean](../../../../examples/lean/certificates/magnon_algebra.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1105.3084 > out.txt
diff out.txt docs/reports/strings/arXiv_1105.3084_magnon_dilaton/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh magnon_algebra.lean
```

Result: 43 comparisons; printed form agrees in 42, differs in 1; of 1 corrected forms 1 agree.

The report has the details, in the section "How to reproduce the results".
