# arXiv:1406.0628

C. Ahn, P. Bozhilov. Finite-size giant magnons on η-deformed AdS₅ × S⁵ (2014). [arXiv:1406.0628](https://arxiv.org/abs/1406.0628)

Compared: finite-size giant magnons, η-deformed AdS₅ × S⁵.

| file | content |
| --- | --- |
| [arXiv_1406.0628_magnon_eta.pdf](arXiv_1406.0628_magnon_eta.pdf) | the report; also as [Markdown](arXiv_1406.0628_magnon_eta.md) and [LaTeX](arXiv_1406.0628_magnon_eta.tex), built from [the source](arXiv_1406.0628_magnon_eta.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [eta_magnons.erl](../../../../comparison/bozhilov/eta_magnons.erl) | the program |
| [rules/eta_magnons.py](../../../../comparison/bozhilov/rules/eta_magnons.py) | where each formula stands in the LaTeX source |
| [magnon_eta.lean](../../../../examples/lean/certificates/magnon_eta.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1406.0628 > out.txt
diff out.txt docs/reports/strings/arXiv_1406.0628_magnon_eta/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh magnon_eta.lean
```

Result: 28 comparisons; printed form agrees in 28, differs in 0; of 0 corrected forms 0 agree.

The report has the details, in the section "How to reproduce the results".
