# arXiv:1106.5656

C. Ahn, P. Bozhilov. Three-point Correlation Function of Giant Magnons in the Lunin-Maldacena background (2011). [arXiv:1106.5656](https://arxiv.org/abs/1106.5656)

Compared: finite-size giant magnons and the dilaton, Lunin-Maldacena background.

| file | content |
| --- | --- |
| [arXiv_1106.5656_magnon_LM.pdf](arXiv_1106.5656_magnon_LM.pdf) | the report; also as [Markdown](arXiv_1106.5656_magnon_LM.md) and [LaTeX](arXiv_1106.5656_magnon_LM.tex), built from [the source](arXiv_1106.5656_magnon_LM.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [hhl_ads5.erl](../../../../comparison/bozhilov/hhl_ads5.erl) | the program |
| [rules/hhl_ads5.py](../../../../comparison/bozhilov/rules/hhl_ads5.py) | where each formula stands in the LaTeX source |
| [magnon_algebra.lean](../../../../examples/lean/certificates/magnon_algebra.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1106.5656 > out.txt
diff out.txt docs/reports/strings/arXiv_1106.5656_magnon_LM/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh magnon_algebra.lean
```

Result: 16 comparisons; printed form agrees in 15, differs in 1; of 1 corrected forms 1 agree.

The report has the details, in the section "How to reproduce the results".
