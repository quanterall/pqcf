# arXiv:1108.3812

P. Bozhilov. Three-point correlators: finite-size giant magnons and singlet scalar operators on higher string levels (2011). [arXiv:1108.3812](https://arxiv.org/abs/1108.3812)

Compared: singlet scalars on higher string levels.

| file | content |
| --- | --- |
| [arXiv_1108.3812_magnon_levels.pdf](arXiv_1108.3812_magnon_levels.pdf) | the report; also as [Markdown](arXiv_1108.3812_magnon_levels.md) and [LaTeX](arXiv_1108.3812_magnon_levels.tex), built from [the source](arXiv_1108.3812_magnon_levels.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [hhl_ads5.erl](../../../../comparison/bozhilov/hhl_ads5.erl) | the program |
| [rules/hhl_ads5.py](../../../../comparison/bozhilov/rules/hhl_ads5.py) | where each formula stands in the LaTeX source |
| [magnon_algebra.lean](../../../../examples/lean/certificates/magnon_algebra.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1108.3812 > out.txt
diff out.txt docs/reports/strings/arXiv_1108.3812_magnon_levels/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh magnon_algebra.lean
```

Result: 21 comparisons; printed form agrees in 21, differs in 0; of 0 corrected forms 0 agree.

The report has the details, in the section "How to reproduce the results".
