# arXiv:1005.2508

C. Ahn, P. Bozhilov. Finite-Size Dyonic Giant Magnons in TsT-transformed AdS₅ × S⁵. JHEP 1007, 048 (2010). [arXiv:1005.2508](https://arxiv.org/abs/1005.2508)

Compared: dispersion relation of dyonic giant magnons, TsT-transformed AdS₅ × S⁵.

| file | content |
| --- | --- |
| [arXiv_1005.2508_magnon_twisted.pdf](arXiv_1005.2508_magnon_twisted.pdf) | the report; also as [Markdown](arXiv_1005.2508_magnon_twisted.md) and [LaTeX](arXiv_1005.2508_magnon_twisted.tex), built from [the source](arXiv_1005.2508_magnon_twisted.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [magnons_fs.erl](../../../../comparison/bozhilov/magnons_fs.erl) | the program |
| [rules/magnons_fs.py](../../../../comparison/bozhilov/rules/magnons_fs.py) | where each formula stands in the LaTeX source |
| [magnon_dispersion.lean](../../../../examples/lean/certificates/magnon_dispersion.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1005.2508 > out.txt
diff out.txt docs/reports/strings/arXiv_1005.2508_magnon_twisted/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh magnon_dispersion.lean
```

Result: 36 comparisons; printed form agrees in 30, differs in 6; of 6 corrected forms 6 agree.

The report has the details, in the section "How to reproduce the results".
