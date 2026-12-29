# arXiv:1106.3686

C. Ahn, P. Bozhilov. Finite-size Giant Magnons on AdS₄ × CP³_γ (2011). [arXiv:1106.3686](https://arxiv.org/abs/1106.3686)

Compared: dispersion relation of dyonic giant magnons, γ-deformed AdS₄ × CP³.

| file | content |
| --- | --- |
| [arXiv_1106.3686_magnon_CP3_gamma.pdf](arXiv_1106.3686_magnon_CP3_gamma.pdf) | the report; also as [Markdown](arXiv_1106.3686_magnon_CP3_gamma.md) and [LaTeX](arXiv_1106.3686_magnon_CP3_gamma.tex), built from [the source](arXiv_1106.3686_magnon_CP3_gamma.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [magnons_fs.erl](../../../../comparison/bozhilov/magnons_fs.erl) | the program |
| [rules/magnons_fs.py](../../../../comparison/bozhilov/rules/magnons_fs.py) | where each formula stands in the LaTeX source |
| [magnon_dispersion.lean](../../../../examples/lean/certificates/magnon_dispersion.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1106.3686 > out.txt
diff out.txt docs/reports/strings/arXiv_1106.3686_magnon_CP3_gamma/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh magnon_dispersion.lean
```

Result: 47 comparisons; printed form agrees in 45, differs in 2; of 2 corrected forms 2 agree.

The report has the details, in the section "How to reproduce the results".
