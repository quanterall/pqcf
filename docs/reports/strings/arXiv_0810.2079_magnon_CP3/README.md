# arXiv:0810.2079

C. Ahn, P. Bozhilov. Finite-size Effect of the Dyonic Giant Magnons in N=6 super Chern-Simons Theory. Phys. Rev. D79, 046008 (2009). [arXiv:0810.2079](https://arxiv.org/abs/0810.2079)

Compared: dispersion relation of dyonic giant magnons, AdS₄ × CP³.

| file | content |
| --- | --- |
| [arXiv_0810.2079_magnon_CP3.pdf](arXiv_0810.2079_magnon_CP3.pdf) | the report; also as [Markdown](arXiv_0810.2079_magnon_CP3.md) and [LaTeX](arXiv_0810.2079_magnon_CP3.tex), built from [the source](arXiv_0810.2079_magnon_CP3.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [magnons_fs.erl](../../../../comparison/bozhilov/magnons_fs.erl) | the program |
| [rules/magnons_fs.py](../../../../comparison/bozhilov/rules/magnons_fs.py) | where each formula stands in the LaTeX source |
| [magnon_dispersion.lean](../../../../examples/lean/certificates/magnon_dispersion.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 0810.2079 > out.txt
diff out.txt docs/reports/strings/arXiv_0810.2079_magnon_CP3/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh magnon_dispersion.lean
```

Result: 16 comparisons; printed form agrees in 11, differs in 5; of 5 corrected forms 5 agree.

The report has the details, in the section "How to reproduce the results".
