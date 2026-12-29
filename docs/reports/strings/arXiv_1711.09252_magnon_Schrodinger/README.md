# arXiv:1711.09252

C. Ahn, P. Bozhilov. Giant magnon-like solution in Sch₅ × S⁵. Phys. Rev. D98, 106005 (2018). [arXiv:1711.09252](https://arxiv.org/abs/1711.09252)

Compared: giant magnon-like string in Sch₅ × S⁵.

| file | content |
| --- | --- |
| [arXiv_1711.09252_magnon_Schrodinger.pdf](arXiv_1711.09252_magnon_Schrodinger.pdf) | the report; also as [Markdown](arXiv_1711.09252_magnon_Schrodinger.md) and [LaTeX](arXiv_1711.09252_magnon_Schrodinger.tex), built from [the source](arXiv_1711.09252_magnon_Schrodinger.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [magnons_fs.erl](../../../../comparison/bozhilov/magnons_fs.erl) | the program |
| [rules/magnons_fs.py](../../../../comparison/bozhilov/rules/magnons_fs.py) | where each formula stands in the LaTeX source |
| [magnon_dispersion.lean](../../../../examples/lean/certificates/magnon_dispersion.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1711.09252 > out.txt
diff out.txt docs/reports/strings/arXiv_1711.09252_magnon_Schrodinger/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh magnon_dispersion.lean
```

Result: 27 comparisons; printed form agrees in 23, differs in 4; of 4 corrected forms 4 agree.

The report has the details, in the section "How to reproduce the results".
