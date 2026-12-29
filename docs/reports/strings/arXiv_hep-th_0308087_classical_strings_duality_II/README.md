# arXiv:hep-th/0308087

D. Aleksandrova, P. Bozhilov. On the Classical String Solutions and String/Field Theory Duality II. Int.J.Mod.Phys. A19 (2004) 4475-4502. [arXiv:hep-th/0308087](https://arxiv.org/abs/hep-th/0308087)

Compared: exact string solutions as functions of σ, strings in an AdS black hole.

| file | content |
| --- | --- |
| [arXiv_hep-th_0308087_classical_strings_duality_II.pdf](arXiv_hep-th_0308087_classical_strings_duality_II.pdf) | the report; also as [Markdown](arXiv_hep-th_0308087_classical_strings_duality_II.md) and [LaTeX](arXiv_hep-th_0308087_classical_strings_duality_II.tex), built from [the source](arXiv_hep-th_0308087_classical_strings_duality_II.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [duality.erl](../../../../comparison/bozhilov/duality.erl) | the program |
| [rules/duality.py](../../../../comparison/bozhilov/rules/duality.py) | where each formula stands in the LaTeX source |
| [duality_strings.lean](../../../../examples/lean/certificates/duality_strings.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0308087 > out.txt
diff out.txt docs/reports/strings/arXiv_hep-th_0308087_classical_strings_duality_II/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh duality_strings.lean
```

Result: 161 comparisons; printed form agrees in 153, differs in 8; of 6 corrected forms 6 agree.

The report has the details, in the section "How to reproduce the results".
