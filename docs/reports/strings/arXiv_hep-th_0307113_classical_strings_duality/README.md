# arXiv:hep-th/0307113

D. Aleksandrova, P. Bozhilov. On the Classical String Solutions and String/Field Theory Duality. JHEP 0308 (2003) 018. [arXiv:hep-th/0307113](https://arxiv.org/abs/hep-th/0307113)

Compared: exact string solutions as functions of τ, pulsating strings.

| file | content |
| --- | --- |
| [arXiv_hep-th_0307113_classical_strings_duality.pdf](arXiv_hep-th_0307113_classical_strings_duality.pdf) | the report; also as [Markdown](arXiv_hep-th_0307113_classical_strings_duality.md) and [LaTeX](arXiv_hep-th_0307113_classical_strings_duality.tex), built from [the source](arXiv_hep-th_0307113_classical_strings_duality.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [duality.erl](../../../../comparison/bozhilov/duality.erl) | the program |
| [rules/duality.py](../../../../comparison/bozhilov/rules/duality.py) | where each formula stands in the LaTeX source |
| [duality_strings.lean](../../../../examples/lean/certificates/duality_strings.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0307113 > out.txt
diff out.txt docs/reports/strings/arXiv_hep-th_0307113_classical_strings_duality/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh duality_strings.lean
```

Result: 88 comparisons; printed form agrees in 83, differs in 5; of 3 corrected forms 3 agree.

The report has the details, in the section "How to reproduce the results".
