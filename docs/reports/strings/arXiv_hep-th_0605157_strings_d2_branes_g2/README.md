# arXiv:hep-th/0605157

P. Bozhilov. Rotating strings and D2-branes in type IIA reduction of M-theory on G₂ manifold and their semiclassical limits. JHEP 0608, 029 (2006). [arXiv:hep-th/0605157](https://arxiv.org/abs/hep-th/0605157)

Compared: rotating strings and D2-branes from a G₂ manifold.

| file | content |
| --- | --- |
| [arXiv_hep-th_0605157_strings_d2_branes_g2.pdf](arXiv_hep-th_0605157_strings_d2_branes_g2.pdf) | the report; also as [Markdown](arXiv_hep-th_0605157_strings_d2_branes_g2.md) and [LaTeX](arXiv_hep-th_0605157_strings_d2_branes_g2.tex), built from [the source](arXiv_hep-th_0605157_strings_d2_branes_g2.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [g2_branes.erl](../../../../comparison/bozhilov/g2_branes.erl) | the program |
| [rules/g2.py](../../../../comparison/bozhilov/rules/g2.py) | where each formula stands in the LaTeX source |
| [g2_branes.lean](../../../../examples/lean/certificates/g2_branes.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0605157 > out.txt
diff out.txt docs/reports/strings/arXiv_hep-th_0605157_strings_d2_branes_g2/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh g2_branes.lean
```

Result: 128 comparisons; printed form agrees in 101, differs in 27; of 14 corrected forms 14 agree.

The report has the details, in the section "How to reproduce the results".
