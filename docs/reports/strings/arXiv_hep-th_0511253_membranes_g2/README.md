# arXiv:hep-th/0511253

P. Bozhilov. Exact rotating membrane solutions on a G₂ manifold and their semiclassical limits. JHEP 0603, 001 (2006). [arXiv:hep-th/0511253](https://arxiv.org/abs/hep-th/0511253)

Compared: rotating membranes on a G₂ manifold.

| file | content |
| --- | --- |
| [arXiv_hep-th_0511253_membranes_g2.pdf](arXiv_hep-th_0511253_membranes_g2.pdf) | the report; also as [Markdown](arXiv_hep-th_0511253_membranes_g2.md) and [LaTeX](arXiv_hep-th_0511253_membranes_g2.tex), built from [the source](arXiv_hep-th_0511253_membranes_g2.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [g2_branes.erl](../../../../comparison/bozhilov/g2_branes.erl) | the program |
| [rules/g2.py](../../../../comparison/bozhilov/rules/g2.py) | where each formula stands in the LaTeX source |
| [g2_branes.lean](../../../../examples/lean/certificates/g2_branes.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0511253 > out.txt
diff out.txt docs/reports/strings/arXiv_hep-th_0511253_membranes_g2/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh g2_branes.lean
```

Result: 181 comparisons; printed form agrees in 152, differs in 29; of 26 corrected forms 26 agree.

The report has the details, in the section "How to reproduce the results".
