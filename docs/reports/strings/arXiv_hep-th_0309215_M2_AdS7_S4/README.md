# arXiv:hep-th/0309215

P. Bozhilov. M2-brane Solutions in AdS₇ × S⁴. JHEP 0310 (2003) 032. [arXiv:hep-th/0309215](https://arxiv.org/abs/hep-th/0309215)

Compared: M2-branes on AdS₇ × S⁴.

| file | content |
| --- | --- |
| [arXiv_hep-th_0309215_M2_AdS7_S4.pdf](arXiv_hep-th_0309215_M2_AdS7_S4.pdf) | the report; also as [Markdown](arXiv_hep-th_0309215_M2_AdS7_S4.md) and [LaTeX](arXiv_hep-th_0309215_M2_AdS7_S4.tex), built from [the source](arXiv_hep-th_0309215_M2_AdS7_S4.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [m2_branes.erl](../../../../comparison/bozhilov/m2_branes.erl) | the program |
| [rules/m2.py](../../../../comparison/bozhilov/rules/m2.py) | where each formula stands in the LaTeX source |
| [m2_branes.lean](../../../../examples/lean/certificates/m2_branes.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0309215 > out.txt
diff out.txt docs/reports/strings/arXiv_hep-th_0309215_M2_AdS7_S4/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh m2_branes.lean
```

Result: 103 comparisons; printed form agrees in 98, differs in 5; of 4 corrected forms 4 agree.

The report has the details, in the section "How to reproduce the results".
