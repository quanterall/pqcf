# arXiv:hep-th/9904208

P. Bozhilov. Null Branes in Curved Backgrounds. Phys.Rev. D60 (1999) 125011. [arXiv:hep-th/9904208](https://arxiv.org/abs/hep-th/9904208)

Compared: null branes in curved backgrounds, with five examples.

| file | content |
| --- | --- |
| [arXiv_hep-th_9904208_null_branes_curved.pdf](arXiv_hep-th_9904208_null_branes_curved.pdf) | the report; also as [Markdown](arXiv_hep-th_9904208_null_branes_curved.md) and [LaTeX](arXiv_hep-th_9904208_null_branes_curved.tex), built from [the source](arXiv_hep-th_9904208_null_branes_curved.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [null_branes.erl](../../../../comparison/bozhilov/null_branes.erl) | the program |
| [rules/null_branes.py](../../../../comparison/bozhilov/rules/null_branes.py) | where each formula stands in the LaTeX source |
| [null_branes.lean](../../../../examples/lean/certificates/null_branes.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/9904208 > out.txt
diff out.txt docs/reports/strings/arXiv_hep-th_9904208_null_branes_curved/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh null_branes.lean
```

Result: 95 comparisons; printed form agrees in 84, differs in 11; of 10 corrected forms 10 agree.

The report has the details, in the section "How to reproduce the results".
