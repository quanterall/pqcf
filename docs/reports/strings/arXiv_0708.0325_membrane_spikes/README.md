# arXiv:0708.0325

P. Bozhilov, R. C. Rashkov. On the multi-spin magnon and spike solutions from membranes. Nucl. Phys. B794, 429 (2008). [arXiv:0708.0325](https://arxiv.org/abs/0708.0325)

Compared: membranes that behave like single spikes and giant magnons.

| file | content |
| --- | --- |
| [arXiv_0708.0325_membrane_spikes.pdf](arXiv_0708.0325_membrane_spikes.pdf) | the report; also as [Markdown](arXiv_0708.0325_membrane_spikes.md) and [LaTeX](arXiv_0708.0325_membrane_spikes.tex), built from [the source](arXiv_0708.0325_membrane_spikes.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [membranes.erl](../../../../comparison/bozhilov/membranes.erl) | the program |
| [rules/membranes.py](../../../../comparison/bozhilov/rules/membranes.py) | where each formula stands in the LaTeX source |
| [membranes.lean](../../../../examples/lean/certificates/membranes.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 0708.0325 > out.txt
diff out.txt docs/reports/strings/arXiv_0708.0325_membrane_spikes/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh membranes.lean
```

Result: 33 comparisons; printed form agrees in 28, differs in 5; of 5 corrected forms 5 agree.

The report has the details, in the section "How to reproduce the results".
