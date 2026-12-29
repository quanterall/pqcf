# arXiv:hep-th/0008006

P. Bozhilov. Exact String Solutions in Curved Backgrounds (2000). [arXiv:hep-th/0008006](https://arxiv.org/abs/hep-th/0008006)

Compared: strings in backgrounds with Killing vectors.

| file | content |
| --- | --- |
| [arXiv_hep-th_0008006_exact_strings.pdf](arXiv_hep-th_0008006_exact_strings.pdf) | the report; also as [Markdown](arXiv_hep-th_0008006_exact_strings.md) and [LaTeX](arXiv_hep-th_0008006_exact_strings.tex), built from [the source](arXiv_hep-th_0008006_exact_strings.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [probe_strings.erl](../../../../comparison/bozhilov/probe_strings.erl) | the program |
| [rules/probe_strings.py](../../../../comparison/bozhilov/rules/probe_strings.py) | where each formula stands in the LaTeX source |
| [wzw_strings.lean](../../../../examples/lean/certificates/wzw_strings.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0008006 > out.txt
diff out.txt docs/reports/strings/arXiv_hep-th_0008006_exact_strings/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh wzw_strings.lean
```

Result: 44 comparisons; printed form agrees in 38, differs in 6; of 5 corrected forms 5 agree.

The report has the details, in the section "How to reproduce the results".
