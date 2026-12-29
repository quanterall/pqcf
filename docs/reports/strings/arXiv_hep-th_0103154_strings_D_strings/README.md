# arXiv:hep-th/0103154

P. Bozhilov. Exact String Solutions in Nontrivial Backgrounds. Phys.Rev. D65 (2002) 026004. [arXiv:hep-th/0103154](https://arxiv.org/abs/hep-th/0103154)

Compared: strings and D-strings in backgrounds with Killing vectors.

| file | content |
| --- | --- |
| [arXiv_hep-th_0103154_strings_D_strings.pdf](arXiv_hep-th_0103154_strings_D_strings.pdf) | the report; also as [Markdown](arXiv_hep-th_0103154_strings_D_strings.md) and [LaTeX](arXiv_hep-th_0103154_strings_D_strings.tex), built from [the source](arXiv_hep-th_0103154_strings_D_strings.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [strings_d.erl](../../../../comparison/bozhilov/strings_d.erl) | the program |
| [rules/strings_d.py](../../../../comparison/bozhilov/rules/strings_d.py) | where each formula stands in the LaTeX source |
| [bfield_strings.lean](../../../../examples/lean/certificates/bfield_strings.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0103154 > out.txt
diff out.txt docs/reports/strings/arXiv_hep-th_0103154_strings_D_strings/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh bfield_strings.lean
```

Result: 134 comparisons; printed form agrees in 118, differs in 16; of 11 corrected forms 11 agree.

The report has the details, in the section "How to reproduce the results".
