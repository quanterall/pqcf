# arXiv:1404.7644

C. Ahn, P. Bozhilov. String solutions in AdS₃ × S³ × T⁴ with NS-NS B-field (2014). [arXiv:1404.7644](https://arxiv.org/abs/1404.7644)

Compared: strings and dyonic giant magnons in AdS₃ × S³ × T⁴ with NS-NS flux.

| file | content |
| --- | --- |
| [arXiv_1404.7644_AdS3_S3_T4.pdf](arXiv_1404.7644_AdS3_S3_T4.pdf) | the report; also as [Markdown](arXiv_1404.7644_AdS3_S3_T4.md) and [LaTeX](arXiv_1404.7644_AdS3_S3_T4.tex), built from [the source](arXiv_1404.7644_AdS3_S3_T4.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [nr_strings.erl](../../../../comparison/bozhilov/nr_strings.erl) | the program |
| [rules/nr_strings.py](../../../../comparison/bozhilov/rules/nr_strings.py) | where each formula stands in the LaTeX source |
| [string_reductions.lean](../../../../examples/lean/certificates/string_reductions.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1404.7644 > out.txt
diff out.txt docs/reports/strings/arXiv_1404.7644_AdS3_S3_T4/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh string_reductions.lean
```

Result: 67 comparisons; printed form agrees in 60, differs in 7; of 7 corrected forms 7 agree.

The report has the details, in the section "How to reproduce the results".
