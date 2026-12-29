# arXiv:1611.00041

P. Bozhilov. String solutions in AdS₃ × S³ × S³ × S¹ with B-field. Int. J. Mod. Phys. A32, 1750007 (2017). [arXiv:1611.00041](https://arxiv.org/abs/1611.00041)

Compared: strings in AdS₃ × S³ × S³ × S¹ with a B-field.

| file | content |
| --- | --- |
| [arXiv_1611.00041_AdS3_S3_S3_S1.pdf](arXiv_1611.00041_AdS3_S3_S3_S1.pdf) | the report; also as [Markdown](arXiv_1611.00041_AdS3_S3_S3_S1.md) and [LaTeX](arXiv_1611.00041_AdS3_S3_S3_S1.tex), built from [the source](arXiv_1611.00041_AdS3_S3_S3_S1.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [nr_strings.erl](../../../../comparison/bozhilov/nr_strings.erl) | the program |
| [rules/nr_strings.py](../../../../comparison/bozhilov/rules/nr_strings.py) | where each formula stands in the LaTeX source |
| [string_reductions.lean](../../../../examples/lean/certificates/string_reductions.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1611.00041 > out.txt
diff out.txt docs/reports/strings/arXiv_1611.00041_AdS3_S3_S3_S1/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh string_reductions.lean
```

Result: 36 comparisons; printed form agrees in 27, differs in 9; of 9 corrected forms 9 agree.

The report has the details, in the section "How to reproduce the results".
