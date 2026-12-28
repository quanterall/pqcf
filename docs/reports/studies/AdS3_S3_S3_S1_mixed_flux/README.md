# Strings in AdS₃ × S³ × S³ × S¹ with mixed flux: eight papers compared

A study on the subject of [arXiv:1611.00041](https://arxiv.org/abs/1611.00041). Its formulas are compared with those of seven other papers, recomputed in PQCF and checked with Lean 4.
Everything that belongs to the study is in this folder.

| file | content |
| --- | --- |
| [AdS3_S3_S3_S1_mixed_flux.pdf](AdS3_S3_S3_S1_mixed_flux.pdf) | the report; also as [Markdown](AdS3_S3_S3_S1_mixed_flux.md) and [LaTeX](AdS3_S3_S3_S1_mixed_flux.tex), built from [the source](AdS3_S3_S3_S1_mixed_flux.src) |
| [formulas.config](formulas.config) | 74 formulas of six papers: name, LaTeX, and the expression that is computed. Those of 1611.00041 and 1404.7644 are in the folders of their [own reports](../../strings/README.md) |
| [extract.py](extract.py) | where each formula stands in the LaTeX sources |
| [study.erl](study.erl) | the program; [check.escript](check.escript) starts it, [run.sh](run.sh) runs it in a container |
| [results.txt](results.txt) | the output of the program |
| [mixed_flux.lean](mixed_flux.lean) | the Lean 4 certificate, 15 theorems; [lean.sh](lean.sh) checks it, [lean.txt](lean.txt) is the output |

The program uses the arithmetic and the finite-size solution of [comparison/bozhilov](../../../../comparison/bozhilov) (`bz.erl`, `nr_strings.erl`).

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
STUDY=docs/reports/studies/AdS3_S3_S3_S1_mixed_flux
sh $STUDY/run.sh > out.txt
diff out.txt $STUDY/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh $STUDY/lean.sh
```

Result: 119 comparisons, 99 printed forms agree, 20 differ; all 20 corrected forms agree.

| paper | comparisons | agree | what differs |
| --- | --- | --- | --- |
| [1611.00041](https://arxiv.org/abs/1611.00041) | 10 | 7 | the B-field on both spheres; with it there is no giant magnon |
| [1506.00218](https://arxiv.org/abs/1506.00218) | 6 | 4 | the B-field (2.5) on both spheres: cos²ϕ, sin²ϕ belong in the denominators |
| [2209.07379](https://arxiv.org/abs/2209.07379) | 20 | 11 | the B-field (2.11); (3.6), (3.27); a sign in (4.22), (4.25), (4.27) |
| [1405.6087](https://arxiv.org/abs/1405.6087) | 17 | 11 | the parameters δ (8.12) and φ (8.13); the energy (8.14) is right |
| [1901.00530](https://arxiv.org/abs/1901.00530) | 29 | 29 | |
| [1311.1794](https://arxiv.org/abs/1311.1794) | 11 | 11 | |
| [1502.05203](https://arxiv.org/abs/1502.05203) | 19 | 19 | |
| [1404.7644](https://arxiv.org/abs/1404.7644) | 5 | 5 | |
| the formula of this study | 2 | 2 | |
