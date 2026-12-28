# Spiky strings on S³ × S¹ with NS-NS flux

The rigid strings with N arcs of [arXiv:2209.07379](https://arxiv.org/abs/2209.07379), section 4, solved again with the correct sign and range, and with NS-NS flux. It continues the
[comparison of eight papers](../AdS3_S3_S3_S1_mixed_flux/README.md). Everything that belongs to the study is in this folder.

| file | content |
| --- | --- |
| [spiky_strings_AdS3_S3_S3_S1.pdf](spiky_strings_AdS3_S3_S3_S1.pdf) | the report; also as [Markdown](spiky_strings_AdS3_S3_S3_S1.md) and [LaTeX](spiky_strings_AdS3_S3_S3_S1.tex), built from [the source](spiky_strings_AdS3_S3_S3_S1.src) |
| [spiky.erl](spiky.erl) | the program; [check.escript](check.escript) starts it, [run.sh](run.sh) runs it in a container |
| [results.txt](results.txt) | the output: constants and charges of eleven closed strings, and 199 comparisons |
| [formulas.config](formulas.config) | 27 formulas of 2209.07379 and hep-th/0607044, read from the LaTeX sources by [extract.py](extract.py) |
| [spiky_strings.lean](spiky_strings.lean) | the Lean 4 certificate, 15 theorems; [lean.sh](lean.sh) checks it, [lean.txt](lean.txt) is the output |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
STUDY=docs/reports/studies/spiky_strings_AdS3_S3_S3_S1
sh $STUDY/run.sh > out.txt
diff out.txt $STUDY/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh $STUDY/lean.sh
```

Results:

- A sharp spike needs zero winding on S¹. Momentum on S¹ does not round the spikes.
- For given roots and windings, the shape of the string at fixed time is the same for every flux q.
- Without winding of φ₃, sharp spikes need J₂ = 0 for q = 0, but not for q ≠ 0.
- Of 22 formulas of 2209.07379 compared here, 14 agree and 8 differ; the corrected forms agree. The sign error starts in (4.12).
