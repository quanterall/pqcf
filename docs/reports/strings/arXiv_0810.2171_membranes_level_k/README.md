# arXiv:0810.2171

C. Ahn, P. Bozhilov. M2-brane Perspective on N=6 Super Chern-Simons Theory at Level k. JHEP 0812, 049 (2008). [arXiv:0810.2171](https://arxiv.org/abs/0810.2171)

Compared: membranes on AdS₄ × S⁷/Z_k.

| file | content |
| --- | --- |
| [arXiv_0810.2171_membranes_level_k.pdf](arXiv_0810.2171_membranes_level_k.pdf) | the report; also as [Markdown](arXiv_0810.2171_membranes_level_k.md) and [LaTeX](arXiv_0810.2171_membranes_level_k.tex), built from [the source](arXiv_0810.2171_membranes_level_k.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [magnons_spikes.erl](../../../../comparison/bozhilov/magnons_spikes.erl) | the program |
| [rules/magnons_spikes.py](../../../../comparison/bozhilov/rules/magnons_spikes.py) | where each formula stands in the LaTeX source |
| [magnon_spikes.lean](../../../../examples/lean/certificates/magnon_spikes.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 0810.2171 > out.txt
diff out.txt docs/reports/strings/arXiv_0810.2171_membranes_level_k/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh magnon_spikes.lean
```

Result: 41 comparisons; printed form agrees in 37, differs in 4; of 4 corrected forms 4 agree.

The report has the details, in the section "How to reproduce the results".
