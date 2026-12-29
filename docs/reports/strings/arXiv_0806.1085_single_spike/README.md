# arXiv:0806.1085

C. Ahn, P. Bozhilov. Finite-size Effects for Single Spike. JHEP 0807, 105 (2008). [arXiv:0806.1085](https://arxiv.org/abs/0806.1085)

Compared: finite-size single spikes and giant magnons on R × S³.

| file | content |
| --- | --- |
| [arXiv_0806.1085_single_spike.pdf](arXiv_0806.1085_single_spike.pdf) | the report; also as [Markdown](arXiv_0806.1085_single_spike.md) and [LaTeX](arXiv_0806.1085_single_spike.tex), built from [the source](arXiv_0806.1085_single_spike.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [magnons_spikes.erl](../../../../comparison/bozhilov/magnons_spikes.erl) | the program |
| [rules/magnons_spikes.py](../../../../comparison/bozhilov/rules/magnons_spikes.py) | where each formula stands in the LaTeX source |
| [magnon_spikes.lean](../../../../examples/lean/certificates/magnon_spikes.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 0806.1085 > out.txt
diff out.txt docs/reports/strings/arXiv_0806.1085_single_spike/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh magnon_spikes.lean
```

Result: 136 comparisons; printed form agrees in 126, differs in 10; of 10 corrected forms 10 agree.

The report has the details, in the section "How to reproduce the results".
