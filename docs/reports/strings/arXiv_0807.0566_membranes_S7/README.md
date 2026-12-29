# arXiv:0807.0566

C. Ahn, P. Bozhilov. Finite-size effects of Membranes on AdS₄ × S⁷. JHEP 0808, 054 (2008). [arXiv:0807.0566](https://arxiv.org/abs/0807.0566)

Compared: finite-size membranes on AdS₄ × S⁷.

| file | content |
| --- | --- |
| [arXiv_0807.0566_membranes_S7.pdf](arXiv_0807.0566_membranes_S7.pdf) | the report; also as [Markdown](arXiv_0807.0566_membranes_S7.md) and [LaTeX](arXiv_0807.0566_membranes_S7.tex), built from [the source](arXiv_0807.0566_membranes_S7.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [magnons_spikes.erl](../../../../comparison/bozhilov/magnons_spikes.erl) | the program |
| [rules/magnons_spikes.py](../../../../comparison/bozhilov/rules/magnons_spikes.py) | where each formula stands in the LaTeX source |
| [magnon_spikes.lean](../../../../examples/lean/certificates/magnon_spikes.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 0807.0566 > out.txt
diff out.txt docs/reports/strings/arXiv_0807.0566_membranes_S7/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh magnon_spikes.lean
```

Result: 114 comparisons; printed form agrees in 98, differs in 16; of 16 corrected forms 16 agree.

The report has the details, in the section "How to reproduce the results".
