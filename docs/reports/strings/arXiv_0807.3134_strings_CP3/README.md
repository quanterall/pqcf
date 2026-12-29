# arXiv:0807.3134

C. Ahn, P. Bozhilov, R. C. Rashkov. Neumann-Rosochatius integrable system for strings on AdS₄ × CP³. JHEP 0809, 017 (2008). [arXiv:0807.3134](https://arxiv.org/abs/0807.3134)

Compared: giant magnons and single spikes on R × CP³.

| file | content |
| --- | --- |
| [arXiv_0807.3134_strings_CP3.pdf](arXiv_0807.3134_strings_CP3.pdf) | the report; also as [Markdown](arXiv_0807.3134_strings_CP3.md) and [LaTeX](arXiv_0807.3134_strings_CP3.tex), built from [the source](arXiv_0807.3134_strings_CP3.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [magnons_spikes.erl](../../../../comparison/bozhilov/magnons_spikes.erl) | the program |
| [rules/magnons_spikes.py](../../../../comparison/bozhilov/rules/magnons_spikes.py) | where each formula stands in the LaTeX source |
| [magnon_spikes.lean](../../../../examples/lean/certificates/magnon_spikes.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 0807.3134 > out.txt
diff out.txt docs/reports/strings/arXiv_0807.3134_strings_CP3/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh magnon_spikes.lean
```

Result: 37 comparisons; printed form agrees in 32, differs in 5; of 6 corrected forms 6 agree.

The report has the details, in the section "How to reproduce the results".
