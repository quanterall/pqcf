# arXiv:0711.1524

P. Bozhilov. Integrable systems from membranes on AdS₄ × S⁷. Fortsch. Phys. 56, 373 (2008). [arXiv:0711.1524](https://arxiv.org/abs/0711.1524)

Compared: Neumann-Rosochatius system and SU(2) spin chain from membranes.

| file | content |
| --- | --- |
| [arXiv_0711.1524_integrable_membranes.pdf](arXiv_0711.1524_integrable_membranes.pdf) | the report; also as [Markdown](arXiv_0711.1524_integrable_membranes.md) and [LaTeX](arXiv_0711.1524_integrable_membranes.tex), built from [the source](arXiv_0711.1524_integrable_membranes.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [chains.erl](../../../../comparison/bozhilov/chains.erl) | the program |
| [rules/chains.py](../../../../comparison/bozhilov/rules/chains.py) | where each formula stands in the LaTeX source |
| [spin_chains.lean](../../../../examples/lean/certificates/spin_chains.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 0711.1524 > out.txt
diff out.txt docs/reports/strings/arXiv_0711.1524_integrable_membranes/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh spin_chains.lean
```

Result: 15 comparisons; printed form agrees in 15, differs in 0; of 0 corrected forms 0 agree.

The report has the details, in the section "How to reproduce the results".
