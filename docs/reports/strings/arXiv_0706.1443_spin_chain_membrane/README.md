# arXiv:0706.1443

P. Bozhilov. Spin chain from membrane and the Neumann-Rosochatius integrable system. Phys. Rev. D76, 106003 (2007). [arXiv:0706.1443](https://arxiv.org/abs/0706.1443)

Compared: the SU(2) spin chain from a membrane on AdS₄ × S⁷.

| file | content |
| --- | --- |
| [arXiv_0706.1443_spin_chain_membrane.pdf](arXiv_0706.1443_spin_chain_membrane.pdf) | the report; also as [Markdown](arXiv_0706.1443_spin_chain_membrane.md) and [LaTeX](arXiv_0706.1443_spin_chain_membrane.tex), built from [the source](arXiv_0706.1443_spin_chain_membrane.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [chains.erl](../../../../comparison/bozhilov/chains.erl) | the program |
| [rules/chains.py](../../../../comparison/bozhilov/rules/chains.py) | where each formula stands in the LaTeX source |
| [spin_chains.lean](../../../../examples/lean/certificates/spin_chains.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 0706.1443 > out.txt
diff out.txt docs/reports/strings/arXiv_0706.1443_spin_chain_membrane/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh spin_chains.lean
```

Result: 47 comparisons; printed form agrees in 46, differs in 1; of 1 corrected forms 1 agree.

The report has the details, in the section "How to reproduce the results".
