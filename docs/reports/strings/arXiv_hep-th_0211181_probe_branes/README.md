# arXiv:hep-th/0211181

P. Bozhilov. Probe Branes Dynamics: Exact Solutions in General Backgrounds. Nucl.Phys. B656 (2003) 199-225. [arXiv:hep-th/0211181](https://arxiv.org/abs/hep-th/0211181)

Compared: probe p-branes and D-branes in general backgrounds.

| file | content |
| --- | --- |
| [arXiv_hep-th_0211181_probe_branes.pdf](arXiv_hep-th_0211181_probe_branes.pdf) | the report; also as [Markdown](arXiv_hep-th_0211181_probe_branes.md) and [LaTeX](arXiv_hep-th_0211181_probe_branes.tex), built from [the source](arXiv_hep-th_0211181_probe_branes.src) |
| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |
| [results.txt](results.txt) | the output of the program |
| [probe_branes.erl](../../../../comparison/bozhilov/probe_branes.erl) | the program |
| [rules/probe_branes.py](../../../../comparison/bozhilov/rules/probe_branes.py) | where each formula stands in the LaTeX source |
| [probe_branes.lean](../../../../examples/lean/certificates/probe_branes.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0211181 > out.txt
diff out.txt docs/reports/strings/arXiv_hep-th_0211181_probe_branes/results.txt        # only the time may differ
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh probe_branes.lean
```

Result: 116 comparisons; printed form agrees in 112, differs in 4; of 4 corrected forms 4 agree.

The report has the details, in the section "How to reproduce the results".
