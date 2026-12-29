# arXiv:2506.09700

A. A. Kampf. Hard bremsstrahlung for the production of prompt photons. arXiv preprint (2025). [arXiv:2506.09700](https://arxiv.org/abs/2506.09700)

Compared: charm pair → gγg.

| file | content |
| --- | --- |
| [arXiv_2506.09700_prompt_photon.pdf](arXiv_2506.09700_prompt_photon.pdf) | the report; also as [Markdown](arXiv_2506.09700_prompt_photon.md) and [LaTeX](arXiv_2506.09700_prompt_photon.tex), built from [the source](arXiv_2506.09700_prompt_photon.src) |
| [prompt.md](prompt.md) | the output of the program; a copy of [comparison/sanc/results/prompt.md](../../../../comparison/sanc/results/prompt.md) |
| [prompt.escript](../../../../comparison/sanc/prompt.escript) | the program |
| [qq_prompt.lean](../../../../examples/lean/certificates/qq_prompt.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit aa185f4:

```sh
rebar3 compile
escript comparison/sanc/prompt.escript
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh qq_prompt.lean
```

Result: all 15 cross sections agree, for polarised and unpolarised quarks.

The report has the details, in the section "How to reproduce the results".
