# arXiv:hep-th/0412141

T. Sakai, S. Sugimoto. Low energy hadron physics in holographic QCD (2005). [arXiv:hep-th/0412141](https://arxiv.org/abs/hep-th/0412141)

Compared: the model of Sakai and Sugimoto.

| file | content |
| --- | --- |
| [arXiv_hep-th_0412141_sakai_sugimoto.pdf](arXiv_hep-th_0412141_sakai_sugimoto.pdf) | the report; also as [Markdown](arXiv_hep-th_0412141_sakai_sugimoto.md) and [LaTeX](arXiv_hep-th_0412141_sakai_sugimoto.tex), built from [the source](arXiv_hep-th_0412141_sakai_sugimoto.src) |
| [mesons.escript](../../../../comparison/holographic/mesons.escript) | the program |
| [mesons_sakai.md](../../../../comparison/holographic/results/mesons_sakai.md) | its output |
| [holographic_mesons.lean](../../../../examples/lean/certificates/holographic_mesons.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF:

```sh
rebar3 compile
escript comparison/holographic/mesons.escript sakai
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh holographic_mesons.lean
```

The report has the details, in the section "How to reproduce the results".
