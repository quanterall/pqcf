# arXiv:hep-ph/0702115

D. Bardin, S. Bondarenko, L. Kalinovskaya, G. Nanava, L. Rumyantsev. The three channels of the process f₁ anti-f₁ H A → 0 in the SANC framework. Eur.Phys.J.C52:83-92,2007 (2007). [arXiv:hep-ph/0702115](https://arxiv.org/abs/hep-ph/0702115)

Compared: e⁻e⁺ → γH, H → μ⁻μ⁺γ, e⁻γ → e⁻H.

| file | content |
| --- | --- |
| [arXiv_hep-ph_0702115_h_gamma.pdf](arXiv_hep-ph_0702115_h_gamma.pdf) | the report; also as [Markdown](arXiv_hep-ph_0702115_h_gamma.md) and [LaTeX](arXiv_hep-ph_0702115_h_gamma.tex), built from [the source](arXiv_hep-ph_0702115_h_gamma.src) |
| [h_gamma.md](h_gamma.md) | the output of the program; a copy of [comparison/sanc/results/h_gamma.md](../../../../comparison/sanc/results/h_gamma.md) |
| [h_gamma.escript](../../../../comparison/sanc/h_gamma.escript) | the program |
| [h_gamma.lean](../../../../examples/lean/certificates/h_gamma.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit 3403439:

```sh
rebar3 compile
escript comparison/sanc/h_gamma.escript
escript comparison/sanc/h_gamma.escript annihilation
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh h_gamma.lean
```

Result: the printed form factors, the decay and the production agree; the paper's figure of the annihilation does not follow from its formulas, an independent calculation supports PQCF.

The report has the details, in the section "How to reproduce the results".
