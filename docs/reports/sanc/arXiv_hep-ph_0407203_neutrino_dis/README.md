# arXiv:hep-ph/0407203

A. B. Arbuzov, D. Y. Bardin, L. V. Kalinovskaya. Radiative Corrections to Neutrino Deep Inelastic Scattering Revisited. JHEP 0506, 078 (2005). [arXiv:hep-ph/0407203](https://arxiv.org/abs/hep-ph/0407203)

Compared: neutrino deep inelastic scattering.

| file | content |
| --- | --- |
| [arXiv_hep-ph_0407203_neutrino_dis.pdf](arXiv_hep-ph_0407203_neutrino_dis.pdf) | the report; also as [Markdown](arXiv_hep-ph_0407203_neutrino_dis.md) and [LaTeX](arXiv_hep-ph_0407203_neutrino_dis.tex), built from [the source](arXiv_hep-ph_0407203_neutrino_dis.src) |
| [nu_dis.md](nu_dis.md) | the output of the program; a copy of [comparison/sanc/results/nu_dis.md](../../../../comparison/sanc/results/nu_dis.md) |
| [nu_dis.escript](../../../../comparison/sanc/nu_dis.escript) | the program |
| [nu_dis.lean](../../../../examples/lean/certificates/nu_dis.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit cc3b622:

```sh
rebar3 compile
escript comparison/sanc/nu_dis.escript
escript comparison/sanc/nu_dis.escript sums
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh nu_dis.lean
```

Result: the four final formulas agree with diagrams; one virtual part and one second-order logarithm are misprinted; sign of the α(0) shift in table 1 differs.

The report has the details, in the section "How to reproduce the results".
