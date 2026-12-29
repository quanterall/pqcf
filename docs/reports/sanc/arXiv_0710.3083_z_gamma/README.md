# arXiv:0710.3083

D. Bardin, S. Bondarenko, L. Kalinovskaya, G. Nanava, L. Rumyantsev, W. von Schlippe. Electroweak radiative corrections to the three channels of the process f₁ anti-f₁ Z A → 0. Eur.Phys.J.C54:187-197,2008 (2007). [arXiv:0710.3083](https://arxiv.org/abs/0710.3083)

Compared: f f̄ → Zγ, Z → μ⁻μ⁺γ, e⁻γ → e⁻Z.

| file | content |
| --- | --- |
| [arXiv_0710.3083_z_gamma.pdf](arXiv_0710.3083_z_gamma.pdf) | the report; also as [Markdown](arXiv_0710.3083_z_gamma.md) and [LaTeX](arXiv_0710.3083_z_gamma.tex), built from [the source](arXiv_0710.3083_z_gamma.src) |
| [z_gamma.md](z_gamma.md) | the output of the program; a copy of [comparison/sanc/results/z_gamma.md](../../../../comparison/sanc/results/z_gamma.md) |
| [z_gamma.escript](../../../../comparison/sanc/z_gamma.escript) | the program |
| [z_gamma.lean](../../../../examples/lean/certificates/z_gamma.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit 91f41df:

```sh
rebar3 compile
escript comparison/sanc/z_gamma.escript
escript comparison/sanc/z_gamma.escript compton
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh z_gamma.lean
```

Result: the production of a Z boson and hard photons for muons agree; the paper's corrections of the annihilation are higher, by a hard photon within 1° of the beam.

The report has the details, in the section "How to reproduce the results".
