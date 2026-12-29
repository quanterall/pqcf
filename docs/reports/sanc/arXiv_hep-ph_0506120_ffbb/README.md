# arXiv:hep-ph/0506120

D. Bardin, S. Bondarenko, L. Kalinovskaya, G. Nanava, L. Rumyantsev, W. von Schlippe. SANCnews: Sector ffbb. Comput.Phys.Commun.177:738-756,2007 (2005). [arXiv:hep-ph/0506120](https://arxiv.org/abs/hep-ph/0506120)

Compared: e⁻e⁺ → ZH and H → f f̄ Z.

| file | content |
| --- | --- |
| [arXiv_hep-ph_0506120_ffbb.pdf](arXiv_hep-ph_0506120_ffbb.pdf) | the report; also as [Markdown](arXiv_hep-ph_0506120_ffbb.md) and [LaTeX](arXiv_hep-ph_0506120_ffbb.tex), built from [the source](arXiv_hep-ph_0506120_ffbb.src) |
| [ffbb.md](ffbb.md) | the output of the program; a copy of [comparison/sanc/results/ffbb.md](../../../../comparison/sanc/results/ffbb.md) |
| [ffbb.escript](../../../../comparison/sanc/ffbb.escript) | the program |
| [h_ffz.lean](../../../../examples/lean/certificates/h_ffz.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit c21d60d:

```sh
rebar3 compile
escript comparison/sanc/ffbb.escript
escript comparison/sanc/ffbb.escript decay
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh h_ffz.lean
```

Result: one-loop corrections agree to five digits and hard photons within 7·10⁻⁵ or the Monte Carlo errors; two inputs inferred; two misprinted numbers and two slips in formulas; resonance curves below the ZZ threshold not reproduced.

The report has the details, in the section "How to reproduce the results".
