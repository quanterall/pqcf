# arXiv:1212.3105

D. Bardin, L. Kalinovskaya, E. Uglov. Zγγγ → 0 processes in SANC (2012). [arXiv:1212.3105](https://arxiv.org/abs/1212.3105)

Compared: γγ → γZ.

| file | content |
| --- | --- |
| [arXiv_1212.3105_Zggg.pdf](arXiv_1212.3105_Zggg.pdf) | the report; also as [Markdown](arXiv_1212.3105_Zggg.md) and [LaTeX](arXiv_1212.3105_Zggg.tex), built from [the source](arXiv_1212.3105_Zggg.src) |
| [lbl/README.md](../../../../comparison/lbl/README.md) | the comparison in detail, with the numbers |
| [components.escript](../../../../comparison/lbl/components.escript) | the program |
| [curves.config](../../../../comparison/lbl/curves.config) | the published values |
| [light_by_light_z.lean](../../../../examples/lean/certificates/light_by_light_z.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit d7487ac:

```sh
rebar3 compile
escript comparison/lbl/components.escript | grep sanc_az
escript comparison/lbl/components.escript points | grep sanc_az
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh light_by_light_z.lean
```

Result: 11 curves agree to about 1 % or better.

The report has the details, in the section "How to reproduce the results".
