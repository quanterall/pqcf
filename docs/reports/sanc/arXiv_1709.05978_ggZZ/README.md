# arXiv:1709.05978

D. Bardin, S. Bondarenko, P. Christova, L. Kalinovskaya, W. von Schlippe, E. Uglov. SANC: the process γγ → ZZ (2017). [arXiv:1709.05978](https://arxiv.org/abs/1709.05978)

Compared: γγ → ZZ.

| file | content |
| --- | --- |
| [arXiv_1709.05978_ggZZ.pdf](arXiv_1709.05978_ggZZ.pdf) | the report; also as [Markdown](arXiv_1709.05978_ggZZ.md) and [LaTeX](arXiv_1709.05978_ggZZ.tex), built from [the source](arXiv_1709.05978_ggZZ.src) |
| [lbl/README.md](../../../../comparison/lbl/README.md) | the comparison in detail, with the numbers |
| [components.escript](../../../../comparison/lbl/components.escript) | the program |
| [curves.config](../../../../comparison/lbl/curves.config) | the published values |
| [light_by_light_zz.lean](../../../../examples/lean/certificates/light_by_light_zz.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit d7487ac:

```sh
rebar3 compile
escript comparison/lbl/components.escript | grep sanc_zz
escript comparison/lbl/components.escript points | grep sanc_zz
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh light_by_light_zz.lean
```

Result: 4 curves agree to about 1 % or better; the printed flux factors are those of γZ.

The report has the details, in the section "How to reproduce the results".
