# arXiv:2409.09640

S. Bondarenko, A. Issadykov, L. Kalinovskaya, A. Sapronov, D. Seitova. Two-loop QED/QCD corrections for polarized γγ → γγ process in SANCphot (2024). [arXiv:2409.09640](https://arxiv.org/abs/2409.09640)

Compared: γγ → γγ, two loops.

| file | content |
| --- | --- |
| [arXiv_2409.09640_two_loop.pdf](arXiv_2409.09640_two_loop.pdf) | the report; also as [Markdown](arXiv_2409.09640_two_loop.md) and [LaTeX](arXiv_2409.09640_two_loop.tex), built from [the source](arXiv_2409.09640_two_loop.src) |
| [lbl/README.md](../../../../comparison/lbl/README.md) | the comparison in detail, with the numbers |
| [totals.escript](../../../../comparison/lbl/totals.escript) | the program |
| [light_by_light.lean](../../../../examples/lean/certificates/light_by_light.lean) | Lean 4 certificate |
| [light_by_light_two_loop.lean](../../../../examples/lean/certificates/light_by_light_two_loop.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit d7487ac:

```sh
rebar3 compile
escript comparison/lbl/totals.escript aa-two-loop
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh light_by_light.lean light_by_light_two_loop.lean
```

Result: all 18 corrections agree in size and are opposite in sign.

The report has the details, in the section "How to reproduce the results".
