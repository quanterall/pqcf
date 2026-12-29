# arXiv:1411.6845

D. Bardin, L. Kalinovskaya, E. Uglov, W. von Schlippe. J functions for the process ud→WA. arXiv preprint (2014). [arXiv:1411.6845](https://arxiv.org/abs/1411.6845)

Compared: box functions of quarks → Wγ.

| file | content |
| --- | --- |
| [arXiv_1411.6845_J_functions.pdf](arXiv_1411.6845_J_functions.pdf) | the report; also as [Markdown](arXiv_1411.6845_J_functions.md) and [LaTeX](arXiv_1411.6845_J_functions.tex), built from [the source](arXiv_1411.6845_J_functions.src) |
| [jfun.md](jfun.md) | the output of the program; a copy of [comparison/sanc/results/jfun.md](../../../../comparison/sanc/results/jfun.md) |
| [jfun.escript](../../../../comparison/sanc/jfun.escript) | the program |
| [jfun.lean](../../../../examples/lean/certificates/jfun.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit 74d5b53:

```sh
rebar3 compile
escript comparison/sanc/jfun.escript
escript comparison/sanc/jfun.escript 10
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh jfun.lean
```

Result: all 30 numbers confirmed, SANC to 10 digits or better; one sign and the row labels of one table corrected.

The report has the details, in the section "How to reproduce the results".
