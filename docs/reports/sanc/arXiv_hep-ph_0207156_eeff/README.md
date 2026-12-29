# arXiv:hep-ph/0207156

A. Andonov, D. Bardin, S. Bondarenko, P. Christova, L. Kalinovskaya, G. Nanava. Update of one-loop corrections for e⁺e⁻ → f anti-f, first run of SANC system. Phys.Part.Nucl.34:577-618,2003; Fiz.Elem.Chast.Atom.Yadra 34:1125-1195,2003 (2002). [arXiv:hep-ph/0207156](https://arxiv.org/abs/hep-ph/0207156)

Compared: e⁻e⁺ → f f̄ with all masses.

| file | content |
| --- | --- |
| [arXiv_hep-ph_0207156_eeff.pdf](arXiv_hep-ph_0207156_eeff.pdf) | the report; also as [Markdown](arXiv_hep-ph_0207156_eeff.md) and [LaTeX](arXiv_hep-ph_0207156_eeff.tex), built from [the source](arXiv_hep-ph_0207156_eeff.src) |
| [eeff.md](eeff.md) | the output of the program; a copy of [comparison/sanc/results/eeff.md](../../../../comparison/sanc/results/eeff.md) |
| [eeff.escript](../../../../comparison/sanc/eeff.escript) | the program |
| [eeff_published.erl](../../../../comparison/sanc/eeff_published.erl) | the published values |
| [ee_ff.lean](../../../../examples/lean/certificates/ee_ff.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit e75e5a2:

```sh
rebar3 compile
escript comparison/sanc/eeff.escript
escript comparison/sanc/eeff.escript cross_sections
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh ee_ff.lean
```

Result: cross sections of top quark pairs agree to seven or eight digits, improved Born cross sections within the rounding; a few signs in the table of form factors are misprinted; a constant imaginary part at 400 GeV is not explained.

The report has the details, in the section "How to reproduce the results".
