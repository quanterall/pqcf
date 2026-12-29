# arXiv:2312.14766

A. B. Arbuzov, S. G. Bondarenko, I. R. Boyko and others. SANC Monte Carlo programs for small-angle Bhabha scattering. arXiv preprint (2023). [arXiv:2312.14766](https://arxiv.org/abs/2312.14766)

Compared: small-angle Bhabha scattering.

| file | content |
| --- | --- |
| [arXiv_2312.14766_small_angle_Bhabha.pdf](arXiv_2312.14766_small_angle_Bhabha.pdf) | the report; also as [Markdown](arXiv_2312.14766_small_angle_Bhabha.md) and [LaTeX](arXiv_2312.14766_small_angle_Bhabha.tex), built from [the source](arXiv_2312.14766_small_angle_Bhabha.src) |
| [sabs.md](sabs.md) | the output of the program; a copy of [comparison/sanc/results/sabs.md](../../../../comparison/sanc/results/sabs.md) |
| [sabs.escript](../../../../comparison/sanc/sabs.escript) | the program |
| [ee_sabs.lean](../../../../examples/lean/certificates/ee_sabs.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit d07a73e:

```sh
rebar3 compile
escript comparison/sanc/sabs.escript
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh ee_sabs.lean
```

Result: agrees with BHLUMI; ReneSANCe up to 0.05 % lower; 0.65·10⁻⁴ of the events have a lepton below 10 mrad, as published; the lowest order at the Z pole differs by 0.015 %.

The report has the details, in the section "How to reproduce the results".
