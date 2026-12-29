# arXiv:2401.13402

S. Bondarenko, Ya. Dydyshka, L. Kalinovskaya, R. Sadykov, V. Yermolchyk. One-loop electroweak radiative corrections to polarized e⁺e⁻ → ZZ process (2024). [arXiv:2401.13402](https://arxiv.org/abs/2401.13402)

Compared: e⁺e⁻ → ZZ.

| file | content |
| --- | --- |
| [arXiv_2401.13402_ZZ.pdf](arXiv_2401.13402_ZZ.pdf) | the report; also as [Markdown](arXiv_2401.13402_ZZ.md) and [LaTeX](arXiv_2401.13402_ZZ.tex), built from [the source](arXiv_2401.13402_ZZ.src) |
| [hard_z_z.txt](hard_z_z.txt) | the output of the program; a copy of [docs/reports/sanc/data/hard_z_z.txt](../../../../docs/reports/sanc/data/hard_z_z.txt) |
| [qed_z_z.txt](qed_z_z.txt) | the output of the program; a copy of [docs/reports/sanc/data/qed_z_z.txt](../../../../docs/reports/sanc/data/qed_z_z.txt) |
| [ee/README.md](../../../../comparison/ee/README.md) | the comparison in detail, with the numbers |
| [born.escript](../../../../comparison/ee/born.escript) | the program |
| [born.config](../../../../comparison/ee/born.config) | the published values |
| [hard.escript](../../../../comparison/ee/hard.escript) | the program |
| [qed.escript](../../../../comparison/ee/qed.escript) | the program |
| [weak.escript](../../../../comparison/ee/weak.escript) | the program |
| [ee_born.lean](../../../../examples/lean/certificates/ee_born.lean) | Lean 4 certificate |
| [ee_hard.lean](../../../../examples/lean/certificates/ee_hard.lean) | Lean 4 certificate |
| [ee_qed.lean](../../../../examples/lean/certificates/ee_qed.lean) | Lean 4 certificate |
| [ee_weak_zz.lean](../../../../examples/lean/certificates/ee_weak_zz.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit d7487ac:

```sh
rebar3 compile
escript comparison/ee/born.escript all | grep 2401.13402
escript comparison/ee/hard.escript z_z 40000 1
escript comparison/ee/qed.escript z_z 200000 1
escript comparison/ee/weak.escript | grep -A 7 "Z Z"
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh ee_born.lean ee_hard.lean ee_qed.lean ee_weak_zz.lean
```

Result: all parts agree; one misplaced decimal point.

The report has the details, in the section "How to reproduce the results".
