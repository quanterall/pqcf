# arXiv:2111.11490

S. Bondarenko, Ya. Dydyshka, L. Kalinovskaya, L. Rumyantsev, R. Sadykov, V. Yermolchyk. One-loop electroweak radiative corrections to polarized e⁺e⁻ → γZ process (2021). [arXiv:2111.11490](https://arxiv.org/abs/2111.11490)

Compared: e⁺e⁻ → γZ.

| file | content |
| --- | --- |
| [arXiv_2111.11490_gammaZ.pdf](arXiv_2111.11490_gammaZ.pdf) | the report; also as [Markdown](arXiv_2111.11490_gammaZ.md) and [LaTeX](arXiv_2111.11490_gammaZ.tex), built from [the source](arXiv_2111.11490_gammaZ.src) |
| [hard_gamma_z.txt](hard_gamma_z.txt) | the output of the program; a copy of [docs/reports/sanc/data/hard_gamma_z.txt](../../../../docs/reports/sanc/data/hard_gamma_z.txt) |
| [qed_gamma_z.txt](qed_gamma_z.txt) | the output of the program; a copy of [docs/reports/sanc/data/qed_gamma_z.txt](../../../../docs/reports/sanc/data/qed_gamma_z.txt) |
| [ee/README.md](../../../../comparison/ee/README.md) | the comparison in detail, with the numbers |
| [born.escript](../../../../comparison/ee/born.escript) | the program |
| [born.config](../../../../comparison/ee/born.config) | the published values |
| [hard.escript](../../../../comparison/ee/hard.escript) | the program |
| [qed.escript](../../../../comparison/ee/qed.escript) | the program |
| [weak.escript](../../../../comparison/ee/weak.escript) | the program |
| [ee_born.lean](../../../../examples/lean/certificates/ee_born.lean) | Lean 4 certificate |
| [ee_hard.lean](../../../../examples/lean/certificates/ee_hard.lean) | Lean 4 certificate |
| [ee_qed.lean](../../../../examples/lean/certificates/ee_qed.lean) | Lean 4 certificate |
| [ee_weak_gz.lean](../../../../examples/lean/certificates/ee_weak_gz.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit d7487ac:

```sh
rebar3 compile
escript comparison/ee/born.escript all | grep 2111.11490
escript comparison/ee/hard.escript gamma_z 200000 1
escript comparison/ee/qed.escript gamma_z 4000000 1
escript comparison/ee/weak.escript | grep -A 7 "gamma Z"
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh ee_born.lean ee_hard.lean ee_qed.lean ee_weak_gz.lean
```

Result: lowest order, QED and weak corrections agree; one small hard-photon value in doubt.

The report has the details, in the section "How to reproduce the results".
