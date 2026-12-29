# arXiv:2211.11467

S. Bondarenko, Ya. Dydyshka, L. Kalinovskaya, A. Kampf, L. Rumyantsev, R. Sadykov, V. Yermolchyk. One-loop radiative corrections to photon-pair production in polarized positron-electron annihilation. Phys. Rev. D 107, 073003 (2023). [arXiv:2211.11467](https://arxiv.org/abs/2211.11467)

Compared: e⁺e⁻ → γγ.

| file | content |
| --- | --- |
| [arXiv_2211.11467_photon_pairs.pdf](arXiv_2211.11467_photon_pairs.pdf) | the report; also as [Markdown](arXiv_2211.11467_photon_pairs.md) and [LaTeX](arXiv_2211.11467_photon_pairs.tex), built from [the source](arXiv_2211.11467_photon_pairs.src) |
| [hard_gamma_gamma.txt](hard_gamma_gamma.txt) | the output of the program; a copy of [docs/reports/sanc/data/hard_gamma_gamma.txt](../../../../docs/reports/sanc/data/hard_gamma_gamma.txt) |
| [qed_gamma_gamma.txt](qed_gamma_gamma.txt) | the output of the program; a copy of [docs/reports/sanc/data/qed_gamma_gamma.txt](../../../../docs/reports/sanc/data/qed_gamma_gamma.txt) |
| [ee/README.md](../../../../comparison/ee/README.md) | the comparison in detail, with the numbers |
| [born.escript](../../../../comparison/ee/born.escript) | the program |
| [born.config](../../../../comparison/ee/born.config) | the published values |
| [hard.escript](../../../../comparison/ee/hard.escript) | the program |
| [qed.escript](../../../../comparison/ee/qed.escript) | the program |
| [weak.escript](../../../../comparison/ee/weak.escript) | the program |
| [ee_born.lean](../../../../examples/lean/certificates/ee_born.lean) | Lean 4 certificate |
| [ee_hard.lean](../../../../examples/lean/certificates/ee_hard.lean) | Lean 4 certificate |
| [ee_qed.lean](../../../../examples/lean/certificates/ee_qed.lean) | Lean 4 certificate |
| [ee_weak.lean](../../../../examples/lean/certificates/ee_weak.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit d7487ac:

```sh
rebar3 compile
escript comparison/ee/born.escript all | grep 2211.11467
escript comparison/ee/hard.escript gamma_gamma 4000000 1
escript comparison/ee/qed.escript gamma_gamma 4000000 1
escript comparison/ee/weak.escript | head -12
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh ee_born.lean ee_hard.lean ee_qed.lean ee_weak.lean
```

Result: agrees without polarisation, except one QED value by 0.08 %; the polarised weak corrections differ, open.

The report has the details, in the section "How to reproduce the results".
