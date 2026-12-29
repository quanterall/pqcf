# arXiv:2207.04332

S. Bondarenko, Y. Dydyshka, L. Kalinovskaya, R. Sadykov, V. Yermolchyk. Hadron-hadron collision mode in ReneSANCe-v1.3.0. arXiv preprint (2022). [arXiv:2207.04332](https://arxiv.org/abs/2207.04332)

Compared: W and Z production at the LHC and the Tevatron, ReneSANCe and MCSANC.

| file | content |
| --- | --- |
| [arXiv_2207.04332_renesance_pp.pdf](arXiv_2207.04332_renesance_pp.pdf) | the report; also as [Markdown](arXiv_2207.04332_renesance_pp.md) and [LaTeX](arXiv_2207.04332_renesance_pp.tex), built from [the source](arXiv_2207.04332_renesance_pp.src) |
| [renesance_pp.md](renesance_pp.md) | the output of the program; a copy of [comparison/sanc/results/renesance_pp.md](../../../../comparison/sanc/results/renesance_pp.md) |
| [renesance_pp.escript](../../../../comparison/sanc/renesance_pp.escript) | the program |
| [renesance_pp_published.erl](../../../../comparison/sanc/renesance_pp_published.erl) | the published values |
| [lepton_names.escript](../../../../comparison/sanc/lepton_names.escript) | the program |
| [renesance_pp.lean](../../../../examples/lean/certificates/renesance_pp.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit 58ca720:

```sh
rebar3 compile
escript comparison/sanc/renesance_pp.escript \
    CT14nlo/CT14nlo_0000.dat \
    CT14qed_inc_proton/CT14qed_inc_proton_0000.dat
    CT14qed_inc_proton/CT14qed_inc_proton_0000.dat photons
escript comparison/sanc/lepton_names.escript CT14nlo/CT14nlo_0000.dat
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh renesance_pp.lean
```

Result: the complete electroweak corrections agree within 0.03 percentage points and the QCD corrections within 0.2; 22 curves agree, two of them only if the labels of the two leptons are exchanged in the paper's figures; the part of W production with a photon and a quark is 3 to 4 % different.

The report has the details, in the section "How to reproduce the results".
