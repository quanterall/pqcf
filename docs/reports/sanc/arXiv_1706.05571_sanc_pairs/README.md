# arXiv:1706.05571

S. Antropov, A. Arbuzov, R. Sadykov, Z. Was. Extra lepton pair emission corrections to Drell-Yan processes in PHOTOS and SANC. Acta Phys.Polon. B48 (2017) 1469 (2017). [arXiv:1706.05571](https://arxiv.org/abs/1706.05571)

Compared: additional lepton pairs in Z decays, SANC, PHOTOS and KORALW.

| file | content |
| --- | --- |
| [arXiv_1706.05571_sanc_pairs.pdf](arXiv_1706.05571_sanc_pairs.pdf) | the report; also as [Markdown](arXiv_1706.05571_sanc_pairs.md) and [LaTeX](arXiv_1706.05571_sanc_pairs.tex), built from [the source](arXiv_1706.05571_sanc_pairs.src) |
| [sanc_pairs.md](sanc_pairs.md) | the output of the program; a copy of [comparison/sanc/results/sanc_pairs.md](../../../../comparison/sanc/results/sanc_pairs.md) |
| [sanc_pairs.escript](../../../../comparison/sanc/sanc_pairs.escript) | the program |
| [sanc_pairs_published.erl](../../../../comparison/sanc/sanc_pairs_published.erl) | the published values |
| [sanc_pairs.lean](../../../../examples/lean/certificates/sanc_pairs.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit 8b94c94:

```sh
rebar3 compile
curl -LO https://lhapdfsets.web.cern.ch/current/NNPDF23_nlo_as_0119.tar.gz
tar xzf NNPDF23_nlo_as_0119.tar.gz
P=NNPDF23_nlo_as_0119/NNPDF23_nlo_as_0119_0000.dat
escript comparison/sanc/sanc_pairs.escript $P
escript comparison/sanc/sanc_pairs.escript $P spectrum
escript comparison/sanc/sanc_pairs.escript $P soft
escript comparison/sanc/sanc_pairs.escript $P decay 50000
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh sanc_pairs.lean
```

Result: the exact decay into four leptons agrees with KORALW mostly within 1 to 3 % and supports PHOTOS; three of four SANC curves follow from leading logarithms within 1.3 % in the sum, the one for electron pairs from muons is not explained.

The report has the details, in the section "How to reproduce the results".
