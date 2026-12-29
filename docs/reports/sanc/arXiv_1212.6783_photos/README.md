# arXiv:1212.6783

A. B. Arbuzov, R. R. Sadykov, Z. Was. QED Bremsstrahlung in decays of electroweak bosons. (2012). [arXiv:1212.6783](https://arxiv.org/abs/1212.6783)

Compared: photons from the leptons of Z and W bosons, SANC and PHOTOS.

| file | content |
| --- | --- |
| [arXiv_1212.6783_photos.pdf](arXiv_1212.6783_photos.pdf) | the report; also as [Markdown](arXiv_1212.6783_photos.md) and [LaTeX](arXiv_1212.6783_photos.tex), built from [the source](arXiv_1212.6783_photos.src) |
| [photos.md](photos.md) | the output of the program; a copy of [comparison/sanc/results/photos.md](../../../../comparison/sanc/results/photos.md) |
| [photos.escript](../../../../comparison/sanc/photos.escript) | the program |
| [photos_published.erl](../../../../comparison/sanc/photos_published.erl) | the published values |
| [photos.lean](../../../../examples/lean/certificates/photos.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit 80ac5c6:

```sh
rebar3 compile
curl -LO https://lhapdfsets.web.cern.ch/current/cteq6l1.tar.gz
tar xzf cteq6l1.tar.gz
escript comparison/sanc/photos.escript cteq6l1/cteq6l1_0000.dat
escript comparison/sanc/photos.escript cteq6l1/cteq6l1_0000.dat z_mu
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh photos.lean
```

Result: twelve curves read from the figures agree within 0.05 to 0.16 percentage points on average; the energy between soft and hard photons is not printed and inferred; the printed formula for W decays leaves −0.34 % where the text says zero.

The report has the details, in the section "How to reproduce the results".
