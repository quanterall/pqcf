# arXiv:hep-ph/0212209

A. Andonov, S. Jadach, G. Nanava, Z. Was. Comparison of SANC with KORALZ and PHOTOS. Acta Phys.Polon. B34 (2003) 2665-2672 (2002). [arXiv:hep-ph/0212209](https://arxiv.org/abs/hep-ph/0212209)

Compared: photons in Z, Higgs and W decays, SANC with KORALZ and PHOTOS.

| file | content |
| --- | --- |
| [arXiv_hep-ph_0212209_decay_photons.pdf](arXiv_hep-ph_0212209_decay_photons.pdf) | the report; also as [Markdown](arXiv_hep-ph_0212209_decay_photons.md) and [LaTeX](arXiv_hep-ph_0212209_decay_photons.tex), built from [the source](arXiv_hep-ph_0212209_decay_photons.src) |
| [decay_photon.md](decay_photon.md) | the output of the program; a copy of [comparison/sanc/results/decay_photon.md](../../../../comparison/sanc/results/decay_photon.md) |
| [decay_photon.escript](../../../../comparison/sanc/decay_photon.escript) | the program |
| [decay_photon_published.erl](../../../../comparison/sanc/decay_photon_published.erl) | the published values |
| [decay_photon.lean](../../../../examples/lean/certificates/decay_photon.lean) | Lean 4 certificate |

Run it, in the main folder of PQCF; the report was made at commit 6f1d146:

```sh
rebar3 compile
escript comparison/sanc/decay_photon.escript
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh decay_photon.lean
```

Result: all twelve curves confirmed; for the Higgs boson PHOTOS is exact for massless fermions; for W decays PHOTOS gave a factor of about 1.024 more photons, unexplained.

The report has the details, in the section "How to reproduce the results".
