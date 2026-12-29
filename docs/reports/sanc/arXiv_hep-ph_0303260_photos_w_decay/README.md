# arXiv:hep-ph/0303260

G. Nanava, Z. Was. How to use SANC to improve the PHOTOS Monte Carlo simulation of bremsstrahlung in leptonic W-Boson decays. Acta Phys.Polon. B34 (2003) 4561-4570 (2003). [arXiv:hep-ph/0303260](https://arxiv.org/abs/hep-ph/0303260)

Compared: the correction of PHOTOS for W decays.

| file | content |
| --- | --- |
| [arXiv_hep-ph_0303260_photos_w_decay.pdf](arXiv_hep-ph_0303260_photos_w_decay.pdf) | the report; also as [Markdown](arXiv_hep-ph_0303260_photos_w_decay.md) and [LaTeX](arXiv_hep-ph_0303260_photos_w_decay.tex), built from [the source](arXiv_hep-ph_0303260_photos_w_decay.src) |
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

Result: the amplitude, its parts and the correction weight are confirmed; the curves with PHOTOS agree up to the same factor of about 1.024.

The report has the details, in the section "How to reproduce the results".
