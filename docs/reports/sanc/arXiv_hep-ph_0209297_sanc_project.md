# The SANC project in 2002: propagators and helicity amplitudes of the decays H, Z, W → f anti-f checked

Quanterall · 2026-12-29  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

The paper of 2002 that introduces the SANC system describes its plan and its method and contains few formulas and no results for processes. We check what can be checked with PQCF, an open library in Erlang and Rust. The propagators of the photon, Z and W boson in a general gauge are right; this is proved with Lean 4. The three printed amplitudes for the decay of a Z boson into two fermions agree with a calculation from the covariant form to 13 digits, for four fermion masses and with three form factors. They give the lowest-order widths of our library. The numbers of independent amplitudes for the decays of H, Z and W bosons, 1, 3 and 4, are also confirmed.

**Keywords:** SANC, CalcPHEP, helicity amplitudes, form factors, Z decay, gauge, PQCF, Lean 4, reproduction

## 1. Introduction

SANC is a system for one-loop calculations of processes at colliders. The paper [1] presents its plan, after an earlier one under the name CalcPHEP [2]. The system later became the source of many results; it is described in full in [3]. We have recalculated a number of its later papers. This report covers the first one, which gives the method.

## 2. What is compared

- **Compared**: the propagators in the general gauge, the three helicity amplitudes of Z → f anti-f, and the numbers of form factors and independent amplitudes.
- **Not compared**: the agreement with other programs that the paper reports only as a number of digits, for example with ZFITTER [4], FeynArts and topfit [5, 6]; the paper prints no values. The structure of the computer system and its programs in FORM [7] are outside this report.

## 3. Method

### Amplitudes

The paper writes the amplitude of a decay as a sum of a few structures of Dirac matrices, each with a form factor. For the Z boson these are F_L, F_Q and F_D. The last belongs to the difference of the momenta of the two fermions. We put explicit spinors for both fermions and the polarization of the boson into this form. The boson is at rest, and the fermion moves along the axis on which the spin of the boson is measured. The mass of the fermion is kept.

The paper uses a metric with imaginary time components. The sign between F_D and the other two form factors depends on this. We fix the sign by comparison with the printed amplitudes, so this sign is not tested. The size of the term is tested.

### Counting

Each form factor in turn is set to one. This gives a table of all amplitudes, and its rank is the number of independent ones.

## 4. Results

### Amplitudes of the Z boson

**Amplitudes in GeV and units of g/(2 cos θ), for F_L = 1.1, F_Q = 0.7 and F_D = 0.0003 GeV⁻². The helicities are those of the Z boson, the fermion and the antifermion.**

| fermion | helicities | printed | from the covariant form |
|---|---|---|---|
| tau | 0++ | −3.065215 | −3.065215 |
| tau | 0−− | −3.065215 | 3.065215 |
| tau | ++− | 39.953087 | −39.953087 |
| tau | −−+ | −101.792339 | −101.792339 |
| c quark | 0++ | 2.898385 | 2.898385 |
| c quark | 0−− | 2.898385 | −2.898385 |
| c quark | ++− | −26.632926 | 26.632926 |
| c quark | −−+ | 115.143499 | 115.143499 |
| b quark | 0++ | −9.997725 | −9.997725 |
| b quark | 0−− | −9.997725 | 9.997725 |
| b quark | ++− | 12.957801 | −12.957801 |
| b quark | −−+ | −128.139695 | −128.139695 |
| heavy, 40 GeV | 0++ | 38.944276 | 38.944276 |
| heavy, 40 GeV | 0−− | 38.944276 | −38.944276 |
| heavy, 40 GeV | ++− | 10.217313 | −10.217313 |
| heavy, 40 GeV | −−+ | 78.293260 | 78.293260 |

All sizes agree to 13 digits. The signs in some rows are different. They depend on the choice of the phases of the spinors, and only the squares enter the decay rate, because each row belongs to a different final state or spin.

### Widths

**Widths of the Z boson at the lowest order, from the printed amplitudes and from the library. The library does not have the channels with a dash.**

| fermion | from the amplitudes, MeV | pq_z_ff, MeV |
|---|---|---|
| neutrino | 160.7382 | – |
| muon | 81.4059 | 81.4059 |
| tau | 81.2235 | 81.2235 |
| c quark | 281.0640 | – |
| b quark | 356.9489 | 356.9489 |

With the form factors F_L = F_Q = 1 and F_D = 0 the squares of the printed amplitudes add up to the known formula v²(1 + 2m²/M²) + a²β², with v = a + δ. Lean 4 proves this for all masses. The widths with one-loop corrections, which the system calculated at that time, are compared in our report on [3].

### Number of amplitudes

**Form factors and amplitudes for each decay.**

| decay | form factors | amplitudes that are not zero | independent | printed |
|---|---|---|---|---|
| H -> f f | 1 | 2 | 1 | 1 |
| Z -> f f | 3 | 4 | 3 | 3 |
| W -> u d | 4 | 4 | 4 | 4 |

The number of form factors is always the number of independent amplitudes, as the paper says. For the Z boson two of the four amplitudes are equal up to the sign, 0++ and 0−−. Lean 4 also proves that the three amplitudes determine the three form factors, if the couplings and the mass and velocity of the fermion are not zero.

The other two numbers in the paper can be found by counting. Four fermions with two helicities each give 16 amplitudes. For e⁺e⁻ → t anti-t without the electron's mass the two electrons have opposite helicities, which leaves 8; the amplitudes with equal helicities of the top quarks are equal in pairs, which leaves 6. The cross sections of this process [8, 9, 10] are the subject of another report.

### Propagators

The paper gives the propagators of the photon, Z and W boson with one gauge parameter ξ for each. Lean 4 proves that each is the inverse of the operator of the free field in that gauge, for all momenta and all ξ except zero. It also proves that the part with ξ is a difference of two poles, one at the mass M of the boson and one at ξM. The second belongs to the unphysical fields and must cancel in a physical result.

## 5. How the calculation is checked

- The amplitudes are calculated in two ways, from the printed formulas and from spinors, for fermions of 1.5, 1.8, 4.7 and 40 GeV.
- The widths from the amplitudes and those of the library come from different formulas.
- Lean 4, a proof assistant [11], checks six statements [12]: three on the propagators and three on the amplitudes. The amplitudes from spinors are compared numerically and not certified.

## 6. Limitations

- The paper has no numbers for processes, so this report confirms formulas and not results of the program.
- The sign of the term with F_D is taken from the paper.
- The program of the SANC group was not run.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 7. How to reproduce the results

### What you need

A Linux machine with git, Erlang/OTP 27 and rebar3. Rust, SANC and other programs are not needed for this comparison.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout b906ea1
rebar3 compile
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers. Without Rust, the compiler prints a note that some functions are not available; this comparison does not use them.

### Input parameters

**Input.**

| quantity | value |
|---|---|
| mass of the Z and W boson | 91.1867 GeV, 80.4514958 GeV |
| fine-structure constant | 1/137.03599976 |
| mass of μ, τ, c, b | 0.10565839 GeV, 1.77705 GeV, 1.5 GeV, 4.7 GeV |
| heavy fermion | 40 GeV with the charges of an up quark |
| W decay, for the counting | masses 40 GeV and 4.7 GeV |

### The commands

**All tables of this report**

```sh
escript comparison/sanc/sanc_project.escript
```

This takes about a second. No random numbers are used. The stored output is the file results/sanc_project.md in the folder of the script.

### One result in one command

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  #{born := B} = pq_z_ff:weak(#{f => b}),
  io:format("~.4f MeV~n", [1000 * B]), halt().'
```

This prints

```sh
356.9489 MeV
```

This is the lowest-order width of Z → b anti-b. The options of the function are f (the fermion), mw, mz, mh, the masses of the fermions and alpha.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    sanc_project.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script and the stored output are in the folder comparison/sanc [13].

## 8. Conclusion

The formulas of the first SANC paper are correct: the propagators in a general gauge, the amplitudes of Z → f anti-f with all three form factors, and the numbers of independent amplitudes. The paper contains no results for processes to compare; those of the later papers are in our other reports.

## References

[1] A. Andonov, D. Bardin, S. Bondarenko and others. Project SANC (former CalcPHEP): Support of Analytic and Numeric calculations for experiments at Colliders. (2002). <https://arxiv.org/abs/hep-ph/0209297>

[2] D. Bardin, G. Passarino, L. Kalinovskaya and others. Project 'CalcPHEP: Calculus for Precision High Energy Physics'. (2002). <https://arxiv.org/abs/hep-ph/0202004>

[3] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[4] D. Bardin, M. Bilenky, P. Christova and others. ZFITTER v.6.21 - A Semi-Analytical Program for Fermion Pair Production in e+e- Annihilation. Comput.Phys.Commun. 133 (2001) 229-395 (1999). <https://arxiv.org/abs/hep-ph/9908433>

[5] J. Fleischer, T. Hahn, W. Hollik, T. Riemann, C. Schappacher, A. Werthenbach. Complete electroweak one-loop radiative corrections to top-pair production at TESLA – a comparison. (2002). <https://arxiv.org/abs/hep-ph/0202109>

[6] J. Fleischer, J. Fujimoto, T. Ishikawa and others. One-loop corrections to the process e⁺e⁻ → t anti-t including hard bremsstrahlung. (2002). <https://arxiv.org/abs/hep-ph/0203220>

[7] J. A. M. Vermaseren. New features of FORM. (2000). <https://arxiv.org/abs/math-ph/0010025>

[8] D. Bardin, L. Kalinovskaya, G. Nanava. An electroweak library for the calculation of EWRC to e⁺e⁻ → f anti-f within the CalcPHEP project. (2000). <https://arxiv.org/abs/hep-ph/0012080>

[9] A. Andonov, D. Bardin, S. Bondarenko, P. Christova, L. Kalinovskaya, G. Nanava. Further study of the e⁺e⁻ → f anti-f process with the aid of CalcPHEP system. (2002). <https://arxiv.org/abs/hep-ph/0202112>

[10] A. Andonov, D. Bardin, S. Bondarenko, P. Christova, L. Kalinovskaya, G. Nanava. Update of one-loop corrections for e⁺e⁻ → f anti-f, first run of SANC system. Phys.Part.Nucl.34:577-618,2003; Fiz.Elem.Chast.Atom.Yadra 34:1125-1195,2003 (2002). <https://arxiv.org/abs/hep-ph/0207156>

[11] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[12] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[13] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

