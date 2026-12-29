# Light-by-light scattering in SANC: form factors, integrals and the total cross section recalculated

Quanterall · 2026-12-29  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

A paper of 2006 describes the scattering of light by light through a loop of fermions in the SANC system. For massless fermions it prints seven form factors, five helicity amplitudes, a table of 15 integrals and the total cross section. We check them with PQCF, an open library in Erlang. The amplitudes follow from the form factors; the proof assistant Lean 4 verifies this for all energies and angles. They agree with the amplitudes of PQCF, which come from another source. All 15 integrals are correct if the limits are 0 and 1; the paper prints −1 and 1. The total cross section is correct as well. It contains a factor 1/2 for the two identical photons, which the printed differential cross section does not contain.

**Keywords:** light-by-light scattering, QED, form factors, helicity amplitudes, SANC, PQCF, Lean 4, reproduction

## 1. Introduction

Light does not scatter from light in classical physics. In quantum theory two photons can turn into a loop of charged particles for a short time and come out in other directions. Euler and Heisenberg found the limit of low energies in 1936 [1], Karplus and Neuman the general result [2]. The paper [3] derives the process again with the SANC system [4], as a first building block for processes with four bosons. A later paper adds the W boson and numerical results [5]; it has a report of its own.

## 2. What is compared

- **Compared**: the form factors for massless fermions, the helicity amplitudes, the integrals over the angle, the scalar integrals for a small mass, and the total cross section.
- **Not compared**: the form factors for massive fermions, which the paper does not print, and the general box integral, which has another form in the later paper and is checked there.

## 3. Method

### The amplitudes of PQCF

PQCF has the process for all charged particles of the Standard Model. Its amplitudes are those of [6] in the form of [7], and its box integral follows [8]. They were used before to recalculate cross sections of the program SANCphot [9, 10]. For this comparison the fermion gets a mass of 1e-6 times the energy, and the result is divided by 8, the factor between the two normalisations.

### Reading the formulas

The seven form factors have more than 100 terms. They are translated from the LaTeX source of the paper by a program, so that no error of copying can enter. The helicity amplitudes are then calculated from them with the printed relations.

### Helicities

The paper counts all four photons as incoming. An amplitude "++++" of the paper is therefore "++−−" in the later paper and in PQCF. The tables use the notation of the paper.

## 4. Results

### Form factors and amplitudes

**Amplitudes for massless fermions at s = 1.**

| t | helicities | from the printed form factors | printed | PQCF |
|---|---|---|---|---|
| −0.3 | ++++ | 1.000000 + 0.000000 i | 1.000000 + 0.000000 i | 1.000000 + 0.000000 i |
| −0.3 | +++− | 1.000000 + 0.000000 i | 1.000000 + 0.000000 i | 1.000000 + 0.000000 i |
| −0.3 | +−+− | −0.376306 + 2.579506 i | −0.376306 + 2.579506 i | −0.376306 + 2.579506 i |
| −0.3 | +−−+ | −0.031916 + 0.748595 i | −0.031916 + 0.748595 i | −0.031916 + 0.748595 i |
| −0.3 | ++−− | −3.731461 + 0.000000 i | −3.731461 + 0.000000 i | −3.731461 + 0.000000 i |
| −0.7 | ++++ | 1.000000 + 0.000000 i | 1.000000 + 0.000000 i | 1.000000 + 0.000000 i |
| −0.7 | +++− | 1.000000 + 0.000000 i | 1.000000 + 0.000000 i | 1.000000 + 0.000000 i |
| −0.7 | +−+− | −0.031916 + 0.748595 i | −0.031916 + 0.748595 i | −0.031916 + 0.748595 i |
| −0.7 | +−−+ | −0.376306 + 2.579506 i | −0.376306 + 2.579506 i | −0.376306 + 2.579506 i |
| −0.7 | ++−− | −3.731461 + 0.000000 i | −3.731461 + 0.000000 i | −3.731461 + 0.000000 i |

The three columns agree. Lean 4 verifies the step from the form factors to the amplitudes as an identity, for all values of the invariants.

### Integrals

**The integrals over the scattering angle.**

| integrand | printed | calculated | difference |
|---|---|---|---|
| ln x ln³(1−x) (…) | −0.4539495603 | −0.4539495603 | &lt; 1e-15 |
| ln³(1−x) (8/x³ …) | 71.7991075638 | 71.7991075638 | 1.4e-14 |
| ln² x ln²(1−x) (…) | 0.0251546259 | 0.0251546259 | &lt; 1e-15 |
| ln x ln²(1−x) (…) | 0.4767185546 | 0.4767185546 | &lt; 1e-15 |
| ln⁴(1−x) (1 − 2x …) | 22.8166717284 | 22.8166717284 | 1.1e-14 |
| ln³(1−x) (−4 + 8x …) | 2.2986111111 | 2.2986111111 | &lt; 1e-15 |
| ln x ln(1−x) (…) | 1.9704683611 | 1.9704683611 | 1.1e-15 |
| ln²(1−x) (8 − 12x …) | 67.2498189356 | 67.2498189356 | 1.4e-14 |
| ln²(1−x) (1/x⁴ …) + … | −1.8599120891 | −1.8599120891 | &lt; 1e-15 |
| ln(1−x) (4/x …) | −119.8316506777 | −119.8316506777 | 1.4e-14 |
| polynomial | 45.6833390235 | 45.6833390235 | 2.1e-14 |
| ln⁴(1−x)/x | 24.8862661234 | 24.8862661234 | 1.4e-14 |
| ln³(1−x)/x | −6.4939394023 | −6.4939394023 | &lt; 1e-15 |
| ln²(1−x)/x² | 3.2898681337 | 3.2898681337 | &lt; 1e-15 |
| ln²(1−x)/x | 2.4041138063 | 2.4041138063 | &lt; 1e-15 |

All agree within rounding. The limits in the paper are −1 and 1. With these limits the integrals with ln x are not real, and the last integral without a logarithm has another value. The paper introduces x as the cosine of the angle; the integrands are written for x = −t/s or −u/s, which runs from 0 to 1.

### Scalar integrals

**Scalar integrals for a small mass.**

| integral | printed | PQCF |
|---|---|---|
| C0(s) | −260.1601 + 72.3378 i | 260.1601 − 72.3378 i |
| C0(t) | 793.6573 + 0.0000 i | −793.6573 + 0.0000 i |
| C0(u) | 367.0654 + 0.0000 i | −367.0654 + 0.0000 i |
| D0(s, t) | −3316.8834 + 457.0363 i | −3316.8834 + 457.0363 i |
| D0(u, t) | 4664.2780 + 0.0000 i | 4664.2780 + 0.0000 i |
| D0(s, u) | −1477.2636 + 203.4780 i | −1477.2636 + 203.4780 i |

The box integrals agree. The triangle integrals have the opposite sign. This is a convention: the paper defines them with the squared momentum of the opposite sign, and its general formula has the same sign as its limits.

### Total cross section

**The total cross section, with ω the energy of one photon.**

|  | value |
|---|---|
| printed total, with α⁴ for e⁸ | 4.7793 |
| integral of the printed differential cross section | 9.5586 |
| half of it | 4.7793 |

The printed total is right. Two remarks on its use: the symbol e⁸ stands for α⁴, so e² means α and not 4πα. And the total contains the factor 1/2 for two identical photons, while the printed differential cross section must be multiplied by this factor before it is integrated over all angles.

## 5. How the calculation is checked

- At low energy PQCF reproduces the result of Euler and Heisenberg with the known number 139; this is a test in our repository.
- The integrals are calculated with a rule for integrands that are singular at the ends; powers of 1/x that cancel were cancelled by hand before.
- Lean 4, a proof assistant [11], checks seven statements: the five amplitudes from the form factors, one integral of the table with the limits 0 and 1, and the sum that gives 139 [12].

## 6. Limitations

- The integrals with logarithms are checked numerically, to about 14 digits, not proved.
- The massive amplitudes are not printed in this paper and are the subject of the report on [5].
- The remark on the limits has not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 7. How to reproduce the results

### What you need

A Linux machine with git, Erlang/OTP 27 and rebar3. Rust, SANC and other programs are not needed for this comparison.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout a4ff167
rebar3 compile
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers. Without Rust, the compiler prints a note that some functions are not available; this comparison does not use them.

### Input parameters

**Parameters.**

| quantity | value |
|---|---|
| squared energy s | 1 |
| momentum transfer t | −0.3 and −0.7 |
| charge and number of fermions | 1 and 1 |
| mass of the fermion in PQCF, amplitudes | 1e-6 |
| squared mass in the scalar integrals | 1e-10 |

### The commands

**All results of this report and of the report on the other paper**

```sh
escript comparison/sanc/lbl_sanc.escript
```

This takes a few seconds. No random numbers are used. The stored output is the file results/lbl_sanc.md in the folder of the script.

### One result in one command

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  #{pppp := {A, _}, pmmp := {B, C}} = pq_lbl:amplitudes(1.0, -0.3,
      #{alpha => 1.0, mw => none, fermions => [{1.0e-6, 1, 1.0}]}),
  io:format("~.6f, ~.6f + ~.6f i~n", [A / 8, B / 8, C / 8]),
  halt().'
```

This prints

```sh
-3.731461, -0.031916 + 0.748595 i
```

The arguments of the function are s, t and the parameters: alpha is the coupling, mw the mass of the W boson or none, fermions a list with mass, number of colours and charge. The names pppp, pmpm and pmmp give the helicities ++++, +−+− and +−−+ with the last two photons outgoing.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    lbl_sanc.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [13].

## 8. Conclusion

The formulas of the paper are correct. The form factors for massless fermions give the printed amplitudes, which is now proved, and these agree with an independent source. The only errors we find are the limits of the integrals in the appendix. The total cross section includes the factor 1/2 for identical photons, the differential one does not.

## References

[1] W. Heisenberg, H. Euler. Consequences of Dirac Theory of the Positron. Z.Phys. 98 (1936) 714-732 (2006). <https://arxiv.org/abs/physics/0605038>

[2] R. Karplus, M. Neuman. The scattering of light by light. Phys. Rev. 83, 776 (1951). <https://doi.org/10.1103/PhysRev.83.776>

[3] D. Bardin, L. Kalinovskaya, V. Kolesnikov, E. Uglov. Light-by-light scattering in SANC. arXiv preprint (2006). <https://arxiv.org/abs/hep-ph/0611188>

[4] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[5] D. Bardin, L. Kalinovskaya, E. Uglov. Standard Model light-by-light scattering in SANC: analytic and numeric evaluation. Phys.Atom.Nucl.73:1878-1888 (2010). <https://arxiv.org/abs/0911.5634>

[6] G. Jikia, A. Tkabladze. Photon-Photon Scattering at the Photon Linear Collider. Phys.Lett. B323 453-458 (1994). <https://arxiv.org/abs/hep-ph/9312228>

[7] G. J. Gounaris, P. I. Porfyriadis, F. M. Renard. The gamma gamma to gamma gamma process in the Standard and SUSY models at high energies. Eur.Phys.J.C9:673-686,1999 (1999). <https://arxiv.org/abs/hep-ph/9902230>

[8] A. I. Davydychev. Standard and hypergeometric representations for loop diagrams and the photon-photon scattering. arXiv preprint (1993). <https://arxiv.org/abs/hep-ph/9307323>

[9] S. G. Bondarenko, A. Issadykov, L. V. Kalinovskaya, A. A. Sapronov. A realistic photon spectra in polarized γγ processes in SANCphot. Eur. Phys. J. C 85, 1165 (2025). <https://arxiv.org/abs/2507.06791>

[10] S. Bondarenko, L. Kalinovskaya, A. Sapronov. Monte-Carlo tool SANCphot for polarized γγ collision simulation (2022). <https://arxiv.org/abs/2201.04350>

[11] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[12] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[13] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

