# Light-by-light scattering in the Standard Model with SANC: amplitudes and cross sections recalculated

Quanterall · 2026-12-29  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

A paper of 2009 gives the amplitudes for the scattering of light by light in the Standard Model from the SANC system, and shows cross sections from 0.1 MeV to 2 TeV. We recalculate both with PQCF, an open library in Erlang. All ten printed amplitudes, for loops of W bosons and of fermions, agree with ours to 12 digits or better. The curves agree with our cross sections within the accuracy of reading them from a picture, over 6 orders of magnitude in the cross section. For this, three labels must be changed: one figure uses the coupling 1/128 and not 1/137.036 as the text says, another has the axes in GeV and fb and not in MeV and pb, and it does not contain the factor 1/2 for identical photons. In the appendix one integral has a wrong sign for a small mass, and the last term of the general box integral gives a wrong imaginary part.

**Keywords:** light-by-light scattering, Standard Model, W boson, helicity amplitudes, SANC, PQCF, Lean 4, reproduction

## 1. Introduction

Two photons can scatter from each other through a loop of charged particles. At low energy the electron dominates; at several hundred GeV the W boson does. The paper [1] extends an earlier one on fermion loops [2] to the Standard Model, within the SANC system [3]. It compares its results with [4, 5]. The process was later calculated for realistic photon beams with the program SANCphot [6, 7].

## 2. What is compared

- **Compared**: the amplitudes for loops of W bosons and of massive fermions, the scalar integrals of the appendix, and the curves of both figures with cross sections.
- **Not compared**: the fermion and W curves of the figures one by one, because dashes and dots cannot be read reliably from the pictures, and the tensor structures, which have no numbers.

## 3. Method

### The amplitudes

The printed amplitudes are written with the scalar integrals B0, C0 and D0 [8]. We put the integrals of PQCF into them and compare with the amplitudes of PQCF, which come from [4] in the form of [9]. The box integral follows [10]. The amplitudes of the paper must be multiplied by 12α² for W bosons and by 8α² for fermions, with a sign that is common to all W amplitudes and has no effect on the cross sections.

### Heavy particles at low energy

For a particle much heavier than the energy, terms of order one cancel to a very small rest, and a calculation with 16 digits gives only noise. This comparison showed the problem in PQCF. For s below a quarter of the squared mass PQCF now uses the exact series in s/m². Its first terms are those of Euler and Heisenberg [11].

### Reading the curves

The figures are pictures. The energies and cross sections are read from the positions of the blue points relative to the tick marks. One point of the picture is 1.6 per cent of the cross section in the first figure and 3.1 and 1.8 per cent in the second. Where a curve is steep, the horizontal position matters more.

## 4. Results

### Amplitudes

**Printed amplitudes and those of PQCF, for a mass of 80.22 GeV; t is −70000 GeV² at 500 GeV and −3000 GeV² at 100 GeV.**

| loop | energy, GeV | helicities | printed | PQCF | relative difference |
|---|---|---|---|---|---|
| W | 500 | ++++ | −5.836719 − 46.299018 i | −5.836719 − 46.299018 i | &lt; 1e-15 |
| W | 500 | +−−+ | 2.538324 − 19.521248 i | 2.538324 − 19.521248 i | &lt; 1e-15 |
| W | 500 | +−+− | 0.554005 − 2.603051 i | 0.554005 − 2.603051 i | 6.6e-15 |
| W | 500 | +++− | 0.293200 − 0.151280 i | 0.293200 − 0.151280 i | &lt; 1e-15 |
| W | 500 | ++−− | 1.012161 − 0.102370 i | 1.012161 − 0.102370 i | &lt; 1e-15 |
| W | 100 | ++++ | −0.555620 + 0.000000 i | −0.555620 + 0.000000 i | 2.6e-15 |
| W | 100 | +−−+ | −0.295096 + 0.000000 i | −0.295096 + 0.000000 i | &lt; 1e-15 |
| W | 100 | +−+− | −0.053543 + 0.000000 i | −0.053543 + 0.000000 i | 1.1e-14 |
| W | 100 | +++− | −0.000323 + 0.000000 i | −0.000323 + 0.000000 i | 1.4e-12 |
| W | 100 | ++−− | −0.037456 + 0.000000 i | −0.037456 + 0.000000 i | &lt; 1e-15 |
| fermion | 500 | ++++ | −3.708021 + 1.886091 i | −3.708021 + 1.886091 i | &lt; 1e-15 |
| fermion | 500 | +−−+ | −0.272306 + 2.120864 i | −0.272306 + 2.120864 i | 1.9e-15 |
| fermion | 500 | +−+− | 0.000251 + 0.412812 i | 0.000251 + 0.412812 i | 6.9e-14 |
| fermion | 500 | +++− | 0.293200 − 0.151280 i | 0.293200 − 0.151280 i | &lt; 1e-15 |
| fermion | 500 | ++−− | 1.012161 − 0.102370 i | 1.012161 − 0.102370 i | &lt; 1e-15 |
| fermion | 100 | ++++ | 0.083803 + 0.000000 i | 0.083803 + 0.000000 i | 9.3e-15 |
| fermion | 100 | +−−+ | 0.035262 + 0.000000 i | 0.035262 + 0.000000 i | 9.4e-15 |
| fermion | 100 | +−+− | 0.006646 + 0.000000 i | 0.006646 + 0.000000 i | &lt; 1e-15 |
| fermion | 100 | +++− | −0.000323 + 0.000000 i | −0.000323 + 0.000000 i | 1.4e-12 |
| fermion | 100 | ++−− | −0.037456 + 0.000000 i | −0.037456 + 0.000000 i | &lt; 1e-15 |

All agree. The names +−−+ and +−+− are exchanged between this paper and the earlier one; this depends on which of the two outgoing photons is counted first.

### First figure: photons with equal and opposite helicities

**Cross sections with the scattering angle above 30 degrees, in fb.**

| helicities | energy, GeV | figure | PQCF, α = 1/137.036 | PQCF, α = 1/128 | difference to 1/128, per cent |
|---|---|---|---|---|---|
| ++ | 100 | 25.94 | 20.52 | 26.95 | 3.9 |
| ++ | 200 | 3.19 | 2.35 | 3.09 | −3.3 |
| ++ | 300 | 10.86 | 8.14 | 10.69 | −1.6 |
| ++ | 400 | 15.70 | 12.27 | 16.12 | 2.7 |
| ++ | 600 | 18.37 | 14.25 | 18.72 | 1.9 |
| ++ | 1000 | 15.34 | 11.69 | 15.35 | 0.1 |
| ++ | 1500 | 10.77 | 8.33 | 10.95 | 1.7 |
| ++ | 1900 | 8.32 | 6.52 | 8.57 | 3.0 |
| +− | 100 | 17.71 | 15.39 | 20.22 | 14.1 |
| +− | 200 | 11.70 | 9.08 | 11.93 | 2.0 |
| +− | 300 | 10.00 | 7.75 | 10.18 | 1.8 |
| +− | 400 | 9.47 | 7.28 | 9.57 | 1.1 |
| +− | 600 | 8.55 | 6.60 | 8.67 | 1.4 |
| +− | 1000 | 6.60 | 5.09 | 6.69 | 1.3 |
| +− | 1500 | 4.75 | 3.64 | 4.79 | 0.8 |
| +− | 1900 | 3.76 | 2.87 | 3.77 | 0.4 |

The text gives the coupling 1/137.036 for this figure. With it, the cross sections are 13 to 26 per cent below the curves. With 1/128, the value that the text gives for the second figure, they agree. The largest difference, at 100 GeV, is within the accuracy of reading: the curve is so steep there that one point of the picture to the side changes the value by 17 per cent.

### Second figure: from 0.1 MeV to 2 TeV

**Cross section at low energy, in fb.**

| energy, GeV | figure | PQCF | twice PQCF | difference to twice, per cent |
|---|---|---|---|---|
| 1.5e-4 | 2.954e+3 | 1.402e+3 | 2.804e+3 | −5.1 |
| 0.0005 | 4.514e+6 | 2.110e+6 | 4.219e+6 | −6.5 |
| 0.0015 | 3.493e+9 | 1.729e+9 | 3.457e+9 | −1.0 |
| 0.003 | 2.230e+9 | 1.117e+9 | 2.235e+9 | 0.2 |
| 0.01 | 2.851e+8 | 1.418e+8 | 2.835e+8 | −0.5 |
| 0.05 | 1.090e+7 | 5.426e+6 | 1.085e+7 | −0.4 |
| 0.1 | 2.587e+6 | 1.277e+6 | 2.554e+6 | −1.3 |
| 0.3 | 8.760e+5 | 4.344e+5 | 8.688e+5 | −0.8 |
| 0.5 | 5.593e+5 | 2.785e+5 | 5.570e+5 | −0.4 |
| 0.9 | 2.246e+5 | 1.122e+5 | 2.245e+5 | −0.0 |

**Cross section at high energy, in fb.**

| energy, GeV | figure | PQCF | twice PQCF | difference to twice, per cent |
|---|---|---|---|---|
| 100 | 46.69 | 23.76 | 47.53 | 1.8 |
| 150 | 16.42 | 8.42 | 16.84 | 2.6 |
| 200 | 15.16 | 7.51 | 15.01 | −1.0 |
| 300 | 21.04 | 10.44 | 20.87 | −0.8 |
| 550 | 27.69 | 13.79 | 27.57 | −0.4 |
| 1000 | 21.80 | 11.02 | 22.04 | 1.1 |
| 1900 | 12.26 | 6.17 | 12.34 | 0.7 |

The axes of the first part are labelled MeV and pb. The cross section must be largest just above twice the mass of the electron, at 0.001 GeV; so the energy is in GeV. The heights fit only in fb. Both parts are twice as high as our cross sections: they do not contain the factor 1/2 for two identical photons. The first figure contains it.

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

The limit of C0 for a small mass has the wrong sign. The general formula of the same paper gives the other sign, and the amplitudes agree only with that one. The limits of D0 are right.

**The general formula for the box integral. The column "step" is the value of the step function in the last term.**

| Q², P² in GeV² | step | printed | printed, without the last term | PQCF |
|---|---|---|---|---|
| 250000, −70000 | 1 | −5.063e−10 + 1.191e−9 i | −5.063e−10 + 7.845e−10 i | −5.063e−10 + 7.845e−10 i |
| 30000, −9000 | 0 | 7.865e−9 + 5.936e−9 i | 7.865e−9 + 5.936e−9 i | 7.865e−9 + 5.936e−9 i |
| 10000, −3000 | 0 | 4.639e−9 | 4.639e−9 | 4.639e−9 |
| −70000, −180000 | 1 | 6.849e−10 − 3.713e−9 i | 6.849e−10 − 3.230e−9 i | 6.849e−10 |

The real part of the general formula is right at all four points. The imaginary part is right for one positive and one negative argument if the last term is left out. With the term it is wrong at the first point, where the step function is 1. For two negative arguments the integral is real, but the printed formula has an imaginary part with and without the term. The formula may assume a rule for logarithms of negative numbers that the paper does not state. The amplitudes and the curves are not affected.

## 5. How the calculation is checked

- The series for heavy loops and the closed formulas agree to 12 digits where both can be used; this is a test in our repository.
- At 0.15 MeV the full set of fermions gives the same cross section as the electron alone, also a test.
- The change for heavy loops alters our cross sections between 20 and 1000 GeV by at most 2e-13 of their value, so the results of our report on [7] stay the same.
- Lean 4, a proof assistant [12], checks seven statements [13]. For this paper the relevant one is the sum of the squared amplitudes at low energy, which gives the known number 139. The massive amplitudes are compared numerically and not certified.

## 6. Limitations

- The curves are read from pictures, with an accuracy of a few per cent.
- The corrections to labels are our conclusions from the numbers; they have not yet been discussed with the authors.
- The amplitudes are compared at two points for each loop, with the same scalar integrals on both sides.
- The program of the SANC group was not run.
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

**Input of the curves.**

| quantity | value |
|---|---|
| mass of the W boson | 80.22 GeV |
| coupling | 1/128 |
| angle | cosine below that of 30 degrees in size |
| top quark | 120 GeV |
| other fermions, first figure | massless in the paper, 0.001 GeV in PQCF |
| e, μ, τ, second figure | 0.51099892 MeV, 0.105658369 GeV, 1.77699 GeV |
| u, c, second figure | 0.062 GeV, 1.5 GeV |
| d, s, b, second figure | 0.083 GeV, 0.215 GeV, 4.7 GeV |

### The commands

**All results of this report and of the report on the other paper**

```sh
escript comparison/sanc/lbl_sanc.escript
```

This takes a few seconds. No random numbers are used. The stored output is the file results/lbl_sanc.md in the folder of the script.

### One result in one command

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  #{pppp := {A, B}, pmpm := {C, D}} = pq_lbl:amplitudes(250000.0, -70000.0,
      #{alpha => 1.0, mw => 80.22, fermions => []}),
  io:format("~.6f ~.6f i, ~.6f ~.6f i~n", [-X / 12 || X <- [A, B, C, D]]),
  halt().'
```

This prints

```sh
-5.836719 -46.299018 i, 2.538324 -19.521248 i
```

These are the amplitudes ++++ and +−−+ for a loop of W bosons at 500 GeV, in units of 12α² and with the sign of the paper. The arguments of the function are s, t and the parameters: alpha is the coupling, mw the mass of the W boson or none, fermions a list with mass, number of colours and charge.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    lbl_sanc.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [14].

## 8. Conclusion

The amplitudes of the paper are correct for W bosons and for fermions, and its curves are confirmed from 0.15 MeV to 1.9 TeV. A reader who wants to use the figures needs three corrections: the coupling of the first figure is 1/128, the axes of the low-energy part are in GeV and fb, and the second figure must be divided by two. In the appendix, the sign of C0 for a small mass and the last term of D0 should not be used as printed.

## References

[1] D. Bardin, L. Kalinovskaya, E. Uglov. Standard Model light-by-light scattering in SANC: analytic and numeric evaluation. Phys.Atom.Nucl.73:1878-1888 (2010). <https://arxiv.org/abs/0911.5634>

[2] D. Bardin, L. Kalinovskaya, V. Kolesnikov, E. Uglov. Light-by-light scattering in SANC. arXiv preprint (2006). <https://arxiv.org/abs/hep-ph/0611188>

[3] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[4] G. Jikia, A. Tkabladze. Photon-Photon Scattering at the Photon Linear Collider. Phys.Lett. B323 453-458 (1994). <https://arxiv.org/abs/hep-ph/9312228>

[5] G. Jikia. Electroweak gauge boson production at gamma-gamma collider. (1997). <https://arxiv.org/abs/hep-ph/9710459>

[6] S. Bondarenko, L. Kalinovskaya, A. Sapronov. Monte-Carlo tool SANCphot for polarized γγ collision simulation (2022). <https://arxiv.org/abs/2201.04350>

[7] S. G. Bondarenko, A. Issadykov, L. V. Kalinovskaya, A. A. Sapronov. A realistic photon spectra in polarized γγ processes in SANCphot. Eur. Phys. J. C 85, 1165 (2025). <https://arxiv.org/abs/2507.06791>

[8] G. Passarino, M. Veltman. One-loop corrections for e+e- annihilation into mu+mu- in the Weinberg model. Nucl. Phys. B 160, 151 (1979). <https://doi.org/10.1016/0550-3213(79)90234-7>

[9] G. J. Gounaris, P. I. Porfyriadis, F. M. Renard. The gamma gamma to gamma gamma process in the Standard and SUSY models at high energies. Eur.Phys.J.C9:673-686,1999 (1999). <https://arxiv.org/abs/hep-ph/9902230>

[10] A. I. Davydychev. Standard and hypergeometric representations for loop diagrams and the photon-photon scattering. arXiv preprint (1993). <https://arxiv.org/abs/hep-ph/9307323>

[11] W. Heisenberg, H. Euler. Consequences of Dirac Theory of the Positron. Z.Phys. 98 (1936) 714-732 (2006). <https://arxiv.org/abs/physics/0605038>

[12] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[13] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[14] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

