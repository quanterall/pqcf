# Polarised muon-electron scattering recalculated: hard photons, lowest order and vacuum polarisation of arXiv:2112.09361

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate three parts of the electroweak corrections to polarised μ⁻e⁻ and μ⁺e⁻ scattering at 250 GeV published by the SANC group [1]: the cross sections with a hard photon, the lowest order in two electroweak schemes, and the correction by vacuum polarisation. The hard-photon cross sections agree with the published ones of SANC, WHIZARD and CalcHEP within 1.6 combined errors for all polarisations. The 20 lowest-order values agree within 2.5 units of the last printed digit, and the ten vacuum-polarisation corrections in the α(0) scheme within 0.002 %. The other corrections, for which PQCF has no virtual amplitudes of this process yet, are not recalculated.

**Keywords:** electroweak corrections, polarised beams, muon-electron scattering, muon-electron collider, SANC, PQCF, reproduction, vacuum polarisation

## 1. Introduction

Elastic scattering of muons on electrons proceeds by the exchange of a photon or a Z boson only, which makes it a clean process for precise measurements. At low energy it is to determine the hadronic part of the vacuum polarisation for the muon's magnetic moment [2, 3], and at high energy it occurs at proposed colliders such as μTRISTAN [4]. The electroweak corrections of the first order were calculated for low energies in [5], with parts of the second order in [6]. The SANC group has published them with polarised beams and with the exact dependence on the muon's mass [1].

The corrections come from the group's system SANC [7], as do those for the related scattering of two electrons [8]. The paper compares the photon radiation with CalcHEP [9] and WHIZARD [10]. The methods for electroweak corrections are reviewed in [11], and the uses of polarised beams in [12].

## 2. What is compared

- **Compared**: at 250 GeV, for unpolarised beams and the four combinations of fully polarised ones, the hard-photon cross sections of three programs, the lowest order in the schemes α(0) and Gμ, and the correction by vacuum polarisation in the scheme α(0).
- **Not compared**: the photonic, weak and higher-order corrections, the split into vacuum polarisation and weak part in the scheme Gμ, the values at 3 TeV, and the distributions. PQCF has no virtual corrections for this process yet.

## 3. Method

The lowest order is the exchange of a photon and a Z boson in t; at this energy the masses can be neglected in it. For the hard photons PQCF calculates the complete tree-level amplitudes with both masses, eight diagrams, for each helicity, and integrates over the phase space by a quasi-Monte Carlo method. The sampling follows the peaks along the electrons and the poles of the exchange. The inner loop is written in Rust; an Erlang version of the same formulas gives the same digits.

The vacuum polarisation is the sum of the loops of leptons and quarks in the photon's self-energy. With Δα(t) for this sum at the momentum transfer t, the photon part of the amplitude is multiplied by 1 + Δα(t), and the correction is linear in Δα.

Both final leptons must have |cos θ| &lt; 0.9, and a hard photon has at least 10⁻⁴ of the beam energy, 12.5 MeV. The head of the tables gives the polarisations of the muon and the electron.

## 4. μ⁻e⁻ scattering

**μ⁻e⁻ → μ⁻e⁻γ at 250 GeV, pb.**

|  | 0, 0 | −1, −1 | −1, 1 | 1, −1 | 1, 1 |
|---|---|---|---|---|---|
| SANC | 102.42(1) | 157.64(1) | 56.53(1) | 56.52(1) | 139.05(1) |
| WHIZARD | 102.43(1) | 157.62(1) | 56.53(1) | 56.54(1) | 139.05(1) |
| CalcHEP | 102.43(1) | 157.63(1) | 56.53(1) | 56.52(1) | 139.06(2) |
| PQCF | 102.446(15) | 157.656(20) | 56.537(12) | 56.537(12) | 139.055(18) |

**μ⁻e⁻ → μ⁻e⁻ at 250 GeV: the lowest order in two schemes and the correction by vacuum polarisation.**

|  | 0, 0 | −1, −1 | −1, 1 | 1, −1 | 1, 1 |
|---|---|---|---|---|---|
| α(0), pb | 75.231(1) | 115.076(1) | 42.157(1) | 42.157(1) | 101.538(1) |
| PQCF | 75.2307 | 115.0750 | 42.1555 | 42.1555 | 101.5367 |
| Gμ, pb | 80.855(1) | 123.679(1) | 45.309(1) | 45.309(1) | 109.128(1) |
| PQCF | 80.8547 | 123.6777 | 45.3069 | 45.3069 | 109.1273 |
| vacuum polarisation, % | 10.849(1) | 9.602(1) | 13.305(1) | 13.305(1) | 10.220(1) |
| PQCF | 10.8489 | 9.6027 | 13.3070 | 13.3070 | 10.2203 |

## 5. μ⁺e⁻ scattering

**μ⁺e⁻ → μ⁺e⁻γ at 250 GeV, pb.**

|  | 0, 0 | −1, −1 | −1, 1 | 1, −1 | 1, 1 |
|---|---|---|---|---|---|
| SANC | 91.63(1) | 77.27(1) | 99.88(1) | 112.12(1) | 77.28(1) |
| WHIZARD | 91.63(1) | 77.28(1) | 99.90(1) | 112.12(1) | 77.28(1) |
| CalcHEP | 91.63(1) | 77.27(1) | 99.89(1) | 112.11(1) | 77.27(1) |
| PQCF | 91.652(15) | 77.287(13) | 99.903(17) | 112.131(18) | 77.287(13) |

**μ⁺e⁻ → μ⁺e⁻ at 250 GeV: the lowest order in two schemes and the correction by vacuum polarisation.**

|  | 0, 0 | −1, −1 | −1, 1 | 1, −1 | 1, 1 |
|---|---|---|---|---|---|
| α(0), pb | 66.487(1) | 55.333(1) | 73.186(1) | 82.097(1) | 55.333(1) |
| PQCF | 66.4862 | 55.3326 | 73.1845 | 82.0950 | 55.3326 |
| Gμ, pb | 71.458(1) | 59.470(1) | 78.658(1) | 88.234(1) | 59.470(1) |
| PQCF | 71.4565 | 59.4691 | 78.6555 | 88.2322 | 59.4691 |
| vacuum polarisation, % | 11.466(1) | 13.729(2) | 10.151(1) | 9.586(1) | 13.729(2) |
| PQCF | 11.4659 | 13.7294 | 10.1516 | 9.5863 | 13.7294 |

The polarisation of the antimuon is its own here. In the group's paper on Møller scattering the table for antimuons had to be read with the opposite sign [8]; in this paper there is no such question.

The published lowest-order values are higher than PQCF's by up to 0.005 %. The difference is at most 2.5 units of the last printed digit, and we have not looked for its cause.

## 6. How the calculation is checked

- The amplitudes with a photon vanish when the photon's polarisation is replaced by its momentum.
- The Rust and the Erlang version agree to 10⁻⁹ or better at the same points.
- For equal helicities the lowest order of μ⁺e⁻ is that of Bhabha scattering, and in the forward direction that of μ⁻e⁻ becomes that of Møller scattering.
- Δα has the known limits for small and large momentum transfer, and the known value at a threshold.
- Lean 4, a proof assistant, checks the algebra on which the programs rely, for all values of the variables: the energies and the denominators for unequal masses, the collinear variables and the norm of the sampling densities [13]. It does not certify the numbers in the tables, which are double-precision or Monte Carlo results.

## 7. Limitations

- This is a comparison of numbers. Agreement shows that two calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- The differences and questions raised here have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.
- The errors of the hard-photon values are estimated from eight shifted copies of the sampling lattice. The values for different polarisations use the same points, so their errors are correlated.
- The vacuum polarisation depends on effective light-quark masses, which stand for the hadronic part.

## 8. How to reproduce the results

### What you need

A Linux machine with git, Erlang/OTP 27 and rebar3. Rust (cargo) is optional: if it is installed, rebar3 compile also builds the fast library, and the Monte Carlo runs are 12 to 40 times faster. Without it a warning is printed and the digits are the same. No SANC, CalcHEP or WHIZARD is needed. The commands below were run in a new clone at the commit given.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout 717b422
rebar3 compile
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**The input of the calculation, from the paper.**

| quantity | value |
|---|---|
| fine structure constant α(0) | 1/137.035999084 |
| Gμ | 1.1663787·10⁻⁵ GeV⁻² |
| W mass | 80.379 GeV |
| Z mass; Z width | 91.1876 GeV; 2.4952 GeV |
| electron; muon mass | 0.51099895 MeV; 105.6583745 MeV |
| τ lepton | 1.77686 GeV |
| quarks u, d, s | 0.062, 0.083, 0.215 GeV |
| quarks c, b, t | 1.5, 4.7, 172.76 GeV |
| cuts | abs(cos θ) &lt; 0.9 for both leptons; photon above 12.5 MeV |

### The commands

**All tables**

```sh
escript comparison/sanc/mue.escript 8
```

The argument is the number of points in millions for each of 8 copies of the sampling lattice. The tables of this report were made with 8, which takes about a minute with Rust on 8 processors. The same command gives the same digits. The output is stored in comparison/sanc/results/mue.md. Without Rust 0.05 is a reasonable number: it takes about a minute and has errors of about 0.3 %.

### Another energy, polarisation or parameter

μ⁺e⁻ scattering at 346 GeV, the energy of μTRISTAN, with 70 % left-handed electrons and 80 % right-handed antimuons. Pol has the electron first; exchange, muon is μ⁻e⁻.

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
P = maps:merge(pq_ee_hard:parameters(), #{alpha => 1 / 137.035999084, mz => 91.1876,
      mw => 80.379, gz => 2.4952, me => 0.51099895e-3, mmu => 0.1056583745}),
E = 346.0, X = {exchange, antimuon}, Pol = {-0.7, 0.8},
B = pq_ee_born:total(X, E, Pol, #{cos_max => 0.9, parameters => P}),
{H, D} = pq_ee_hard:total(X, E, Pol, #{omega => 1.0e-4 * E / 2, cos_max => 0.9,
      points => 100000, parameters => P}),
io:format("lowest order ~.4f pb, hard photon ~.2f(~b) pb~n", [B, H, ceil(100 * D)]),
halt().'
```

This prints:

```sh
lowest order 42.7789 pb, hard photon 60.84(18) pb
```

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    ee_born.lean ee_hard.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 2 of 2 certificates valid".

The scripts, the published values and the stored output are in the folder comparison/sanc [14].

## 9. Conclusion

The photon radiation, the lowest order and the vacuum polarisation of the paper are confirmed for both charges of the muon and all polarisations. The photonic and weak corrections remain to be compared.

## References

[1] A. B. Arbuzov, S. G. Bondarenko, L. V. Kalinovskaya, L. A. Rumyantsev, V. L. Yermolchyk. Electroweak effects in polarized muon-electron scattering. arXiv preprint (2021). <https://arxiv.org/abs/2112.09361>

[2] C. M. Carloni Calame, M. Passera, L. Trentadue, G. Venanzoni. A new approach to evaluate the leading hadronic corrections to the muon g-2. Phys. Lett. B 746, 325 (2015). <https://arxiv.org/abs/1504.02228>

[3] P. Banerjee, C. M. Carloni Calame, M. Chiesa and others. Theory for muon-electron scattering @ 10ppm: A report of the MUonE theory initiative. Eur. Phys. J. C 80, 591 (2020). <https://arxiv.org/abs/2004.13663>

[4] Y. Hamada, R. Kitano, R. Matsudo, H. Takaura, M. Yoshida. μTRISTAN. Prog. Theor. Exp. Phys. (2022). <https://arxiv.org/abs/2201.06664>

[5] M. Alacevich, C. M. Carloni Calame, M. Chiesa, G. Montagna, O. Nicrosini, F. Piccinini. Muon-electron scattering at NLO. JHEP 1902, 155 (2019). <https://arxiv.org/abs/1811.06743>

[6] C. M. Carloni Calame, M. Chiesa, S. M. Hasan, G. Montagna, O. Nicrosini, F. Piccinini. Towards muon-electron scattering at NNLO. arXiv preprint (2020). <https://arxiv.org/abs/2007.01586>

[7] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[8] S. G. Bondarenko, L. V. Kalinovskaya, L. A. Rumyantsev, V. L. Yermolchyk. One-loop electroweak radiative corrections to polarized Møller scattering (2022). <https://arxiv.org/abs/2203.10538>

[9] A. Belyaev, N. D. Christensen, A. Pukhov. CalcHEP 3.4 for collider physics within and beyond the Standard Model. arXiv preprint (2012). <https://arxiv.org/abs/1207.6082>

[10] W. Kilian, T. Ohl, J. Reuter. WHIZARD: Simulating Multi-Particle Processes at LHC and ILC. Eur.Phys.J.C71:1742 (2011). <https://arxiv.org/abs/0708.4233>

[11] A. Denner, S. Dittmaier. Electroweak Radiative Corrections for Collider Physics. arXiv preprint (2019). <https://arxiv.org/abs/1912.06823>

[12] G. Moortgat-Pick, T. Abe, G. Alexander and others. The role of polarized positrons and electrons in revealing fundamental interactions at the Linear Collider. Phys.Rept.460:131-243 (2008). <https://arxiv.org/abs/hep-ph/0507011>

[13] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[14] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

