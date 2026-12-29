# e⁺e⁻ → μ⁺μ⁻ and τ⁺τ⁻ at 5 and 7 GeV recalculated: lowest order, vacuum polarisation and radiation logarithms of arXiv:2206.09469

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate three parts of the cross sections of muon and τ pairs at 5 and 7 GeV published by the SANC group [1]: the lowest order with polarised electrons, the vacuum polarisation, and the leading logarithms of initial-state radiation in the second and third order, with the paper's cuts on angles and mass. All 12 polarised lowest-order values, the more precise values for muons, and all 12 logarithmic corrections with their two sums agree; the largest difference is two units of the last printed digit. The third-order corrections show that they were calculated with the coefficient −1/9 of one term, for which the evolution equations give 2/9; the effect is 0.003 % of the cross section. The logarithm used for muon pairs is questioned as well, with an effect of 0.09 %. The complete one-loop corrections are not recalculated.

**Keywords:** electroweak corrections, polarised beams, tau-charm factory, initial-state radiation, leading logarithms, vacuum polarisation, SANC, PQCF, reproduction, lepton pairs

## 1. Introduction

Pairs of muons and τ leptons are produced in great number at electron-positron colliders of a few GeV: at Belle II [2, 3] and at a planned τ-charm factory with polarised electrons [4]. Their cross section must be known to about 0.1 %, which needs radiative corrections beyond the first order. The situation of the programs for this purpose is reviewed in [5]; among them are MCGPJ [6], which goes back to [7], BabaYaga [8] and KKMC [9].

The SANC group [10] has extended its calculation of lepton pairs with polarised beams [11] to low energies, and has compared it with BabaYaga [1]. The higher orders are treated by structure functions of the electron [12], as in the group's paper on ZH production [13], which we have recalculated in another report.

## 2. What is compared

- **Compared**: the lowest-order cross sections of muon and τ pairs for three polarisations of the electron (12 values), those of muon pairs with and without the Z boson (4), the correction by vacuum polarisation with effective quark masses (2), and the logarithms of initial-state radiation by photons and pairs (12 and 2 sums).
- **Not compared**: the one-loop corrections by photons and by weak interactions, the vacuum polarisation in Jegerlehner's parametrisation [14], final-state logarithms, and the distributions.

## 3. Method

The lowest order is the exchange of a photon and a Z boson with the exact mass of the final leptons. The vacuum polarisation is the sum of the loops of leptons and quarks in the photon's self-energy, and the correction is twice its real part, since at these energies the Z boson does not count.

For the radiation, each beam electron keeps a fraction x of its energy with the density D(x), whose orders are built from the splitting functions P and R; the formulas are in our report on [13]. PQCF lets P and R act on the cross section instead of on D, so there is no cut between soft and hard photons. Because of the cuts the cross section depends on the two fractions separately: the pair moves along the beam with the velocity (x₁ − x₂)/(x₁ + x₂), and both muons must have |cos θ| &lt; 0.9 in the laboratory. The operators therefore act on each beam's fraction in turn. The range of angles that passes the cuts is calculated with the muon's mass, and the cross section is integrated over it exactly.

## 4. Lowest order and vacuum polarisation

**The lowest order for three polarisations of the electron beam, pb.**

| process | √s, GeV | P(e⁻) = 0 | PQCF | 0.8 | PQCF | −0.8 | PQCF |
|---|---|---|---|---|---|---|---|
| μ⁺μ⁻ | 5 | 2978.6(1) | 2978.56 | 2979.1(1) | 2979.12 | 2978.0(1) | 2978.00 |
| μ⁺μ⁻ | 7 | 1519.6(1) | 1519.54 | 1520.1(1) | 1520.10 | 1519.0(1) | 1518.99 |
| τ⁺τ⁻ | 5 | 2703.3(1) | 2703.31 | 2703.8(1) | 2703.81 | 2702.8(1) | 2702.80 |
| τ⁺τ⁻ | 7 | 1503.0(1) | 1503.00 | 1503.6(1) | 1503.56 | 1502.4(1) | 1502.45 |

**Muon pairs without polarisation.**

| √s, GeV |  | Z and photon, pb | photon only, nb | vacuum polarisation, % |
|---|---|---|---|---|
| 5 | published | 2978.58(1) | 2.9786(1) | 5.467(1) |
|  | PQCF | 2978.562 | 2.97863 | 5.4661 |
| 7 | published | 1519.55(1) | 1.5196(1) | 6.272(1) |
|  | PQCF | 1519.545 | 1.51961 | 6.2723 |

## 5. Radiation in higher orders

**The leading logarithms of initial-state radiation in per cent of the lowest order.**

| √s, GeV |  | γ, L² | e⁺e⁻, L² | μ⁺μ⁻, L² | γ, L³ | e⁺e⁻, L³ | μ⁺μ⁻, L³ | sum |
|---|---|---|---|---|---|---|---|---|
| 5 | published | 0.315(1) | 0.238(1) | 0.100(1) | −0.008(1) | 0.016(1) | 0.007(1) | 0.668(1) |
|  | PQCF | 0.3144 | 0.2382 | 0.1000 | −0.0080 | 0.0165 | 0.0069 | 0.6681 |
| 7 | published | 0.436(1) | 0.258(1) | 0.114(1) | −0.004(1) | 0.033(1) | 0.015(1) | 0.850(1) |
|  | PQCF | 0.4347 | 0.2577 | 0.1134 | −0.0038 | 0.0337 | 0.0148 | 0.8505 |

The table is calculated with the paper's formulas: the coefficient c = −1/9 for the term R in the third order of the structure function, and muon pairs as electron pairs times L(μ)/L(e), with L = log(s/m²).

## 6. The coefficient of the singlet term

Our report on [13] found that the evolution equations of electrons and photons with one running coupling give c = 2/9 where the paper has −1/9; Lean 4 checks the expansion [15]. For ZH production near its threshold the difference is not visible. Here it is.

**The third-order correction by electron pairs in per cent.**

| √s, GeV | published | c = −1/9 | c = 2/9 |
|---|---|---|---|
| 5 | 0.016(1) | 0.0165 | 0.0192 |
| 7 | 0.033(1) | 0.0337 | 0.0366 |

The published values are those with −1/9. With 2/9 the correction would be 0.003 % of the cross section larger, which is well below the precision needed today.

The logarithm used for the muon pairs, also questioned there, has a larger effect at these energies. We expect L(μ)² instead of L(e)·L(μ), and no term R, since an electron cannot turn into a muon that annihilates with the other beam's positron. The second-order correction by muon pairs would then be 0.01 % instead of 0.10 % at 5 GeV, and 0.01 % instead of 0.11 % at 7 GeV. That is comparable with the precision wanted.

## 7. How the calculation is checked

- On powers of the energy the operators P and R have known eigenvalues, which PQCF reproduces to 10⁻⁵.
- With 32 and 48 points per variable the logarithms differ by less than 0.0007 %.
- Δα, the vacuum polarisation, has the known limits for small and large energies and the known value at a threshold.
- Lean 4, a proof assistant, checks the expansion of the evolution equations up to the third order and the algebra of the lowest order [15]. It does not certify the numbers in the tables, which are double-precision results.

## 8. Limitations

- This is a comparison of numbers. Agreement shows that two calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- The differences and questions raised here have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.
- Only leading logarithms are treated here, for radiation from the beams.
- The vacuum polarisation depends on effective light-quark masses. Near hadronic resonances this is a rough model, as the paper says itself.

## 9. How to reproduce the results

### What you need

A Linux machine with git, Erlang/OTP 27 and rebar3. Nothing else is needed for the numbers: no SANC program, no BabaYaga, no Python and no Rust. The commands below were run in a new clone at the commit given.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout 072097c
rebar3 compile
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**The input of the calculation, from the paper.**

| quantity | value |
|---|---|
| fine structure constant α(0) | 1/137.035999084 |
| W mass | 80.379 GeV |
| Z mass; Z width | 91.1876 GeV; 2.4952 GeV |
| electron; muon mass | 0.51099895 MeV; 105.6583745 MeV |
| τ lepton | 1.77686 GeV |
| quarks u, d, s | 0.062, 0.083, 0.215 GeV |
| quarks c, b, t | 1.5, 4.7, 172.76 GeV |
| cuts | abs(cos θ) &lt; 0.9 for both leptons; mass of the pair above 1 GeV |

### The commands

**All tables**

```sh
escript comparison/sanc/tau_factory.escript
```

The script has no parameters and takes about a second. It prints the four tables of this report in the same order as here, with the published values beside PQCF's. Its output is stored in comparison/sanc/results/tau_factory.md.

### Another energy, polarisation or parameter

Muon pairs at the energy of Belle II, 10.58 GeV, with 70 % left-handed electrons. The energy and the polarisations {P(e⁻), P(e⁺)} are in the last lines; {pair, tau} gives τ pairs.

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
P = #{alpha => 1 / 137.035999084, mz => 91.1876, mw => 80.379, gz => 2.4952,
      mh => 125.25, me => 0.51099895e-3, mmu => 0.1056583745, mtau => 1.77686,
      mt => 172.76},
E = 10.58, B = pq_ee_born:total({pair, muon}, E, {-0.7, 0}, #{cos_max => 0.9, parameters => P}),
io:format("lowest order ~.3f pb, vacuum polarisation ~.4f %~n",
          [B, 200 * pq_ew:delta_alpha(E * E, P)]),
halt().'
```

This prints:

```sh
lowest order 664.632 pb, vacuum polarisation 7.1034 %
```

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    ee_born.lean ee_ll.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 2 of 2 certificates valid".

The scripts, the published values and the stored output are in the folder comparison/sanc [16].

## 10. Conclusion

The lowest order, the vacuum polarisation and the higher-order radiation logarithms of the paper are confirmed. Two points of the higher-order formulas, one coefficient and the logarithm of the muon pairs, should be discussed with the authors; they change the cross section by 0.003 and about 0.09 %.

## References

[1] A. Arbuzov, S. Bondarenko, Y. Dydyshka and others. Effects of electroweak radiative corrections in polarized low-energy electron-positron annihilation into lepton pairs. arXiv preprint (2022). <https://arxiv.org/abs/2206.09469>

[2] T. Abe, I. Adachi, K. Adamczyk and others. Belle II Technical Design Report. arXiv preprint (2010). <https://arxiv.org/abs/1011.0352>

[3] E. Kou, P. Urquijo, W. Altmannshofer and others. The Belle II Physics Book. Prog. Theor. Exp. Phys. (2019). <https://arxiv.org/abs/1808.10567>

[4] M. Achasov, X. C. Ai, R. Aliberti and others. STCF Conceptual Design Report: Volume 1 – Physics & Detector. Front. Phys. 19, 14701 (2024). <https://arxiv.org/abs/2303.15790>

[5] S. Actis, A. Arbuzov, G. Balossini and others. Quest for precision in hadronic cross sections at low energy: Monte Carlo tools vs. experimental data. Eur.Phys.J.C66:585-686 (2010). <https://arxiv.org/abs/0912.0749>

[6] A. B. Arbuzov, G. V. Fedotovich, F. V. Ignatov, E. A. Kuraev, A. L. Sibidanov. Monte-Carlo generator for e+e- annihilation into lepton and hadron pairs with precise radiative corrections. Eur.Phys.J.C46:689-703 (2006). <https://arxiv.org/abs/hep-ph/0504233>

[7] A. B. Arbuzov, G. V. Fedotovich, E. A. Kuraev, N. P. Merenkov, V. D. Rushai, L. Trentadue. Large angle QED processes at e⁺e⁻ colliders at energies below 3 GeV. JHEP 9710, 001 (1997). <https://arxiv.org/abs/hep-ph/9702262>

[8] G. Balossini, C. M. Carloni Calame, G. Montagna, O. Nicrosini, F. Piccinini. Matching perturbative and Parton Shower corrections to Bhabha process at flavour factories. Nucl.Phys.B758:227-253 (2006). <https://arxiv.org/abs/hep-ph/0607181>

[9] S. Jadach, B. F. L. Ward, Z. Was. The Precision Monte Carlo Event Generator KK For Two-Fermion Final States In e+e- Collisions. Comput.Phys.Commun.130:260-325 (2000). <https://arxiv.org/abs/hep-ph/9912214>

[10] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[11] S. Bondarenko, Ya. Dydyshka, L. Kalinovskaya, R. Sadykov, V. Yermolchyk. One-loop electroweak radiative corrections to lepton pair production in polarized electron-positron collisions. Phys. Rev. D 102, 033004 (2020). <https://arxiv.org/abs/2005.04748>

[12] A. B. Arbuzov. Non-singlet splitting functions in QED. Phys.Lett.B470:252-258 (1999). <https://arxiv.org/abs/hep-ph/9908361>

[13] A. Arbuzov, S. Bondarenko, L. Kalinovskaya, R. Sadykov, V. Yermolchyk. Electroweak effects in e⁺ e⁻ → Z H process. arXiv preprint (2021). <https://arxiv.org/abs/2105.11708>

[14] F. Jegerlehner. The running fine structure constant alpha(E) via the Adler function. Nucl.Phys.Proc.Suppl.181-182:135-140 (2008). <https://arxiv.org/abs/0807.4206>

[15] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[16] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

