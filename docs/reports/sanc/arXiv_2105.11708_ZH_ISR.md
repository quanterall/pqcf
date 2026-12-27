# e⁺e⁻ → ZH beyond one loop recalculated: radiation logarithms to the fourth order and three electroweak schemes of arXiv:2105.11708

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the higher-order corrections to e⁺e⁻ → ZH published by the SANC group [1]: the leading logarithms of photon and lepton-pair radiation from the second to the fourth order at 240 and 250 GeV, and the weak corrections in three electroweak schemes. PQCF uses its own method for the logarithms, without a cut between soft and hard photons. All 14 published logarithmic corrections agree within 0.0015 % of the cross section, that is 1.5 units of the last printed digit, and all 18 values of the scheme comparison agree within two units. Two points in the formulas are questioned: the coefficient of one third-order term, which has no visible effect on the numbers, and the logarithm used for muon pairs, which changes the correction by 0.03 to 0.04 %.

**Keywords:** electroweak corrections, initial-state radiation, leading logarithms, structure functions, electron-positron collider, SANC, PQCF, reproduction, Higgs boson

## 1. Introduction

A Higgs factory at 240 to 250 GeV will measure the cross section of e⁺e⁻ → ZH to a few tenths of a per cent. The threshold is near, so photons radiated by the beams change the cross section strongly, and one order of perturbation theory is not enough. The SANC group has added the leading logarithms of the higher orders to its one-loop calculation [2] and has compared three choices of the electroweak input parameters [1].

The corrections come from the group's system SANC [3] and are used in its generator ReneSANCe [4]. Structure functions of the electron in this approximation are treated in [5]; the complete second order of initial-state radiation, beyond the logarithms, is known as well [6]. The methods for electroweak corrections are reviewed in [7], and mixed corrections of the strong and electroweak interactions to this process were calculated in [8, 9]. The colliders for which such precision is needed are CEPC [10], FCC-ee [11] and ILC [12].

## 2. What is compared

- **Compared**: the corrections by photons and pairs at 240 and 250 GeV, order by order (14 values and 2 sums), the sums for two other scales of the logarithm (4), the convergence of the series (8), and the lowest order, the weak correction and their sum in the schemes α(0), Gμ and α(MZ) (18).
- **Not compared**: the two exponentiated forms of the structure functions, and the energy dependence, which the paper shows as figures.

## 3. Method

In the leading logarithmic approximation each beam electron keeps the fraction x of its energy with the probability density D(x), the structure function. The cross section is that at the reduced energy, summed over both beams. The orders of D are built from the splitting function P(x) = (1 + x²)/(1 − x), regularised at x = 1, and a kernel R(x) for an electron that comes from a photon which comes from an electron. With ℓ = (α/2π)(L − 1) for photons, ℓ = (α/2π)L for pairs, and L = log(s/m²) with the electron's mass m, the two beams together give

- photons, order n: ℓⁿ 2ⁿ/n! Pⁿ, where powers are convolutions;
- pairs, order 2: ℓ² (2/3 P + R);
- pairs, order 3: ℓ³ (4/3 P² + 8/27 P + 5/3 P·R + 2c R), with a coefficient c that is discussed below.

The usual way is to split P at a small photon energy into a soft and a hard part. PQCF lets the operators act on the cross section instead of on D: f(y) = σ(ys)/σ(s) is kept as a polynomial in a variable that is regular at the threshold, P and R become matrices on its values, and the n-th order is the n-th power of a matrix. No cut is needed, and the numbers do not change when the number of points is raised from 40 to 64.

The weak corrections are those of our report on the one-loop paper [2], derived anew in PQCF. In the scheme α(MZ) the running of the charge to 1/129.02, and in Gμ the correction Δr to the muon's decay, is taken out once for each power of α of the lowest order; the coupling inside the loops stays α(0).

## 4. Radiation order by order

**The leading logarithms in per cent of the lowest order.**

| √s, GeV |  | γ, L² | e⁺e⁻, L² | μ⁺μ⁻, L² | γ, L³ | e⁺e⁻, L³ | μ⁺μ⁻, L³ | γ, L⁴ | sum |
|---|---|---|---|---|---|---|---|---|---|
| 240 | published | 0.500(1) | −0.163(1) | −0.097(1) | 0.078(1) | 0.008(1) | 0.005(1) | −0.010(1) | 0.322(1) |
|  | PQCF | 0.5014 | −0.1632 | −0.0966 | 0.0779 | 0.0084 | 0.0050 | −0.0099 | 0.3230 |
| 250 | published | −0.099(1) | −0.119(1) | −0.070(1) | 0.094(1) | −0.004(1) | −0.003(1) | −0.007(1) | −0.207(1) |
|  | PQCF | −0.0982 | −0.1186 | −0.0703 | 0.0934 | −0.0043 | −0.0026 | −0.0070 | −0.2075 |

The muon pairs are calculated here as the published numbers require: see the section on open points.

**The sum of all these corrections in per cent when the logarithm's scale is not √s.**

| √s, GeV | scale | published | PQCF |
|---|---|---|---|
| 240 | 2√s | 0.361(1) | 0.3615 |
| 240 | √s/2 | 0.286(1) | 0.2870 |
| 250 | 2√s | −0.228(1) | −0.2285 |
| 250 | √s/2 | −0.187(1) | −0.1872 |

**The cross section with photon radiation up to the order N. The paper divides by its exponentiated form of the third order, PQCF by its own sum of eight orders.**

| √s, GeV |  | N = 1 | N = 2 | N = 3 | N = 4 |
|---|---|---|---|---|---|
| 240 | published | 0.9934 | 0.9993 | 1.0002 | 1.0001 |
|  | PQCF | 0.9933 | 0.9992 | 1.0001 | 1.0000 |
| 250 | published | 1.0001 | 0.9990 | 1.0000 | 0.9999 |
|  | PQCF | 1.0001 | 0.9990 | 1.0001 | 1.0000 |

The different denominators explain differences of 0.0001 in the last table. Both show that four orders give the cross section to 10⁻⁴.

## 5. Three electroweak schemes

**Lowest order, weak correction and their sum in three schemes.**

| √s, GeV | scheme | lowest order, fb | PQCF | weak, % | PQCF | sum, fb | PQCF |
|---|---|---|---|---|---|---|---|
| 240 | α(0) | 225.74(1) | 225.73 | 2.72(1) | 2.724 | 231.88(1) | 231.88 |
|  | Gμ | 240.43(1) | 240.43 | −2.99(1) | −2.988 | 233.25(1) | 233.25 |
|  | α(MZ) | 254.65(1) | 254.66 | −8.97(1) | −8.975 | 231.80(1) | 231.80 |
| 250 | α(0) | 225.59(1) | 225.59 | 2.47(1) | 2.473 | 231.17(1) | 231.17 |
|  | Gμ | 240.27(1) | 240.27 | −3.24(1) | −3.239 | 232.49(1) | 232.49 |
|  | α(MZ) | 254.49(1) | 254.49 | −9.22(1) | −9.226 | 231.01(1) | 231.01 |

The lowest order and the correction agree in all schemes. The spread of the sums, 0.6 % between the lowest and the highest, is a measure of the missing second order of the weak corrections.

## 6. Two open points

- **The coefficient c.** The paper prints −1/9 for the term R in the third order of D. Expanding the evolution equations of electrons and photons, with the same running coupling everywhere, gives 2/9: −1/9 from the vacuum polarisation of the exchanged photon and +1/3 from the running of the coupling. The other coefficients of the paper follow from the same expansion. Lean 4 checks it [13]. The term changes the ZH cross section by less than 0.0001 %, so the published numbers of this paper cannot decide between the two. Those of the group's later paper on muon pairs at 5 and 7 GeV [14] can: they were calculated with −1/9, and two of them would be 0.003 % larger with 2/9.
- **Muon pairs.** The published corrections by μ⁺μ⁻ pairs are those by e⁺e⁻ pairs times L(μ)/L(e), with L(μ) = log(s/m²) for the muon's mass; this is how the table above is calculated. We expect another logarithm. The mass of the pair cuts off the collinear radiation of the heavy photon as well, which gives L(μ)² instead of L(e)·L(μ), and an incoming electron cannot turn into a muon that annihilates with the other beam's positron, so the term R should be absent. The next table shows the effect.

**The correction by muon pairs in the second order, per cent.**

| √s, GeV | with L(e)·L(μ) and the singlet term, as published | with L(μ)² and without it |
|---|---|---|
| 240 | −0.0966 | −0.0576 |
| 250 | −0.0703 | −0.0425 |

## 7. How the calculation is checked

- On powers of the energy the operators P and R have known eigenvalues, which PQCF reproduces to 10⁻⁵.
- The first order agrees to 10⁻⁸ with a direct integration over the photon's energy.
- Lean 4, a proof assistant, checks the expansion of the evolution equations up to the third order, the product form of the kernel R and the conservation of momentum [13]. It does not certify the numbers in the tables, which are double-precision results.

## 8. Limitations

- This is a comparison of numbers. Agreement shows that two calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- The differences and questions raised here have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.
- Only leading logarithms are treated here. The part of the first order without a logarithm is in the one-loop calculation; from the second order on it is neglected, as in the paper.

## 9. How to reproduce the results

### What you need

A Linux machine with git, Erlang/OTP 27 and rebar3. Nothing else is needed for the numbers: no SANC program, no Python and no Rust. The commands below were run in a new clone at the commit given.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout 4af9dd6
rebar3 compile
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**The input of the calculation.**

| quantity | value |
|---|---|
| fine structure constant α(0) | 1/137.03599976 |
| Gμ; α(MZ) | 1.16637·10⁻⁵ GeV⁻²; 1/129.02 |
| W mass | 80.4514958 GeV |
| Z mass; Z width | 91.1876 GeV; 2.49977 GeV |
| Higgs mass | 125 GeV |
| electron; muon mass | 0.51099907 MeV; 105.658389 MeV |
| light quarks u, d, s | 0.062, 0.083, 0.215 GeV |
| c, b, t quarks; τ lepton | 1.5, 4.7, 173.8 GeV; 1.77705 GeV |
| cuts | none |

The paper refers for its input to the one-loop paper [2].

### The commands

**All tables**

```sh
escript comparison/sanc/zh.escript
```

The script has no parameters and takes about a second. It prints the five tables of this report in the same order as here, with the published values beside PQCF's. Its output is stored in comparison/sanc/results/zh.md.

### Another energy, polarisation or parameter

The logarithms at 365 GeV, for example, need the energy in the third line. P holds the constants, and the option order => N of pq_qed_ll:moments the number of photon orders.

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
P = #{alpha => 1 / 137.03599976, mw => 80.4514958, mz => 91.1876,
      gz => 2.49977, mh => 125.0},
E = 365.0, Me = 0.51099907e-3, Y0 = math:pow((91.1876 + 125.0) / E, 2),
S = fun(X) -> pq_ee_born:total(higgs_z, X, {0, 0}, #{parameters => P}) end,
F = fun(Y) -> S(E * math:sqrt(max(Y, Y0 * (1 + 1.0e-13)))) / S(E) end,
L = fun(Shift) -> pq_qed_ll:log_factor(1 / 137.03599976, E * E / (Me * Me), Shift) end,
C = pq_qed_ll:corrections(pq_qed_ll:moments(F, Y0, #{}), #{photon => L(1), pair => L(0)}),
[io:format("~p: ~s~n", [K, [io_lib:format("~9.4f", [100 * X]) || X <- V]])
 || {K, V} <- lists:sort(maps:to_list(C))],
halt().'
```

This prints the pairs' second and third order and the photons' first to fourth order in per cent:

```sh
pairs:    0.1176  -0.0238
photons:    6.0918  -0.8919   0.0034   0.0023
```

The coefficient c is 2/9 here; the option singlet => -1/9 of pq_qed_ll:corrections takes the paper's.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    ee_ll.lean ee_weak_zh.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 2 of 2 certificates valid".

The scripts and the published values are in the folder comparison/sanc [15].

## 10. Conclusion

The higher-order corrections of the paper are confirmed by a different method, as are its weak corrections in three schemes. For the precision of 0.1 % planned at Higgs factories the muon pairs' logarithm should be settled: it changes the cross section by up to 0.04 %.

## References

[1] A. Arbuzov, S. Bondarenko, L. Kalinovskaya, R. Sadykov, V. Yermolchyk. Electroweak effects in e⁺ e⁻ → Z H process. arXiv preprint (2021). <https://arxiv.org/abs/2105.11708>

[2] S. Bondarenko, Ya. Dydyshka, L. Kalinovskaya, L. Rumyantsev, R. Sadykov, V. Yermolchyk. One-loop electroweak radiative corrections to polarized e⁺e⁻ → ZH. Phys. Rev. D 100, 073002 (2019). <https://arxiv.org/abs/1812.10965>

[3] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[4] R. Sadykov, V. Yermolchyk. Polarized NLO EW e⁺e⁻ cross section calculations with ReneSANCe-v1.0.0. arXiv preprint (2020). <https://arxiv.org/abs/2001.10755>

[5] A. B. Arbuzov. Non-singlet splitting functions in QED. Phys.Lett.B470:252-258 (1999). <https://arxiv.org/abs/hep-ph/9908361>

[6] J. Blümlein, A. De Freitas, C. Raab, K. Schönwald. The O(α²) Initial State QED Corrections to e⁺e⁻ → γ*/Z₀*. arXiv preprint (2020). <https://arxiv.org/abs/2003.14289>

[7] A. Denner, S. Dittmaier. Electroweak Radiative Corrections for Collider Physics. arXiv preprint (2019). <https://arxiv.org/abs/1912.06823>

[8] Y. Gong, Z. Li, X. Xu, L. L. Yang, X. Zhao. Mixed QCD-EW corrections for Higgs boson production at e⁺e⁻ colliders. Phys. Rev. D 95, 093003 (2017). <https://arxiv.org/abs/1609.03955>

[9] Q.-F. Sun, F. Feng, Y. Jia, W.-L. Sang. Mixed electroweak-QCD corrections to e⁺e⁻→ HZ at Higgs factory. Phys. Rev. D 96, 051301 (2017). <https://arxiv.org/abs/1609.03995>

[10] The CEPC Study Group. CEPC Conceptual Design Report: Volume 2 - Physics & Detector. arXiv preprint (2018). <https://arxiv.org/abs/1811.10545>

[11] A. Blondel, J. Gluza, S. Jadach and others. Theory for the FCC-ee: Report on the 11th FCC-ee Workshop. CERN Yellow Reports: Monographs, CERN-2020-003 (2019). <https://arxiv.org/abs/1905.05078>

[12] H. Baer, T. Barklow, K. Fujii and others. The International Linear Collider Technical Design Report - Volume 2: Physics. arXiv preprint (2013). <https://arxiv.org/abs/1306.6352>

[13] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[14] A. Arbuzov, S. Bondarenko, Y. Dydyshka and others. Effects of electroweak radiative corrections in polarized low-energy electron-positron annihilation into lepton pairs. arXiv preprint (2022). <https://arxiv.org/abs/2206.09469>

[15] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

