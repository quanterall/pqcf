# Electroweak corrections to single top quark production recalculated: the tables of arXiv:1008.1859

Quanterall · 2026-12-28  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the one-loop electroweak corrections to single top quark production at the level of quarks, published in [1] for the SANC system. PQCF agrees with the paper for all lowest orders, for the s channel up to 7 TeV, for the subtraction of quark masses, for hard photons, and for every effect of the top quark's width, including that of 0.86 % in the decay. It does not agree with the complete corrections of the two t-channel processes. The paper has 9 to 10 % at all energies; PQCF has 7.0 % at 200 GeV, 0.8 % at 1 TeV and −6.9 % at 7 TeV for b u → t d. Two checks support PQCF. Its box diagrams change with the energy as the theory of W exchange at high energy demands, and its corrections are negative at typical LHC energies, as in an independent calculation by another group. The paper itself reports only rough agreement with earlier work in this channel.

**Keywords:** single top, top quark, electroweak corrections, top quark width, W reggeization, SANC, CompHEP, PQCF, reproduction

## 1. Introduction

Single top quarks are produced by the weak force. In the s channel a quark and an antiquark annihilate to a virtual W, which gives a top quark and an anti-b. In the t channel a b quark and a light quark exchange a W. The t channel is the largest at the LHC, and measures the coupling between top quark, b quark and W directly.

The paper [1] calculates the first-order electroweak corrections to both channels in the SANC system [2, 3], for free quarks at fixed energies. It also returns to the decay of the top quark [4], and puts the top quark's width in the place of the photon's mass as the regulator of soft photons. The QCD corrections are in a sister paper [5]. The results went into the program mcsanc [6, 7]. Other groups calculated the t channel before [8, 9, 10, 11] and after [12].

## 2. What is compared

- **Compared**: the lowest orders; the complete corrections of all three processes at 200, 1000 and 7000 GeV, with quark masses and with their logarithms subtracted; the effect of the top quark's width in production and decay; and the cross sections with a photon of more than 2 GeV, for which the paper has results of CompHEP [13].
- **Not compared in detail**: the corrections to the decays without a width. They are the subject of the report on [4]. The paper now has 6.98 % for t → b μ ν and 7.13 to 7.14 % for t → b u anti-d, with a b quark of 4.7 GeV; PQCF has 7.00 and 7.01 % with a massless b quark. The disagreement for quarks found there remains.
- **Left out**: the width schemes called "overall" and "fixed 2", and the rows for quark masses ten times smaller, which only test the paper's own subtraction. PQCF tests its own in another way, given below.
- **The b quark's mass**: it is exact in PQCF's lowest orders, hard photons and width effects. In the complete corrections only its logarithm is kept.

## 3. Method

**Diagrams**: production is the decay t → b u anti-d with particles moved between the initial and the final state. The same diagrams are evaluated at other values of the two invariants, those of the W and of top and up quark. They were already used for the report on [4]: on-shell scheme [14], coupling α(0), exact reduction to scalar integrals at rational kinematics. For production by exchange the interference of the second form factor of the top quark's vertex depends on the angle, and is included at each angle.

**Scalar integrals**: triangles and boxes with a photon hold in all channels. The box with a Z needed a new routine. It gives the invariants a finite positive imaginary part, for which the integral has no singularity, and extrapolates to zero. It agrees with the earlier routine where that is valid, and has six digits or more there.

**Hard photons**: amplitudes with a photon from all four quarks and from the W, for general masses, summed over a lattice of points in Rust. The integral uses separate variables for photons along each light quark.

**Quark masses**: diagrams and photons are calculated with one small mass for b, u and d. The change to the masses of the paper, or to the MS-bar scheme at the scale M_W, is an integral over the lowest order with the splitting function.

**Width**: the top quark's propagator next to a photon gets the factor z/(z + i m_t Γ), z = 2 p_t·k, the scheme the paper calls "fixed 1". It enters the hard photons, and the infrared divergent parts of the diagrams. The current is then not conserved; the sum over polarisations is −g.

## 4. Results that agree

### Lowest orders

**Lowest-order cross sections in pb. The relative difference is about 10⁻⁷ everywhere.**

|  | GeV | PQCF | published |
|---|---|---|---|
| u anti-d → t anti-b | 200 | 0.30809058 | 0.30809055(1) |
| u anti-d → t anti-b | 1000 | 0.105977197 | 0.105977185(2) |
| u anti-d → t anti-b | 7000 | 0.00223529528 | 0.00223529503(4) |
| b u → t d | 200 | 7.3551163 | 7.3551155(1) |
| b u → t d | 1000 | 48.99341552 | 48.99340951(6) |
| b u → t d | 7000 | 50.82423735 | 50.82423111(8) |
| b anti-d → t anti-u | 200 | 4.495791195 | 4.495790646(3) |
| b anti-d → t anti-u | 1000 | 46.68696167 | 46.68695597(6) |
| b anti-d → t anti-u | 7000 | 50.72449675 | 50.72449055(7) |

### The s channel

**Corrections to u anti-d → t anti-b in per cent.**

| GeV | with quark masses | published | MS-bar | published |
|---|---|---|---|---|
| 200 | 2.25649(84) | 2.297(1) | 6.37304(84) | 6.489(1) |
| 1000 | −2.9291(16) | −2.928(3) | −5.5614(16) | −5.559(3) |
| 7000 | −28.7765(38) | −28.79(1) | −34.8224(38) | −34.84(1) |

At 1000 GeV the two calculations agree within their errors, at 7000 GeV within 0.02 %. At 200 GeV they differ by 0.04 and 0.12 %. This is 21 GeV above the threshold, where the b quark's mass alone changes the lowest order by several per cent. We expect the difference to come from PQCF's massless b quark, but did not calculate that.

### The width of the top quark

**What the width adds to the correction, in per cent. The published values are differences of the paper's rows with and without a width at its smallest cuts; their errors are 0.001 to 0.014.**

|  | GeV | PQCF | published |
|---|---|---|---|
| u anti-d → t anti-b | 200 | 0.0927(81) | +0.099 |
| u anti-d → t anti-b | 1000 | −0.0975(99) | −0.096 |
| u anti-d → t anti-b | 7000 | −0.106(16) | −0.10 |
| b u → t d | 200 | 0.0068(20) | 0.000 |
| b u → t d | 1000 | −0.1036(26) | −0.105 |
| b u → t d | 7000 | −0.1044(59) | −0.111 |
| b anti-d → t anti-u | 200 | −0.0315(11) | −0.039 |
| b anti-d → t anti-u | 1000 | −0.1053(56) | −0.105 |
| b anti-d → t anti-u | 7000 | −0.106(12) | −0.103 |
| t → b μ ν |  | 0.86462(72) | +0.864 |
| t → b u anti-d |  | 0.88064(83) | +0.879 |

All eleven values agree within the errors or 0.008 %. This is a strong test of the infrared parts of the diagrams, and of the hard photons, in all channels.

For a very small width the change does not vanish. Soft photons alone give its limit, for every process:

```sh
-4 Q_t^2 * alpha / (4 pi) = -4 alpha / (9 pi) = -0.103 %
```

At high energies production is already there. In the decay, and close to the threshold of production, photons have little energy and the finite width matters. The large effect in the decay, which the paper notes, is therefore no sign of new physics or of an error: it is a property of this way to introduce a width, which breaks the conservation of the photon's current. A complete calculation for an unstable top quark would not have it.

### Hard photons

**Photons above 2 GeV in u anti-d → t anti-b, in fb.**

| GeV | Γt | m_q, MeV | CompHEP | SANC | PQCF |
|---|---|---|---|---|---|
| 200 | 0 | 66 | 8.172(1) | 8.173(1) | 8.1864(59) |
| 1000 | 0 | 66 | 17.19(1) | 17.19(1) | 17.165(12) |
| 7000 | 0 | 66 | 0.7966(2) | 0.7964(1) | 0.79503(56) |
| 200 | 1.54688 | 66 | 7.788(1) | 7.788(1) | 7.8025(53) |
| 1000 | 1.54688 | 66 | 16.90(1) | 16.91(1) | 16.8810(88) |
| 7000 | 1.54688 | 66 | 0.7884(1) | 0.7884(1) | 0.78698(47) |

**Photons above 2 GeV in b u → t d, in pb. SANC: the paper's fully massive version where it is given.**

| GeV | Γt | m_q, MeV | CompHEP | SANC | PQCF |
|---|---|---|---|---|---|
| 200 | 0 | 66 | 0.2468(1) | 0.2467(1) | 0.246160(52) |
| 1000 | 0 | 66 | 9.078(1) | 9.090(1) | 9.07161(65) |
| 7000 | 0 | 66 | 18.68(1) | 18.45(1) | 18.4090(33) |
| 200 | 1.54688 | 66 | 0.2392(1) | 0.2392(1) | 0.238660(50) |
| 1000 | 1.54688 | 66 | 9.161(1) | 9.174(1) | 9.15610(49) |
| 7000 | 1.54688 | 66 | 18.68(1) | 18.70(1) | 18.6638(27) |
| 200 | 0 | 660 | 0.1740(1) | 0.1740(1) | 0.173654(39) |
| 1000 | 0 | 660 | 7.512(1) | 7.514(1) | 7.49833(77) |
| 7000 | 0 | 660 | 16.11(1) | 16.12(1) | 16.0753(34) |
| 200 | 1.54688 | 660 | 0.1694(1) | 0.1694(1) | 0.169071(37) |
| 1000 | 1.54688 | 660 | 7.597(1) | 7.599(1) | 7.58384(56) |
| 7000 | 1.54688 | 660 | 16.36(1) | 16.37(1) | 16.3301(26) |

**Photons above 2 GeV in b anti-d → t anti-u, in pb.**

| GeV | Γt | m_q, MeV | CompHEP | SANC | PQCF |
|---|---|---|---|---|---|
| 200 | 0 | 66 | 0.1562(1) | 0.1562(2) | 0.155831(8) |
| 1000 | 0 | 66 | 8.620(1) | 8.634(1) | 8.6170(16) |
| 7000 | 0 | 66 | 18.27(1) | 18.33(1) | 18.2818(43) |
| 200 | 1.54688 | 66 | 0.1522(1) | 0.1522(1) | 0.151856(7) |
| 1000 | 1.54688 | 66 | 8.706(1) | 8.717(1) | 8.7009(13) |
| 7000 | 1.54688 | 66 | 18.53(1) | 18.57(1) | 18.5366(34) |
| 200 | 0 | 660 | 0.1032(1) | 0.1032(1) | 0.103005(6) |
| 1000 | 0 | 660 | 7.120(1) | 7.123(1) | 7.1084(15) |
| 7000 | 0 | 660 | 15.98(1) | 15.98(1) | 15.9528(39) |
| 200 | 1.54688 | 660 | 0.1009(1) | 0.1009(1) | 0.100731(6) |
| 1000 | 1.54688 | 660 | 7.204(1) | 7.207(1) | 7.1931(11) |
| 7000 | 1.54688 | 660 | 16.22(1) | 16.24(1) | 16.2076(29) |

The paper does not list the constants of this comparison. PQCF uses those found for the report on [5]: e = 0.31333, sin θ_W = 0.48076, a top quark of 174.3 GeV. They are our inference, and limit the comparison to about 0.3 %. The paper gives the unit of its t-channel tables as fb; the numbers are pb.

One difference between SANC and CompHEP can be decided. For b u → t d at 7000 GeV without a width, SANC has 18.45 and CompHEP 18.68. CompHEP's number is the same as in its row with a width. PQCF has 18.41 without and 18.66 with a width, so SANC's is right.

## 5. Results that differ: the t channel

**Corrections to b u → t d in per cent.**

| GeV | with quark masses | published | MS-bar | published |
|---|---|---|---|---|
| 200 | 3.2337(25) | 6.3146(6) | 6.9622(25) | 10.043(1) |
| 1000 | 0.6455(32) | 8.881(2) | 0.7922(32) | 9.028(2) |
| 7000 | −6.953(14) | 9.587(4) | −6.948(14) | 9.592(4) |

**Corrections to b anti-d → t anti-u in per cent.**

| GeV | with quark masses | published | MS-bar | published |
|---|---|---|---|---|
| 200 | 5.18517(39) | 8.3603(7) | 6.42726(39) | 9.6023(7) |
| 1000 | 0.9316(71) | 9.354(2) | 0.9997(71) | 9.422(2) |
| 7000 | −7.026(17) | 9.572(4) | −7.023(17) | 9.575(4) |

The difference between the two columns of each program, with quark masses and MS-bar, agrees: 3.73 % at 200 GeV for the first process in both. Hard photons agree, and so do the parts that change with the width. What is left are the finite parts of the diagrams in this channel. The differences are 3 % at 200 GeV, 8 % at 1000 GeV and 17 % at 7000 GeV, and nearly the same for both processes.

### Why PQCF's numbers should be right

**The energy dependence of the boxes.** At a fixed momentum transfer and high energy, the exchange of a W together with a photon or a Z must follow a simple law, the reggeization of the W [15]. The correction then changes with the logarithm of the energy squared, with a factor that is an integral over transverse momenta:

```sh
-4 G^2 * (1 + q^2) / pi * integral d^2k / ((k^2 + m^2) ((k - q)^2 + 1))
G = c_W / s_W, m = M_Z for the Z;   G = 1, m: the photon's mass
units of alpha / (4 pi), momenta in units of the W mass, q^2 = -t
```

**Change of the box diagrams per unit of the logarithm of the energy squared.**

|  |  | t / M_W² | PQCF, diagrams | W exchange at high energy |
|---|---|---|---|---|
| Z | b u → t d | −0.001 | −12.288 | −12.299 |
| Z | b u → t d | −1.000 | −21.491 | −21.511 |
| Z | b u → t d | −10.000 | −60.356 | −60.439 |
| Z | b anti-d → t anti-u | −0.001 | −12.309 | −12.299 |
| Z | b anti-d → t anti-u | −1.000 | −21.531 | −21.511 |
| Z | b anti-d → t anti-u | −10.000 | −60.525 | −60.439 |
| photon | b u → t d | −0.001 | −128.952 | −128.953 |
| photon | b u → t d | −1.000 | −134.487 | −134.490 |
| photon | b u → t d | −10.000 | −148.122 | −148.128 |
| photon | b anti-d → t anti-u | −0.001 | −128.969 | −128.953 |
| photon | b anti-d → t anti-u | −1.000 | −134.511 | −134.490 |
| photon | b anti-d → t anti-u | −10.000 | −148.183 | −148.128 |

PQCF's diagrams, which know nothing of this law, follow it to better than 0.2 % for both bosons, both processes and three momentum transfers. The law makes corrections more negative with growing energy. The paper's corrections do not fall between 1000 and 7000 GeV.

**An independent calculation.** The large positive corrections in the scheme with α(0) are mostly due to the coupling. With the Fermi constant as input they are lower by 2Δr = 5.71 %.

**Corrections to b u → t d with the Fermi constant as input, in per cent. The last column is the paper's value less 5.71 %.**

| GeV | PQCF | from the paper |
|---|---|---|
| 200 | 1.2477(25) | 4.33 |
| 300 | −0.1781(17) | — |
| 500 | −2.1681(14) | — |
| 1000 | −4.9207(32) | 3.31 |

In this scheme Frederix, Pagani and Tsinikos [12] find with an automated program that electroweak corrections lower the cross section of the t-channel signature at the LHC by about 3 % of the QCD-corrected value. Their calculation includes the decay and cuts, so it can only be compared in sign and size. PQCF's values between 300 GeV and 1 TeV fit. SANC's program, also with the Fermi constant, has +3.6 % for the LHC [7], which fits with the table's last column. An earlier calculation without hard photons also finds a large reduction [8], and one with them a few per cent [10].

**The paper's own remark.** Its conclusions say that a comparison with [8] or its successors gave "only rough agreement" for the t channel, and that the situation "is not satisfactory".

**The same diagrams in other channels.** PQCF's diagrams are the same functions in the decay, in the s channel and in the t channel. The first two agree with SANC, apart from the known term in the decay to quarks. The vertices, the self-energy and the boxes were followed through zero virtuality of the W into the t channel, and are continuous there.

We do not know what causes the difference in SANC. Leaving out the boxes with a Z would explain the trend between 200 and 1000 GeV, but not the values.

## 6. How the calculation is checked

- The ultraviolet poles cancel in every channel. Diagrams and soft photons together change by less than 0.0002 % in all three processes if the photon's mass squared is a hundred times larger.
- Soft and hard photons together do not depend on the cut, and with the MS-bar subtraction not on the regulating mass.
- The average over the angle changes by 0.004 % or less from 8 to 12 nodes.
- The amplitude with a photon vanishes when the photon's momentum takes the place of its polarisation.
- Triangles and boxes with a photon were compared with separate one-dimensional integrals, or with versions of any precision, at the invariants of all channels.
- Lean 4, a proof assistant [16], checks the algebra: the crossed lowest orders, the interference of the second form factor, the constants of the subtracted splitting function, the charges, the couplings of the exchanged pair, and the limit of a small width [17]. It does not certify the diagrams or the numbers in the tables.

## 7. Limitations

- This is a comparison of numbers. Agreement shows that two calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- The differences raised here have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist. This matters most for the t channel, where we contradict published numbers.
- The numbers in brackets are statistical errors of the photon loop, from eight shifted copies of the lattice. The quadrature over the diagrams adds up to 0.005 %.
- The results are for free quarks at fixed energies. Distributions of quarks in the proton are not included, so there is no number here for the LHC.

## 8. How to reproduce the results

### What you need

A Linux machine with git, Erlang/OTP 27, rebar3 and Rust (cargo). Rust is required here: rebar3 compile builds PQCF's library with it, and both the diagrams and the photon loop use this library. If cargo is missing, a warning is printed and the commands below stop with the error nif_not_loaded. No SANC program and no CompHEP is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout 8ae313a
rebar3 compile
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**The input, from the paper.**

| quantity | value |
|---|---|
| fine structure constant α(0) | 1/137.035999 |
| W boson | mass 80.403 GeV, width 2.141 GeV |
| Z boson | mass 91.1876 GeV |
| Higgs boson | mass 120 GeV |
| top quark | mass 174.2 GeV, width 0 or 1.54688 GeV |
| b, u and d quarks | 4.7, 0.062 and 0.083 GeV |
| c and s quarks, in self-energies only | 1.5 and 0.215 GeV |
| leptons, in self-energies only | 0.51099892 MeV, 0.105658369 and 1.77699 GeV |
| scale of the MS-bar subtraction | M_W (our inference; it reproduces the paper's subtraction) |

**Numerical parameters; the result does not depend on the first three.**

| quantity | value |
|---|---|
| mass of b, u and d as regulators | 10⁻³ of the W mass |
| photon mass squared | 10⁻¹⁴ of the W mass squared |
| cut between soft and hard photons | 10⁻⁵ of half the energy (10⁻⁶ at 7 TeV; 10⁻⁶ and 10⁻⁷ for the width) |
| nodes in the angle | 8 |
| points of the photon loop | 1 million (s channel 4 million) for each of 8 copies and 2 sets of variables |

### The commands

**All tables**

```sh
escript comparison/sanc/single_top.escript
```

This takes about six minutes with Rust on 20 processors. The same command gives the same digits. The output is stored in comparison/sanc/results/single_top.md.

**One part**

```sh
escript comparison/sanc/single_top.escript bu
```

The parts are born, slopes, s, bu, bd, gmu, width and hard; each takes between a few seconds and two minutes. A second argument multiplies the number of points: "bu 0.1" is faster and has larger errors.

### Another energy

The s channel at 500 GeV, for a top quark of 172.5 GeV and a Higgs boson of 125 GeV:

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  O = #{process => s, rs => 500.0, mt => 172.5, mh => 125.0},
  #{born := B, delta := D, msbar := M, error := E} = pq_single_top:correction(O),
  io:format("lowest order ~.6f pb~n", [B]),
  io:format("with quark masses ~.2f %, MS-bar ~.2f %, error ~.2f %~n",
            [100 * D, 100 * M, 100 * E]),
  halt().'
```

This prints:

```sh
lowest order 0.379838 pb
with quark masses 1.73 %, MS-bar 0.54 %, error 0.01 %
```

The option process is s, bu or bd. Further options are mw, mz, gw, alpha, mb, mu, md, mu_f, mass, cut, nodes and points; masses and energies are in GeV, mass in units of the W mass, and cut in units of half the energy. pq_single_top:width_effect(O#{gt => 1.5}) gives what a width of 1.5 GeV adds, in units of α/4π, and pq_single_top:photons(O#{e_min => 2.0}) the cross section in pb with a photon above 2 GeV.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    single_top.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [18].

## 9. Conclusion

The paper's s channel, its hard photons, its subtraction of quark masses and its study of the top quark's width are confirmed. Its complete corrections to the t channel are not. They, and results of later programs with the same formulas, should be checked before they are used further. The authors can test their form factors without PQCF: at a fixed momentum transfer, the box diagrams must follow the law of W exchange at high energy given above.

## References

[1] D. Bardin, S. Bondarenko, L. Kalinovskaya, V. Kolesnikov, W. von Schlippe. Electroweak Radiative Corrections to Single-top Production. Eur. Phys. J. C 71, 1533 (2011). <https://arxiv.org/abs/1008.1859>

[2] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[3] A. Andonov, A. Arbuzov, D. Bardin and others. Standard SANC Modules. Comput. Phys. Commun. 181, 305 (2010). <https://arxiv.org/abs/0812.4207>

[4] D. Bardin, S. Bondarenko, P. Christova, L. Kalinovskaya, V. Kolesnikov, W. von Schlippe. SANCnews: top decays in QCD and EW sectors. Phys. Part. Nucl. Lett. 7, 72 (2010). <https://arxiv.org/abs/0903.1533>

[5] D. Bardin, S. Bondarenko, P. Christova and others. Standard SANC modules for NLO QCD Radiative Corrections to Single-top Production. arXiv preprint (2011). <https://arxiv.org/abs/1110.3622>

[6] D. Bardin, S. Bondarenko, P. Christova and others. SANC integrator in the progress: QCD and EW contributions. (2012). <https://arxiv.org/abs/1207.4400>

[7] S. G. Bondarenko, A. A. Sapronov. NLO EW and QCD proton-proton cross section calculations with mcsanc-v1.01. Comput.Phys.Commun. 184 (2013) 2343-2350 (2013). <https://arxiv.org/abs/1301.3687>

[8] M. Beccaria, G. Macorini, F. M. Renard, C. Verzegnassi. Single top production in the t-channel at LHC: a realistic test of electroweak models. Phys.Rev.D74:013008,2006 (2006). <https://arxiv.org/abs/hep-ph/0605108>

[9] M. Beccaria, G. Macorini, F. M. Renard, C. Verzegnassi. The relevance of virtual electroweak effects in the overall t-channel single top production at LHC. (2006). <https://arxiv.org/abs/hep-ph/0609189>

[10] M. Beccaria, C. M. C. Calame, G. Macorini and others. A complete one-loop calculation of electroweak supersymmetric effects in t-channel single top production at LHC. Phys.Rev.D77:113018,2008 (2008). <https://arxiv.org/abs/0802.1994>

[11] E. Mirabella. Electroweak Corrections to t-channel single top production at the LHC. Nuovo Cim.B123:1111-1117,2008 (2008). <https://arxiv.org/abs/0811.2051>

[12] R. Frederix, D. Pagani, I. Tsinikos. Precise predictions for single-top production: the impact of EW corrections and QCD shower on the t-channel signature. (2019). <https://arxiv.org/abs/1907.12586>

[13] E. Boos, V. Bunichev, M. Dubinin and others. CompHEP 4.4 - Automatic Computations from Lagrangians to Events. Nucl. Instrum. Meth. A 534, 250 (2004). <https://arxiv.org/abs/hep-ph/0403113>

[14] A. Denner. Techniques for the calculation of electroweak radiative corrections at the one-loop level and results for W-physics at LEP200. Fortschr. Phys. 41, 307 (1993). <https://arxiv.org/abs/0709.1075>

[15] J. Bartels, L. N. Lipatov, K. Peters. The Pomeranchuk Singularity and Vector Boson Reggeization in Electroweak Theory. Nucl.Phys.B772:103-132,2007 (2006). <https://arxiv.org/abs/hep-ph/0610303>

[16] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[17] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[18] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

