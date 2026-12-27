# Top quark decays and single-top production with one gluon recalculated: the tables of arXiv:1110.3622

Quanterall · 2026-12-27  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the first-order QCD corrections to the decays of the top quark and to its single production, published in [1] for the SANC system. PQCF agrees with SANC for all lowest orders, for the decay to leptons, for the s channel and for both t-channel processes, with and without a width of the top quark in its propagator. One result differs: for the decay to a pair of quarks the paper has −19.9 %, PQCF −5.0 %. The difference is a term with π² in the correction of the light pair, whose value αs/π is well known. For hard gluons in the t channel at 1 and 7 TeV, where SANC and CompHEP differ by 0.3 %, PQCF confirms SANC. A formula of the paper for the regularisation by the width lacks a constant, which compensates a mismatch in the limit of zero width.

**Keywords:** top quark, single top, QCD corrections, top quark width, SANC, CompHEP, PQCF, reproduction

## 1. Introduction

Single top quarks are produced by the weak interaction [2]. The rate measures the coupling of top and bottom quark to the W boson directly. Calculations with first-order QCD corrections exist for production and decay [3, 4], and corrections beyond that order for the width [5] and for the t channel [6].

The paper [1] describes the QCD part of these processes in the SANC system [7, 8]; the electroweak part is in [9, 10]. It gives numbers for the decays, for the s channel and for the two processes of the t channel, and compares hard gluons with CompHEP [11]. Its special topic is the width of the top quark. In the propagator next to a gluon it takes the place of the infrared regularisation for that quark.

## 2. What is compared

- **Compared**: the lowest orders; the corrections to the decays to leptons and to quarks, for three masses of the b quark and four widths; the corrections in the s channel at three energies, for four masses and three widths; the corrections in the t channel for two processes at three energies, with and without subtraction of the light quarks' masses; and the cross sections and widths with a hard gluon.
- **Not compared**: electroweak corrections, which are in the sister papers; the t channel at 200 GeV for intermediate widths; and the independence of the soft cut, which has its own check here. For the three charged leptons the paper gives equal values for hard gluons; only the muon is calculated here.

## 3. Method

Colour forbids an interference between gluons from the two quark lines. Each line has its own correction, and they add up.

**Virtual gluons**: the vertex with two massive quarks is an integral over two Feynman parameters. One is done in closed form, the other numerically. Above the threshold the path of integration is moved into the complex plane. The quarks are on their mass shells and the infrared divergence is regulated by a small gluon mass, which cancels against soft gluons.

**Hard gluons**: the amplitudes are evaluated numerically for all helicities and quark masses, and integrated by a quasi-Monte Carlo method over the full phase space. The inner loop is written in Rust; an Erlang version gives the same digits.

**The width**: the top quark's propagator next to the gluon has the width, and its emission amplitude the factor z/(z − i mΓ), with z = 2 p·k, as in [10]. The current is then no longer conserved, and the result depends on the gauge of the gluon. The published values are reproduced with the sum −g over the gluon's polarisations. With two transverse polarisations in the top quark's rest frame the width would have nearly no effect on the decay with hard gluons. The complex-mass scheme [12] is a method without this problem.

**The light quarks** have small masses, whose logarithms remain in the cross sections. The columns "MS-bar" have them subtracted at the scale of the W mass, for both incoming quarks.

## 4. Results

### Lowest order

**Lowest orders. The input is that of the paper.**

| quantity | published | PQCF |
|---|---|---|
| Γ(t → b μ ν), m_b = 4.7, GeV | 0.149094 | 0.1490946 |
| Γ(t → b μ ν), m_b = 1.0, GeV | 0.149466 | 0.1494661 |
| Γ(t → b μ ν), m_b = 0.1, GeV | 0.149483 | 0.1494835 |
| Γ(t → b u anti-d), m_b = 4.7, GeV | 0.447284 | 0.4472849 |
| Γ(t → b u anti-d), m_b = 1.0, GeV | 0.448399 | 0.4483996 |
| Γ(t → b u anti-d), m_b = 0.1, GeV | 0.448451 | 0.4484519 |
| σ(u anti-d → t anti-b), 200 GeV, fb | 308.09055 | 308.090583 |
| σ(u anti-d → t anti-b), 1000 GeV, fb | 105.97718 | 105.977197 |
| σ(u anti-d → t anti-b), 7000 GeV, fb | 2.2352950 | 2.235295 |
| σ(b u → t d), 200 GeV, pb | 7.3551153 | 7.355116 |
| σ(b u → t d), 1000 GeV, pb | 48.993407 | 48.993416 |
| σ(b u → t d), 7000 GeV, pb | 50.824228 | 50.824237 |
| σ(b anti-d → t anti-u), 200 GeV, pb | 4.4957906 | 4.495791 |
| σ(b anti-d → t anti-u), 1000 GeV, pb | 46.6869560 | 46.686962 |
| σ(b anti-d → t anti-u), 7000 GeV, pb | 50.72449 | 50.724497 |

All 15 values agree within about one unit of the last published digit.

### Decay to leptons

**t → b μ ν: correction in per cent of the lowest order.**

| m_b, GeV | Γt = 1.5517 GeV | published | Γt / 10 | published | Γt / 100 | published | Γt = 0 | published |
|---|---|---|---|---|---|---|---|---|
| 4.7 | −7.8822(57) | −7.881(1) | −8.3839(77) | −8.384(1) | −8.4412(94) | −8.436(2) | −8.4355(69) | −8.437(2) |
| 1.0 | −7.7278(70) | −7.726(1) | −8.4515(94) | −8.448(1) | −8.532(11) | −8.523(2) | −8.520(14) | −8.530(2) |
| 0.1 | −7.3673(78) | −7.362(1) | −8.425(11) | −8.418(1) | −8.540(12) | −8.526(2) | −8.515(22) | −8.537(3) |

All twelve values agree within 1.3 of PQCF's errors.

### Decay to quarks

**t → b u anti-d: correction in per cent of the lowest order.**

| m_b, GeV | Γt = 1.5517 GeV | published | Γt / 10 | published | Γt / 100 | published | Γt = 0 | published |
|---|---|---|---|---|---|---|---|---|
| 4.7 | −4.4764(57) | −19.39(2) | −4.9782(77) | −19.89(2) | −5.0356(94) | −19.94(2) | −5.0300(69) | −19.94(1) |
| 1.0 | −4.3221(70) | −19.25(2) | −5.0460(94) | −19.96(2) | −5.127(11) | −20.02(2) | −5.115(14) | −20.00(1) |
| 0.1 | −3.9618(78) | −18.88(2) | −5.020(11) | −19.95(2) | −5.135(12) | −20.05(2) | −5.110(22) | −20.03(2) |

Here PQCF differs from the paper by 14.9 for every mass and width. The line of top and bottom gives the same correction as in the decay to leptons. The rest comes from the light pair alone:

**The correction of the pair of quarks from the W, in per cent.**

|  | PQCF |
|---|---|
| virtual, soft and hard parts with quarks of 0.1 GeV | 3.413(11) |
| αs/π, for massless quarks | 3.41 |
| the same without the term C_F αs/π · π²/3 | −11.53 |
| published: decay to quarks − decay to leptons, m_b = 4.7 GeV, Γt = 0 | −11.50 |

For massless quarks the correction to the decay of a W into quarks is αs/π, 3.41 % here. It holds for all masses of the W and all energies, and is the same as in the annihilation of electrons and positrons into quarks. PQCF finds it also as the sum of virtual, soft and hard parts. The paper has −11.50 %. This is what remains when the term C_F αs/π · π²/3 = 14.94 % is left out of the virtual part. That term comes from the logarithm of a negative argument for a pair from a decaying W, as opposed to the exchange of one. The same term is present in the paper's s channel, whose values agree.

We therefore think that the published values for t → b u anti-d are wrong, and that the correction is −5.0 %. The first paper of the group on this decay [9] also has about −20 %. The cause of the difference in SANC is not known to us; a missing term is an inference from the numbers.

### s channel

**u anti-d → t anti-b: corrections in per cent, energies in GeV.**

| GeV | Γt | δ | published | δ, MS-bar | published |
|---|---|---|---|---|---|
| 200 | 0 | −221.434(27) | −221.41(1) | 70.509(27) | 70.51(1) |
| 1000 | 0 | 243.902(116) | 243.90(1) | 60.947(116) | 60.95(1) |
| 7000 | 0 | 687.375(64) | 687.34(1) | 267.314(64) | 267.28(1) |
| 200 | 1.5517 | −221.031(17) | −221.02(1) | 70.912(17) | 70.90(1) |
| 1000 | 1.5517 | 243.953(91) | 243.99(1) | 60.998(91) | 61.03(1) |
| 7000 | 1.5517 | 687.467(46) | 687.40(1) | 267.407(46) | 267.34(1) |

**u anti-d → t anti-b at 200 GeV: correction in per cent after the subtraction.**

| m_b, GeV | Γt = 1.5517 GeV | published | Γt / 100 | published | Γt = 0 | published |
|---|---|---|---|---|---|---|
| 4.70 | 70.912(18) | 70.90(1) | 70.488(22) | 70.50(1) | 70.508(29) | 70.51(1) |
| 1.00 | 69.643(27) | 69.65(1) | 68.596(34) | 68.64(1) | 68.612(73) | 68.62(1) |
| 0.10 | 70.438(50) | 70.44(1) | 68.491(63) | 68.54(1) | 68.504(129) | 68.52(1) |
| 0.01 | 71.337(84) | 71.30(1) | 68.490(104) | 68.55(1) | 68.498(172) | 68.52(1) |

All 24 values agree within 1.5 of PQCF's errors. For Γt = 0 at 200 GeV and a light b quark the closed formula of the paper gives the same without Monte Carlo.

### t channel

**b u → t d: corrections in per cent, energies in GeV.**

| GeV | Γt | m_q | δ | published | δ, MS-bar | published |
|---|---|---|---|---|---|---|
| 200 | 0 | 62, 83 MeV | −178.090(100) | −178.06(1) | 38.865(100) | 38.88(1) |
| 1000 | 0 | 62, 83 MeV | −10.852(204) | −10.90(2) | −2.652(204) | −2.70(2) |
| 7000 | 0 | 62, 83 MeV | −0.393(152) | −0.50(3) | −0.136(152) | −0.23(3) |
| 200 | 0 | a tenth | −218.411(109) | — | 38.859(109) | 38.88(2) |
| 1000 | 0 | a tenth | −12.755(228) | — | −2.669(228) | −2.73(4) |
| 7000 | 0 | a tenth | −0.487(192) | — | −0.168(192) | −0.22(5) |
| 200 | 1.5517 | 62, 83 MeV | −175.806(95) | −175.77(1) | — | — |
| 1000 | 1.5517 | 62, 83 MeV | −10.286(197) | −10.29(3) | — | — |
| 7000 | 1.5517 | 62, 83 MeV | 0.121(232) | 0.097(29) | — | — |

**b anti-d → t anti-u: corrections in per cent, energies in GeV.**

| GeV | Γt | m_q | δ | published | δ, MS-bar | published |
|---|---|---|---|---|---|---|
| 200 | 0 | 62, 83 MeV | −172.655(109) | −172.64(1) | 45.888(109) | 45.88(1) |
| 1000 | 0 | 62, 83 MeV | −14.922(202) | −14.95(2) | −2.947(202) | −2.98(2) |
| 7000 | 0 | 62, 83 MeV | −0.881(154) | −0.99(3) | −0.294(154) | −0.38(3) |
| 200 | 0 | a tenth | −214.022(122) | — | 45.881(122) | 45.91(2) |
| 1000 | 0 | a tenth | −17.703(228) | — | −2.964(228) | −3.01(4) |
| 7000 | 0 | a tenth | −1.056(198) | — | −0.327(198) | −0.42(5) |
| 200 | 1.5517 | 62, 83 MeV | −170.150(103) | −170.12(1) | — | — |
| 1000 | 1.5517 | 62, 83 MeV | −14.337(202) | −14.35(2) | — | — |
| 7000 | 1.5517 | 62, 83 MeV | −0.367(228) | −0.40(3) | — | — |

All values agree within PQCF's errors. The subtracted corrections do not depend on the light quarks' masses. The size of the corrections before the subtraction, up to −178 %, only reflects the logarithms of these masses.

### Hard gluons in the t channel

**b u → t d with a gluon above 2 GeV, in pb.**

| GeV | Γt | m_q, MeV | CompHEP | SANC | PQCF |
|---|---|---|---|---|---|
| 200 | 0 | 66 | 17.908(1) | 17.904(1) | 17.9103(22) |
| 1000 | 0 | 66 | 415.04(6) | 416.39(1) | 416.550(66) |
| 7000 | 0 | 66 | 617.40(6) | 618.94(1) | 619.209(68) |
| 200 | 1.5517 | 66 | 17.761(1) | 17.760(1) | 17.7631(21) |
| 1000 | 1.5517 | 66 | 404.29(6) | 405.63(1) | 405.651(60) |
| 7000 | 1.5517 | 66 | 574.02(6) | 575.62(1) | 575.460(70) |
| 200 | 1.5517 | 660 | 11.792(1) | 11.789(1) | 11.8000(17) |
| 1000 | 1.5517 | 660 | 286.79(7) | 287.08(1) | 287.299(45) |
| 7000 | 1.5517 | 660 | 400.29(2) | 400.48(1) | 400.579(50) |

**b anti-d → t anti-u with a gluon above 2 GeV, in pb.**

| GeV | Γt | m_q, MeV | CompHEP | SANC | PQCF |
|---|---|---|---|---|---|
| 200 | 0 | 66 | 10.335(1) | 10.332(1) | 10.3368(15) |
| 1000 | 0 | 66 | 388.74(7) | 389.87(1) | 390.027(64) |
| 7000 | 0 | 66 | 615.5(1) | 616.86(1) | 617.136(72) |
| 200 | 1.5517 | 66 | 10.245(1) | 10.241(1) | 10.2449(14) |
| 1000 | 1.5517 | 66 | 378.21(7) | 379.35(1) | 379.372(58) |
| 7000 | 1.5517 | 66 | 572.0(1) | 573.59(1) | 573.427(72) |
| 200 | 1.5517 | 660 | 6.641(1) | 6.640(1) | 6.6450(11) |
| 1000 | 1.5517 | 660 | 266.75(2) | 266.83(1) | 267.045(44) |
| 7000 | 1.5517 | 660 | 398.68(4) | 398.83(1) | 398.935(50) |

SANC and CompHEP differ by up to 0.3 % at 1000 and 7000 GeV for quarks of 66 MeV. The paper leaves the reason open and mentions poor statistical convergence. PQCF agrees with SANC there within 0.05 %, and lies above CompHEP by about 20 times its own error. For quarks of 660 MeV all three are close to each other.

The paper does not list the constants for this comparison, but names CompHEP's default setup and "the α(0) scheme". The values do not fit with α(0). They fit with a coupling e = 0.31333, sin θ_W = 0.48076, a W mass of 79.96 GeV that follows from it, and a top quark mass of 174.3 GeV. PQCF used these values. They are our inference, and limit the comparison with SANC to about 0.1 %.

### Hard gluons in the s channel and in decays

**u anti-d → t anti-b with a gluon above 2 GeV, in fb.**

| GeV | fb: published, Γt = 0 | PQCF | width / no width: published | PQCF |
|---|---|---|---|---|
| 200 | 729.28 | 731.711(46) | 0.99600 | 0.99593 |
| 1000 | 1634.00 | 1633.25(13) | 0.99890 | 0.99881 |
| 7000 | 71.23 | 71.167(97) | 0.99598 | 0.99592 |

**Decay widths with a gluon above a cut, in MeV. The cut holds in the top quark's rest frame, or in that of the gluon and the pair.**

| decay, cut | MeV: published, Γt = 0 | PQCF | width / no width: published | PQCF |
|---|---|---|---|---|
| b μ ν, 5 GeV | 72.28 | 71.0644(37) | 0.99322 | 0.99316 |
| b μ ν, 10 GeV | 47.20 | 46.4390(26) | 0.99788 | 0.99783 |
| b μ ν, 5 GeV, pair's frame | 96.45 | 94.836(34) | 0.97940 | 0.97929 |
| b μ ν, 10 GeV, pair's frame | 67.49 | 66.402(24) | 0.99397 | 0.99393 |
| b u anti-d, 5 GeV | 1296.30 | 1272.154(61) | 0.99892 | 0.99885 |
| b u anti-d, 10 GeV | 819.80 | 804.228(44) | 0.99963 | 0.99962 |
| b u anti-d, 5 GeV, pair's frame | 1245.60 | 1211.01(12) | 0.99518 | 0.99513 |
| b u anti-d, 10 GeV, pair's frame | 763.09 | 742.391(79) | 0.99840 | 0.99837 |

The ratios of the widths with and without Γt agree within about 0.0001. The absolute decay widths of the paper are 1.6 to 2.8 % larger than PQCF's. They were made with an older version of CompHEP, whose constants we do not know; the small difference in the s channel at 200 GeV, close to the threshold, corresponds to 0.03 GeV in the masses. So these tables confirm the effect of the width, not the absolute values.

## 5. A constant in the regularisation by the width

With the width as a regulator, the correction for Γt → 0 should tend to that for Γt = 0. The paper proves this for the s channel, and shows it numerically for the others. The proof uses the derivative of a two-point function, printed as ln(Γt/mt)/mt². The integral that defines it is

```sh
derivative x mt^2 = - integral from 0 to 1 of (1 - x) x / (x^2 + (Gt/mt)^2) dx
                  = ln(Gt/mt) + 1 + terms that vanish with Gt
```

With the constant 1 the correction would be smaller by C_F αs/π = 4.5 % for all processes, and it would not have the right limit. Without it the limit is right. So the printed form works, but as a prescription: soft emission near the top quark's pole is cut off by the width differently in real and in virtual gluons, and the difference is just this constant. PQCF follows the paper here. We recommend to state this choice explicitly.

## 6. How the calculation is checked

- The sum of virtual, soft and hard parts does not depend on the cut between soft and hard gluons.
- In the limit of a light b quark the massive calculation for the s channel reproduces the closed formula of the paper.
- The light quarks' line in the t channel was calculated a second time without Monte Carlo and without quark masses, from the coefficient functions of deep inelastic scattering [13]. This check found an error in our own first version: the integral over the scattering angle was 0.35 % off at 7 TeV, because its integrand has a squared logarithm at one end. Both now agree within the errors, and the check is part of the tests.
- The Rust and the Erlang version agree to 10⁻⁹ or better at the same points.
- Lean 4, a proof assistant [14], checks the algebra on which the program relies: the trace of the lowest order, the sign of the imaginary part along the complex path, the width's factor in the amplitude, the split of the integral for the constant above, and the sampling density [15]. It does not certify the numbers in the tables.

## 7. Limitations

- This is a comparison of numbers. Agreement shows that two calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- The differences and questions raised here have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.
- PQCF's values with a hard gluon have statistical errors, estimated from eight shifted copies of the sampling lattice. For the total corrections in the t channel they are up to 0.2 %, larger than SANC's.
- All cross sections are for quarks, not for protons.

## 8. How to reproduce the results

### What you need

A Linux machine with git, Erlang/OTP 27 and rebar3. Rust (cargo) is recommended: if it is installed, rebar3 compile also builds the fast library. Without it a warning is printed, the digits are the same, and the Monte Carlo parts are much slower. No SANC program and no CompHEP is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout f45f0ad
rebar3 compile
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**The input for the corrections, from the paper.**

| quantity | value |
|---|---|
| fine structure constant α(0) | 1/137.035999 |
| strong coupling | 0.107 |
| W boson | mass 80.403 GeV, width 2.141 GeV |
| Z boson | mass 91.1876 GeV |
| top quark | mass 174.2 GeV, width 0 or 1.5517 GeV |
| b quark | mass 4.7 GeV, or as given in the tables |
| u and d quark | 62 and 83 MeV |
| scale of the subtraction | mass of the W boson |

**The input for the tables with hard gluons, inferred.**

| quantity | value |
|---|---|
| electromagnetic coupling e | 0.31333 |
| sin θ_W | 0.48076 |
| strong coupling | 0.12201 (from the paper) |
| Z boson | mass 91.1876 GeV |
| W boson | mass 91.1876 · cos θ_W = 79.958 GeV, width 2.08895 GeV |
| top and b quark | mass 174.3 and 4.7 GeV |
| u and d quark | 66 or 660 MeV (from the paper) |

### The commands

**All tables**

```sh
escript comparison/sanc/top_gluon.escript
```

This takes about eight minutes with Rust on 20 processors. The optional argument is the number of points in millions for each of 8 copies of the sampling lattice; the tables were made with the default, 1. With 0.2 it takes about one minute, with larger errors. The same command gives the same digits. The output is stored in comparison/sanc/results/top_gluon.md.

### Another mass, energy or coupling

A top quark of 172.5 GeV, its decay to leptons with another strong coupling, and the t channel at 500 GeV:

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  Show = fun(N, X, D) -> io:format("~s ~.3f(~.3f) %~n", [N, 100 * X, 100 * D]) end,
  #{delta := {A, DA}} = pq_top_gluon:width(#{mt => 172.5, alpha_s => 0.1078}),
  Show("t -> b mu nu, 172.5 GeV  ", A, DA),
  #{delta := B, error := DB, born := X} = pq_top_gluon:exchange(#{process => bu,
      rs => 500.0, m1 => 0.062, m2 => 0.083, cut => 0.005, mt => 172.5}),
  Show("b u -> t d, 500 GeV      ", B, DB),
  io:format("its lowest order          ~.4f pb~n", [X]),
  halt().'
```

This prints:

```sh
t -> b mu nu, 172.5 GeV   -8.490(0.024) %
b u -> t d, 500 GeV       -30.934(0.200) %
its lowest order          43.5345 pb
```

The module's functions are width (decays), cross (s channel), exchange (t channel) and hard (gluons above a cut). Further options are mb, gt (the top quark's width), mw, gw, alpha, sw2, mu_f, points and cut, in GeV.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    top_gluon.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [16].

## 9. Conclusion

The QCD corrections of the paper are confirmed for the decay to leptons and for all three production processes. For the decay to quarks a correction of −5.0 % should replace −19.9 %. The authors can test this quickly: the correction of the light pair alone must be αs/π.

## References

[1] D. Bardin, S. Bondarenko, P. Christova and others. Standard SANC modules for NLO QCD Radiative Corrections to Single-top Production. arXiv preprint (2011). <https://arxiv.org/abs/1110.3622>

[2] T. Stelzer, Z. Sullivan, S. Willenbrock. Single-top-quark production at hadron colliders. Phys. Rev. D 58, 094021 (1998). <https://arxiv.org/abs/hep-ph/9807340>

[3] B. W. Harris, E. Laenen, L. Phaf, Z. Sullivan, S. Weinzierl. The fully differential single-top-quark cross section in next-to-leading order QCD. Phys. Rev. D 66, 054024 (2002). <https://arxiv.org/abs/hep-ph/0207055>

[4] J. Campbell, R. K. Ellis, F. Tramontano. Single top production and decay at next-to-leading order. Phys. Rev. D 70, 094012 (2004). <https://arxiv.org/abs/hep-ph/0408158>

[5] A. Czarnecki, K. Melnikov. Two-loop QCD corrections to top quark width. Nucl. Phys. B 544, 520 (1999). <https://arxiv.org/abs/hep-ph/9806244>

[6] N. Kidonakis. Next-to-next-to-leading-order collinear and soft gluon corrections for t-channel single top quark production. Phys. Rev. D 83, 091503 (2011). <https://arxiv.org/abs/1103.2792>

[7] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[8] A. Andonov, A. Arbuzov, D. Bardin and others. Standard SANC Modules. Comput. Phys. Commun. 181, 305 (2010). <https://arxiv.org/abs/0812.4207>

[9] D. Bardin, S. Bondarenko, P. Christova, L. Kalinovskaya, V. Kolesnikov, W. von Schlippe. SANCnews: top decays in QCD and EW sectors. Phys. Part. Nucl. Lett. 7, 72 (2010). <https://arxiv.org/abs/0903.1533>

[10] D. Bardin, S. Bondarenko, L. Kalinovskaya, V. Kolesnikov, W. von Schlippe. Electroweak Radiative Corrections to Single-top Production. Eur. Phys. J. C 71, 1533 (2011). <https://arxiv.org/abs/1008.1859>

[11] E. Boos, V. Bunichev, M. Dubinin and others. CompHEP 4.4 - Automatic Computations from Lagrangians to Events. Nucl. Instrum. Meth. A 534, 250 (2004). <https://arxiv.org/abs/hep-ph/0403113>

[12] A. Denner, S. Dittmaier. The complex-mass scheme for perturbative calculations with unstable particles. Nucl. Phys. B Proc. Suppl. 160, 22 (2006). <https://arxiv.org/abs/hep-ph/0605312>

[13] J. A. M. Vermaseren, A. Vogt, S. Moch. The third-order QCD corrections to deep-inelastic scattering by photon exchange. Nucl. Phys. B 724, 3 (2005). <https://arxiv.org/abs/hep-ph/0504242>

[14] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[15] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[16] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

