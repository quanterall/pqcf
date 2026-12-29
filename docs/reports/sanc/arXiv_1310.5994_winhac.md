# Drell-Yan processes with WINHAC: the electroweak corrections at large transverse momentum recalculated

Quanterall · 2026-12-29  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

The paper [1] presents the event generator WINHAC and gives electroweak corrections for the production of W bosons at 14 TeV, above six values of the muon's transverse momentum. We recalculate the parts of its two tables without a parton shower. The paper does not name its parton densities, scale and cuts; its twelve cross sections at the lowest order single out one choice among those we tried, and agree with it within 0.07 per cent where the paper is precise. The first order alone does not give the published corrections. With the weak correction as a factor of the photons, and with a second photon in leading logarithms, we find −2.750 and −2.613 per cent above 25 GeV for the two charges, where the paper has −2.748(3) and −2.612(3). Eleven of twelve corrections agree within about two of the paper's errors, one within three. The weak part is 1 to 2 per cent of itself larger than in the paper, which is not explained. The results with the parton shower of PYTHIA are not compared.

**Keywords:** W boson, Drell-Yan process, electroweak corrections, WINHAC, SANC, QED radiation, exponentiation, parton densities, PQCF, Lean 4, reproduction

## 1. Introduction

WINHAC [2] generates events for the production of W bosons with several photons from the lepton. Its weak corrections come from the library of the SANC group [3, 4]. It was compared with the program HORACE [5] for photons, and with SANC for the complete first order [6]; the second comparison is the subject of an earlier report of ours. The paper [1], a conference talk, extends the results to large transverse momenta, as the talk [7] had announced.

At large transverse momenta the corrections reach 30 per cent [8, 9]. Products of two corrections are then no longer small. This makes the tables a test of how a program combines them, not only of the first order.

## 2. What is compared

- **Compared**: for W⁺ and W⁻ decaying to a muon and a neutrino at 14 TeV, above 25, 50, 100, 200, 500 and 1000 GeV of the muon's transverse momentum pT: the cross section at the lowest order, the electroweak correction and the weak correction. These are the upper halves of tables 1 and 2, 36 numbers.
- **Not compared**: the lower halves of the tables, with the parton shower of PYTHIA. PQCF has no parton shower.

## 3. Method

### The input

The paper gives the energy and the cut, but not the densities, their scale, a cut on the direction, or the masses. We searched for them with the lowest order. The result is: MSTW2008 at next-to-leading order [10], the mass of the lepton pair as scale, pseudorapidity below 2.5, and a W boson of 80.385 GeV with a width of 2.085 GeV. So this part is a fit of the input. The agreement of twelve numbers with a few choices supports it, but the authors have not confirmed it.

### The first order

The calculation is that of our report on [6]: loop diagrams of PQCF, complete amplitudes for hard photons with the muon's mass, and the scheme of the paper for the photons of the incoming quarks, which are subtracted. The table of loop diagrams now reaches 12 TeV. The Fermi constant is the coupling. The event loop is written in Rust.

### Beyond the first order

WINHAC generates any number of photons, and the weak correction is a weight of the event. We add two terms to the first order:

- **Weak correction times photons**: in the event loop, the weak correction at the energy of the quarks and at the angle of the muon multiplies the photons' part of each event.
- **A second photon** in the leading logarithm: a photon along the muon leaves it the part z of its momentum, with the known splitting function. The change of the cross section is an integral over z of the lowest order at the cut pT / z. Applied twice and divided by 2, it gives the second order.

The weak correction in the paper is the difference between the electroweak correction and a part with photons only. With the product, this difference is the weak correction times 1 plus the photons' part.

## 4. Results

### The lowest order

**W⁺: cross section at the lowest order in pb.**

| pT above, GeV | scale: mass of the pair | scale: MW | paper | difference, per cent | error of the paper, per cent |
|---|---|---|---|---|---|
| 25 | 4781.5 | 4780.3 | 4779.0(2) | 0.05 | 0.00 |
| 50 | 30.326 | 28.302 | 30.34(1) | −0.05 | 0.03 |
| 100 | 1.9468 | 1.8132 | 1.944(3) | 0.15 | 0.15 |
| 200 | 0.17913 | 0.18200 | 0.178(1) | 0.64 | 0.56 |
| 500 | 5.0971e-3 | 6.5272e-3 | 0.0051(1) | −0.06 | 1.96 |
| 1000 | 1.5541e-4 | 2.6610e-4 | 0.00015(1) | 3.61 | 6.67 |

**W⁻: cross section at the lowest order in pb.**

| pT above, GeV | scale: mass of the pair | scale: MW | paper | difference, per cent | error of the paper, per cent |
|---|---|---|---|---|---|
| 25 | 3722.5 | 3722.6 | 3720.1(1) | 0.07 | 0.00 |
| 50 | 22.449 | 20.960 | 22.45(1) | −0.01 | 0.04 |
| 100 | 1.2103 | 1.1230 | 1.211(2) | −0.05 | 0.17 |
| 200 | 9.7250e-2 | 9.8627e-2 | 0.0971(4) | 0.15 | 0.41 |
| 500 | 2.1245e-3 | 2.7289e-3 | 0.00211(3) | 0.69 | 1.42 |
| 1000 | 5.2051e-5 | 8.8166e-5 | 0.000052(2) | 0.10 | 3.85 |

With MW as scale the numbers differ by 7 per cent above 50 GeV and by more than 50 per cent above 1000 GeV. The scale is therefore certain. The first line differs by 0.05 and 0.07 per cent, more than the paper's error; a width about 0.001 GeV larger would remove most of this.

**W⁺: ratio of our lowest order to the paper's for six sets of densities.**

| densities | above 25 GeV | above 50 GeV | above 100 GeV | above 200 GeV |
|---|---|---|---|---|
| MSTW2008nlo68cl | 1.0005 | 0.9995 | 1.0015 | 1.0064 |
| MSTW2008nnlo68cl | 1.0355 | 1.0247 | 1.0172 | 1.0122 |
| MSTW2008lo68cl | 0.9551 | 0.9292 | 0.9122 | 0.9140 |
| cteq66 | 1.0312 | 1.0155 | 1.0008 | 0.9909 |
| CT10nlo | 1.0229 | 1.0142 | 1.0064 | 1.0011 |
| CT09MCS | 0.9488 | 0.9384 | 0.9442 | 0.9614 |

**W⁻: the same ratio.**

| densities | above 25 GeV | above 50 GeV | above 100 GeV | above 200 GeV |
|---|---|---|---|---|
| MSTW2008nlo68cl | 1.0007 | 0.9999 | 0.9995 | 1.0015 |
| MSTW2008nnlo68cl | 1.0330 | 1.0236 | 1.0148 | 1.0127 |
| MSTW2008lo68cl | 0.9329 | 0.9073 | 0.8849 | 0.8852 |
| cteq66 | 0.9980 | 0.9781 | 0.9541 | 0.9427 |
| CT10nlo | 0.9941 | 0.9822 | 0.9673 | 0.9609 |
| CT09MCS | 0.9124 | 0.8946 | 0.8817 | 0.8910 |

Only one of the six sets fits all columns and both charges.

### The electroweak correction

**W⁺: electroweak correction in per cent. The error is that of the first order.**

| pT above, GeV | first order | error | weak times photons | second photon | sum | paper |
|---|---|---|---|---|---|---|
| 25 | −2.771 | 0.005 | 0.003 | 0.018 | −2.750 | −2.748(3) |
| 50 | −6.368 | 0.010 | 0.048 | 0.132 | −6.188 | −6.10(3) |
| 100 | −9.201 | 0.006 | 0.180 | 0.105 | −8.916 | −8.7(1) |
| 200 | −13.740 | 0.009 | 0.414 | 0.133 | −13.193 | −12.8(4) |
| 500 | −23.333 | 0.009 | 1.102 | 0.204 | −22.027 | −21.4(1.3) |
| 1000 | −33.685 | 0.008 | 2.169 | 0.322 | −31.194 | −28(5) |

**W⁻: electroweak correction in per cent.**

| pT above, GeV | first order | error | weak times photons | second photon | sum | paper |
|---|---|---|---|---|---|---|
| 25 | −2.628 | 0.005 | 0.002 | 0.013 | −2.613 | −2.612(3) |
| 50 | −6.393 | 0.011 | 0.045 | 0.140 | −6.207 | −6.16(3) |
| 100 | −9.145 | 0.005 | 0.178 | 0.111 | −8.856 | −8.9(1) |
| 200 | −13.677 | 0.011 | 0.416 | 0.141 | −13.121 | −12.9(4) |
| 500 | −23.339 | 0.010 | 1.124 | 0.220 | −21.996 | −21.6(1.5) |
| 1000 | −33.727 | 0.010 | 2.182 | 0.330 | −31.215 | −32(5) |

Above 25 GeV, where the paper is most precise, the first order differs by 0.023 and 0.016 percentage points, and the sum by 0.002 and 0.001. Above 50 GeV the first order is 0.27 and 0.23 too low, and the sum 0.09 and 0.05. For W⁺ this is still three times the paper's error. For all other cuts the sum is within about two errors. The two added terms bring all twelve rows closer to the paper.

The agreement above 25 GeV depends on the scale for events with a photon.

**First-order correction above 25 GeV for three scales, in per cent.**

| scale | W+ | error | W− | error |
|---|---|---|---|---|
| mass of the pair with its photon | −2.771 | 0.005 | −2.628 | 0.005 |
| mass of the pair without the photon | −2.842 | 0.005 | −2.702 | 0.005 |
| MW | −2.773 | 0.005 | −2.630 | 0.005 |

If the scale does not include the photon, the correction is 0.07 lower. The paper does not say which scale WINHAC takes; the numbers fit the mass with the photon.

### The weak correction

**W⁺: weak correction in per cent.**

| pT above, GeV | alone | with photons | paper | alone over paper | with photons over paper |
|---|---|---|---|---|---|
| 25 | −0.112 | −0.109 | −0.108(0) | 1.037 | 1.014 |
| 50 | −1.264 | −1.216 | −1.193(1) | 1.060 | 1.020 |
| 100 | −4.138 | −3.959 | −3.88(1) | 1.067 | 1.020 |
| 200 | −7.901 | −7.487 | −7.36(4) | 1.074 | 1.017 |
| 500 | −16.012 | −14.910 | −15.7(3) | 1.020 | 0.950 |
| 1000 | −24.558 | −22.389 | −23(2) | 1.068 | 0.973 |

**W⁻: weak correction in per cent.**

| pT above, GeV | alone | with photons | paper | alone over paper | with photons over paper |
|---|---|---|---|---|---|
| 25 | −0.110 | −0.107 | −0.106(0) | 1.034 | 1.013 |
| 50 | −1.160 | −1.114 | −1.094(1) | 1.060 | 1.018 |
| 100 | −3.988 | −3.811 | −3.72(1) | 1.072 | 1.024 |
| 200 | −7.702 | −7.287 | −7.13(4) | 1.080 | 1.022 |
| 500 | −15.798 | −14.674 | −14.4(3) | 1.097 | 1.019 |
| 1000 | −24.529 | −22.347 | −22(2) | 1.115 | 1.016 |

Alone, our weak correction is 3 to 8 per cent of itself larger than the paper's up to 200 GeV. With the photons as a factor 1 to 2.4 per cent remain up to 200 GeV, nearly the same for all these cuts and both charges. In absolute terms this is 0.001 percentage points above 25 GeV and 0.16 above 200 GeV. The errors in the paper are smaller than that up to 200 GeV, so the difference is real. Above 500 GeV our value for W⁺ is smaller than the paper's by 2.6 of its errors, and for W⁻ it agrees. We also tried the mass of the pair without the photon for the weak correction of an event; this makes the first row worse. A denser table of the loop diagrams, 11 instead of 7 angles, changes nothing above 500 GeV. The difference may lie in the definition of the photons' part, which the paper takes from another talk and does not write down.

### How good is the leading logarithm

**W⁺: the photons' part in per cent, complete and in the leading logarithm.**

| pT above, GeV | first order less weak | first order, leading logarithm | second order, leading logarithm |
|---|---|---|---|
| 25 | −2.659 | −2.825 | 0.018 |
| 50 | −5.104 | −4.967 | 0.132 |
| 100 | −5.063 | −4.584 | 0.105 |
| 200 | −5.838 | −5.182 | 0.133 |
| 500 | −7.322 | −6.449 | 0.204 |
| 1000 | −9.128 | −8.112 | 0.322 |

In the first order the leading logarithm gives the photons' part within 2 to 12 per cent. An error of this size, or twice of it, in the second order would be at most 0.03 percentage points up to 200 GeV. Third and higher orders are left out.

## 5. How the calculation is checked

- The lowest order above 25 GeV from three programs, two with fixed nodes and the event loop, agrees within 0.1 per cent.
- For a cross section that is a power of pT, the integral over the splitting function is a sum of simple fractions, and the second order is half the square of the first. Both are tests in our repository.
- With a constant weak correction the product in the event loop is the product of the two totals; this is also a test.
- If the densities do not depend on the scale, the choice of scale for events with a photon changes nothing.
- Lean 4, a proof assistant [11], checks six statements, among them the integral of the splitting function in the first case, the half square, the shift of the cut, and the weak part that remains when the photons are taken away [12]. It does not certify the numerical integration or the loop diagrams.

## 6. Limitations

- This is a comparison of numbers. Agreement shows that calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- The input was inferred from the results for the lowest order.
- WINHAC sums photons to all orders in another way than we do. The two terms that we add are an approximation of it.
- The difference of 1 to 2 per cent in the weak correction is not explained.
- The results with the parton shower, which the paper regards as the realistic ones, are not tested.
- The open points have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 7. How to reproduce the results

### What you need

A Linux machine with git, curl, Erlang/OTP 27, rebar3 and Rust (cargo); rebar3 compile builds the Rust library. WINHAC is not needed. The parton densities [10] are files in the format of LHAPDF [13] from its server; they are not part of our repository.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout bf59f9c
rebar3 compile
curl -LO https://lhapdfsets.web.cern.ch/current/MSTW2008nlo68cl.tar.gz
tar xzf MSTW2008nlo68cl.tar.gz \
    MSTW2008nlo68cl/MSTW2008nlo68cl_0000.dat
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**Physical input.**

| quantity | value |
|---|---|
| collider | proton and proton, 14 TeV |
| 1/α(0), Fermi constant | 137.03599911, 1.16637e-5 / GeV² |
| W boson, mass and width | 80.385 and 2.085 GeV |
| Z boson, Higgs boson, top quark | 91.1876, 125 and 173.5 GeV |
| quark mixing: ud and cs, us and cd | 0.97427, 0.22534 |
| muon | 0.105658 GeV |
| parton densities | MSTW2008nlo68cl, member 0 |
| scale of the densities | mass of the pair with its photon |
| cuts | pT of muon and neutrino above the value of the table, pseudorapidity of the muon below 2.5 |

**Numerical parameters.**

| quantity | value |
|---|---|
| least energy of a hard photon | 0.0001 of half the energy of the quarks |
| points for each shift | 1 000 000 |
| random shifts | 8, seed 1 |
| nodes of the loop diagrams | 7 angles, 8 to 40 energies up to 12 TeV |
| table of the lowest order | about 170 cuts from 25 to 6500 GeV |

### The commands

**All results**

```sh
escript comparison/sanc/winhac_lhc.escript \
    MSTW2008nlo68cl/MSTW2008nlo68cl_0000.dat
```

This takes about 14 minutes on a computer with 20 cores that also does other work. The random numbers have a fixed seed, so the digits are the same in every run. The output is stored in comparison/sanc/results/winhac_lhc.md.

**One part**

```sh
escript comparison/sanc/winhac_lhc.escript \
    MSTW2008nlo68cl/MSTW2008nlo68cl_0000.dat lowest
```

The parts are lowest, corrections and scale. The first takes a few seconds. After corrections one of the six cuts can follow, for example 1000; this takes about a minute or two.

**Several densities**

```sh
escript comparison/sanc/winhac_lhc.escript densities \
    MSTW2008nlo68cl/MSTW2008nlo68cl_0000.dat
```

Further files can follow. The tables above used MSTW2008nnlo68cl, MSTW2008lo68cl, cteq66, CT10nlo and CT09MCS from the same server.

### One result in one command

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  Grid = "MSTW2008nlo68cl/MSTW2008nlo68cl_0000.dat",
  O = #{pdf => pq_pdf:load(Grid, average), charge => 1},
  #{second := D} = pq_dy_ll:photons(50.0, O),
  io:format("~.2f pb, second photon ~.3f per cent~n",
            [pq_dy_ll:lowest(50.0, O), 100 * D]),
  halt().'
```

This prints

```sh
30.33 pb, second photon 0.132 per cent
```

The number 50.0 is the cut in GeV, charge is 1 or -1. The function pq_dy_w:run gives the first order and the product.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    winhac_lhc.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [14].

## 8. Conclusion

The electroweak corrections of WINHAC without a parton shower are confirmed by a separate calculation, if two effects beyond the first order are included: the weak correction multiplies the photons, and a second photon is emitted. Above 25 GeV the agreement is 0.002 percentage points. For large transverse momenta the first order alone is lower by 0.2 to 2.5 percentage points than with these effects. In the weak part a difference of 1 to 2 per cent of itself remains open.

## References

[1] W. Placzek, S. Jadach, M. W. Krasny. Drell-Yan processes with WINHAC. (2013). <https://arxiv.org/abs/1310.5994>

[2] W. Placzek, S. Jadach. Multiphoton Radiation in Leptonic W-Boson Decays. Eur.Phys.J.C29:325-339,2003 (2003). <https://arxiv.org/abs/hep-ph/0302065>

[3] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[4] A. Arbuzov, D. Bardin, S. Bondarenko and others. One-loop corrections to the Drell-Yan process in SANC (I). The charged current case. Eur.Phys.J.C46:407-412,2006; Erratum-ibid.C50:505,2007; Erratum-ibid.C50:505-505,2007 (2005). <https://arxiv.org/abs/hep-ph/0506110>

[5] C. M. C. Calame, S. Jadach, G. Montagna, O. Nicrosini, W. Placzek. Comparisons of the Monte Carlo programs HORACE and WINHAC for single-W-boson production at hadron colliders. Acta Phys.Polon. B35 (2004) 1643-1674 (2004). <https://arxiv.org/abs/hep-ph/0402235>

[6] D. Bardin, S. Bondarenko, S. Jadach, L. Kalinovskaya, W. Placzek. Implementation of SANC EW corrections in WINHAC Monte Carlo generator. Acta Phys.Polon.B40:75-92,2009 (2008). <https://arxiv.org/abs/0806.3822>

[7] W. Placzek. WINHAC - the Monte Carlo event generator for single W-boson production in hadronic collisions. PoS EPS-HEP2009:340,2009 (2009). <https://arxiv.org/abs/0911.0572>

[8] S. Dittmaier, M. Kramer. Electroweak radiative corrections to W-boson production at hadron colliders. Phys.Rev.D65:073007,2002 (2001). <https://arxiv.org/abs/hep-ph/0109062>

[9] U. Baur, D. Wackeroth. Electroweak Radiative Corrections to pp/ppbar -> W+/- -> l+/- nu Beyond the Pole Approximation. Phys.Rev.D70:073015,2004 (2004). <https://arxiv.org/abs/hep-ph/0405191>

[10] A. D. Martin, W. J. Stirling, R. S. Thorne, G. Watt. Parton distributions for the LHC. Eur.Phys.J.C63:189-285,2009 (2009). <https://arxiv.org/abs/0901.0002>

[11] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[12] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[13] A. Buckley, J. Ferrando, S. Lloyd and others. LHAPDF6: parton density access in the LHC precision era. (2014). <https://arxiv.org/abs/1412.7420>

[14] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

