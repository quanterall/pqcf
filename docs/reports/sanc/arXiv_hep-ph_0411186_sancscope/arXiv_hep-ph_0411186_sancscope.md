# The benchmark tables of SANCscope recalculated: the width of Z → b anti-b and the angular distribution of u anti-d → e⁺ν

Quanterall · 2026-12-28  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

The paper [1] describes version 1.00 of the SANC system and gives two benchmark tables for its users. We recalculate both with our own program. The paper does not print the input; we infer it from the numbers, and the two tables turn out to use different masses of the W boson. The decay width of a Z boson into two b quarks agrees in all six printed figures: at lowest order, with virtual and soft photons, and at one loop. For the production of a positron and a neutrino from two quarks, all fifteen lowest-order values agree within one unit of the last figure. The one-loop values at 40 and 120 GeV agree within 0.02 per cent of the lowest order at four of five angles, and within 0.5 and 0.04 per cent at the fifth. At 80 GeV, next to the resonance, ours are lower by a constant 0.08 per cent. The totals of a later SANC paper differ from ours at this energy in the same way. The helicity amplitudes printed for four decays give the known sums over spins; this is proved with Lean 4.

**Keywords:** Z boson decay, charged-current Drell-Yan process, electroweak corrections, angular distribution, helicity amplitudes, SANC, PQCF, Lean 4, reproduction

## 1. Introduction

SANC is a computer system for one-loop corrections to processes of elementary particles. Its description [1] is the basis of many later papers, which add further processes [2, 3, 4]. Earlier stages are described in [5, 6].

Most of the paper explains how the system works. For the user it gives two examples with numbers. They are small, but they are good tests: they contain electroweak loops, virtual photons, and soft and hard photons at once, and they are printed with six figures. The authors compared their numbers with other systems, among them FeynArts [7] and the programs of [8, 9].

## 2. What is compared

In this report, table 1 and table 2 in the text are the two benchmark tables of the paper.

- **Compared**: table 1 of the benchmarks, the width of the decay Z → b anti-b; table 2, the cross section of u anti-d → e⁺ν at three energies and five angles; the printed helicity amplitudes for the decays Z → f anti-f, W → u anti-d, t → bW and t → b l ν, by their sums over spins.
- **Not compared**: the amplitudes for the decays of a Higgs boson, for neutral currents, for electron-positron scattering and for processes with two bosons, and the formulas for the building blocks of loops. For neutral currents see our report on [6]. The tables of computing times are not a subject of this comparison.

## 3. Method

- **Decay of the Z boson, weak part**: vertices with Z, W and Higgs bosons with all masses, the self-energies and the counterterms in the scheme with the fine structure constant α(0) [10]. The diagrams are those we used for the production of fermion pairs, now at the mass of the Z boson.
- **Decay of the Z boson, photons**: a photon acts like a gluon with another coupling. We use the routine of our report on [3], with all masses and without a Monte Carlo method.
- **Production of e⁺ν, loops**: the diagrams of our report on [4], here at a fixed angle. The width of the W boson is included in the logarithm that diverges on the resonance.
- **Production of e⁺ν, hard photons**: the complete amplitude with all masses in Rust. The direction of the positron is fixed; the photon's energy and direction are integrated with fixed nodes. The directions near each charged particle are treated separately, in logarithms.

## 4. The input

The paper says that the default parameters were used, but it does not print them. We inferred them.

- **Table 2**: the lowest order depends on the Fermi constant, the mass and the width of the W boson only. The values of [4] reproduce all fifteen numbers. The light quarks' masses, 4.85 MeV, and the other masses are also taken from there.
- **Table 1**: here these values do not fit. The masses of an earlier SANC paper on fermion pairs [6], with 80.4514958 GeV for the W boson, 4.7 GeV for the b quark and α(0) as the coupling, reproduce the lowest order.
- **Higgs boson**: its mass is the only free value left for table 1. 120 GeV gives both corrected widths.

**The width for other masses of the Higgs boson. The paper has 0.336732 and 0.360224.**

| MH, GeV | with soft photons, GeV | one loop, GeV | weak correction, % |
|---|---|---|---|
| 100 | 0.336499 | 0.359991 | 0.8303 |
| 115 | 0.336677 | 0.360170 | 0.8803 |
| 120 | 0.336732 | 0.360225 | 0.8958 |
| 125 | 0.336786 | 0.360278 | 0.9107 |
| 150 | 0.337029 | 0.360521 | 0.9788 |

**The lowest order of table 2 with two masses of the W boson.**

| √s, GeV | paper | MW = 80.35 | MW = 80.4514958 |
|---|---|---|---|
| 40 | 0.99225 | 0.99225 | 0.99060 |
| 80 | 2996.79 | 2996.79 | 2816.55 |
| 120 | 3.33966 | 3.33965 | 3.37038 |

## 5. Results

### The width of the Z boson

**Widths in GeV. ω is the energy that separates soft from hard photons.**

|  | paper | PQCF | PQCF, more digits |
|---|---|---|---|
| lowest order | 0.356948 | 0.356948 | 0.35694894 |
| with virtual and soft photons, ω = 1e-10 GeV | 0.336732 | 0.336732 | 0.33673234 |
| one loop | 0.360224 | 0.360224 | 0.36022495 |
| one loop, Monte Carlo method | 0.360229 ± 0.000721 |  |  |

The paper truncates its numbers to six figures and does not round them. In this form all three agree. One number, the mass of the Higgs boson, was adjusted, and two corrected widths are reproduced. The Monte Carlo value of the paper has a larger error and agrees with both.

The photons' correction is negative without hard photons and almost vanishes with them: the sum is 0.022 % of the lowest order. The weak correction is 0.896 %.

### The angular distribution

**40 GeV. The last column is PQCF minus paper.**

| cos θ | lowest order | paper | one loop | paper | correction, % | difference from the paper in parts of the lowest order, % |
|---|---|---|---|---|---|---|
| −0.9 | 3.58202 | 3.58202 | 3.53418 | 3.53427 | −1.335 | −0.002 |
| −0.5 | 2.23256 | 2.23256 | 2.18956 | 2.18961 | −1.926 | −0.002 |
| 0.0 | 0.99225 | 0.99225 | 0.97194 | 0.97192 | −2.046 | 0.003 |
| 0.5 | 0.24806 | 0.24806 | 0.24456 | 0.24453 | −1.411 | 0.013 |
| 0.9 | 0.00992 | 0.00992 | 0.01077 | 0.01072 | 8.553 | 0.516 |

**80 GeV, next to the resonance.**

| cos θ | lowest order | paper | one loop | paper | correction, % | difference from the paper in parts of the lowest order, % |
|---|---|---|---|---|---|---|
| −0.9 | 10818.4 | 10818.4 | 9982.29 | 9990.97 | −7.729 | −0.080 |
| −0.5 | 6742.77 | 6742.78 | 6220.66 | 6226.00 | −7.743 | −0.079 |
| 0.0 | 2996.79 | 2996.79 | 2766.83 | 2769.11 | −7.673 | −0.076 |
| 0.5 | 749.197 | 749.198 | 694.639 | 695.224 | −7.282 | −0.078 |
| 0.9 | 29.9679 | 29.9679 | 30.2648 | 30.2878 | 0.991 | −0.077 |

**120 GeV, above the resonance.**

| cos θ | lowest order | paper | one loop | paper | correction, % | difference from the paper in parts of the lowest order, % |
|---|---|---|---|---|---|---|
| −0.9 | 12.0561 | 12.0561 | 28.1232 | 28.1226 | 133.269 | 0.006 |
| −0.5 | 7.51423 | 7.51423 | 12.8566 | 12.8563 | 71.098 | 0.005 |
| 0.0 | 3.33965 | 3.33966 | 5.12184 | 5.12160 | 53.364 | 0.007 |
| 0.5 | 0.83491 | 0.83491 | 1.48005 | 1.47999 | 77.271 | 0.008 |
| 0.9 | 0.03339 | 0.03339 | 0.09278 | 0.09277 | 177.826 | 0.043 |

- **Lowest order**: all values agree within one unit of the last figure.
- **40 GeV**: the differences are 0.0001 pb or less at every angle. At cos θ = 0.9 the lowest order is very small, so that the same difference is 0.5 % of it.
- **120 GeV**: the corrections are large, because a photon can take away energy until the W boson is on its resonance. The values agree within 0.01 % of the lowest order, and at cos θ = 0.9 within 0.05 %.
- **80 GeV**: our values are lower by 0.076 to 0.080 % of the lowest order, at all angles. In our report on [4] the total at 80 GeV was lower than the paper's by the same amount, while an independent calculation [11] agreed with ours. A difference that does not depend on the angle points to a common factor and not to the boxes or the photons. We do not know its origin.

### The angle

The paper calls θ the angle between the incident and the outgoing particle. The numbers of table 2 fall as (1 − cos θ)². This is the distribution for the angle between the up quark and the positron. The printed amplitude for the same process has 1 + cos θ; its angle is between the up quark and the neutrino. Both are correct, but the cosine of the table has the opposite sign of the one in the formula.

### The helicity amplitudes

The paper prints the amplitudes for each combination of spins. Their squares, summed, must give the known result. We checked this for the lowest order of Z → f anti-f, W → u anti-d and t → bW with all masses, and for t → b l ν at every angle of the lepton. All are correct. For the Z boson we also compared the term with the magnetic form factor, which confirms the sign in our own program.

## 6. How the calculation is checked

- In the weak part of the Z boson's width the infinities cancel for b quarks, tau leptons and neutrinos.
- The energy that separates soft from hard photons does not remain in the sum. For a light charged lepton the photons' correction is 3α/4π.
- The hard photons at a fixed angle, integrated over the angle, give the closed formula of [4] for each energy of the photon, within 0.01 %. This check found an error in our first version, which integrated only one half of the photon's directions: with the width of the W boson the two halves are not equal.
- The cross section changes by less than 0.001 % of the lowest order with a ten times smaller energy of the softest photon, and with twice as many nodes.

**Numerical stability of the correction.**

| √s, GeV | cos θ | cut 1e-5 | cut 1e-6 | nodes × 2 |
|---|---|---|---|---|
| 40 | 0.9 | 8.5531 | 8.5530 | 8.5527 |
| 80 | −0.5 | −7.7433 | −7.7440 | −7.7424 |
| 120 | −0.9 | 133.2689 | 133.2690 | 133.2687 |

- Lean 4, a proof assistant [12], checks eight statements: the five sums over spins, the total over the angle with the lepton's mass, the normalisation of the lowest order, and the comparison of the three widths [13]. It does not certify the loops and the integrations.

## 7. Limitations

- This is a comparison of numbers and formulas. Agreement shows that calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- All input is inferred. The values that the lowest order does not fix, among them the masses of the light quarks, are taken from other papers of the same group; the Higgs boson's mass for table 1 is adjusted.
- The difference at 80 GeV and the small one at 40 GeV and cos θ = 0.9 are not explained.
- The open points have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 8. How to reproduce the results

### What you need

A Linux machine with git, Erlang/OTP 27 and rebar3. Rust (cargo) is required for table 2; rebar3 compile then builds the library. For table 1 a warning that cargo is missing can be ignored. No SANC program is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout b860ccf
rebar3 compile
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**Physical input, inferred.**

| quantity | table 1 | table 2 |
|---|---|---|
| W boson, mass | 80.4514958 GeV | 80.35 GeV |
| W boson, width | not used | 2.08699 GeV |
| Z boson, mass | 91.1867 GeV | 91.1867 GeV |
| Higgs boson, mass | 120 GeV | 150 GeV |
| top quark, mass | 173.8 GeV | 174.17 GeV |
| b quark, mass | 4.7 GeV | 4.5 GeV |
| c quark, mass | 1.5 GeV | 1.55 GeV |
| s quark, mass | 0.215 GeV | 0.15 GeV |
| u and d quark, mass | 0.062, 0.083 GeV | 0.00485 GeV |
| coupling, lowest order | 1/137.03599976 | Fermi constant |
| coupling of the correction | 1/137.03599976 | 1/137.0359895 |
| Fermi constant | not used | 1.16637 × 10⁻⁵ GeV⁻² |

**Numerical parameters.**

| quantity | value |
|---|---|
| table 1, least energy of hard photons | 1e-10 GeV |
| table 2, least energy of hard photons | 1e-5 of the beam energy |
| table 2, nodes for each section in the photon's energy | 6 |
| table 2, nodes for the photon's polar angle | 8 sections of 8 |
| table 2, nodes for the photon's azimuth | 32 |

### The commands

**Both tables**

```sh
escript comparison/sanc/sancscope.escript
```

This takes about one minute. No random numbers are used, so the digits are the same in every run. The output is stored in comparison/sanc/results/sancscope.md.

**One part**

```sh
escript comparison/sanc/sancscope.escript width
```

The parts are width, input, angle and cut. The parts angle and cut need the Rust library.

### One result in one command

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  #{born := B, soft_width := S, total := T} =
      pq_z_ff:width(#{f => b, mh => 120.0, cut => 1.0e-10}),
  io:format("~.8f ~.8f ~.8f~n", [B, S, T]),
  halt().'
```

This prints

```sh
0.35694894 0.33673234 0.36022495
```

These are the three widths of table 1 in GeV. The option f chooses the fermion: b, d, u, tau, mu, e or nu. One point of table 2 is

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  #{born := B, delta := D} =
      pq_dy_cc:angle(-0.9, #{rs => 120, ml => 0.51099907e-3}),
  io:format("~.4f ~.4f~n", [B, B * (1 + D)]),
  halt().'
```

It prints

```sh
12.0562 28.1233
```

The first argument is the cosine of the angle, rs the energy in GeV and ml the mass of the lepton in GeV.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    sancscope.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [14].

## 9. Conclusion

The benchmark tables of SANCscope are confirmed: the width of the Z boson in all printed figures, and the angular distribution at 40 and 120 GeV within the small differences given above. At 80 GeV a constant difference of 0.08 % remains, which is also present in a later paper of the group. The two tables use different input, which the paper does not say; whoever repeats them needs the values listed here.

## References

[1] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[2] D. Bardin, S. Bondarenko, L. Kalinovskaya, G. Nanava, L. Rumyantsev, W. von Schlippe. SANCnews: Sector ffbb. Comput.Phys.Commun.177:738-756,2007 (2005). <https://arxiv.org/abs/hep-ph/0506120>

[3] A. Andonov, A. Arbuzov, S. Bondarenko, P. Christova, V. Kolesnikov, R. Sadykov. QCD branch in SANC. (2006). <https://arxiv.org/abs/hep-ph/0610268>

[4] A. Arbuzov, D. Bardin, S. Bondarenko and others. One-loop corrections to the Drell-Yan process in SANC (I). The charged current case. Eur.Phys.J.C46:407-412,2006; Erratum-ibid.C50:505,2007; Erratum-ibid.C50:505-505,2007 (2005). <https://arxiv.org/abs/hep-ph/0506110>

[5] A. Andonov, D. Bardin, S. Bondarenko and others. Project SANC (former CalcPHEP): Support of Analytic and Numeric calculations for experiments at Colliders. (2002). <https://arxiv.org/abs/hep-ph/0209297>

[6] A. Andonov, D. Bardin, S. Bondarenko, P. Christova, L. Kalinovskaya, G. Nanava. Update of one-loop corrections for e⁺e⁻ → f anti-f, first run of SANC system. Phys.Part.Nucl.34:577-618,2003; Fiz.Elem.Chast.Atom.Yadra 34:1125-1195,2003 (2002). <https://arxiv.org/abs/hep-ph/0207156>

[7] T. Hahn. Generating Feynman Diagrams and Amplitudes with FeynArts 3. Comput.Phys.Commun. 140 (2001) 418-431 (2000). <https://arxiv.org/abs/hep-ph/0012260>

[8] J. Fleischer, J. Fujimoto, T. Ishikawa and others. One-loop corrections to the process e⁺e⁻ → t anti-t including hard bremsstrahlung. (2002). <https://arxiv.org/abs/hep-ph/0203220>

[9] J. Fleischer, T. Hahn, W. Hollik, T. Riemann, C. Schappacher, A. Werthenbach. Complete electroweak one-loop radiative corrections to top-pair production at TESLA – a comparison. (2002). <https://arxiv.org/abs/hep-ph/0202109>

[10] A. Denner. Techniques for the calculation of electroweak radiative corrections at the one-loop level and results for W-physics at LEP200. Fortschr. Phys. 41, 307 (1993). <https://arxiv.org/abs/0709.1075>

[11] S. Dittmaier, M. Kramer. Electroweak radiative corrections to W-boson production at hadron colliders. Phys.Rev.D65:073007,2002 (2001). <https://arxiv.org/abs/hep-ph/0109062>

[12] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[13] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[14] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

