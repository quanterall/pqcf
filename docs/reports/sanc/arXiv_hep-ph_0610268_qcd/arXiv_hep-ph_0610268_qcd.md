# Gluon corrections to decays and to the Drell-Yan process recalculated: the numbers and formulas of hep-ph/0610268

Quanterall · 2026-12-28  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

The paper [1] describes the first QCD calculations with the SANC system. We recalculate its numbers with our own program. The corrections to the decays of W and Z bosons into quarks agree, with the masses of the quarks. The lowest-order widths of the top quark and the W boson agree to all printed digits after the input was inferred from them. The correction to the decay of a top quark into a bottom quark and an on-shell W boson does not agree: the paper has -7.32 per cent, we find -8.46 per cent. The paper's own formula gives -7.32 per cent, and we show which term is missing in it for a light bottom quark. The paper's correction to the complete decay with leptons, -8.48 per cent, is close to ours. The printed formulas for virtual and soft gluons in the Drell-Yan process lack a term with the square of pi, which is 22 per cent of the lowest order. We cannot tell whether the figures of the paper are affected.

**Keywords:** QCD corrections, W boson decay, Z boson decay, Higgs boson decay, top quark decay, Drell-Yan process, SANC, PQCF, Lean 4, reproduction

## 1. Introduction

The strong interaction changes the decay rates of W, Z and Higgs bosons into quarks by a few per cent or more, and those of the top quark by almost ten per cent. In first order one gluon is exchanged or emitted. These corrections have been known for a long time [2, 3, 4]. For the production of lepton pairs in proton collisions, the Drell-Yan process, they are large [5, 6].

The SANC system was first built for electroweak corrections [7]. The paper [1] adds a branch for QCD. Its test cases have answers in the literature, and this makes it suitable for a check of numbers and formulas. The later SANC papers on top quarks [8, 9, 10] and on the Drell-Yan process [11, 12] were compared in earlier reports of this series.

## 2. What is compared

- **Compared**: the table with decays of vector bosons; the limit for the decay of a Higgs boson; the table with the top quark's decay in two steps; the correction to the complete decay with leptons; the printed formulas for the top quark; the printed lowest-order cross sections and the formulas for virtual and soft gluons in the Drell-Yan process.
- **Not compared**: the four figures with distributions for proton collisions. They need parton densities of that time [13], which we do not have in our system.

## 3. Method

- **Decays into two quarks**: the vertex with a gluon for any two masses, as an integral over one parameter on a path in the complex plane; soft gluons with an integral over one parameter; hard gluons with two integrations. The spin sums come from traces calculated by the program. No Monte Carlo method is used.
- **Currents**: the vector and the axial current are calculated separately and combined with the couplings of the boson.
- **Top quark**: the same vertex with one quark on the other side of the reaction. For hard gluons we use the spectrum printed in the paper. A Monte Carlo program in Rust with its own amplitudes, written for an earlier report, confirms the sum.
- **Units**: corrections are given in per cent for αs = 0.107, or in units of CF αs/π with CF = 4/3. One such unit is 4.54 per cent.

## 4. Results

### Decays of W and Z bosons

**Corrections in per cent.**

| decay | paper | PQCF | PQCF, only the vector current | PQCF, only the axial current |
|---|---|---|---|---|
| W → c anti-s | 3.44 | 3.438 | 3.432 | 3.445 |
| Z → b anti-b | 3.88 | 3.876 | 3.518 | 4.056 |
| Z → u anti-u | 3.41 | 3.406 | 3.406 | 3.406 |

The three numbers agree. The paper does not print the strong coupling. Its value for massless quarks, 3.41 % = αs/π, gives 0.107. The quark masses are those of other SANC papers: 1.5 and 0.15 GeV for c and s, 4.7 GeV for b.

The table shows how the mass of the b quark acts: it raises the correction a little for the vector current and much more for the axial current.

### Decay of a Higgs boson

**The correction relative to the lowest order with the pole mass.**

| quark mass, GeV | PQCF | printed limit | difference |
|---|---|---|---|
| 0.01 | −25.9280 | −25.9280 | 0.0000 |
| 0.1 | −19.0201 | −19.0202 | 0.0001 |
| 1.5 | −10.8826 | −10.8961 | 0.0135 |
| 4.7 | −7.3684 | −7.4698 | 0.1014 |

The printed formula 9/4 + 3/2 ln(m²/M²) is the limit of our result for small masses. For the b quark the neglected terms are 0.10 units, or 0.5 % of the width.

### Decay of the top quark

The paper does not print the masses for this table. The ratio of its two lowest-order widths does not depend on the coupling constants. It leads to a top quark of 178 GeV and a W boson of 80.425 GeV, the measured values of 2004.

**Widths and corrections of the top quark.**

| quantity | paper | PQCF |
|---|---|---|
| Γ(t → b W), lowest order, GeV | 1.5930 | 1.5930 |
| Γ(W → e ν), GeV | 0.22018 | 0.22018 |
| Γ(t → b e ν) as a product, GeV | 0.16405 | 0.16405 |
| correction of t → b W, % | −7.32 | −8.46 |
| correction of t → b e ν, % | −8.48 | −8.4638(73) |
| Γ(t → b W), one loop, GeV | 1.4764 | 1.4582 |

- **Lowest order**: the three widths agree to all digits. The width of the W boson, 2.138 GeV, is taken from them.
- **Complete decay with leptons**: our correction is −8.46 %, with a Monte Carlo error of 0.01 %. The paper has −8.48 %, and quotes −8.5 % from [14]. The small difference may come from an input that is not printed.
- **Decay into an on-shell W boson**: here the paper has −7.32 % and we have −8.46 %. The two corrections should be almost equal, because the width of the W boson is small. The paper notes the difference and explains it by the approximation. We find no such difference.

## 5. The formula for the top quark

The paper prints its result for virtual and soft gluons and the spectrum of hard gluons. We evaluated both.

**Parts of the correction, with soft gluons up to 0.001 GeV.**

| part | value |
|---|---|
| virtual and soft, proportional to the lowest order | −246.675 |
| the additional term | 0.194 |
| hard | 239.160 |
| sum | −7.32 |
| PQCF | −8.46 |
| paper | −7.32 |

The printed formulas give −7.32 %, the number of the table. So the number is not a slip of the pen; it follows from the formula. The hard spectrum is correct: with our own virtual and soft part it gives −8.46 %, as our Monte Carlo program does. The error is in the virtual and soft part.

- **Terms odd in the mass of the b quark**: the printed formula has two terms with the product of both quark masses in the first power. In a decay through a left-handed current, summed over spins, such terms must cancel. In the formula they do not.
- **Light b quark**: if these terms are left out, one term is missing. With x = MW²/mt² and in units of CF αs/π it is

**The difference between our result and the printed formula for a b quark of 10⁻⁵ of the top quark's mass.**

| MW²/mt² | PQCF − printed | (1 − x) ln(1 − x) / (2 x (1 + 2 x)) |
|---|---|---|
| 0.05 | −0.4429 | −0.4430 |
| 0.10 | −0.3951 | −0.3951 |
| 0.20 | −0.3161 | −0.3161 |
| 0.30 | −0.2601 | −0.2601 |
| 0.45 | −0.1923 | −0.1923 |

The printed formula contains the logarithm −(1 − x) ln(1 − x)/(2x). Together with the missing term it becomes −(1 − x) ln(1 − x)/(1 + 2x). We have not derived the missing term for a heavy b quark in closed form. The numbers of PQCF hold for any mass.

## 6. The formulas for the Drell-Yan process

The lowest-order cross sections of the paper, with the mass of the lepton, are correct. The formulas for virtual and soft gluons were compared with our calculation for small quark masses. The virtual and soft parts are the same for the decay of a boson and for its production.

**Virtual and soft gluons for different energies, masses and limits of the gluon's energy.**

| process | √s, GeV | quark masses, GeV | largest gluon energy, GeV | PQCF | printed | difference / π² |
|---|---|---|---|---|---|---|
| neutral | 91.1876 | 0.062, 0.062 | 0.01 | −205.7702 | −210.7050 | 0.50000 |
| neutral | 91.1876 | 0.062, 0.062 | 0.001 | −268.3410 | −273.2758 | 0.50000 |
| neutral | 500.0 | 0.1, 0.1 | 0.01 | −297.9072 | −302.8420 | 0.50000 |
| neutral | 500.0 | 0.1, 0.1 | 0.001 | −371.7483 | −376.6831 | 0.50000 |
| charged | 80.425 | 0.062, 0.083 | 0.01 | −194.1603 | −199.0951 | 0.50001 |
| charged | 80.425 | 0.062, 0.083 | 0.001 | −254.2309 | −259.1658 | 0.50001 |
| charged | 200.0 | 0.01, 0.1 | 0.01 | −276.4756 | −281.4104 | 0.50000 |
| charged | 200.0 | 0.01, 0.1 | 0.001 | −352.4812 | −357.4160 | 0.50000 |

The logarithms agree. The constant does not: in all cases the difference is π²/2. The printed constant −2 − π²/6 should be −2 + π²/3, and for the charged current −4 − π²/3 should be −4 + 2π²/3. The missing term arises when the double logarithm of the vertex is continued to energies above the threshold. It is one reason why the corrections to the Drell-Yan process are large [5].

With our constant and hard gluons the decay into light quarks has the well-known correction αs/π. With the printed constant it would be −19 %. For the Drell-Yan process the missing term is 22 % of the lowest order. The paper says that its total corrections are small. This would fit a missing term, but it is not a proof, because parton densities and cuts also matter. In the group's papers on photons in the same process [11, 12] our earlier reports found no error of this size.

## 7. How the calculation is checked

- For massless quarks the correction is 3/4 in units of CF αs/π, for the vector and the axial current, within 0.00001.
- The first term with the mass of the quark in the vector current is 12 m²/M², as known.
- The result does not depend on the energy that separates soft and hard gluons, and not on the order of the two quarks.
- For a light W boson the top quark's correction goes to 5/4 − π²/3 [4, 15], within 0.0001.
- Lean 4, a proof assistant [16], checks seven statements: the sums over spins, the vertex of the scalar current, both lowest-order cross sections, the π² of the continuation, the Drell-Yan constant, and the sum of logarithms for the top quark [17]. It does not certify the integrations.

## 8. Limitations

- This is a comparison of numbers and formulas. Agreement shows that calculations made separately give the same result for the same input; it does not show that the input or the model describes nature.
- The strong coupling and the masses are inferred, since the paper does not print them for these tables.
- The hard spectrum of the top quark is taken from the paper. Its integral is confirmed by our own Monte Carlo program within 0.01 % of the width.
- We do not know whether the programs behind the figures contain the slips of the printed formulas.
- The open points have not yet been discussed with the authors.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 9. How to reproduce the results

### What you need

A Linux machine with git, Erlang/OTP 27 and rebar3. Rust (cargo) is required for one part only, the complete decay of the top quark; rebar3 compile then builds the library. For all other parts a warning that cargo is missing can be ignored. No SANC program is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
cd pqcf
git checkout ec63cb2
rebar3 compile
```

All further commands are run in this folder. Without the checkout the newest version is used, which should give the same numbers.

### Input parameters

**Physical input. Only the values marked with a star are not inferred or assumed: they are common constants.**

| quantity | value |
|---|---|
| strong coupling | 0.107 |
| fine structure constant * | 1/137.03599911 |
| Z boson, mass * | 91.1876 GeV |
| W boson, mass | 80.425 GeV |
| W boson, width (complete decay) | 2.138 GeV |
| Higgs boson, mass | 120 GeV |
| top quark, mass | 178 GeV |
| b quark, mass | 4.7 GeV |
| c and s quark, mass | 1.5 and 0.15 GeV |
| u quark, mass | 0.062 GeV |

**Numerical parameters.**

| quantity | value |
|---|---|
| least energy of hard gluons | 10⁻⁸ of the boson's mass |
| points for each section of an integral | 24 |
| Monte Carlo points, complete decay | 8 × 3000000 |

### The commands

**All tables**

```sh
escript comparison/sanc/qcd.escript
```

This takes some seconds. The same command gives the same digits, also for the Monte Carlo part. The output is stored in comparison/sanc/results/qcd.md.

**One part**

```sh
escript comparison/sanc/qcd.escript printed
```

The parts are decays, higgs, top, printed and drell_yan. Only top needs the Rust library.

### One result in one command

```sh
erl -noshell -pa _build/default/lib/pq/ebin -eval '
  D = pq_qcd_pair:delta([{v, 1}, {a, 1}],
        #{mass => 80.425, m1 => 1.5, m2 => 0.15, alpha_s => 0.107}),
  T = 0.107 * 4 / 3 / math:pi() * pq_qcd_pair:top(178.0, 4.7, 80.425),
  io:format("~.3f ~.3f~n", [100 * D, 100 * T]),
  halt().'
```

This prints

```sh
3.438 -8.462
```

These are the corrections to W → c anti-s and to t → b W in per cent. The list has the currents with the squares of their couplings: v and a for vector and axial current, s and p for a Higgs boson. The other options are the masses in GeV and the strong coupling.

### The Lean 4 certificates

This part needs Docker, about 12 GB of disk and 16 GB of memory; the image takes 15 to 30 minutes to build the first time.

```sh
git clone https://github.com/quanterall/erlang-lean4.git ../erlang-lean4
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh \
    qcd_pair.lean
```

Every theorem must be reported as valid, and the last line must be "summary: 1 of 1 certificates valid".

The script, the published values and the stored output are in the folder comparison/sanc [18].

## 10. Conclusion

The corrections of the paper to W and Z decays, its limit for the Higgs boson and its lowest-order results are confirmed. The correction to the decay of a top quark into an on-shell W boson should be −8.46 % and not −7.32 %, because a term is missing in the printed formula. With this change the two numbers of the paper for the top quark no longer contradict each other. The formulas for virtual and soft gluons in the Drell-Yan process need the additional term π²/2.

## References

[1] A. Andonov, A. Arbuzov, S. Bondarenko, P. Christova, V. Kolesnikov, R. Sadykov. QCD branch in SANC. (2006). <https://arxiv.org/abs/hep-ph/0610268>

[2] E. Braaten, J. P. Leveille. Higgs-boson decay and the running mass. Phys. Rev. D 22, 715 (1980). <https://doi.org/10.1103/PhysRevD.22.715>

[3] M. Drees, K. Hikasa. Note on QCD corrections to hadronic Higgs decay. Phys. Lett. B 240, 455 (1990). <https://doi.org/10.1016/0370-2693(90)91130-4>

[4] M. Jeżabek, J. H. Kühn. QCD corrections to semileptonic decays of heavy quarks. Nucl. Phys. B 314, 1 (1989). <https://doi.org/10.1016/0550-3213(89)90108-9>

[5] G. Altarelli, R. K. Ellis, G. Martinelli. Large perturbative corrections to the Drell-Yan process in QCD. Nucl. Phys. B 157, 461 (1979). <https://doi.org/10.1016/0550-3213(79)90116-0>

[6] J. Kubar-André, F. E. Paige. Gluon corrections to the Drell-Yan model. Phys. Rev. D 19, 221 (1979). <https://doi.org/10.1103/PhysRevD.19.221>

[7] A. Andonov, A. Arbuzov, D. Bardin and others. SANCscope – v.1.00. Comput.Phys.Commun.174:481-517 (2006); Erratum-ibid.177:623-624,2007. <https://arxiv.org/abs/hep-ph/0411186>

[8] A. Arbuzov, D. Bardin, S. Bondarenko and others. SANCnews: Sector 4f, Charged Current. Eur.Phys.J.C51:585-591,2007 (2007). <https://arxiv.org/abs/hep-ph/0703043>

[9] D. Bardin, S. Bondarenko, P. Christova, L. Kalinovskaya, V. Kolesnikov, W. von Schlippe. SANCnews: top decays in QCD and EW sectors. Phys. Part. Nucl. Lett. 7, 72 (2010). <https://arxiv.org/abs/0903.1533>

[10] D. Bardin, S. Bondarenko, P. Christova and others. Standard SANC modules for NLO QCD Radiative Corrections to Single-top Production. arXiv preprint (2011). <https://arxiv.org/abs/1110.3622>

[11] A. Arbuzov, D. Bardin, S. Bondarenko and others. One-loop corrections to the Drell-Yan process in SANC (I). The charged current case. Eur.Phys.J.C46:407-412,2006; Erratum-ibid.C50:505,2007; Erratum-ibid.C50:505-505,2007 (2005). <https://arxiv.org/abs/hep-ph/0506110>

[12] A. Arbuzov, D. Bardin, S. Bondarenko and others. One-loop corrections to the Drell–Yan process in SANC (II). The neutral current case. Eur.Phys.J.C54:451-460,2008 (2007). <https://arxiv.org/abs/0711.0625>

[13] C. Buttar, S. Dittmaier, V. Drollinger and others. Les Houches Physics at TeV Colliders 2005, Standard Model and Higgs working group: Summary report. (2006). <https://arxiv.org/abs/hep-ph/0604120>

[14] M. Fischer, S. Groote, J. G. Körner, M. C. Mauser. Complete angular analysis of polarized top decay at O(alpha_s). Phys.Rev.D65:054036,2002 (2001). <https://arxiv.org/abs/hep-ph/0101322>

[15] K. G. Chetyrkin, R. Harlander, T. Seidensticker, M. Steinhauser. Second Order QCD Corrections to Γ(t → Wb). Phys. Rev. D 60, 114015 (1999) (1999). <https://arxiv.org/abs/hep-ph/9906273>

[16] The mathlib Community. The Lean mathematical library. arXiv preprint (2019). <https://arxiv.org/abs/1910.09336>

[17] Quanterall. The Lean 4 certificates of PQCF, with what each one covers. <https://github.com/quanterall/pqcf/blob/main/examples/lean/certificates/MANIFEST.md>

[18] Quanterall. PQCF's comparison with further SANC papers: scripts, published values and output. <https://github.com/quanterall/pqcf/blob/main/comparison/sanc/README.md>

