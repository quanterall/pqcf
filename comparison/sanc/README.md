# More SANC papers

Papers of the SANC group beside those of [`comparison/ee`](../ee/README.md) and [`comparison/lbl`](../lbl/README.md). The scripts have the
published values and the input; their output is in `results`. Each paper has its own folder in
[`docs/reports/sanc`](../../docs/reports/sanc/README.md) with the report, a copy of the output and the commands; `python3 comparison/sanc/tools/folders.py` updates
their READMEs, the copies and the index, `... folders.py check` tells whether they are up to date.

The quoted errors were tested by runs with other random numbers: [error_check.md](results/error_check.md), with `tools/errors.py`.

| paper | script | output |
| --- | --- | --- |
| [arXiv:2105.11708](https://arxiv.org/abs/2105.11708), e⁺e⁻ → ZH beyond one loop | `zh.escript` | [zh.md](results/zh.md) |
| [arXiv:2001.10755](https://arxiv.org/abs/2001.10755), the generator ReneSANCe | `renesance.escript` | [ZH](results/renesance_zh.md), [Bhabha](results/renesance_bhabha.md) |
| [arXiv:2112.09361](https://arxiv.org/abs/2112.09361), polarised μ⁻e⁻ and μ⁺e⁻ scattering | `mue.escript` | [mue.md](results/mue.md) |
| [arXiv:2206.09469](https://arxiv.org/abs/2206.09469), lepton pairs at 5 and 7 GeV | `tau_factory.escript` | [tau_factory.md](results/tau_factory.md) |
| [arXiv:2312.14766](https://arxiv.org/abs/2312.14766), small-angle Bhabha scattering | `sabs.escript` | [sabs.md](results/sabs.md) |
| [arXiv:0903.1533](https://arxiv.org/abs/0903.1533), top quark decays with electroweak corrections | `top_weak.escript` | [top_weak.md](results/top_weak.md) |
| [arXiv:1008.1859](https://arxiv.org/abs/1008.1859), single-top production with electroweak corrections | `single_top.escript` | [single_top.md](results/single_top.md) |
| [arXiv:1110.3622](https://arxiv.org/abs/1110.3622), top quark decays and single-top production | `top_gluon.escript` | [top_gluon.md](results/top_gluon.md) |
| [arXiv:1411.6845](https://arxiv.org/abs/1411.6845), J functions of u d̄ → Wγ | `jfun.escript` | [jfun.md](results/jfun.md) |
| [arXiv:2506.09700](https://arxiv.org/abs/2506.09700), c̄c → gγg | `prompt.escript` | [prompt.md](results/prompt.md) |
| [arXiv:hep-ph/0407203](https://arxiv.org/abs/hep-ph/0407203), neutrino deep inelastic scattering | `nu_dis.escript` | [nu_dis.md](results/nu_dis.md) |
| [arXiv:hep-ph/0506110](https://arxiv.org/abs/hep-ph/0506110), charged-current Drell-Yan process | `dy_cc.escript` | [dy_cc.md](results/dy_cc.md) |
| [arXiv:hep-ph/0703043](https://arxiv.org/abs/hep-ph/0703043), t → b l ν | `top_lnu.escript` | [top_lnu.md](results/top_lnu.md) |
| [arXiv:0711.0625](https://arxiv.org/abs/0711.0625), q q̄ → μ⁻μ⁺ | `dy_nc.escript` | [dy_nc.md](results/dy_nc.md) |
| [arXiv:hep-ph/0702115](https://arxiv.org/abs/hep-ph/0702115), e⁻e⁺ → γH, H → μ⁻μ⁺γ, e⁻γ → e⁻H | `h_gamma.escript` | [h_gamma.md](results/h_gamma.md) |
| [arXiv:hep-ph/0207156](https://arxiv.org/abs/hep-ph/0207156), e⁻e⁺ → f f̄ with all masses | `eeff.escript` | [eeff.md](results/eeff.md) |
| [arXiv:hep-ph/0506120](https://arxiv.org/abs/hep-ph/0506120), e⁻e⁺ → ZH and H → f f̄ Z | `ffbb.escript` | [ffbb.md](results/ffbb.md) |
| [arXiv:hep-ph/0610268](https://arxiv.org/abs/hep-ph/0610268), QCD corrections to decays and Drell-Yan | `qcd.escript` | [qcd.md](results/qcd.md) |
| [arXiv:hep-ph/0411186](https://arxiv.org/abs/hep-ph/0411186), Z → b b̄ and u d̄ → e⁺ν over the angle | `sancscope.escript` | [sancscope.md](results/sancscope.md) |
| [arXiv:1011.5444](https://arxiv.org/abs/1011.5444), W and Z production before the parton shower, photons from the protons | `gamma_quark.escript` | [gamma_quark.md](results/gamma_quark.md) |
| [arXiv:1207.4400](https://arxiv.org/abs/1207.4400) and [arXiv:1301.3687](https://arxiv.org/abs/1301.3687), Z, W, H Z, H W and single top production, MCSANC | `mcsanc.escript` | [mcsanc.md](results/mcsanc.md) |
| [arXiv:1310.5994](https://arxiv.org/abs/1310.5994), W production above a least transverse momentum at 14 TeV, WINHAC | `winhac_lhc.escript` | [winhac_lhc.md](results/winhac_lhc.md) |
| [arXiv:0901.2785](https://arxiv.org/abs/0901.2785), W and Z production with QCD corrections, SANC and MCFM | `dy_qcd.escript` | [dy_qcd.md](results/dy_qcd.md) |
| [arXiv:hep-ph/0209297](https://arxiv.org/abs/hep-ph/0209297), the SANC project: propagators, amplitudes of Z → f f̄ | `sanc_project.escript` | [sanc_project.md](results/sanc_project.md) |
| [arXiv:0812.4207](https://arxiv.org/abs/0812.4207), SANC's modules: distributions for p p → W⁺ → μ⁺ν at 14 TeV; and the tuned comparison in [arXiv:0705.3251](https://arxiv.org/abs/0705.3251) | `sanc_modules.escript` | [sanc_modules.md](results/sanc_modules.md) |
| [arXiv:hep-ph/0212209](https://arxiv.org/abs/hep-ph/0212209) and [arXiv:hep-ph/0303260](https://arxiv.org/abs/hep-ph/0303260), photons in Z, H and W decays, SANC, KORALZ and PHOTOS | `decay_photon.escript` | [decay_photon.md](results/decay_photon.md) |
| [arXiv:hep-ph/0611188](https://arxiv.org/abs/hep-ph/0611188) and [arXiv:0911.5634](https://arxiv.org/abs/0911.5634), light-by-light scattering | `lbl_sanc.escript` | [lbl_sanc.md](results/lbl_sanc.md) |
| [arXiv:2207.04332](https://arxiv.org/abs/2207.04332), W and Z production at the LHC and the Tevatron, ReneSANCe and MCSANC | `renesance_pp.escript` | [renesance_pp.md](results/renesance_pp.md) |
| [arXiv:2211.03561](https://arxiv.org/abs/2211.03561) and [arXiv:2212.05292](https://arxiv.org/abs/2212.05292), Z production by polarized protons at 500 GeV | `sanc_polarized.escript` | [sanc_polarized.md](results/sanc_polarized.md) |
| [arXiv:0806.3822](https://arxiv.org/abs/0806.3822), p p → W⁺ → l⁺ν at 14 TeV with electroweak corrections, SANC and WINHAC | `winhac.escript` | [winhac.md](results/winhac.md) |
| [arXiv:1212.6783](https://arxiv.org/abs/1212.6783), photons from the leptons of Z and W bosons at 7 TeV | `photos.escript` | [photos.md](results/photos.md) |
| [arXiv:0710.3083](https://arxiv.org/abs/0710.3083), f f̄ → Zγ, Z → μ⁻μ⁺γ, e⁻γ → e⁻Z | `z_gamma.escript` | [z_gamma.md](results/z_gamma.md) |
| [arXiv:1706.05571](https://arxiv.org/abs/1706.05571), additional lepton pairs in Z → l⁻l⁺ | `sanc_pairs.escript` | [sanc_pairs.md](results/sanc_pairs.md) |
| [arXiv:1310.3644](https://arxiv.org/abs/1310.3644), SANC for the LHC: W and Z production at 14 TeV against HORACE, WGRAD2 and ZGRAD2; totals of [arXiv:0803.0678](https://arxiv.org/abs/0803.0678) | `sanc_lhc.escript` | [sanc_lhc.md](results/sanc_lhc.md) |
| [arXiv:1401.1133](https://arxiv.org/abs/1401.1133), evolution of parton densities with photons; benchmark tables of [arXiv:hep-ph/0204316](https://arxiv.org/abs/hep-ph/0204316) | `sanc_evolution.escript` | [sanc_evolution.md](results/sanc_evolution.md) |
| [arXiv:0911.0572](https://arxiv.org/abs/0911.0572), a talk on WINHAC: shift of the W mass by photons ([arXiv:hep-ph/0303102](https://arxiv.org/abs/hep-ph/0303102)), corrections at large transverse momentum ([arXiv:hep-ph/0109062](https://arxiv.org/abs/hep-ph/0109062)) | `winhac_talk.escript` | [winhac_talk.md](results/winhac_talk.md) |

```sh
rebar3 compile
escript comparison/sanc/zh.escript
escript comparison/sanc/mue.escript 8
escript comparison/sanc/tau_factory.escript
escript comparison/sanc/sabs.escript
escript comparison/sanc/prompt.escript
escript comparison/sanc/h_gamma.escript                   # 20 seconds; one part: amplitude, annihilation, born, decay, resonance or production
escript comparison/sanc/eeff.escript                      # 1 to 3 minutes; one part: form_factors, improved, total, top or cross_sections
escript comparison/sanc/ffbb.escript                      # half a minute, needs the Rust library for the part photons; one part: loops, photons, decay, alpha, hard or four
escript comparison/sanc/qcd.escript                       # seconds, needs the Rust library for the part top; one part: decays, higgs, top, printed or drell_yan
escript comparison/sanc/sancscope.escript                 # 1 minute, needs the Rust library for the parts angle and cut; one part: width, input, angle or cut
escript comparison/sanc/photos.escript cteq6l1_0000.dat   # 5 to 10 minutes, needs the Rust library and the grid of https://lhapdfsets.web.cern.ch/current/cteq6l1.tar.gz; one part: z_mu, z_el, z_calo, w_mu, w_el, w_calo, cutoff, scan_z or scan_w
escript comparison/sanc/gamma_quark.escript MRST2004qed_proton_0000.dat   # needs the Rust library and the same grid as winhac.escript; one part: lowest, neutral, charged, curves_z, curves_w, w_cut1 or w_cut2
escript comparison/sanc/mcsanc.escript FOLDER   # needs the Rust library and a folder with CT10_0000.dat and CT10.info of https://lhapdfsets.web.cern.ch/current/CT10.tar.gz; one part: totals, pieces, top_qcd, top_weak, weak or figures
escript comparison/sanc/winhac_lhc.escript GRID   # needs the Rust library and MSTW2008nlo68cl_0000.dat of https://lhapdfsets.web.cern.ch/current/MSTW2008nlo68cl.tar.gz; one part: lowest, corrections or scale; densities GRID1 GRID2 ... compares several sets
escript comparison/sanc/dy_qcd.escript GRID   # needs the Rust library and cteq6l1_0000.dat of https://lhapdfsets.web.cern.ch/current/cteq6l1.tar.gz; one part: constant, regions, w or z
escript comparison/sanc/sanc_project.escript
escript comparison/sanc/sanc_modules.escript MRST2004qed_proton_0000.dat   # needs the Rust library and the same grid as winhac.escript; one part: lowest, correction or workshop
escript comparison/sanc/decay_photon.escript              # seconds, needs the Rust library
escript comparison/sanc/lbl_sanc.escript
escript comparison/sanc/renesance_pp.escript CT14nlo_0000.dat CT14qed_inc_proton_0000.dat   # needs the Rust library and two grids of LHAPDF; one part: photons, qcd, z or w
escript comparison/sanc/sanc_polarized.escript GRID POLARIZED_GRID   # needs the Rust library and NNPDF23_nlo_as_0119_0000.dat and NNPDFpol11_100_0000.dat of https://lhapdfsets.web.cern.ch/current/; one part: lowest or correction
escript comparison/sanc/lepton_names.escript CT14nlo_0000.dat   # which lepton is l+ in pq_dy_z, against a separate integral
escript comparison/sanc/winhac.escript MRST2004qed_proton_0000.dat   # about 10 minutes, needs the Rust library and the grid of https://lhapdfsets.web.cern.ch/current/MRST2004qed_proton.tar.gz; one part: lowest, bracket, muon, electron or quarks
escript comparison/sanc/jfun.escript
escript comparison/sanc/top_weak.escript                  # 4 minutes; 1 as argument: 2 minutes with larger errors
escript comparison/sanc/z_gamma.escript                   # 4 minutes; one part: born, hard, compton, electron, quarks or decay
escript comparison/sanc/sanc_pairs.escript GRID           # 1 minute, needs the Rust library and NNPDF23_nlo_as_0119_0000.dat of https://lhapdfsets.web.cern.ch/current/; one part: spectrum, soft or decay
escript comparison/sanc/sanc_lhc.escript MRST2004qed_proton_0000.dat   # needs the Rust library; one part: z or w, and a number of points
escript comparison/sanc/sanc_evolution.escript MRST2004qed_proton_0000.dat   # seconds, needs the Rust library
escript comparison/sanc/winhac_talk.escript MRST2004qed_proton_0000.dat   # needs the Rust library; one part: shift (seconds) or large, and a number of points
escript comparison/sanc/dy_nc.escript                     # 2 minutes; one part: born, correction, higgs or photons
escript comparison/sanc/top_lnu.escript                   # 1 minute; one part: born, complete, cascade or hard
escript comparison/sanc/dy_cc.escript                     # 2 minutes; one part: total, resonance, hard or bins
escript comparison/sanc/nu_dis.escript                    # 2 minutes; one part: photons, powers, sums, logs, couplings, figures or scheme
escript comparison/sanc/single_top.escript                # 6 minutes; one part: born, s, bu, bd, gmu, width, hard or slopes
escript comparison/sanc/top_gluon.escript                 # 8 minutes; 0.2 as argument: one minute with larger errors
escript comparison/sanc/renesance.escript zh 8            # millions of points per copy of the lattice
escript comparison/sanc/renesance.escript bhabha 8        # 5 minutes; "bhabha 2 1000" is one energy with fewer points
```

Monte Carlo runs use the Rust library when it is built (`native/build.sh`, by `rebar3 compile` where cargo is installed) and are 12 to 40 times
slower without it, with the same digits. `top_weak.escript`, `single_top.escript`, `nu_dis.escript`, `dy_cc.escript`, `dy_nc.escript`, `z_gamma.escript` and `top_lnu.escript` need the library: `pq_ibp`, which reduces
their diagrams, has no version in Erlang.

## Findings

- **hep-ph/0702115, form factors**: the formulas printed in the paper and PQCF's diagrams give the same amplitude to seven digits, for the annihilation, the decay and the
  production.
- **hep-ph/0702115, e⁻e⁺ → γH**: the paper's figure and its two printed values do not follow from these formulas. At 500 GeV the figure is 5 to 28 % below PQCF, at 1500 GeV
  2 to 5 % above. The independent [hep-ph/9609420](https://arxiv.org/abs/hep-ph/9609420) agrees with PQCF within 3 % at 500 GeV and 5 % at 1500 GeV if two of the four couplings
  are 1/128, an assumption that fits its curves; no single factor does this for the paper's. The cause is not known.
- **hep-ph/0702115, e⁻γ → e⁻H**: agreement within 1.2 % with the paper and with [hep-ph/9702414](https://arxiv.org/abs/hep-ph/9702414) if the part in which the electron's helicity
  changes is left out. It is negative and lowers the cross section by 2 to 3 %.
- **hep-ph/0702115, H → μ⁻μ⁺γ**: lowest order in all digits but the last, the loops 0.1 to 0.2 % (from 2 m_μ 0.9 %) above the paper. The paper's sums of loops and lowest order are
  smaller than the sum of its own parts by 0.108 of the lowest order; the interference is a fifth of that or less. The cause is not known.
- **0710.3083, e⁻γ → e⁻Z and the decay's hard photons** agree, also the paper's comparison of three programs up to a constant 0.03 % from the input that is not given.
- **0710.3083, f f̄ → Zγ**: the paper's corrections are higher: 17 to 32 % for electrons, 5.8 to 6.6 % for u, 1.3 to 1.6 % for d quarks. Divided by Q² ln(E²/m²) with
  E = 1° √s/2 they are the same for all three at 200 GeV: one hard photon within 1° of the beam that the paper counts and PQCF does not. The cause is not known.
- **0710.3083, dΓ/ds of Z → μ⁻μ⁺γ**: the lowest order agrees, the correction does not (table 7).
- **0711.0625, input**: the tables need a Z of 91.1876 GeV and a Higgs boson of about 80 GeV (or a top quark of about 179 GeV); printed are 91.1867, 150 and 174.17 GeV.
- **hep-ph/0703043, complete correction**: 7.47 %; PQCF and the later [0903.1533](https://arxiv.org/abs/0903.1533) have 7.00 % with the same input. The difference is 2α/π.
- **hep-ph/0703043, table 2** (hard photons) fits a tau lepton, not a muon; the paper does not name the lepton.
- **hep-ph/0506110, table 2**: the α(0) results belong to 66 MeV for the light quarks in the vacuum polarisation, not the 4.85 MeV of the input the paper refers to;
  these give 1.35 % more.
- **hep-ph/0506110 at 80 GeV**: 2.48 %, PQCF 2.41 %, [hep-ph/0109062](https://arxiv.org/abs/hep-ph/0109062) 2.42 %. All other energies agree. Compared with arXiv version 2; the journal's erratum of 2007 was not available.
- **hep-ph/0407203, the virtual part for antineutrinos** (charged current) must have 4 (2 − Q₁)² ζ₂, the paper prints 4 (4 − Q₁ + Q₁²) ζ₂. Its virtual, soft
  and hard parts then add up to its sum, which PQCF confirms with diagrams and photons calculated without its formulas.
- **hep-ph/0407203, second-order logarithm for antineutrinos**: the term −4 (1 − y)² ln y ln(1 − y) in the bracket is missing; it is 0.01 % at most.
- **hep-ph/0407203, α(0) scheme**: table 1 goes from the Fermi constant to α(0) by −0.06, [hep-ph/0310364](https://arxiv.org/abs/hep-ph/0310364) and PQCF by +0.058 = 2 Δr.
- **1008.1859, t channel**: lowest orders, hard photons, the s channel, the MS-bar subtraction and all effects of the top quark's width agree. The
  complete corrections of b u → t d and b d̄ → t ū do not: the paper has 9 to 10 % at 200, 1000 and 7000 GeV (MS-bar), PQCF 7.0, 0.8 and −6.9 % for
  the first. Evidence for PQCF: the change of its photon and Z boxes with energy is that of a W exchanged at high energy (part `slopes`), and with the
  Fermi constant as input its corrections are negative above 300 GeV, as in the independent [1907.12586](https://arxiv.org/abs/1907.12586); SANC's later
  hadron-level value ([1301.3687](https://arxiv.org/abs/1301.3687)) is +3.6 %. The cause in SANC is not known.
- **1008.1859, a small width of the top quark** changes every correction by −4α/(9π) = −0.103 %, not by zero: a constant of soft photons.
- **0903.1533, decay to quarks**: the electroweak correction to t → b u d̄ is 7.012 % here and 7.182 % in the paper, a difference of
  8π²/27 · α/4π = 0.170 %: π²/3 times the photon between u and d̄, the same constant as with a gluon in the entry below. The decay to leptons, which
  has no such photon, agrees (6.997 and 6.993 %). An independent check: for a W a hundred times narrower the complete correction must be the sum of
  those of t → W b and W → u d̄, and it is, 6.9869(3) and 6.9868 %.
- **0903.1533, a width in the logarithms**: the factor of ln|s − M_W²| is the interference of the classical photon currents of the two stages. With it
  the paper's changes for ΓW/10 and below are reproduced; for ΓW itself the paper has −0.044 and −0.071 %, PQCF +0.03 and −0.03 %. The cause is not known.
- **0903.1533, the width in the place of the photon's mass**: for ΓW → 0 the paper's corrections of t → W b and W → e ν do not go to those of the
  decays with a stable W; they are lower by α/π = 0.232 % each. That is the constant of the derivative with a width, see 1110.3622 below.
- **1110.3622, decay to quarks**: the paper has −19.9 % for the correction to t → b u d̄, PQCF −5.0 %. The two quark lines' corrections add up:
  that of top and bottom is the one of the decay to leptons, −8.44 %, on which both agree, and that of a pair of massless quarks from a W is
  αs/π = 3.41 %. The paper's difference, −11.50 %, is αs/π without the term C_F αs/π · π²/3 = 14.94 %. The sister paper
  [0903.1533](https://arxiv.org/abs/0903.1533) has the same value.
- **1110.3622, CompHEP at 1 and 7 TeV**: for hard gluons in the t channel with quarks of 66 MeV PQCF confirms SANC's values; CompHEP's are 0.3 %
  lower.
- **1110.3622, the derivative with a width**: the paper gives ln(Γt/mt)/mt² for the derivative of the two-point function. The integral is
  (ln(Γt/mt) + 1)/mt² (`top_gluon.lean`, `field_constant`). With the 1 the correction for Γt → 0 would be lower than that for Γt = 0 by
  C_F αs/π = 4.5 %; without it the limit is right, and PQCF follows the paper.
- **1110.3622, input of the tables with hard gluons**: the paper names CompHEP's default constants without listing them. The production tables fit
  e = 0.31333, sin θ_W = 0.48076 and mt = 174.3 GeV; the decay tables are 1.6 to 2.8 % above PQCF's values for them, with the same ratios
  of the widths with and without Γt.
- **1411.6845, an inverted relation**: where the paper solves the definition of J_sub for topology T2 for the box, J_sub must enter with a plus sign;
  a minus is printed (`jfun.lean`, `inverted`). The definition, the closed forms and the triangles' formulas checked are right as printed.
- **1411.6845, table 2**: its rows for cos θ = ±0.999 belong to T6′ if those of tables 1 and 3 belong to T2 and T1, or the other way round.
- **1411.6845, LoopTools' column for T2** differs from SANC's from the 8th digit. PQCF's boxes with quarks of mass 10⁻⁵ GeV differ from the
  massless limit by nearly the same amounts at s = 10⁴ GeV²; SANC's column is the massless limit.
- **2312.14766, selections of the LEP workshop**: PQCF agrees with BHLUMI and OLDBIS within 1.4 of their errors. ReneSANCe's BARE1 values are
  0.03 to 0.05 % lower, 4 to 8 times their printed error in four of the five cases.
- **2312.14766, Z pole**: the lowest order is 0.015 % above PQCF's at 91.18 GeV and agrees within 10⁻⁶ at 240 GeV. The convention
  for the Z's mass and width does not explain it; the cause is not known.
- **1 TeV**: all one-loop values of ReneSANCe for ZH agree with PQCF, also at 1 TeV, where the group's
  [2018 paper](https://arxiv.org/abs/1812.10965) differs from both by 0.15 to 0.18 %.
- **A misprint in 2001.10755**: Bhabha scattering at 250 GeV, polarisations (1, 1), ReneSANCe's lowest order is printed as 55.253 pb. It must
  be 55.263 pb: parity makes it equal to that for (−1, −1), and CalcHEP's and WHIZARD's lines have 55.263.
- **A coefficient in 2105.11708**: the paper has −1/9 for the singlet term R_s in the third order of the electron's structure function.
  The evolution equations with one running coupling give 2/9 (`ee_ll.lean`). The effect on ZH is below 0.0001 %,
  so its numbers cannot decide. Those of [2206.09469](https://arxiv.org/abs/2206.09469) for muon pairs at 5 and 7 GeV can: they were calculated
  with −1/9; with 2/9 two of them would be 0.003 % larger.
- **Muon pairs in 2105.11708**: the printed values are those of electron pairs times L_μ/L_e, L = log(s/m²). The leading logarithm of
  a pair heavier than the radiating electron is L_μ², since the photon's collinear logarithm is cut at the pair's mass, and an incoming
  electron has no singlet partner among muons. This would make the correction 0.04 (240 GeV) and 0.03 % (250 GeV) of the cross section smaller in size
  for ZH, and 0.09 % for muon pairs at 5 and 7 GeV (2206.09469 uses the same logarithm).
