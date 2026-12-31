# Changelog

PQCF follows semantic versioning from the API freeze (`docs/decisions/API-freeze.md`). Until 2.0, every change to
the public API is additive.

## Unreleased

### Fixed

- `comparison/sanc/mcsanc.escript` averaged the QCD curves of Z production over the seeds 1, 2 and 3, where only 15 of the 24 starts of the
  random numbers are different: `rand:seed` gives neighbouring seeds of different processes the same state. The seeds are now 1, 101 and 201, with 24 different
  starts. The reports on arXiv:1207.4400 and arXiv:1301.3687 have the new numbers; no conclusion changed.
- The quoted errors of all SANC comparisons with random shifts were tested by runs with other starts (`comparison/sanc/results/error_check.md`,
  `comparison/sanc/tools/errors.py`). Most hold. The reports on arXiv:2207.04332, arXiv:1310.3644, arXiv:2506.09700 and arXiv:1301.3687 are corrected;
  the scripts of the first three have the start as an argument.
- `pq_dy_w:lowest/1` ignored the option `beams => ppbar` and gave the result for two protons; it now has the antiproton. `run/1` was right.
- **`pq_lbl` lost all precision for loops much heavier than the energy.** Below about 1 GeV the muon, tau, quark and W loops of
  the full set gave rounding noise in place of the cross section. For s < m²/4 the amplitudes now come from their exact
  low-energy series (`pq_lbl_low`).
- **The application did not start without the Rust NIF.** `native/build.sh` says the pure-Erlang modules work
  without it and that only `pq_nif`'s functions raise `nif_not_loaded`, but `pq_app:start/2` called
  `pq_nif:check_version/0` — one of those functions — before starting the supervisor, so on a machine without cargo
  `application:start(pq)` failed outright and a dependent had to load `pq` as a library instead. The NIF's absence
  is now a warning, a version mismatch is still an error, and `pq_app_tests` covers both.
- **No certificate raised `maxRecDepth`.** Lean's default of 512 is a few hundred terms deep, and past it a true
  identity comes back `invalid`: the kernel stops inside `PqcfCert.eval` on the reflective path (found on the
  256-pattern enumeration of the repetition code at d = 9, which failed while d = 7 passed), and the elaborator
  stops inside the conjunction on the tactic path (found on Grover's 43-gate run, 344 equations). Both writers now
  set `maxRecDepth` with the size of the statement, so every certificate carries the option line (lean-check allows
  it and `maxHeartbeats`, nothing else).
- **`pq_pc:pc_plane` and `pc/4,5` were badly wrong when the covariance is narrow against the hard-body radius.**
  Examples: 1.5e-15 for a true 5.8e-3, and 6.4e-5 for a true 0.256. The cause was a 48×48 quadrature over the disc,
  whose points were too sparse for a narrow Gaussian.
  - Now: the 1-D reduction (the minor axis in closed form with erfc), with x = R sin φ and adaptive Gauss–Kronrod.
  - Accuracy: 1e-7 to 1e-14 against a 200,000-step reference; unchanged under rotation of the plane.
  - Cost: 0.03 to 0.6 ms.
- **`pq_ode`: Frobenius series with gaps were cut short.** The series stopped once two coefficients in a row were
  negligible; a series in z^k (k > 2) has k - 1 zeros between its terms. The hard wall's chiral-limit f_pi
  (`comparison/holographic/HARDWALL.md`) was 1e-6 low: 90.903245 and 82.254526 MeV, now 90.903337 and 82.254552,
  equal to the exact power series; m_pi (GOR) moves in its fourth decimal. Found by the new SciPy cross-check. No
  other published result changed: walls, Sakai-Sugimoto, the brane, the Weyl anomaly, Gubser-Nellore and the IHQCD
  quick check were rerun.

- **`pq_top_weak:soft/3` lost digits for very light particles**: its sum ended too early when a mass² is far below the scalar product. For an
  electron at 400 to 1000 GeV the error was 1e-5 to 2e-4 of the cross section. The range is now wider for a ratio below 1e-7.

### Added

- **Neural networks for physics** (decision record `NN1`; demonstrations in `comparison/nn`):
  - `pq_ad`: automatic differentiation on matrix graphs, to any order, evaluated in Rust (`pq_nif:ad_eval/3`);
  - `pq_nn`: fully connected networks, physics-informed losses, Hamiltonian networks and port-Hamiltonian networks with trained damping;
  - `pq_optimise`: gradient descent, heavy ball, Nesterov, Adam and the port-Hamiltonian method of arXiv:1909.02702, for networks and for circuits.
  - **Certificate**: `nn.lean`.
- **Report on arXiv:1909.02702** (`docs/reports/neural`), port-Hamiltonian training of networks, with the program `comparison/nn/ph_paper.erl`.
- **Reports on three papers on mesons in holographic models** (`docs/reports/holographic`): the soft wall arXiv:hep-ph/0602229, the hard wall arXiv:hep-ph/0501128
  and the model of Sakai and Sugimoto arXiv:hep-th/0412141, with the program `comparison/holographic/mesons.escript`. The hard wall's pion decay
  constant, pion mass and coupling to the ρ meson, open until now, agree with the paper.
  - **Certificate**: `holographic_mesons.lean`.
- **Check of arXiv:hep-ph/0209297** (`comparison/sanc/sanc_project.escript`): the propagators and the helicity amplitudes of the first SANC paper.
- **DIS scheme for the photons of the quarks** (`pq_dy_w:quarks/1`, `quarks_bins/1`, `collinear/4`, option `scheme => dis`), with the Lean certificate `sanc_modules.lean`.
- **Comparison with arXiv:0812.4207 and arXiv:0705.3251** (`comparison/sanc/sanc_modules.escript`): distributions of W production from SANC's event generator, and the tuned comparison of SANC, HORACE and WGRAD2.
- **`pq_decay_photon`: one photon in the decays of W, Z and Higgs bosons**, with all masses, the simplified amplitudes of arXiv:hep-ph/0303260 and the
  published weight of the PHOTOS program; the loop is in Rust (`decays.rs`). Compared with arXiv:hep-ph/0212209 and arXiv:hep-ph/0303260
  (`comparison/sanc/decay_photon.escript`).
- **Comparison with arXiv:hep-ph/0611188 and arXiv:0911.5634** (`comparison/sanc/lbl_sanc.escript`): light-by-light scattering, the printed formulas and curves.
- **Comparison with arXiv:0901.2785** (`comparison/sanc/dy_qcd.escript`): QCD corrections to W and Z production, with the curves of SANC and MCFM.
- **`pq_dy_ll`: photons of the lepton in leading logarithms for W production**, the first and the second order, and the lowest order without random
  points. `pq_dy_w` has the scale `quarks` (the pair's mass with its photon), the result `product` (the weak correction as a factor of each event with
  photons), and its table of the weak correction reaches 12 TeV. Compared with arXiv:1310.5994 (`comparison/sanc/winhac_lhc.escript`).
- **`pq_hadron` and `pq_top_hadron`: inclusive cross sections at a proton collider** (`gt.rs`). Z, W, H Z, H W and single top quarks with the first order in the
  strong coupling, and the electroweak correction for single top quarks; `gt.rs` is the event loop of single top quarks from a gluon in the t channel. `pq_dy_qcd`
  gives distributions, `pq_dy_qcd` and `pq_dy_fsr` take a fixed scale of the densities, and the scale tables of `pq_dy_qcd` reach below 30 GeV. Compared with
  arXiv:1207.4400 and arXiv:1301.3687 (`comparison/sanc/mcsanc.escript`).
- **`pq_dy_zpol`: Z production by longitudinally polarized protons with electroweak corrections** (`zpol.rs`). Cross sections without
  polarization and with one or both protons polarized, their asymmetries A_L and A_LL, with cuts, real densities and distributions. The kernel
  that absorbs the quarks' photons in the polarized densities has the term of the flipped helicity (option `flip`). `pq_dy_nc` takes quarks of one
  helicity (option `helicity`). Compared with arXiv:2211.03561 and arXiv:2212.05292 (`comparison/sanc/sanc_polarized.escript`).
- **`pq_dy_z` and `pq_dy_qcd`: W and Z production with electroweak and QCD corrections** (`zpp.rs`, `wpp.rs`). `pq_dy_z` gives the
  complete electroweak correction to Z production with cuts, real densities and distributions, `pq_dy_qcd` the first order in the strong
  coupling for W and Z. `pq_dy_w` and `pq_dy_gq` take antiprotons, both charges and the pair's mass as scale; `pq_dy_nc:angular/1` gives
  the correction at single angles; `pq_pdf` reads grids with numbers that are not separated. Compared with arXiv:2207.04332
  (`comparison/sanc/renesance_pp.escript`).
- **`pq_dy_gq`: photons from the protons in W and Z production** (`gq.rs`). gamma q -> q' l+ nu and gamma q -> q l- l+ with cuts, real densities with a photon, and
  the collinear parts subtracted in the MS-bar scheme; totals and distributions relative to the lowest order. Agrees with the tables of two groups in
  arXiv:0707.0423 and arXiv:1011.5444 (`comparison/sanc/gamma_quark.escript`). `pq_dy_w:quarks_bins/1` gives the quarks' photons as distributions, and
  `pq_dy_w` takes pairs lighter than 40 GeV.
- **`pq_dy_w`: W production at a proton collider with the complete one-loop electroweak correction** (`wpp.rs`). Totals and distributions in the transverse
  mass and in the lepton's transverse momentum and pseudorapidity, with cuts and real parton densities, in the G_mu and alpha(0) schemes; the photons of the
  incoming quarks are subtracted as in arXiv:0806.3822, or absorbed in MS-bar densities. `pq_pdf:load/2` offers the slopes of the MRST/MSTW programs besides
  those of LHAPDF 6; `slice/3` and `slopes/3` prepare grids for the Rust loops. Compared with SANC and WINHAC (`comparison/sanc/winhac.escript`).
- **`pq_dy_fsr`: photons from the leptons of Z and W bosons at a proton collider** (`fsr.rs`). Relative corrections to the distributions in the
  (transverse) mass and in the lepton's transverse momentum, with cuts, the lepton's mass, an optional recombination of electron and photon, and real parton
  densities. `pq_pdf` reads grids in the format of LHAPDF 6 (the grids are not part of PQCF). Compared with twelve curves of SANC in
  arXiv:1212.6783 (`comparison/sanc/photos.escript`): all agree within the errors, for an energy between soft and hard photons that the paper does not give.
- **`pq_grass`: an exact Grassmann algebra, in Rust** (`grass.rs`; decision GR1). Polynomials in up to four commuting
  variables with a cut-off degree, up to 48 anticommuting generators, coefficients in Q(i); sums of products in one call,
  derivatives, coefficients of generators from the left or the right, inverses. Without the library it runs in Erlang,
  which is also the check. For graded Poisson brackets, BRST charges and supersymmetry variations.
- **`pq_mpk`: expressions and their integrals at arbitrary precision, in Rust** (`mpreal.rs`; decision MP1). `eval` and
  `integrate` take an expression tree with exp, log, sin, cos, the complete elliptic integrals K, E, Π and 2F1;
  tanh-sinh quadrature as in `pq_quad`, on several threads if asked. The kernel is compared with `pq_mp` and `pq_quad` at
  64, 200 and 700 bits.
  - **Result**: integrals at 150 bits 3.5 to 11 times faster than `pq_quad` on one thread.
- **`pq_elliptic`: the complete elliptic integrals K, E, Π and Appell's F1 at arbitrary precision**, for real arguments below 1,
  negative ones included. K, E and Π by the arithmetic-geometric mean; F1 by its series or Euler's integral.
  - **Result**: 55 values agree with mpmath to 48 digits. Needed to check the giant-magnon structure constants of
    [arXiv:1712.04816](https://arxiv.org/abs/1712.04816), whose appendix has three misprints in the reductions of F1.
  - **Certificate**: `elliptic.lean`, the corrected reductions.
- **`pq_z_ff`: the width of Z → f f̄ at one loop** with all masses, electroweak and with photons, and **`pq_dy_cc:angle/2`: u d̄ → ν l⁺ at a fixed angle**
  with photons integrated without a Monte Carlo method (Rust, `pq_nif:dy_photon_angle/6`). Against both benchmark tables of
  [SANCscope](https://arxiv.org/abs/hep-ph/0411186): the widths agree in all six figures; the angular distribution to 0.02 % of the lowest order at 40
  and 120 GeV but for cos θ = 0.9, and it is 0.08 % lower at 80 GeV, where the total of hep-ph/0506110 differs in the same way.
- **`pq_qcd_pair`: gluon corrections to decays into two quarks** with all masses, W → q q̄', Z → q q̄, H → q q̄, and `top/3` for t → bW, without a
  Monte Carlo integral.
  - **Comparison**: `comparison/sanc/qcd.escript`, arXiv:hep-ph/0610268. The decays of W and Z agree. The paper's correction to t → bW, −7.32 %, should be
    −8.46 %: a term is missing in its formula. Its soft and virtual part for Drell-Yan lacks π²/2 in units of CF αs/π.
  - **Certificate**: `qcd_pair.lean`.
- **`pq_h_ffz`: the decay H → f f̄ Z** with one-loop electroweak corrections, its hard photons with all masses, and H → 4μ at lowest order. The loops are
  those of e⁻e⁺ → ZH at the crossed invariants, with the square of the photon exchange, which is ten times the lowest order at a pair mass of 1 GeV.
  - **`pq_zh_int`**: the integrals of both processes for any sign of the invariants. `pq_ee_weak_zh` now takes a Higgs boson of any mass; `integral/2` moved
    from it to the new module. Tables of earlier papers are unchanged.
  - **Comparison**: `comparison/sanc/ffbb.escript`, arXiv:hep-ph/0506120: one-loop corrections to five digits, hard photons in e⁻e⁺ → HZ, ZZ and in the
    decay to 1e-4 or better.
  - **Certificate**: `h_ffz.lean`.
- **`pq_ee_ff`: a pair of massive fermions in e⁻e⁺ annihilation** at one loop, electroweak and with photons: the six complex form factors, dσ/dcos θ
  with soft photons, and the improved Born approximation, for quarks, leptons and neutrinos. `pq_ee_vertex` has the vertices of a photon or a Z
  boson with all masses, `pq_ee_box` the boxes with any two of γ, Z, W, `pq_ee_int` fast complex integrals. Table by table against
  arXiv:hep-ph/0207156 in `comparison/sanc/eeff.escript`. No Rust library is needed.
- **`pq_h_gamma`: a lepton pair, a Higgs boson and a photon** at one loop in all three regions: e⁻e⁺ → γH, e⁻γ → e⁻H and H → μ⁻μ⁺γ, the decay with
  its lowest order and the interference, also through a Z resonance. Complex integrals for any signs of the invariants; sums over the spins with the
  lepton's mass in closed form. `comparison/sanc/h_gamma_diagrams.erl` writes `pq_h_gamma_table`; no Rust library is needed.
  - **Second evaluation**: `printed/3`, the form factors of arXiv:hep-ph/0702115, equal to the diagrams to seven digits.
  - **Comparison**: `comparison/sanc/h_gamma.escript`. The decay and the production agree; the paper's figure of the annihilation does not, an independent
    calculation (arXiv:hep-ph/9609420) supports PQCF.
  - **Certificate**: `h_gamma.lean`.
- **`pq_pair_emission`: additional lepton pairs in Z → l⁻l⁺** (`pairs.rs`). The factorized form of arXiv:1706.05571 and its form for the initial state as a
  kernel, leading logarithms, their corrections to a mass spectrum with a limit on the pair's energy, and the exact lowest order Z → l⁻l⁺f⁻f⁺ with all masses,
  also for four equal leptons, with six mass spectra. The exact decay agrees with the spectra of KORALW, the corrections with those of SANC and PHOTOS
  (`comparison/sanc/sanc_pairs.escript`).
  - **Certificate**: `sanc_pairs.lean`.
- **`pq_dglap`: evolution of parton densities with photons** (`evolve.rs`). QCD kernels of the first and second order and photons of the first, with fixed or
  variable flavours, the colour factor and the leptons in the photon's loss as options, and the exact running coupling (`strong/3`). It reproduces the tables of
  arXiv:hep-ph/0204316 to five digits and is compared with arXiv:1401.1133 (`comparison/sanc/sanc_evolution.escript`).
  - **Certificate**: `sanc_evolution.lean`.
- `pq_dy_z`: option `factorization => dis` for the photons of the quarks. Compared with arXiv:1310.3644 (`comparison/sanc/sanc_lhc.escript`); certificate `sanc_lhc.lean`.
- Each paper compared with SANC has its own folder in [docs/reports/sanc](docs/reports/sanc/README.md) with the report, the stored output and a README; the reports moved from
  `docs/reports/sanc/ID.pdf` to `docs/reports/sanc/ID/ID.pdf`. `comparison/sanc/tools/folders.py` writes the READMEs and the index.
- **`pq_w_shift`: shift of the W boson's mass by photons from the lepton** in a fit to the transverse mass, leading logarithms to any order, compared with
  arXiv:hep-ph/0303102 (`comparison/sanc/winhac_talk.escript`). Certificate `winhac_talk.lean`.
- **`pq_z_gamma`: a fermion pair, a Z and a photon** with one-loop electroweak corrections in all three regions: f f̄ → Zγ for electrons and quarks,
  e⁻γ → e⁻Z, Z → μ⁻μ⁺γ. Weak part for any charge from ten structures (`comparison/sanc/z_gamma_diagrams.erl` writes `pq_z_gamma_table`), its integrals for
  any signs of the invariants.
  - **Rust library**: `zgamma.rs`, `z_gamma_sum/4`: a lepton line with a Z and two photons, with all masses, for l γ → l Z γ and Z → l⁻l⁺γγ.
  - **Comparison**: `comparison/sanc/z_gamma.escript` with arXiv:0710.3083. Production and hard photons agree; the corrections of the annihilation and the
    decay's distribution do not.
  - **Certificate**: `z_gamma.lean`.
- **`pq_dy_nc`: the neutral-current Drell-Yan process** q q̄ → γ, Z → l⁻l⁺ of free quarks with the complete one-loop electroweak correction, in the
  schemes with α(0) and the Fermi constant. Hard photons also by a Monte Carlo loop in Rust (`ncpair.rs`).
  - **New in `pq_cc_oneloop`**: `pair_box/4`, boxes with two neutral or two charged bosons between massless fermions. `pq_ew:self_energy(aa, ..)`.
  - **Comparison**: `comparison/sanc/dy_nc.escript` with arXiv:0711.0625. All lowest orders agree; the corrections agree with a Higgs boson of 80 GeV, not
    with the printed 150 GeV.
  - **Certificate**: `dy_nc.lean`.
- **`pq_top_weak:photons/1`, `fermi/1`**: t → b l ν with a photon above an energy, with all masses, and the scheme with the Fermi constant. Option
  `real_products` for W propagators without their width in products, as in CompHEP.
  - **Comparison**: `comparison/sanc/top_lnu.escript` with arXiv:hep-ph/0703043. The two single decays agree; the complete correction there is higher by 2α/π.
  - **Certificate**: `top_lnu.lean`.
- **`pq_dy_cc`: the charged-current Drell-Yan process u d̄ → ν l⁺ with the one-loop electroweak correction**, for free quarks: `correction/1` (quark masses or
  MS-bar), `spectrum/2` and `hard/1` (the closed formula for hard photons of arXiv:hep-ph/0506110), `photons/1` (the same by a loop in Rust, `dy_photon_sum/4`,
  also in bins), the W's width in the logarithms, Fermi constant or α(0).
  - **Comparison**: `comparison/sanc/dy_cc.escript`. The tables for free quarks agree but for 0.07 % at 80 GeV.
  - **Certificate**: `dy_cc.lean`.
- **`pq_nu_dis`: neutrino scattering on quarks with the one-loop electroweak correction**, charged and neutral current. `closed/3`, `parts/2` (the formulas of
  arXiv:hep-ph/0407203, corrected), `leading/3` and `radiator/3` (logarithms of the lepton's mass), `diagrams/3` (the same from diagrams and photons),
  `neutral/3` (ρ and κ from diagrams). The photon loop is in Rust (`nu_photon_sum/4`).
  - **`pq_cc_oneloop`**: `two_light_pairs/2`, `light_triangles/3`, and boxes for any charges of the first line.
  - **Comparison**: `comparison/sanc/nu_dis.escript`. The paper's sums are right; one virtual part and one second-order logarithm are misprinted.
  - **Certificate**: `nu_dis.lean`.
- **`pq_single_top`: production of single top quarks with the complete one-loop electroweak correction**, u d̄ → t b̄, b u → t d and b d̄ → t ū.
  `correction/1` (with quark masses and MS-bar), `photons/1` (hard photons with all masses), `width_effect/1` and `decay_width_effect/1` (a width of the
  top quark), `width_shift/1` (its limit). `pq_nif:top_photon_sum/4` now takes `{Kind, Heavy}` and has the production channels and the width.
  - **`pq_triangle:crossed_box/5`**: the box with a heavy boson for any invariants; `heavy_box/5` is for a decay only.
  - **Comparison**: arXiv:1008.1859, `comparison/sanc/single_top.escript`. All but the complete corrections of the t channels agree.
  - **Certificate**: `single_top.lean`.
- **`pq_top_weak`: the top quark's decay t → b f f′ with the complete one-loop electroweak correction**, and its approximations by the decays t → W b
  and W → f f′. `width/1`, `decay/2`, `cascade/1`, `resonance/2` (the factor of ln|s − M_W²| from the classical photon currents), `log_shift/2`,
  `pole_born/2`. The photon loop is in Rust (`top_photon_sum`), the same in Erlang.
  - **`pq_cc_oneloop`**: the diagrams of charged-current processes of a top quark (vertices, fields, W self-energy, photon and Z boxes), traces and
    reduction by `pq_dirac` and `pq_ibp`. **`pq_triangle`**: triangles and a box in floats, microseconds to a millisecond each.
  - **Comparison**: arXiv:0903.1533, `comparison/sanc/top_weak.escript`. The decay to leptons agrees, that to quarks differs by a constant.
  - **Certificate**: `top_weak.lean`.
- **`pq_top_gluon`: top quark decays and single-top production with first-order QCD corrections**, with all quark masses and with or without a
  width in the top quark's propagator next to the gluon: `width/1` (t → b f f̄'), `cross/1` (u d̄ → t b̄), `exchange/1` (b u → t d, b d̄ → t ū),
  `hard/2` (gluons above a cut; Rust loop `top_gluon_sum`, the same in Erlang), `light_line/1` (the light quarks' line from the coefficient
  functions of deep inelastic scattering, a check without Monte Carlo).
  - **Result**: the corrections of [arXiv:1110.3622](https://arxiv.org/abs/1110.3622) agree except that of t → b u d̄, where the paper appears
    to lack a term with π² (`comparison/sanc/README.md`).
  - **Certificate**: `top_gluon.lean`.
- **`pq_oneloop:soft_box/8` and `pq_jfun`: boxes with a photon between two lines on their mass shells**, without the infrared divergence, at
  arbitrary precision, integrated in Rust through `pq_mpk` (which gets `atan`); and the subtracted J functions of u d̄ → Wγ in closed form.
  - **Result**: the 30 values of [arXiv:1411.6845](https://arxiv.org/abs/1411.6845) agree (`comparison/sanc/jfun.escript`).
  - **Certificate**: `jfun.lean`.
- **`pq_qq_prompt`: a prompt photon with two gluons from polarised, massive quarks** at tree level, loop in Rust (`prompt.rs`,
  `pq_nif:qq_prompt_sum/3`), certificate `qq_prompt.lean`. All cross sections of [arXiv:2506.09700](https://arxiv.org/abs/2506.09700)
  agree (`comparison/sanc/prompt.escript`).
- **`pq_ee_sabs`: small-angle Bhabha scattering in first order** for selections of luminosity monitors, with radiation from each lepton line,
  loop in Rust (`sabs.rs`, `pq_nif:ee_sabs_sum/4`), certificate `ee_sabs.lean`. Agrees with BHLUMI for the selections of the 1996 LEP
  workshop and with the corrections of [arXiv:2312.14766](https://arxiv.org/abs/2312.14766) (`comparison/sanc/sabs.escript`).
- **`pq_qed_ll`: leading logarithms of initial-state radiation to any order**, photons and lepton pairs, as operators on the
  cross section, without a cut between soft and hard photons.
  - **Result**: the higher-order corrections to e⁺e⁻ → ZH of [arXiv:2105.11708](https://arxiv.org/abs/2105.11708), 14 of 14 within 0.0015 %.
  - **Certificate**: `ee_ll.lean`; the third-order singlet term has the coefficient 2/9, where the paper prints −1/9.
- **The hard-photon Monte Carlo loop in Rust** (`eehard.rs`, `pq_nif:ee_hard_sum/4`, NIF 1.4.0 with one more function), used by `pq_ee_hard`
  when the library is there; `backend => erlang` takes the Erlang version.
  - **Same numbers**: same points, same formulas; the seven processes agree to the last digits; 12 to 40 times faster.
- **Muon-electron scattering**: `{exchange, muon}` and `{exchange, antimuon}` in `pq_ee_born` and `pq_ee_hard`, with both masses, and
  `pq_ew:delta_alpha/2`, the vacuum polarisation at one loop.
  - **Result**: hard photons, lowest order and vacuum polarisation of [arXiv:2112.09361](https://arxiv.org/abs/2112.09361) agree.
- **Lepton pairs at 5 and 7 GeV** ([arXiv:2206.09469](https://arxiv.org/abs/2206.09469)): `pq_qed_ll` with cuts in the laboratory, 12 of 12 radiation logarithms agree.
- **`comparison/sanc`**: the generator ReneSANCe ([arXiv:2001.10755](https://arxiv.org/abs/2001.10755)) and ZH beyond one loop. The former
  settles PQCF's difference at 1 TeV with the group's 2018 paper: the newer values agree with PQCF.
- **`comparison/decoding/union_find.escript`** checks another decoder's corrections against the syndrome and the proved least weight. The
  union-find decoder of quantum_computing_simulations: 240,000 corrections, all explain their syndrome, at most 4.8 % heavier on average.
- **`pq_matching`: minimum-weight decoding with a proof of optimality** (decision record
  [Q6](docs/decisions/Q6-decoding.md)): Edmonds' matching in integers on the decoding graph of a Stim error model. Each correction
  comes with a packing of odd cuts that bounds the weight of every other one.
  - **Result**: the same least weight as PyMatching for 240,000 surface-code syndromes, each proved minimal:
    [comparison/decoding](comparison/decoding/README.md).
  - **Certificate**: `pq_lean:decoding/3`; the general theorem is `priv/lean/decoding.lean`, an instance `decoding.lean`.
- **`pq_photon_collider`: the electron-to-photon conversion of a photon collider, event by event**: repeated Compton scattering
  with up to n laser photons absorbed at once, a focused pulse, the crossing angle, the bunch's sizes and angles, and the
  helicities of both particles. Seeded and parallel; no time steps.
  - **Result**: agrees with CAIN 2.4.2's nonlinear mode in yields, energies and helicities. In its linear mode CAIN's
    total cross section and energy balance have errors, found here; with both corrected it agrees too:
    [comparison/cain](comparison/cain/README.md).
  - **`pq_compton:tabulated/2` and `pq_photon_collider:spectrum/3`** put a simulated beam into `pq_lbl`'s cross sections. The
    rows made with CAIN in [arXiv:2507.06791](https://arxiv.org/abs/2507.06791) come out within 11 % rms, without a fitted parameter.
  - **Certificate**: `photon_collider.lean`.
- **`pq_ee_weak`: weak corrections to e⁺e⁻ → γγ with polarised beams**, virtual Z and W in the on-shell scheme with α(0),
  derived with `pq_dirac` and `pq_ibp`. `pq_eps`: the series in d - 4 that it shares with `pq_ee_qed`.
  - **Result**: the unpolarised corrections of [arXiv:2211.11467](https://arxiv.org/abs/2211.11467) to the last digit; its
    polarised ones differ and look inconsistent with that paper's own figure: [comparison/ee](comparison/ee/README.md).
  - **Certificate**: `ee_weak.lean`.
- **Reports**: a preprint (PDF, LaTeX, Markdown) for each of the 12 SANC papers that PQCF has recalculated, with every
  number compared, the open differences, the misprints found and the commands to reproduce it: [docs/reports](docs/reports/README.md). `docs/reports/build.escript`
  makes them from their sources and the comparison data.
- **`pq_ee_weak_gz`: weak corrections to e⁺e⁻ → γZ with polarised beams**, and `pq_ew`: the on-shell renormalisation of the
  electroweak theory (self-energies, counterterms, Δr), for α(0) and the Gμ scheme.
  - **Result**: all 21 corrections of [arXiv:2111.11490](https://arxiv.org/abs/2111.11490) within the printed error.
  - **Certificate**: `ee_weak_gz.lean`.
- **`pq_ee_weak_zz`: weak corrections to e⁺e⁻ → ZZ with polarised beams**, with the Higgs boson's exchange and the fermion
  triangles with one and three axial couplings.
  - **Result**: the 21 corrections of [arXiv:2401.13402](https://arxiv.org/abs/2401.13402) to 0.013 % of the Born cross section or
    better, most of them within the printed error, and its Gμ scheme.
  - **Certificate**: `ee_weak_zz.lean`.
- **`pq_ee_weak_zh`: weak corrections to e⁺e⁻ → ZH with polarised beams**, and `pq_ee_qed` for ZH, which together with
  `pq_ee_hard` is the whole correction of order α.
  - **Result**: the four corrections of [arXiv:1812.10965](https://arxiv.org/abs/1812.10965) at 250 GeV to 0.01 % of the Born
    cross section and at 500 GeV to 0.03 %. At 1 TeV PQCF is 0.15 to 0.18 % lower, an open difference.
  - **Certificate**: `ee_weak_zh.lean`.
- **`pq_lbl_two_loop`: the two-loop QED and QCD corrections to γγ → γγ** (`two_loop` in `pq_lbl`'s parameters), with the
  massless amplitudes of [hep-ph/0109079](https://arxiv.org/abs/hep-ph/0109079).
  - **Result**: all 18 corrections of [arXiv:2409.09640](https://arxiv.org/abs/2409.09640) in size, within 0.3 of their
    errors, but with the opposite sign, and with α_s = 0.1176 where that paper prints 0.176:
    [comparison/lbl](comparison/lbl/README.md).
  - **Certificate**: `light_by_light_two_loop.lean`.
- **The components of γγ → γZ and γγ → ZZ at fixed photon energy against published curves**
  (`comparison/lbl/components.escript`, `curves.config`): 15 SANC curves
  ([arXiv:1212.3105](https://arxiv.org/abs/1212.3105), [arXiv:1709.05978](https://arxiv.org/abs/1709.05978)) to 1.2 % or
  better, most to 0.5 %, and those of Gounaris et al. with two differences, the longitudinal Z in γγ → γZ and σ₃₃′ of
  γγ → ZZ: [comparison/lbl](comparison/lbl/README.md). The light-fermion limit of `pq_lbl` against the massless amplitudes
  of [hep-ph/0611188](https://arxiv.org/abs/hep-ph/0611188).
  - **Certificate**: `light_by_light_massless.lean`, three of that paper's 15 exact angular integrals.
- **`pq_ee_qed`: QED corrections to e⁺e⁻ → γγ, γZ and ZZ with polarised beams**, the virtual part derived with `pq_dirac` and
  `pq_ibp`, the hard photons from `pq_ee_hard`.
  - **Result**: SANC's 42 values for γZ and ZZ within the errors; for γγ up to 0.1 % of the Born cross section above SANC's, not
    explained: [comparison/ee](comparison/ee/README.md).
  - **Certificate**: `ee_qed.lean`.
- **`pq_ee_hard`: hard photon radiation in polarised e⁺e⁻ and e⁻e⁻ collisions** for the processes of `pq_ee_born`, with the
  electron's mass kept throughout (`pq_ee_line`, `pq_ee_four`: the amplitudes).
  - **Result**: the cross sections of seven SANC papers at 250, 500 and 1000 GeV within the Monte Carlo errors, 0.004 % to
    0.2 % for most and up to 2 % for the small equal-helicity ones: [comparison/ee](comparison/ee/README.md).
  - **Certificate**: `ee_hard.lean`.
- **`pq_ee_born`: polarised e⁺e⁻ and e⁻e⁻ cross sections at lowest order**: fermion pairs, Bhabha and Møller scattering, ZH,
  γγ, γZ and ZZ, totals with an angular cut and distributions.
  - **Result**: 138 published Born values of seven SANC papers, 135 within 2.5 of their printed errors; one is a misprint, and
    for the other two PQCF agrees with the BabaYaga values printed beside them: [comparison/ee](comparison/ee/README.md).
  - **Certificate**: `ee_born.lean`.
- **`pq_lbl_zz`: γγ → ZZ at a photon collider** (`final => zz` in `pq_lbl:total/4` and `distribution/6`), after
  [arXiv:hep-ph/9909243](https://arxiv.org/abs/hep-ph/9909243): W, fermion (vector and axial) and Higgs-pole parts.
  - **Result**: eight of the nine published SANCphot totals ([arXiv:2201.04350](https://arxiv.org/abs/2201.04350)) to 5e-5,
    about their errors; the linear one at 500 GeV is 2.1e-4 higher: [comparison/lbl](comparison/lbl/README.md).
  - **`pq_loop64`**: the triangle and both boxes with two equal massive legs, in dilogarithms.
  - **Certificate**: `light_by_light_zz.lean`, eight theorems.
- **`pq_lbl_z`: γγ → γZ at a photon collider**, with `pq_lbl`'s convolution extended to a massive final particle
  (`final => az` in `total/4` and `distribution/6`).
  - **Result**: the published SANCphot totals ([arXiv:2201.04350](https://arxiv.org/abs/2201.04350)) for the circular and
    mixed polarisations to 1e-4 from 500 GeV to 2 TeV, and to 0.15 % at 250 GeV, which is outside their errors. The
    linear totals are 3 to 20 % away and look inconsistent with the published mixed ones:
    [comparison/lbl](comparison/lbl/README.md).
  - **A misprint found** in the amplitudes of [arXiv:hep-ph/9904450](https://arxiv.org/abs/hep-ph/9904450): the sign of
    C0(u) in F+-+0. With the published sign a heavy loop does not decouple; the published totals agree with the
    corrected one.
  - **`pq_loop64`**: the double-precision loop integrals, moved out of `pq_lbl` and extended to one massive leg.
  - **Certificate**: `light_by_light_z.lean`, nine theorems.
- **`pq_lbl` and `pq_compton`: light-by-light scattering at a photon collider.** γγ → γγ at one loop in the Standard
  Model (W and all charged fermions with their masses), for photons made by scattering laser light off polarised
  electron beams: the helicity amplitudes, the six polarised cross sections, the totals and the distributions in
  invariant mass, transverse momentum and laboratory angle.
  - **Result**: the twelve published SANCphot totals ([arXiv:2201.04350](https://arxiv.org/abs/2201.04350),
    [arXiv:2507.06791](https://arxiv.org/abs/2507.06791)), 250 GeV to 2 TeV in three polarisations, each within two of
    its Monte Carlo errors (relative differences below 1e-4), in 0.5 to 1 s each at the default settings. Table 1 of the
    second paper, which disagrees with its tables 2 and 3, is not reproduced: [comparison/lbl](comparison/lbl/README.md).
  - **Loop integrals** in closed form at double precision, written without the cancellations that cost a light loop all
    its digits; equal to `pq_oneloop`'s box to 14 digits.
  - **Certificate**: `light_by_light.lean` (the spectrum's norm and polarisations, the amplitudes' symmetries and
    finiteness, the cut, the Euler-Heisenberg coefficient). The cross sections are numerical.
  - Not included: nonlinear Compton scattering, the beams' geometry.

- **`pq_qec`: the exact variance of any sum of detectors** (decision record Q1). `linear_variance/2` gives
  Var(Σ c_i D_i) — the total detection events, one round's sum, the first round minus the final round — in exact
  rationals, with `moments/1` computing the rates and the covariances once for many sums, and `total_variance/1`
  and `covariances/1` beside them. Two detectors that share no error mechanism are exactly uncorrelated, so only the
  pairs inside some mechanism's detector set contribute: 782 at d = 5, 6,238 of 258,840 at d = 9, the six published
  memories taking 26 s to 4.5 minutes each. Checked against the enumeration of the mechanisms' outcomes for the total,
  a contrast and arbitrary rational weights, and against 200,000 Stim shots: the per-shot standard deviation of the
  total at d = 5, p = 0.6 % is 4.430 exactly and 4.427 sampled. `examples/lean/detector_moments.erl` writes the
  moments the quantum repository's deployment tests take their thresholds from. Not certified yet: a statement
  would list every covariance term.

- **`pq_sde`: stochastic differential equations, one step at a time** (request from radiation-monitor's
  Lagrangian particle transport). dY = a(t, Y) dt + b(t, Y) dW with diagonal noise: `euler_maruyama/6` (strong
  order 1/2, weak order 1), `split_step/6` (the drift by `pq_integrators:rk4/4`, then the noise: strong order 1
  for additive noise) and `path/7`. The normals come from `stream/1` and `normals/2`, a seeded pure-Erlang stream
  (rand's exsss), so the module needs no NIF and a Monte Carlo run split into `pq_task` tasks with their own seeds
  gives the same answer however it is spread. Checked on fixed seeds: Brownian motion, the Ornstein-Uhlenbeck
  process's mean and variance, geometric Brownian motion's mean, and no noise equal to RK4.
- **`pq_qubit`: exact qubit circuits** (decision record [Q3](docs/decisions/Q3-exact-qubit-circuits.md)). The state
  vector of a small circuit in exact arithmetic over ℚ(i)[√2], where every entry of the demos' gate set lives: X, Y,
  Z, H, S, T, a phase of 2π/2^k, CNOT, CZ, SWAP, CCX and `control` around any of them. Probabilities come out as the
  numbers they are — 121/128 for Grover on three qubits after two iterations, (2 ± √2)/4 for H T H — and
  `rational/1` says which are rational. Checked against a dense reference built from the textbook matrices
  independently of the module, on circuits of up to four qubits.
- **`pq_lean:qubit_run/3` and `qubit_probability/4`** certify the run gate by gate and the probability that follows
  from the final amplitudes, as polynomials in s for √2 and j for i with the relations s² = 2 and j² = −1 carried as
  cofactors Lean checks (the M3 method). Valid for a Bell pair's run (903 bytes, 1.1 s), a GHZ state's (2.1 kB),
  teleportation's (5.8 kB, 6.9 s) and Grover's 43-gate run on three qubits (41.7 kB, 344 equations, 447 s), with a
  wrong probability invalid; a probability is one identity of about 250 bytes however long the circuit.
- **The published demo circuits, exactly**: the Bell pair at a half, the published two-qubit Grover at certainty on
  |11>, Grover on three qubits at 121/128 after two iterations, and Shor for N = 15, a = 7, whose counting register
  reads one of four values at exactly a quarter each and nothing else - the period 4, and so the factors 3 and 5.
  The demos' `cp(-pi/2)` and `cp(-pi/4)` are the ring's inverse phases. The teleportation demo's random angles do
  not close in the ring and stay outside this record.

- **`pq_mc`: the exact part of sampling** (decision record
  [Q2](docs/decisions/Q2-exact-tests-and-code-capacity.md)). `binomial_pmf/3`, `binomial_cdf/3` and `binomial_sf/3`
  for a rational probability, and `binomial_test_half/2`, the two-sided p-value of K of N against 1/2 that the
  comparisons of two samplers use. Every point probability has 2^N under it, so the tail is one sum of binomial
  coefficients and the computation stays in integers: 35 ms at N = 10,000. The values agree with SciPy's
  `binomtest` to its own float precision (relative difference 0 to 1e-10 over a range of K and N), and are exact.
- **The repetition code's failure probability as a polynomial**: `pq_qec:repetition_failure/1` enumerates the error
  patterns that majority decoding fails on, one term each, and `repetition_failure_binomial/1` writes the binomial
  closed form the published sweep uses. `pq_lean:repetition_failure/2` has Lean prove the two equal **for every p**
  (reflection, decided by the kernel), where the sweep compares them at 22 values of p with a worst difference of
  8e-22. Valid at every distance the sweep publishes; the kernel's cost grows steeply, from 2 s at d = 3 and 5 and
  7 s at d = 7 to 14 minutes for the 256 patterns of d = 9 (20 kB of source), so that one is asked with a
  `timeout`. `ring` does not carry d = 9 at all.
- **`pq_lean:binomial_test/3`** certifies a p-value as a sum of exact point probabilities (`norm_num`), up to
  `max_terms` (256) of them, and **`pq_lean:identity/3`** certifies any identity between two canonical expressions,
  which both of the above are built on.

- **`pq_qec`: the detector statistics of an error model, exactly** (decision record
  [Q1](docs/decisions/Q1-detector-error-models.md)). `from_dem/1` reads a detector error model in Stim's flattened
  text form, as the decimals it is written with; `detector_rates/1`, `pair_rate/3`, `total/1` and `round_sums/1`
  give every detector's firing probability (1 − Π(1 − 2p_e))/2, the pairs' joint probabilities, the expected
  detection events per shot and their per-round sums, in exact rationals. `decimal_string/2` prints a rounded
  decimal in integer arithmetic, which the exact values need: 35 decimals per mechanism and up to 80 mechanisms on
  one detector put their denominators beyond any float. The formulas are tested against a brute-force enumeration
  of the mechanisms' outcomes.
- **The rates are certified by Lean**: `pq_lean:detector_rate/1,2` and `detector_total/1,2` (`norm_num`), with
  `claim => Rational` to show a wrong value being rejected. On the public distance-5 memory at p = 0.6 %
  (`examples/lean/data/surface_d5_p006.dem`, 120 detectors, 1677 mechanisms): the rates, the total and the round
  sums in 3.3 s, and Lean checks the detector with 3 mechanisms (647 bytes of source, 1.2 s), the one with 80
  (14 kB, 1.7 s) and the total of all 120 rates (367 kB, 3.5 s) as valid, while a rate wrong by 1e-9 is invalid
  (`examples/lean/detector_rates.erl`, `DEMO=detector_rates sh examples/lean/run.sh`).

- `pq_pc:required_miss_exact/3,4`: the least miss beyond which the exact Pc is at most the threshold in every
  direction. It takes the major axis, checks 8 more directions, and searches if one fails (1.5 ms on average). Lean
  certifies that `required_miss/3` is exact for the approximation it inverts.
- **E8's trace identities are certified** (`e8_traces.lean`): the 128 dense roots' sum is factored by the binomial
  theorem, which Lean proves once, so the check fits in 8 GB (about 60 s). All 14 certificates are valid.
- **Fast float paths for the gravity field and the zonal terms** (for satellite-swarm-eagents' engine, pure Erlang):
  - `pq_geopotential:prepare/2` now returns straight-line code for degrees 2..10
    (`pq_geopotential_unrolled`, generated by `tools/gen_geopotential_unrolled.erl`). `accel/2` takes 1.3 µs at degree
    8, against 7.0 before, with the same results (3e-16). Degrees above 10, or `unrolled => false`, keep the general
    path.
  - `pq_geopotential:accel_many/2`: many positions in one call.
  - `pq_zonal:prepare/4` and `accel/2`. J2 alone uses the closed form about any axis: 0.06 µs a call, against 0.55
    before. Other sets of J terms use a flat recursion: 0.25 µs for J2–J4, against 1.15 before.
- Tests from satellite-swarm-eagents' M2 reference points (`pq_m2_reference_tests`).
- Tests from their M3 reference points (`pq_m3_reference_tests`): least squares, Gauss-Newton, their CW fit and
  two-body fit with covariance (rebuilt from PQCF's functions), collision probability, shadow, normal draws, metrics.
- `pq_linalg:gauss_newton/3` options `difference => forward` and `stop => [S_i]` (per-parameter step limits), as their
  estimator uses.
- `pq_pc:pc_plane/2,3` and `pc_approx_plane/2`: the probability from an encounter plane's miss and covariance.
- `pq_relative:to_curv/4` (the difference step), with a default of 0.5 s as in their engine.
- **The astrodynamics of satellite-swarm-eagents' math inventory** (phases M1-M4,
  `docs/decisions/M1-M4-astrodynamics.md`):
  - **M1:** `pq_vec3`, `pq_kepler` (universal variables, elements, Stumpff, float and pq_mp), `pq_zonal` (any degree,
    any axis), `pq_timescales` (UTC/TAI/TT/UT1 with the IERS leap seconds), `pq_integrators` (RK4, Dormand-Prince
    5(4), kick-drift-kick and Yoshida).
  - **M2:** `pq_relative` (RTN, curvilinear, HCW, Schweighart-Sedwick), `pq_approach` (segments, closest approach,
    radial band), `pq_roots` (search, bisection, Brent, golden section), `pq_rocket` (Tsiolkovsky, burns, vis-viva,
    Gauss's equations).
  - **M3:** `pq_linalg` (QR least squares, exact least squares, Gauss-Newton, Levenberg-Marquardt), `pq_pc` (collision
    probability), `pq_sun` (Sun, Moon, shadows), `pq_metrics`.
  - **M4:** `pq_atmosphere` (the exponential bands, drag in the rotating atmosphere).

  Lean certificates for their exact claims are written and checked valid; the zonal one covers every degree.
- **Lean 4 certificates for every module** (`examples/lean/certificates/`, `docs/lean-certificates.md`): the brane
  and M-theory instruments (worldsheet central charges and critical dimensions, the quintic's period recurrence for all
  n and its instanton numbers, modular forms and lattice theta series, the D7 meson eigenfunctions, the Green-Schwarz
  factorisations, the SO(32) and E8 trace identities) and the gravity field. A manifest lists every module with its
  certificate or the reason it has none; `pq_lean_manifest_tests` fails when a module is missing from it.
  `examples/lean/certify_all.sh` checks them all with lean-check (>= 0.4.0, for `PqcfCert.cert2`).
- **The Earth's gravity field and orientation** (phases G1-G3, `docs/decisions/G1-G3-gravity-field-and-earth-orientation.md`):
  - **`pq_geopotential`:** normalised Legendre functions, the potential and its gradient by Cunningham's
    recursions, float (6.3 µs per degree-8 acceleration), `pq_mp`, and as a Taylor system in the turning Earth-fixed
    frame with its Jacobi integral.
  - **`pq_frames`:** rotations, ERA, GMST, GST, IAU 1976 and 2006 precession, IAU 2000A_R06 nutation from the IERS
    tables, polar motion, GCRS to ITRS, and the IERS EOP reader. Checked against SOFA's test values.
  - **`pq_icgem`:** the ICGEM `.gfc` reader with time-variable terms.
  - **`pq_jet`:** named intermediate values (straight-line programs).
  - **Lean certificates** for Legendre functions, the harmonic polynomials, every gradient term to degree 8, the
    normalised recurrence to degree 70, the rotations and the sidereal-time constants.
- **The worldsheet and matrix models** (plan "brane theory and M-theory", BR7, first items;
  `docs/decisions/BR7-worldsheet-and-matrix-models.md`): `pq_worldsheet` computes central charges exactly from the
  mode algebra (boson 1, bc ghosts -26, beta gamma ghosts 11, ...), and from them the critical dimensions 26 and 10.
  It also gives the Gaussian matrix model's genus expansion by the Harer-Zagier recursion, equal to a direct count of
  ribbon graphs for k = 1 .. 6.
- **Mirror symmetry for the quintic, exactly** (plan "brane theory and M-theory", BR6;
  `docs/decisions/BR6-mirror-symmetry.md`): `pq_mirror` computes the periods by Frobenius's method, checks the
  Picard-Fuchs operator on them, and gives the mirror map, its inverse, the Yukawa coupling and the instanton numbers
  2875, 609250, 317206375, 242467530000, 229305888887625, ..., all in rational arithmetic (integers out).
- **Brane actions and probes** (plan "brane theory and M-theory", BR5; `docs/decisions/BR5-brane-actions.md`):
  `pq_branes` computes the pullback of a background to a worldvolume, the Nambu-Goto / DBI density, and for profiles
  the Euler-Lagrange equation, the first integral and the fluctuations' quadratic Lagrangian. Results:
  - **The Maldacena-Rey Wilson loop**, E L / sqrt(lambda) = -4 pi^2 / Gamma(1/4)^4, to 60 digits.
  - **The D7-brane in AdS5 x S5:** the flat embedding solves its equation for every mass, and its fluctuations give
    the meson spectrum M^2 = 4 m^2 (n+1)(n+2) / L^4 to 30 digits.

  `pq_radfun:set_point/1` gives the reference point by variable name, for expressions read later in any variables.
- **Modular forms and lattice theta series, exactly** (plan "brane theory and M-theory", BR4 part 1;
  `docs/decisions/BR4-modular-forms-and-lattices.md`): `pq_modular` computes Eisenstein series with exact Bernoulli
  numbers, Delta and Ramanujan's tau, the j-invariant, Jacobi's theta functions, and the theta series of any even
  lattice from its Gram matrix (Fincke-Pohst). The E8 lattice's theta series is E4. E8 + E8 and D16+, the heterotic
  strings' lattices, have the same theta series, E4^2.
- **Multiple zeta values at arbitrary precision** (BR4 part 2, `pq_mzv`): by the Hölder convolution at 1/2. Known
  evaluations agree to about 100 digits; PSLQ finds zeta(4,2) = zeta(3)^2 - 4 pi^6/2835 and zeta(6,2) in terms of
  zeta(5,3), both confirmed at 200 digits, and no relation reducing zeta(5,3) with coefficients below 10^9.
- **Lie algebras by Cartan matrix and the Green-Schwarz anomaly cancellation** (plan "brane theory and M-theory", BR3;
  `docs/decisions/BR3-lie-algebras-and-anomalies.md`):
  - **`pq_liealg`:** every simple type including E6, E7, E8, F4, G2: roots, root lengths, Weyl's dimension formula,
    minuscule representations as Weyl orbits, and power sums over weights (traces on the Cartan subalgebra). The
    published dimensions of the fundamental representations of E6, E7, E8, F4, G2, so(10), sp(6) and so(7). The
    trace identities of E8 (Tr F^4 = (Tr F^2)^2/100, Tr F^6 = (Tr F^2)^3/7200) and SO(32) (Tr F^6 = 15 tr F^2 tr F^4)
    hold exactly.
  - **`pq_anomaly`:** the anomaly polynomial of ten-dimensional N = 1 supergravity with super-Yang-Mills from
    characteristic classes. Its pure gravitational part vanishes exactly for dim G = 496; for SO(32) and E8 x E8 it
    factorises over the rationals as (tr R^2 - (1/30) Tr F^2) X_8, and for a generic group of dimension 496, or E8 x E8
    with a wrong sextic relation, it is irreducible.
- **Supersymmetry of eleven-dimensional backgrounds, exactly** (plan "brane theory and M-theory", BR2 part 1;
  `docs/decisions/BR2-spinors-and-supersymmetry.md`):
  - **`pq_clifford`:** Clifford algebras in any dimension and signature, symbolically: sums of antisymmetrised gamma
    products with exact coefficients, the product of blades exact; in eleven dimensions the top blade identified
    with 1; traces and projector ranks. Every product of two blades in five dimensions equals the product of
    explicit gamma matrices.
  - **`pq_spinors`:** frames and the spin connection of diagonal metrics ([nabla, nabla] = (1/4) R Γ holds exactly on
    S^4 and the M5-brane); the supercovariant derivative of eleven-dimensional supergravity; `killing/5` (spinors
    f P eta, the number of supersymmetries as the projector's rank) and `integrability/4`.
  - **Results:** AdS4 x S7 and AdS7 x S4 have a flat supercovariant connection (32 supersymmetries); the M2-brane
    (eps = H^(-1/6) eta) and the M5-brane (H^(-1/12)) preserve 16, with the projector of the right sign; the wrong
    sign, power of H or flux fails.
  - **Type IIB** (complex Weyl spinors): AdS5 x S5 is maximally supersymmetric exactly for negative chirality and
    the coefficient 1/(16 5!) of the five-form term (1/960 and 1/480 fail); with it, the D3-brane
    (eps = H^(-1/8) eta, a complex projector) preserves 16.
  - **Intersecting branes:** an M2-brane inside an M5-brane over a string (two independent harmonic functions)
    solves the equations and preserves 8 (1/4), for one choice of the projectors' signs per sign of the flux.
- **Supergravity backgrounds checked exactly** (plan "brane theory and M-theory", BR1; `docs/decisions/BR1-supergravity-geometry.md`):
  - **`pq_radfun`:** rational functions with radicals, Q(x)(p_1^(1/q_1), ...), in a canonical normal form: a sum of
    rational functions times products of irreducible polynomials to exponents in (0, 1). Equal elements have equal
    terms, so H^(-2/3), H^(1/3) and sqrt(1 - x^2) cancel exactly. Each radicand is taken positive at a reference
    point (or with a positive constant term).
  - **`pq_geometry` over `pq_radfun`:** metrics with rational powers, the curvature as before (`curvature/3`: a
    reference point, and only the results asked for; `tensors/3` for other modules). Against SymPy 1.14: every Ricci
    component and the scalar of four metrics with radicals, one of them not diagonal, to 30 digits
    (`test/oracle/gt_radical_geometry.py`).
  - **`pq_forms`:** p-forms in components: wedge, d, raised components, the Hodge star, the contractions
    F_MPQR F_N^PQR and F^2.
  - **`pq_sugra`:** the field equations of eleven-dimensional supergravity (Einstein, d*G + 1/2 G ^ G, dG) and of
    type IIB with the five-form (Einstein, self-duality, dF), as exact residuals; the round S^n in rational
    coordinates (x = cos theta). The M2- and M5-branes, AdS4 x S7, AdS7 x S4, AdS5 x S5 and the D3-brane solve
    them exactly (0.1-0.8 s each); a wrong exponent, flux or orientation does not.
  - **Ten dimensions with the dilaton** (`check(dilatonic, ...)`): gravity, a dilaton and field strengths with
    couplings e^(a phi) in any dimension (Stelle's single-charge system). The D0- to D6-branes, the fundamental
    string and the NS5-brane solve it exactly.
  - **From M-theory** (`kk_reduce/4`): eleven-dimensional backgrounds reduced on a circle to the IIA Einstein frame.
    The wrapped M2-brane gives the fundamental string and the smeared one the D2-brane, which solve the
    ten-dimensional equations.
- **Published results certified by Lean 4, part 1:** the polynomial gcds (T7, 10) and factorisations (T8, 5) of
  the published comparison with FORM, all 15 accepted by Lean's kernel from the standard axioms (27-99 s each;
  `examples/lean/certify_published.erl`, `examples/lean/results/part1-2026-11-25.txt`, `examples/lean/REPRODUCE.md`).
  `ring` does not finish on these (572-751 terms; over 30 minutes on the first), so `pq_lean` writes reflective
  certificates for integer coefficients: `PqcfCert.eval ρ A = PqcfCert.eval ρ B` proved by `PqcfCert.cert` and
  `decide +kernel` (PqcfCert: a polynomial normaliser with its soundness proved once, in lean-check's base
  environment). `method => tactic` keeps the statement over ℚ with `ring`. `compare.erl` exports its gcd and
  factorisation problems.
- **Results certified by Lean 4** (`pq_lean`, `docs/lean-certificates.md`): PQCF writes a Lean statement and proof
  for an exact result and has it checked by lean-check (a separate application: Lean 4.36.0 and Mathlib behind a
  supervised pool of workers, in the same node or another). Factorisations (`pq_symbolic:factor/1`: the product of
  the factors is the input, by `ring`), gcds with their cofactors (`ring`) and exact solutions of linear systems
  (`norm_num`). `examples/lean/run.sh` runs a PQCF node and a lean-check node on an internal Docker network: the
  three certificates valid in 0.4-0.6 s each, a wrong solution rejected. PQCF does not depend on lean-check to
  build.
- **Feynman diagrams, second part** (`pq_diagrams`, step F4): orderly generation, fermions, QED and QCD against FORM.
  - **Orderly generation:** multigraphs built by joining free legs to partners in order, a vertex joined first only
    if it is the first untouched one of its type; a canonical form by individualisation and refinement, whose
    equal leaves count the automorphisms; 1/S = 1/(|Aut| prod m! 2^(self-loops)). phi^3 vacuum graphs at five loops
    (eight vertices) in 1.8 s (out of reach before), equal to ln Z; graph by graph equal to the Wick pairings.
  - **Fermions:** Grassmann fields (fermions, ghosts), (-1) per closed fermion loop; zero-dimensional QED with N
    flavours equals ln <(1 - e A)^N> exactly (N = 1, 2, 3, up to eight vertices).
  - **Against FORM 5's generator** (`test/oracle/gt_diagrams.sh`, `comparison/diagrams`): 24 QED and QCD cases (self-
    energies to three loops, vertices to two, vacuum graphs), the same number of diagrams and the same multiset of
    weights sign/S in every one; the three-loop gluon self-energy (324 diagrams) in 0.1 s.
- **Feynman rules from a Lagrangian** (`pq_lagrangian`, step F4): monomials of fields with indices and derivatives,
  coefficients with couplings, metrics, deltas, structure constants, Dirac matrices and generators; a vertex is i times
  the sum over the assignments of legs to fields (d_mu -> -i p_mu), field indices joined to the legs' by metrics or
  deltas and contracted, f's indices ordered with their sign, dummy indices renamed: a canonical form. phi^4, Yukawa,
  QED, scalar QED and the QCD vertices (quark-gluon, three-gluon, four-gluon, ghost) equal Peskin and Schroeder's
  term by term; the scalar, Dirac and R_xi gauge-field propagators are -Gamma_2^-1 of their quadratic Lagrangians.
- **Feynman diagrams** (`pq_diagrams`, step F4, first part): every graph of a theory (vertex types as multisets of
  fields, the propagators that join them) with given external legs and loops, and its weight 1/S, computed exactly as
  the number of Wick pairings over the vertex normalisations (no automorphism group); legs of a vertex with the same
  field paired as classes; graphs identified by a canonical form from colour refinement. Filters as in QGRAF:
  connected, one_pi, no_tadpoles, no_snails.
  - **Checks** against zero-dimensional field theory (Cvitanovic, Lautrup and Pearson,
    [doi:10.1103/PhysRevD.18.1939](https://doi.org/10.1103/PhysRevD.18.1939)), its generating functions computed in the
    test in exact rationals: phi^4 vacuum graphs = ln Z to six loops (1/8, 1/12, 11/96, 17/72, 619/960; 1, 2, 4, 10,
    28 graphs), connected and one-particle-irreducible two- and four-point graphs = the cumulants of Z(J), the
    self-energy 1 - 1/G and the vertex G_c4 / G^4; phi^3 and a two-field theory (phi^2 chi) vacuum graphs = ln Z.
  - **Reach:** labelled pairings, so phi^4 to six loops in 0.3 s, phi^3 to four loops in 4 s; eight cubic vertices
    are out of reach. Next: orderly generation, fermions (signs, oriented lines), and the QED and QCD counts.
- **QCD's renormalisation group** (`pq_qcd`, step QCD1): beta_0 .. beta_4 and gamma_m 0 .. 4 exactly (rationals and
  zeta values, polynomials in n_f); alpha_s and MS-bar masses run at arbitrary precision (ln(mu1^2/mu0^2) =
  -int da/beta(a) solved by Newton's method, ln(m1/m0) = int gamma/beta, the integrals by pq_quad); alpha_s decoupled
  at an MS-bar threshold to three loops, upward by the inverse series. beta_0 .. beta_3 also for any gauge group
  (vRVL's formula in pq_lie's invariants), which for SU(3) equals the SU(3) coefficients exactly. Against mpmath (a
  separate transcription; its ODE solver at 45 digits): coefficients to 38 digits, running and decoupling to 28;
  against CRunDec 3.1.2: running to 1e-8 (its step tolerance), decoupling to 1e-14 (`comparison/qcd`).
- `pq_quad`: an integral with its limits reversed is minus the integral the other way (it failed before).
- **The one-loop four-point function D0** (`pq_oneloop:d0/11`, step F3, third part), at arbitrary precision for
  real kinematics. One analytic integration of 1/F^2 leaves singularities that are not integrable, so D0 is reduced by
  the dimension-shift relation (Bern, Dixon and Kosower, [hep-ph/9306240](https://arxiv.org/abs/hep-ph/9306240);
  Binoth, Guillet and Heinrich, [hep-ph/9911342](https://arxiv.org/abs/hep-ph/9911342)):
  D0 = -(1/2) sum_i b_i C0^(i) - (1/2) B E, b = S^-1 (1, 1, 1, 1), E the six-dimensional box (the integral of 1/F over
  the simplex, finite), computed like C0 one dimension higher: the innermost integral in closed form, the two others
  by pq_quad, split where the singular curves (quadratics in y with coefficients polynomial in x) cross and meet.
  - **Checks** (`test/oracle/gt_d0.sh`): three Euclidean configurations equal mpmath's direct 3D integral to 16
    digits; four above threshold equal LoopTools to 1e-15, two of them also QCDLoop (which returns nan for the other
    two).
  - **Speed:** 7-11 s for a Euclidean configuration at 18 digits, 45 s to 5 minutes above threshold (20 cores; the
    outer integral's nodes run in parallel). Refused: det S = 0, where the reduction does not apply.
- **Real roots of rational polynomials** (`pq_rroots`): Sturm sequences in exact rationals, bisection to any
  precision; for the singular points of loop integrands.
- `pq_quad`: `ends => 3` takes the nodes to 2^-(3P + 48) from the ends (singularities up to x^-2/3, met where two
  singular curves of the box meet; the default stays 2^-(2P + 48)), `parallel => true` for expensive integrands, and for an integral inside an integral
  `on_no_convergence => last` with `max_level` (it fails only at outer nodes whose weight makes any value
  negligible; the outer integral keeps its own test).
- **The one-loop three-point function C0** (`pq_oneloop:c0/7`, step F3, second part), at arbitrary precision for
  real kinematics, every region in one method: the y integral of the Feynman parameters in closed form (the roots of
  D as a quadratic in y with their -i eps prescription, the logarithms through the roots' products so nothing cancels
  where a root meets an end), the x integral by `pq_quad`, split where h(x) is singular. 't Hooft and Veltman's real
  substitution was tried first and dropped: it does not exist when the Kallen function lambda(p1^2, p2^2, p3^2) is
  negative (Euclidean configurations among them). Zero momenta in closed form (a divided difference of z log z);
  soft and collinear divergences refused.
  - **Checks** (`test/oracle/gt_c0.sh`, 40 configurations, 0.3-3 s each at 36 digits): mpmath's direct integral to
    28 digits where D > 0 on the whole triangle (9 configurations); mpmath's contour deformation to 1e-12 where two
    deformation parameters agree (28); elsewhere the value two of the deformation, QCDLoop 2.1.0 and LoopTools 2.16
    agree on; C0(1, 1, 1; 1, 1, 1) = -0.671253105748004686.
  - **The two external programs**, in our aarch64 builds: QCDLoop is wrong in 6 of the 40 configurations (and off
    by 7e-9 in one more), LoopTools in 7; each of them with lambda < 0, where PQCF equals the deformation to 1e-14 or
    better. Below threshold with lambda < 0 LoopTools is wrong as well (C0(1, 1, 1; 1, 1, 1) = 6.87 + 34.2 i).
    Details: `comparison/oneloop/README.md`.
- **Quadrature at arbitrary precision** (`pq_quad`): tanh-sinh (Takahasi and Mori), nodes placed from the ends so
  logarithmic and inverse-square-root end singularities cost nothing, breakpoints for interior singular points,
  complex integrands.
- **One-loop two-point functions** (`pq_oneloop`, step F3, first part): A0, B0, B1, B00, B11 and dB0/dp^2 at
  arbitrary precision for real kinematics, in LoopTools' conventions; B0 in closed form in every region (space-like,
  between the thresholds through an angle, above threshold with Im B0 = pi sqrt(lambda)/p^2, massless lines, p^2 = 0),
  the rest by Passarino-Veltman reduction. 60 configurations equal mpmath's Feynman-parameter integrals to 35 digits
  and LoopTools 2.16 to 1e-11 (`comparison/oneloop/`, `test/oracle/gt_oneloop.sh`). `pq_mp:atan/2` added (the header
  listed it already). (This entry said first that LoopTools' default C0 is wrong for a negative Kallen function and
  its Denner version right; corrected below under the three-point function: no version of our build is right there.)
- **Dirac algebra in d dimensions** (`pq_dirac`, step F2, first part): traces of gamma matrices and slashed momenta
  natively. Repeated indices are removed first by the identity gamma^mu X S gamma_mu = 2 S X - X (gamma^mu S gamma_mu)
  (gamma^mu gamma_mu = d), then the rest by the pairing recursion, memoised: a trace of 18 matrices with six
  contracted indices takes 0.2 s. 60 fully contracted traces of up to 12 matrices equal FORM's `tracen` exactly
  (`test/oracle/gt_dirac.sh`).
- **Spectra on the half-line** (step QM2, first part): `pq_ode:eigenvalues/3` takes a Neumann left end
  (`{neumann, A}`, psi'(A) = 0), for the even states of symmetric potentials. The quartic oscillator H = p^2 + x^4: its
  first four eigenvalues (1.0603620904841828996470460166926635455...) equal an independent mpmath shooting
  (`test/oracle/gt_quartic.py`) to 38 digits.
  The Frobenius start at 0 also takes a simple pole of V (a regular singular point: N and D are multiplied by z), so
  hydrogen's s-states are solved like the others: every level n =< 3 for l = 0, 1, 2 equals -1/n^2 to 30 digits.
- **Perturbation theory to high order** (`pq_perturb`, step QM1): the ground state of H = p^2 + x^2 + g V(x), V a
  polynomial, as an exact power series in g, by Bender and Wu's recursion (rational arithmetic; 100 orders in about
  5 s). The anharmonic oscillator's coefficients equal Bender and Wu's table
  ([Phys. Rev. 184, 1231](https://doi.org/10.1103/PhysRev.184.1231)) exactly, and their large-order formula holds to
  2e-4 at order 100 (with its first correction, the remainder falling like 1/n^2); V = x^2 gives the binomial series of
  sqrt(1 + g) exactly.
- **Lie algebras for physics** (`pq_lie`; plan "theoretical physics instruments", step F1).
  - **Wigner symbols exactly:** 3j, 6j and Clebsch-Gordan coefficients as signed square roots of rationals, 9j symbols
    as sums over 6j products (Racah's formulas, half-integers as doubled integers). Equal to SymPy's on every 3j and 6j
    with j =< 3, a sample up to j = 10 (5,402 in all, exactly) and 150 9j symbols (to 40 digits).
  - **SU(N) colour algebra with N symbolic:** products of traces of generators reduced by the Fierz identity to
    Laurent polynomials in N; f and d as traces. T_F, C_F, C_A, d33 and the quartic Casimirs of the four-loop beta
    function (d_F d_F, d_F d_A, d_A d_A over N_A) equal the closed forms of van Ritbergen, Schellekens and Vermaseren
    ([arXiv:hep-ph/9802376](https://arxiv.org/abs/hep-ph/9802376)) exactly; d_A d_A takes 0.5 s.
- **Input-output networks** (`pq_slh`, quantum optics Q6).
  - **What:** SLH triples (Gough and James, [arXiv:0707.0048](https://arxiv.org/abs/0707.0048); Combes, Kerckhoff,
    Sarovar, [arXiv:1611.00375](https://arxiv.org/abs/1611.00375)) with pq_qop operators: concatenation, series,
    feedback reduction, static elements and coherent inputs; the reduced network's master equation.
  - **Checks:** two cavities in cascade reduce exactly to Gardiner's and Carmichael's cascaded system; a cavity's output
    fed back through a phase gives L = (sqrt(k2) + e^(i phi) sqrt(k1)) a and the shift sqrt(k1 k2) sin phi (three
    phases, exactly); a three-mode mesh's S equals PQCF's own symbolic circuit unitary entry by entry; a coherent drive
    cascaded through two cavities relaxes to <a> = -2 alpha/sqrt(ka), <b> = 2 alpha/sqrt(kb).
- **Collective systems in the Dicke basis** (`pq_dicke`, quantum optics Q5).
  - **What:** N identical two-level atoms with collective and local emission, dephasing and pumping (PIQS's
    coefficients, Shammah et al., [arXiv:1805.05129](https://arxiv.org/abs/1805.05129)) and H = omega J_z +
    omega_x J_x, in arbitrary precision; only the populations when nothing mixes m - m' (about N^2/4 numbers).
  - **Checks:** the superradiant burst of 100 atoms equals the exact population equations (mpmath, 40 digits) to 34
    digits; its peak at ln N/(N gamma) as Gross and Haroche give; QuTiP's PIQS on three problems within 1e-8, PIQS's
    own precision (its rates are single-precision floats, `comparison/dicke`).
- **Cumulant expansions** (`pq_cumulant`, quantum optics Q4).
  - **Equations for averages** from a Hamiltonian and jump operators (`pq_qop:heisenberg/4`), closed at order K by
    setting the cumulants above K to zero (the sum over partitions with blocks of at most K operators), completed until
    the set closes; an average and its adjoint's share one variable. Solved by `pq_jet` in real and imaginary parts.
  - **Checks:** the driven damped cavity exactly (order 2); against QuantumCumulants.jl 0.3.7
    (`comparison/cumulants`): the single-atom laser (8 equations, the same <a^dagger a> and P_e to 1e-13) and the
    driven Jaynes-Cummings model at orders 2, 3, 4 (8, 15, 24 equations, the same <a^dagger a>(2) to 1e-15); against
    the exact master equation, order 4 within 6e-6.
- **Exact steady states and spectra** (`pq_qo_exact`, quantum optics Q3).
  - **Exact Liouvillian:** pq_qop operators with rational parameters, in Gaussian rationals. In the basis
    f_n = sqrt(n!) |n> the boson operators are integer matrices, so the master equation of a rational model is rational;
    the jump terms take the products of the coefficients symbolically, under the declared domains.
  - **Steady states** by exact sparse elimination; **spectra** by the quantum regression theorem, S(w) at rational w,
    exactly.
  - **Checks:** equal, as rationals, to SymPy's dense exact solutions in the Fock basis (`test/oracle/gt_qo_exact.py`)
    for resonance fluorescence (steady state and spectrum, five drives and detunings), a driven Kerr cavity and the
    driven, damped Jaynes-Cummings model; the Mollow triplet's strong-field limit (central peak three times the side
    peaks, at +-Omega); g2(tau) of resonance fluorescence against Kimble and Mandel's closed form to 35 digits, and
    g2(0) = 0.
  - **The driven Kerr cavity, exactly:** `pq_qo_exact:kerr_moment/3`, Drummond and Walls's complex-P solution
    ([J. Phys. A 13, 725](https://doi.org/10.1088/0305-4470/13/2/034)) with its Gamma functions as finite products,
    summed to any precision. Across the semiclassically bistable region (Delta = -2, chi = 1/2, kappa = 1, four
    drives), <a^dagger a> and <a^dagger^2 a^2> equal the master equation's steady state at 40 photons to 30 digits
    (to 60 at the first drive).
  - **Steady states as rational functions of the parameters:** `pq_qo_exact:steady_state_symbolic/6`. rho' in real
    coordinates (Hermitian), the master equation's real and imaginary parts with the trace replacing its dependent
    row, solved by finite-field reconstruction (`pq_recon:linear/4`, decision record R1): no symbolic elimination.
    Resonance fluorescence with Omega, Delta and gamma symbolic gives the optical Bloch steady state exactly
    (rho_ee = Omega^2/(4 Delta^2 + gamma^2 + 2 Omega^2), and <sigma_x>, <sigma_y>) in 0.05 s; the Kerr cavity with all
    four parameters symbolic equals the exact numeric steady state at every point tried.
  - **One- and two-photon driving and dissipation, exactly:** `pq_qo_exact:kerr2_moment/4`, Bartolo, Minganti,
    Casteels and Ciuti's complex-P solution ([arXiv:1607.06739](https://arxiv.org/abs/1607.06739)): the Kerr resonator
    with coherent and parametric drives and one- and two-photon loss, its terminating 2F1 functions summed in
    arbitrary precision. With U = 0 and F = 0 it is the degenerate parametric oscillator with its pump eliminated.
    <a^dagger a> and <a^2> equal the master equation at 40 photons to 30 digits in three cases, that one included.
  - `pq_lindblad`: zero to a positive real power is 0 (it took the logarithm of 0).
- **Master equations** (`pq_lindblad`, quantum optics Q2).
  - **Matrices:** pq_qop operators in a truncated basis (Fock states of each mode, levels of each atom), the
    coefficients evaluated at given parameters; the Liouvillian as a sparse superoperator.
  - **Time evolution:** the Schrödinger and master equations by the Taylor series to the working precision, in
    arbitrary precision (pq_mp); expectation values.
  - **Steady states** by sparse Gaussian elimination; **quantum trajectories** (Monte Carlo wave functions,
    Dalibard, Castin and Mølmer, [PRL 68, 580](https://doi.org/10.1103/PhysRevLett.68.580)).
  - **Checks, to 100-200 bits:** vacuum Rabi oscillations cos^2(g t); Jaynes-Cummings collapse and revival against
    the closed-form sum of Eberly, Narozhny and Sanchez-Mondragon ([PRL 44, 1323](https://doi.org/10.1103/PhysRevLett.44.1323));
    a damped coherent state, alpha e^(-kappa t/2); atomic decay e^(-gamma t); the steady state of resonance
    fluorescence (Mollow) and of the driven damped cavity; the average of 400 trajectories against the master
    equation, within four standard errors.
  - **Speed:** the Taylor terms in block fixed point (exact integers at one scale, 24 guard bits) and steps of
    8/|M|: the same 36 digits as pq_mp throughout, 40-100 times faster.
  - **Against QuTiP** (`comparison/quantum-optics`, a pinned QuTiP 5.3.1 image): the same problems on the same core,
    digits against the closed forms and times; `run.sh` writes RESULTS.md, `results/` and history.csv.
- **Operator algebra for quantum optics** (`pq_qop`, the first step of quantum optics in PQCF).
  - **Objects:** bosonic modes and N-level atoms (sigma^-, sigma^+, sigma_z for two levels), with exact coefficients.
  - **Canonical form:** normal-ordered within each mode, subsystems commuting, the ground projector eliminated by
    completeness; equal operators have equal forms.
  - **Operations:** products, powers, commutators, adjoints, and the Heisenberg-Lindblad equation of any operator for
    a Hamiltonian and jump operators. Symbol domains (positive, real) are declared with the spaces.
  - **Checks:** identical to SymPy's normal ordering on 60 random words of two modes (`test/oracle/gt_qop.py`);
    (a + a^dagger)^4, [a, (a^dagger)^n] = n (a^dagger)^(n-1), the BCH shift e^(-alpha a^dagger) a e^(alpha a^dagger)
    = a + alpha, the two- and three-level atom identities, and the Jaynes-Cummings equations with cavity loss.
- **Multivariate polynomial gcd** (decision record SY2, which lifts the scope fence of SY 1.2):
  - `pq_symbolic:gcd/2,3` on expressions; `pq_sym_gcd:gcd/2` and `divide/2` on polynomials over the rationals;
    `pq_form:gcd/2,3` for comparison.
  - The gcd is primitive, with integer coefficients and its leading term positive.
  - **The modular method:**
    - the gcd modulo primes near 2^63 in Rust (`mgcd.rs`): monomial contents first, a univariate coprimality
      proof, Zippel's sparse interpolation, and Brown's dense algorithm as a fallback, in Montgomery arithmetic;
    - Chinese remaindering in Erlang;
    - each candidate accepted only when it divides both inputs exactly.
  - Square-free decomposition, `pq_sym_gcd:squarefree/1` (Yun's algorithm, contents recursively).
- **Holographic renormalisation, first result** (SY2 phase 5):
  - **What:** the AdS_5 black brane's free energy from its renormalised on-shell action. Bulk, Gibbons-Hawking and
    counterterm, the eps^-4 divergences cancelling.
  - **Result:** F = -L^3/(16 pi G z_h^4) = -pi^2 N^2 T^4/8 (`comparison/holographic/BRANE.md`,
    `test/pq_holo_tests.erl`).
  - **New:** `pq_symbolic:integrate/2` for Laurent polynomials, the first case of integration.
- **The holographic Weyl anomaly** (SY2 phase 5): a = c = N^2/4 (`comparison/holographic/WEYL.md`,
  `test/pq_holo_tests.erl`).
  - **Method:** a Fefferman-Graham expansion on S^4 and on S^2 x S^2, its coefficients (g_(2), Tr g_(4)) derived
    from the 5-dimensional Einstein equations, then the volume coefficient a_4.
- **Abstract-index tensor monomials** (SY2 phase 4): `pq_tensor`.
  - **Canonical forms:** under slot symmetries (Riemann, Ricci, metric), the commutation of equal tensors and dummy
    renaming; zero detection.
  - **Checked against SymPy's Butler-Portugal `canon_bp`:** the same classes, zeros and signs on 160 random
    monomials (`test/oracle/gt_tensor.py`).
  - **Invariants:** the full contractions of k Riemann tensors, and their number of independent invariants by exact
    rank on random algebraic curvature tensors: 3 quadratic and 8 cubic (Fulling, King, Wybourne, Cummins 1992).
- **Curvature in components** (SY2 phase 4): `pq_geometry:curvature/2`.
  - **Output:** the inverse metric, Christoffel symbols, Riemann, Ricci, scalar curvature, Einstein, a Weyl test and
    the Kretschmann scalar, in any dimension.
  - **Components:** exact rational functions in normal form.
  - **Checks:**
    - AdS_5: R = -20/L^2, R_ab = -(4/L^2) g_ab, Weyl 0, Kretschmann 40/L^4;
    - the black brane solves G_ab + Lambda g_ab = 0 with Lambda = -6/L^2, has Kretschmann
      (40 + 72 z^8/z_h^8)/L^4, and T = 1/(pi z_h);
    - Schwarzschild: Ricci flat, Kretschmann 48 M^2/r^6.
- **Equations of motion and spectra** (SY2 phase 3): `pq_ode`.
  - `euler_lagrange/5` and `schrodinger/5`: from a mode's Lagrangian to -phi'' + V phi = lambda phi, symbolically.
  - `eigenvalues/3`: the spectrum to any number of digits, for V a rational function. It uses a Frobenius start at a
    singular end, Taylor-series integration on the polynomial form of the equation, Dirichlet or Robin conditions,
    and the Illinois method.
  - `eigenvalues_sl/3`: Sturm-Liouville problems with polynomial coefficients and two regular singular ends, one of
    them at infinity (Frobenius from both ends, Taylor integration, the Wronskian at a match point).
    - **Sakai-Sugimoto** (`comparison/holographic/SAKAI.md`): lambda_n = 0.66931449, 1.56876575, 2.87432253,
      4.54610227, ... to 25 digits.
    - **Check:** against the paper's 0.67, 1.6, 2.9, 4.5, and an independent SciPy solution to its 1e-7.
  - `frobenius_solution/4`: the Frobenius solution of either exponent at the right end, with int phi^2 (eigenfunction
    norms).
  - **The hard wall's axial and pion sector** (`comparison/holographic/HARDWALL.md`): m_a1, F_rho, F_a1, f_pi (chiral
    limit) and m_pi (GOR) for the paper's two parameter sets.
    - **Agreement:** with Table II of hep-ph/0501128 to its rounding, apart from f_pi, which is 1.6-2.1% lower: the
      quark-mass term, confirmed by an independent SciPy solution.
    - **Open:** model A's m_a1, 0.35% lower than the paper's but equal to the independent solution.
  - `eigenvalues_collocation/3`: the same spectrum by an independent method, Chebyshev collocation of phi / z^s
    with shifted inverse iteration.
  - **The holographic QCD walls from the action to the spectrum** (`comparison/holographic/RESULTS.md`), equal to
    30 digits:
    - soft wall: m^2 = 4(n+1);
    - hard wall: the zeros of J_0, computed independently.
- **Arbitrary-precision evaluation** (SY2 phase 2): `pq_symbolic:evaluate_digits/3`, `pq_mp`.
  - **Numbers:** binary floating point on Erlang's integers.
  - **Constants:** pi, log 2, Euler's gamma (Brent-McMillan), zeta(k) (Borwein).
  - **Functions:** exp, log, sin, cos, powers; Gamma and polygamma (Stirling with exact Bernoulli numbers); Bessel J
    and Y; Laguerre; 2F1.
  - **Bessel zeros:** `pq_mp:besselj_zero/3`.
  - **Checked against mpmath 1.3:** 37 values and 8 zeros to 48 digits (`test/oracle/gt_mp.py`).
  - **Integer relations:** `pq_mp:pslq/3` (Ferguson-Bailey PSLQ) finds exact forms of high-precision numbers. It
    recovers 6 zeta(2) = pi^2 and Y_0's series constant (2/pi)(gamma - log 2).
- **The Taylor-series method for nonlinear ODE systems** (SY2 phase 6): `pq_jet:integrate/6,7`.
  - **What it does:** solves y' = F(x, y), with F built from +, *, powers, exp, log, sin, cos, sinh, cosh, sqrt, by
    automatic differentiation on truncated series, in arbitrary precision.
  - **Improved holographic QCD** (arXiv:0707.1349, `comparison/holographic/IHQCD.md`): background I and the 0++ and
    2++ glueballs.
    - **Checks:** independent of the integration constants (the paper's section 7.2) and of the cutoff.
    - **Results:** R00 = 1.875 and R20 = 1.394 at b0 = 4.2, against the paper's 1.866 and 1.393; every ratio of the
      first four 0++ and 2++ states within 0.6 %. The first run used a = 5/16 in X and W, where the paper's (8.4) and
      (8.6) need a = 3/8 for linear confinement, and was 6-15 % low.
  - `pq_jet:diff/2`: derivatives of right-hand sides with log.
  - **Gubser-Nellore** (arXiv:0804.0434, `comparison/holographic/GUBSER.md`): the nonlinear master equation from the
    horizon series, then the entropy, the temperature and the speed of sound.
    - **Checks:** the exact Chamblin-Reall solution is kept to 25 digits; Delta = 3.927 (paper 3.93); c_s^2 goes from
      1/3 in the UV through a dip at the crossover toward 1/3 - gamma^2/2 = 0.1497 (paper 0.15).
    - **Against SciPy:** a double-precision solution agrees to 6 digits where it is stable.
- **Truncated series and limits** (SY2 phase 2): `pq_symbolic:series/3,4` and `limit/3,4`, `pq_series`.
  - **Terms:** C x^e log(x)^m, e rational, at 0, at a point or at infinity.
  - **Coefficients:** exact rational functions of the other symbols. Constants that are not rational (log 2, pi,
    Euler's gamma, zeta(k), Gamma(q), ...) are kept as opaque atoms.
  - **Functions:** sums, products, powers (integer, rational, symbolic), exp, log, sin, cos, sqrt; Bessel J_nu (nu
    rational) and Y_n (with its logarithms); Laguerre L_n^alpha; 2F1; Gamma at any rational point.
  - **Precision:** the working order rises until cancellations are covered.
  - **Checked against SymPy 1.14 and mpmath:** 32 expansions (`test/oracle/gt_series.py`,
    `test/fixtures/gt_series.json`), every coefficient to 1e-10.
- **Rational functions in normal form** (SY2): `pq_symbolic:cancel/1,2` (N D^-1, N and D coprime, D primitive with a
  positive leading coefficient: equal rational functions give equal results) and `numer_denom/1,2`;
  `pq_sym_ratfun`.
- **Changed:** `pq_symbolic:equiv/3` decides rational functions of symbols by their normal forms, true or false,
  where it answered `unknown` before (the scope fence of SY 10.3, lifted by SY2).
- **Factorisation over the rationals** (SY2): `pq_symbolic:factor/1,2` -> `{ok, {Constant, [{Factor, Multiplicity}]}}`,
  `pq_sym_factor`, `pq_form:factor/1,2` for comparison.
  - **One variable:** Zassenhaus's method. Factors modulo a small prime in Rust (`pq_nif:factor_mod/3`:
    distinct-degree by the Frobenius matrix, then Cantor-Zassenhaus), quadratic Hensel lifting on a factor tree,
    recombination by trial division.
  - **Several variables:** Wang's method.
    - Every variable is tried as the main one: a content splits the polynomial, and an irreducible image proves
      irreducibility.
    - The leading coefficient is imposed on each factor.
    - Lifting runs in Rust modulo 63-bit primes (`pq_nif:mfactor_lift/6`, in powers of (x_j - a_j)), followed by
      Chinese remaindering.
    - A two-factor subset search is the fallback.
  - Every factorisation is checked by multiplying back.
  - **FORM comparison:** new task T8, polybench's factorisation problems (5 each). Results equal to FORM's, factor
    for factor. On core 8: factor(a b) 1.02 s for PQCF against 0.13 s for FORM 5; factor(a b + c) 0.077 s against
    0.019 s.
  - `pq_simplify`'s gcd now uses it; the old pseudo-remainder gcd stays as `gcd_prs/2`, the reference in the tests.
  - **FORM comparison:** new task T7, polybench's defaults (T. Ueda; 5 variables, 10 problems each), results equal
    to FORM's. On core 8, 10 nontrivial gcds take PQCF 0.083 s and FORM 5 with FLINT 0.075 s; 10 with a monomial
    gcd take 0.052 s and 0.044 s.
- **The task behaviour** (`pq_task`, decision record P1): PQCF's executors run any application's work.
  - A task is `{pq_task, Module, Args}`; `Module` implements `run/2`, and optionally `resources/1` and `describe/1`.
  - A node runs only the modules it allows (PQCF's own, the `task_modules` environment, `pq_task:allow/1`).
  - `pq_rexec:map_traced/3` returns each result with its provenance record: task hash, module and code checksum,
    node, version, times.
  - The finite-field reconstruction's tasks are now `pq_ff_task`, with their bare tuples still accepted; results
    unchanged.
- Feynman-integral families with **massive propagators** and **any number of loops** (`pq_ibp_family`):
  - a propagator may be `{Sign, Momentum, MassSquared}`, D = Sign (q^2 - m^2), the mass squared an expression in
    the family's variables; the masses enter the scalar products' constants and the Symanzik polynomial F (zero
    sectors and symmetries see them);
  - U and F by determinant and adjugate for any number of loops (the two-loop special case is gone);
  - derivatives in a variable of the masses (the propagator's index raised), and vacuum families (no external
    momenta);
  - tests: the massive tadpole's I(2) = (d - 2)/(2 m^2) I(1) and its differential equation in m^2, a bubble with
    one massive line (zero sectors), and the three-loop massless banana (four lines, five numerators), whose
    differential equation in s is (3d/2 - 4)/s as dimensional analysis requires.
- **Sector symmetries with numerators** (`pq_ibp_family:expand/2`, `mapped/2`): for a sector equivalent to its
  representative, a change of the loop momenta k -> A k + B p (A integer, det A = +-1) carrying its propagators onto
  the representative's, found from the permutation (Pak) and an exact linear solve over the sign choices. Every
  integral of the sector, numerators included, then expands into integrals of the representative and its
  subsectors. Such sectors get no identities of their own, and a target in one is defined by its expansion. The
  kite's identities 2,274 -> 1,579; the double box 7,296 -> 6,807 and 18,366 -> 16,967, answers unchanged (equal to
  FIRE's). The maps may also move the external momenta (p1 <-> p2 and the like), when the move preserves every
  scalar product of the kinematics: the double box has 31 sector maps, its example target needs 3,018 equations
  (0.27 s on one core, FIRE 8.0 s). A sector whose dotted integrals expand into ones its representative's
  identities do not reduce is handled by the `sector_maps => false` option (every sector's identities, scalar
  symmetries only), which the automatic seeds try after `true` at each budget: I(1,1,1,1,1,1,1,-2,-1) takes
  1.28 s on one core this way (18,366 equations; FIRE 12.0 s).
- **Comparison with FORM's Forcer on FORM's own four-loop checks** (`comparison/forcer`; Forcer:
  [arXiv:1704.06650](https://arxiv.org/abs/1704.06650)): PQCF reduces the integrals of `forcer.frm`
  (`Forcer_example`, `Forcer_1`, `Forcer_2`: the four-loop non-planar topologies no1-no3 with dots and numerators,
  and a two-loop kite with insertions), and every answer is exact: equal to Forcer's results as epsilon expansions,
  and equal in MS-bar to the numbers FORM's checks assert (zeta_3 to zeta_7). Forcer is 17-25x faster on the
  four-loop checks (`Forcer_1`: 10.3 s against 175 s, from 918 s before the changes below); PQCF 13x faster on the
  three-loop example.
- **Reduction overheads:** the seed search's completeness check is one solve on a random combination of the
  targets (four loops: 37.7 s -> 5.2 s); `reduce_sum/3` reconstructs only the masters found non-zero;
  `pq_recon:linear/4` stores its program once per call and runs univariate columns concurrently. The seed search
  takes the global budgets first while they stay within 3x the smallest, then the sector-by-sector search: the
  double box's harder target is back to 1.4 s (3.0 s with the sector search first).
- **Seeds chosen sector by sector** (`pq_ibp:auto_seeds/3`): each master that is not a seed raises only its own
  sector's budget (`pq_ibp_family:sector_seeds/4`); the global budgets stay as the fallback, `sector_seeds =>
  false` restores them. Four loops: 374,416 equations -> 97,949 for one case.
- **`pq_ibp:reduce_sum/3`**: a combination of targets reduced as one result (one extra unknown and equation, one
  reconstruction); **`pq_recon:linear/4`** leaves out the zero right-hand sides (19,841 -> 21 on a four-loop
  system).
- **`pq_ibp_family`: insertions and numerators** -- `eps => #{Line => M}` (a line's power index + M epsilon, as a
  one-loop insertion leaves it) and `numerator/3` (an integral times scalar products, as integrals of the family).
- **Four-loop symmetry classes 75 s -> 0.7 s**: sector maps found by backtracking over lines with equal invariants
  instead of every permutation (11! for a four-loop top sector).
- **A reduction benchmark suite** (`bench/ibp.sh`, `bench/ibp_suite.erl`, `bench/fire_run.sh`): PQCF and FIRE
  6.5.2 on FIRE's own examples (the one-loop box, the two-loop vertex v2, the double box) and harder double-box
  targets, on the same core back to back. Every answer is checked equal to FIRE's (`fire_check:compare/5`,
  `tables/1`), and each run is compared with the previous one. PQCF-only cases: the kite, the massive tadpole and
  the three-loop banana. The first run: PQCF at 0.03–0.78 of FIRE's time on one core, every answer equal.
- **Smaller results** (decision record R1, "Smaller results"):
  - `pq_ibp:choose_masters/3`: a greedy search over master bases (each master swapped for a neighbour in its
    sector, kept when the simplified coefficients shrink), every candidate an exact reduction on the default
    reduction's seeds; `reduce/3` takes `masters => [Integral]` (preferred masters) and `pq_ibp:size_of/2` measures
    a reduction. The double box: 18 -> 12, 56 -> 32 and 102 -> 69 additions (12.7 s, 53 s and 295 s of search on
    16 cores); the expanded coefficients 25 -> 16, 79 -> 48 and 148 -> 103.
  - `pq_simplify`: multivariate partial fractions (Leinartas's decomposition for affine denominator factors, then
    the numerators reduced modulo the denominators; nested: in d, then in the kinematics) as a fourth form, chosen
    when smaller or forced by `form => partial`; `apart => [[Var]]` the variable sets tried.
  - `pq_simplify:discover/2` and `gcd_poly/2`: factors outside the alphabet, repeated in a coefficient or shared
    by several, found by exact multivariate gcds (primitive pseudo-remainder sequences) and a coprime refinement,
    to pass as `extra`.
- **Large systems: Laporta's elimination equation by equation** (`pq_nif:ff_pivots/4`): the equations from the
  simplest to the most complex, each reduced only while its leading integral already has a pivot, its other entries
  left as they are, the redundant ones dropped at once. The pivot columns (the masters) are the same; mark and
  sweep is unchanged. The column-by-column elimination it replaces carried every row along: on a double-box system
  of 194,739 equations (I(1,1,1,1,1,1,2,-2,-2): seeds with a dot and four numerators), 8.8 billion merged entries
  against a final 654,082, 31 s; now 3.2 s, and the target needs 18,543 equations instead of 67,663. That reduction:
  10.7 s on one core (FIRE 6.5.2: 12.8 s on one thread), 9.6 s on 20 (FIRE: 6.9 s on 20 threads), peak memory
  1.9-3.7 GB; FIRE's example targets 0.31 s and 0.79 s on one core (FIRE 8.0 s and 12.2 s), answers equal to FIRE's.
- The systems' coefficients are evaluated mod p in the processes that generate them (one copy of the equations
  instead of two): the large double-box system 6.45 -> 5.28 s on 20 cores, its whole reduction about 7.1 s (FIRE: 6.9
  s on 20 threads). A batched parallel learning elimination (equations reduced in parallel against earlier pivots,
  then inserted in order: exact, the same result as sequential) was measured and dropped: no faster, since
  neighbouring equations reduce mostly against each other's pivots.
- Fixed: `pq_ibp_family:canon/2` mapped integrals even in a family with `symmetries => false`; the automatic seeds
  could then never be complete for such a family. Found by the sector-map test, which compares mapped reductions
  with unmapped ones, master by master.

### Documentation

- After the external reviews of 15 Nov 2026:
  - `REPRODUCE.md`: every published result (PQCF's, GenHub2's and quantum_computing_simulations'), its step-by-step
    page, the commit it was tested at, its time and what it needs;
  - every step-by-step page has two paths: the published run, at the commit it was tested at, and the latest.
  - every Dockerfile names its base image by digest; the digests are in REPRODUCE.md.
  - the SciPy cross-checks quoted in SAKAI.md, HARDWALL.md and GUBSER.md as committed scripts with tolerances
    (`comparison/holographic/scipy_*.py`, in the oracle image);
  - `REPRODUCE.md`: how the answers of every comparison are compared, exactly, to how many digits or statistically,
    and why.
  - CI in four groups on both targets (`tools/ci.sh`: static, fast, integration, scientific), each its own job; the
    README shows its status. The x86 failures since 14 Nov were one test past EUnit's default 5 s timeout.
  - the README opens with PQCF's two capabilities, the scientific engine and distributed execution, and an
    architecture diagram (`docs/architecture/`); the mathematical physics and the task layer are in "What is done".
- After an external review of the repository (8 Nov 2026):
  - the user guide's introduction said PQCF was not ready and its API not frozen (stale since 1 Nov); it now
    states the freeze and the release;
  - a new guide section, 17, on reducing results: a photonic quantity (the permanent of a symbolic interferometer
    block) reconstructed over finite fields, a Feynman-integral reduction, a differential equation; every example
    is a test;
  - the README says that PQCF is not post-quantum cryptography;
  - "One computational foundation": the four layers (the symbolic engine, compiled programs, reconstruction over
    finite fields, execution on the BEAM) that the photonic simulator and the symbolic work share, what each serves
    on either side, and how each is validated;
  - "Next" brought up to date.

### Changed

- **The symbolic engine, faster where FORM was ahead** (found by profiling the FORM comparison, 14 Nov 2026):
  - a result kept in Rust comes back as its handle, its node count taken in Rust (`pq_nif:rpoly_nodes/2`, exactly
    `pq_symbolic:size/1`, so `max_expr_nodes` refuses at the same count, before building), and is built in the caller
    with a faster `rpoly_to_ast`;
  - powers of a base of up to 64 terms multiply by merging instead of hashing;
  - the permanent of a matrix of symbols with integer coefficients runs in Rust (`pq_sym_poly:kernel_permanent/3`).

  Results unchanged. Old against new on one core, same load: powers 1.6-2.2x faster, the sparse product 1.6-1.9x,
  permanents 2.9-5.3x (now faster than FORM), the 8-mode mesh 1.5x.
- Programs are evaluated over finite fields in Montgomery arithmetic (`Mont` in `ffslp.rs`: three 64-bit products per
  multiplication, no 128-bit division, which is a library call on aarch64): a double-box sample 2.86 -> 2.14 ms,
  the same values.
- `pq_ibp:system/4` builds its systems from the identities' coefficients as exact polynomials
  (`pq_ibp_family:identities_poly/2`, the zero test and symmetry name of each integral computed once per call),
  evaluated mod p directly, only the needed rows turned into ASTs; Shoup multiplication in the search-based
  eliminations: the harder double-box target's seeds and system 1.12 -> 0.63 s, the whole reduction on one worker
  2.04 -> 1.63 s, the same answers (equal to FIRE's).
- Reductions use the cores: the systems' identities and their values are generated in parallel chunks (the
  family's caches computed once and handed to the chunks, `pq_ibp_family:warm/2`, `load/1`); the search-based
  eliminations update their column index only where a row changes (fill-in, cancellations), which made the
  learning elimination about 4x faster; a system's solved points are cells that concurrent requests wait on, and
  its learned elimination is shared by its black boxes; the guessing slices run as parallel tasks. Two double-box
  targets with four numerators each: 9.4 s on one core before, now 6.3 s on one and 4.4 s on 20 (the harder single
  target 1.14 s on 20); answers unchanged (equal to FIRE's). Reconstructing the masters' coefficients concurrently
  was measured slower than one after another (each then repeats the others' setup, and points are shared anyway),
  so they stay sequential.

## 1.4.0 (8 November 2026)

Reducing large symbolic results, additive under the API freeze (decision record `R1`). Results are reconstructed
exactly from evaluations modulo primes, spread over local workers or Erlang nodes with the same answer on any of
them. Feynman integrals reduce to master integrals through `pq_ibp`; on FIRE's own two-loop double box, PQCF is
3-7x faster than FIRE 6.5.2 on one core (1.21 s against 7.99, 3.73 s against 11.99), with answers checked equal
master by master. Results are simplified by verified rewriting (`pq_simplify`), and master-integral differential
equations are derived exactly.

### Added

- **Feynman-integral reduction as part of the library** (`pq_ibp`, `pq_ibp_family`; R1):
  - `pq_ibp_family:new/1`: a family as data (loop and external momenta, propagators with numerators, external
    scalar products as a map, variables, top sector), validated; `example/1` gives the benchmarks' box, kite and
    FIRE's double box; identities, scaleless sectors (Lee-Pak), sector symmetries (Pak), seeds and derivatives with
    respect to the invariants, cached per process by the family's hash, random points from local states;
  - `pq_ibp:reduce/3`: several targets at once, seeds automatic (`seeds => auto`, the default) or given
    (`{dots, D, S}`, Kira's `{R, S}`, a list), the masters' order (`order => numerators | dots`), pq_recon's options
    (executors, denominator guessing); a zero target maps to `[]`, a master to itself; `system/4`, `seeds/3` and
    `auto_seeds/3` for the system itself; `differential_equation/4`: the masters' equation in an invariant;
  - the double box's two targets in one call: 2.7 s on one core; the benchmark drivers (`comparison/form/ibp.erl`,
    `comparison/pinn/box_de.erl`, `comparison/fire/fire_check.erl`) now use the library, with the same results;

- **Reducing results by finite-field reconstruction, phase 1** (`R1`; the project owner's decision, 7 Nov 2026):
  - `pq_symbolic:compile/3` with `exact_constants => true`: constants known exactly stay exact in the program
    (float evaluation unchanged);
  - `pq_ff`: compiled programs evaluated modulo primes below 2^63 in Rust (`ffslp.rs`), a batch of points at a
    time, a division by zero marking a point as bad; deterministic primes (Miller-Rabin); inverses, Chinese
    remaindering and Wang's rational reconstruction;
  - `pq_recon:polynomial/3`: a polynomial reconstructed from its program's values (Zippel over the first prime,
    the support reused in the next, Chinese remaindering and rational reconstruction, a final check); the resultants
    res(7,4) and res(7,5) exactly, in 12.6 s and 248 s on one core;
  - the store and the executors (phase 3): `pq_rstore` (content-addressed blobs, fetched once by key, programs
    kept prepared) and `pq_rexec` (`local`, the default, or `{nodes, Nodes}` over erpc, a failed node's tasks run
    elsewhere); a reconstruction's columns run in parallel with the same result for any executor (res(7,4) in
    2.5 s, res(7,5) in 42 s on 16 local workers);
  - `pq_recon:rational/3` (phase 4): a rational function N / D reconstructed from its program, along lines with a
    shift, the coefficients by one multi-output Zippel, the shift taken out by a Taylor recursion; checked against
    FORM 5's `PolyRatFun` on sums of fractions (`comparison/form/fractions.erl`): the same results exactly, FORM
    300-12,000x faster on that task (an explicit sum, where adding fractions is the right tool);
  - `pq_recon:linear/4` (phase 5): the components of the solution of a linear system with polynomial entries, each
    reconstructed from eliminations mod p at the sample points (`pq_nif:ff_linsys/3`), never solved symbolically;
    against FORM 5's symbolic elimination under `PolyRatFun` (`comparison/form/linsys.erl`), the same answers, FORM
    12-18x faster when the answer is about as large as the elimination, PQCF 25 to 35,000x faster when it is
    compact (as in integration-by-parts reductions; n = 24: FORM 697 s, PQCF 0.02 s);
  - several right-hand sides at once (one per master integral): sparse elimination per point in Laporta order, all
    right-hand sides tested for 0 together; on the integration-by-parts identities of the one-loop massless box
    (`comparison/form/ibp.erl`, 86 to 497 equations), the same reductions as FORM 5 and, core for core, 1.9-4.5x
    faster than its symbolic elimination from about 260 equations up; on a two-loop family, the massless propagator "kite" (222 to 2,102
    equations, the kite reduced to the bubble squared and the sunset), 3-4.8x faster; `linear/4` passes its
    options' expression limits to the compiler, and takes A's rows sparse (maps Column => entry), only the non-zero
    entries compiled; B's rows may be sparse too (`rhs => M`), the right-hand sides carried as sparse columns of the
    elimination (`pq_nif:ff_linsys/7` with both patterns, a blob in the store), so thousands of masters cost their
    non-zero entries: the kite 11-38x faster than FORM on one core; `pq_nif:ff_pivots/3` (the pivots of a sparse
    matrix mod p, shortest row first); `comparison/form/ibp_family.erl`, IBP identities for any family from its
    propagators (scalar products solved, zero sectors by the Lee-Pak criterion, Kira-style seeds; it found and fixed
    a gap in the kite's zero rule); against FIRE 6.5.2 (FLINT) on its double box, FIRE reduces in 16 s what costs
    PQCF 56 s per sample point -- the gap is the Laporta front end (no symmetries, no equation selection), recorded
    in R1 with the steps that would close it; then closed: mark and sweep (`pq_nif:ff_pivots/4` records which
    rows each row was combined with, and only the equations the target needs are solved: 0.19 s per point instead
    of 56 s), sector symmetries by Pak's criterion (`ibp_family:canon/2`: the double box reduces to its 8 masters), a
    cache of solved points shared by a system's right-hand sides (prefix-stable sample points), and dot-free seeds
    (`{dots, D}`); the double box checked equal to FIRE's at a random point mod p, and reduced in 3.5 s on one core
    against FIRE's 7.7-8.4 s; seeds chosen automatically (`{auto, Family[, Target]}`: the smallest seeds whose
    reduction is complete, every non-zero master itself a seed): the double box in 3.95 s (FIRE 7.7-8.4 s), and
    I(1,1,1,1,1,1,1,-2,-1) in 32.2 s (FIRE 11.9-12.2 s), both checked equal to FIRE's;
  - `pq_simplify`: results simplified by verified rewriting (exact division by an alphabet of candidate factors,
    collecting by monomials, the smallest of the expanded, factored and collected forms by the additions written,
    checked at random points; `format/1` prints the structure); the double box's coefficients 25 -> 18 additions
    and 79 -> 58, in the textbook form (factors in d, monomials in s, t); the remaining numerators are irreducible
    (checked with FORM), so a network proposing factors has nothing to add on these results;
  - master-integral differential equations derived by PQCF (`ibp_family:derivative/3`, external-momentum
    operators reduced by IBP; `comparison/pinn/box_de.erl`): the one-loop box's textbook equation, checked to 1e-8
    against direct Feynman-parameter integration; a physics-informed neural network on it
    (`comparison/pinn/pinn_box.py`, after TechUPGRADE's PINN-PONN, in its JAX image): 1e-4 accuracy after 52 s of
    training against an ODE solver's 1e-13 in 19 ms, and 0.3-5.7% as a surrogate over unseen dimensions; recorded in
    R1 with what was positive and what was negative; `ibp:system/4` with `order => numerators | dots`;
  - denominator guessing in `pq_recon:linear/4` (default on, `guess => false` to turn off): univariate denominators
    on one line per variable matched against the factor alphabet, F * D reconstructed as a polynomial through a
    scaled black box (`pq_nif:ff_linsys/8`), falling back to the rational reconstruction when the guess fails its
    check; bit-identical results; the double box I(1,1,1,1,1,1,1,-2,-1) 32 -> 9 s reconstruction, whole runs on one
    core 3.16 s and 11.87 s against FIRE's 8.10 s and 12.21 s;
  - a learned elimination for linear systems (`Plan` in `ffslp.rs`: recorded at the first point, replayed on a
    flat array at the others, the wanted component through the transposed triangular system), `invmod` by the
    extended Euclidean algorithm instead of Fermat (every inversion in PQCF), Shoup multiplication in the replay:
    a double-box sample point 31 -> 2.9 ms, bit-identical results; whole runs on one core 1.21 s and 3.73 s against
    FIRE's 7.99 s and 11.99 s (6.6x and 3.2x); three executors
    behind one task interface (this node, Erlang nodes, FVLLMP federation peers), from a single node to 100+.

## 1.3.0 (7 November 2026)

The symbolic engine against FORM 5. Everything is additive; the default programs and canonical forms are the same as
1.2.0's, term for term. Expansion: dense products about 4 times faster than FORM, sparse products, powers and the
symbolic mesh 1.5–4.3 times FORM's time (from 1.3–32 times on 2 November). Compiled programs: on FORM's resultant
benchmarks, fewer operations than FORM 5's `O4` on all three (decision records K1, K2, H1–H4).

### Added

- **Horner schemes for compiled expressions** (`H1`):
  - `pq_symbolic:compile/3` with `#{optimize => horner}`: every polynomial is compiled as a multivariate Horner
    scheme, in a fixed occurrence order, with identical sub-polynomials shared;
  - on the resultant benchmarks of FORM's expression-simplification papers: 2.6–3.0× fewer operations than the
    default program, 4–6 % fewer than FORM 5's `Format O1`, and evaluation 3.4–3.6× faster;
  - the default is unchanged, bit for bit.
- **Common subexpressions across compiled programs** (`H2`):
  - `optimize => horner_cse` (Horner, then the pass) and `optimize => cse` (the default program, then the pass);
  - sums and products are treated as n-ary nodes, and the operand pair that most nodes share becomes one
    operation, repeatedly (FORM's `O2` step);
  - on the resultants: 4,285 / 18,166 / 61,404 operations, against Horner's 4,678 / 19,490 / 67,928 and FORM 5's
    `O2` 3,969 / 16,398 / 55,685.
- **A search over Horner variable orders** (`H3`):
  - `order_search => #{trials, seed, batch, nodes}` with `optimize => horner | horner_cse`;
  - batches of candidate orders are scored in parallel, one process each, on this node or spread over nodes, with
    the same program for any number of cores or nodes;
  - on the resultants, 160 trials give 4,273 / 16,408 / 54,643 operations, below FORM 5's `O2` on the two larger
    ones; 16 cores are 6.3 times faster than one.

- **Toward FORM's `O3`** (`H4`):
  - Horner nodes are computed as their primitive parts (content and sign taken out), so negated and scaled copies of a
    sub-polynomial share one slot;
  - a subtraction operation `{sub, Slot, A, B}` in Horner programs;
  - `order_search => #{strategy => mcts}`: a parallel, deterministic Monte Carlo tree search over order prefixes,
    with `exploration` and `direction`;
  - the search scores an order by counting its Horner operations in Rust (`pq_nif:horner_prepare/2`,
    `horner_count/2`), equal to the built program's count;
  - on the resultants: below FORM 5's `O2` at the occurrence order (3,771 / 15,875 / 52,423); with the tree search
    2,741 / 10,243 / 34,799 (5,000 / 5,000 / 10,000 trials), below FORM's `O4` (2,936 / 10,722 / 35,419) on all
    three.

### Changed

- **Polynomials that stay in Rust** (`K2`):
  - inside `canonicalise`, large plain products and powers stay in Rust between operations, and the result's
    expression tree is built there in print order;
  - the canonical form is the same, term for term; `poly_kernel => false` turns it off with the kernel;
  - against FORM 5: powers 4.3×, sparse products 2.4× (from 25–32× on 2 Nov), dense products about 4× faster.
  - exponentials exp(k i x) of symbols count as kernel variables, and `circuit_unitary` keeps its entries in Rust:
    the 8-mode symbolic mesh in 0.6 s (1.5× FORM 5, from 5×).
- **Products of polynomials in Rust** (`K1`):
  - `pq_sym_poly` multiplies plain polynomials in a NIF: symbols, conjugates and π with integer exponents, and
    exact coefficients;
  - exponents are packed into 64 bits and coefficients are exact i128, with a fallback to the Erlang product on
    overflow, on exponents that don't pack, or when no NIF is loaded;
  - powers of plain polynomials too (`pq_nif:sym_poly_pow/5`), with the multinomial enumeration as the fallback;
  - the result is the same polynomial, term for term (D1); `poly_kernel => false` turns the kernel off;
  - the canonical print order sorts once instead of twice, and by binary keys when every monomial is a product of
    symbols with integer exponents: 2.4 times faster on 591k terms, with the same output.

## 1.2.0 (5 November 2026)

Beyond the specification's roadmap: PQCF from Python, and faster density matrices. Everything is additive and
results are bit for bit the same as 1.1.0's. Upgrade every node of a cluster together, as for 1.1.0.

### Added

- **A JSON service and a Python client** (`C1`):
  - `pq_service`: version, validate, backend_for, run, sample, probabilities, evolve and gradient as JSON
    requests;
  - two transports: stdio (`-s pq_service stdio`), and HTTP (`-s pq_service http`, `start_http/1,2`, 127.0.0.1 by
    default);
  - atom-safe: option keys, enum values and symbol names are matched against fixed tables or the circuit's own
    symbols.
- **The `pqcf` package** (`python/`, standard library only):
  - `Circuit`, a builder of the JSON circuit format;
  - `connect()`, the client;
  - observables;
  - `pqcf.convert`, to and from Perceval and Piquasso;
  - `pqcf.linear`, a passive circuit's unitary.
- `pq_json:predicate_from_json/1` (internal).

### Changed

- **Faster density-matrix gates** (`B2`): each gate is prepared once (index groups, sector matrices, the Clements
  mesh, the truncated matrices) instead of for every column and row. On photon-number blocks, number-conserving
  gates touch only the stored sectors.
  - Dense ρ: 5–23× per gate.
  - Blocks: 25× per beamsplitter.
  - Cutoff 20 on 4 modes, end to end: 12 s → 1.2 s.

  Results are identical bit for bit.

## 1.1.0 (5 November 2026)

The first release after 1.0.0-rc.1: Phase 4 of the specification's roadmap (FS 15). Everything is additive. Code
written for 1.0.0-rc.1 runs unchanged, and with the defaults its results are bit for bit the same, including the
sampling streams. Each item has a decision record in `docs/decisions/`.

### Added

- **Threshold detection of displaced Gaussian states** (the loop torontonian, `L1`). Threshold probabilities and
  the threshold sampler now accept non-zero means instead of returning `nonzero_mean_threshold`.
- **Feed-forward** (`F1`):
  - the instructions `{feed_forward, Gate, #{Symbol => Mode}}` and `{conditional, Predicate, [Gate]}`;
  - gate parameters and conditions may depend on earlier measurement outcomes in the same shot;
  - the JSON ops `feed_forward` and `conditional`.
- **Gradients** (`AD1`):
  - `mode => adjoint`: one forward and one backward pass over the Fock state, on density matrices when there is
    loss, with the loss transmissivity differentiated too;
  - `mode => parameter_shift`: exact shift rules with frequencies bounded by the cutoff, also with loss;
  - the strategy modules `pq_gradient_adjoint` and `pq_gradient_shift`, and the type `pq_gradient:observable/0`.
- **Noise models** (`N1`):
  - `visibility` and `gram`: partially distinguishable photons in boson sampling;
  - `multi_photon`: multi-photon source terms;
  - `dark_counts`: detector dark counts, also in exact probabilities;
  - the instruction `{thermal_loss, Mode, Eta, Nth}`, exact on the Gaussian backend and truncated on density
    matrices, with the JSON op `thermal_loss`.
- **GPU offload** (`G1`): `device => cpu | gpu | auto` for permanents, boson probabilities and hafnians, on NVIDIA
  GPUs through the CUDA driver.
  - The GPU computes every term bit-identically to the CPU kernel, and the results are reproducible bit for bit.
  - `auto` uses the GPU for permanents from n = 24 and keeps hafnians on the CPU (spike G1 on the GB10).
  - Building needs no CUDA.
- **Density matrices by photon-number blocks** (`B1`): `dm_storage => blocks` and `max_dm_entries`. Results are the
  same, with far less memory for number-conserving circuits: cutoff 20 on 4 modes takes 0.18 GB instead of 1.81 GB.
- **New metadata and info keys:** `dark_count_truncated_mass`, and `device` in the permanent and hafnian kernels'
  info maps.

### Fixed

- `pq_stats:mean_photon_number/2` had no clause for density matrices, so the numeric gradient of a mean photon
  number through loss crashed with `function_clause`.

### Changed

- The NIF contract is 0.2: new kernels only, and `pq_nif` remains internal.
- **Upgrade every node of a cluster together.** The node handshake (unchanged) shares work only between nodes with
  the same `pq` version and NIF minor version. A 1.1.0 node and a 1.0.0-rc.1 node do not split jobs: each runs its
  own jobs locally, with the same results.
- `pq_api:backend_for/2` chooses `boson` when `visibility`, `gram` or `multi_photon` is given, and `fock_dm` for
  circuits with `thermal_loss`. These are the only backends that model them.

## 1.0.0-rc.1 (1 November 2026)

- The API frozen (`docs/decisions/API-freeze.md`).
- Every functional requirement of the specification implemented and tested.
- Benchmarks on a provisional reference machine (`bench/HARDWARE.md`).
