# Reports

One report for each paper that PQCF has recalculated: what was compared, the numbers side by side, the differences, the checks and the
limits. The layout is that of the preprints written by our research swarm, whose module `rse_doc` writes the PDF, LaTeX and Markdown
files. Each report has a section "How to reproduce the results" with the commands, their parameters,
the input and what is printed; all these commands were run in a new clone. All reports are preprints: the text was written by an AI system from the calculations and is not yet reviewed by a specialist.

## SANC

| paper | process | result |
| --- | --- | --- |
| [0903.1533](sanc/arXiv_0903.1533_top_decays.pdf) | top quark decays, electroweak corrections | t → W b, W → e ν and t → b l ν agree; t → b u d̄: 7.012 % instead of 7.182 %, confirmed by the limit of a narrow W |
| [1008.1859](sanc/arXiv_1008.1859_single_top.pdf) | single-top production, electroweak corrections | s channel, hard photons and all width effects agree; complete corrections of the t channel do not: 0.8 % instead of 9.0 % at 1 TeV |
| [1110.3622](sanc/arXiv_1110.3622_top_quarks.pdf) | top quark decays, single-top production | corrections agree, except t → b u d̄: −5.0 % instead of −19.9 %; hard gluons: SANC confirmed against CompHEP |
| [1411.6845](sanc/arXiv_1411.6845_J_functions.pdf) | box functions of quarks → Wγ | all 30 numbers confirmed, SANC to 10 digits or better; one sign and the row labels of one table corrected |
| [1212.3105](sanc/arXiv_1212.3105_Zggg.pdf) | γγ → γZ | 11 curves agree to about 1 % or better |
| [1709.05978](sanc/arXiv_1709.05978_ggZZ.pdf) | γγ → ZZ | 4 curves agree to about 1 % or better; the printed flux factors are those of γZ |
| [1801.00125](sanc/arXiv_1801.00125_bhabha.pdf) | e⁺e⁻ → e⁺e⁻ | lowest order and hard photons agree, with M_Z = 91.1867 GeV instead of the printed 91.1876 |
| [1812.10965](sanc/arXiv_1812.10965_ZH.pdf) | e⁺e⁻ → ZH | agrees at 250 GeV; at 1 TeV 0.15 to 0.18 % lower, where the group's later paper agrees with PQCF; one misprint |
| [2001.10755](sanc/arXiv_2001.10755_ReneSANCe.pdf) | e⁺e⁻ → e⁺e⁻, ZH, polarised | all ZH values agree at all energies; Bhabha lowest order and hard photons agree; one misprint |
| [2005.04748](sanc/arXiv_2005.04748_lepton_pairs.pdf) | e⁺e⁻ → μ⁺μ⁻ | lowest order and hard photons agree; supports SANC where three programs differ |
| [2105.11708](sanc/arXiv_2105.11708_ZH_ISR.pdf) | e⁺e⁻ → ZH beyond one loop | photon and pair logarithms and three schemes agree; one coefficient and the muon pairs' logarithm are questioned |
| [2111.11490](sanc/arXiv_2111.11490_gammaZ.pdf) | e⁺e⁻ → γZ | lowest order, QED and weak corrections agree; one small hard-photon value in doubt |
| [2201.04350](sanc/arXiv_2201.04350_SANCphot.pdf) | γγ → γγ, γZ, ZZ | 29 of 33 totals agree to 0.15 % or better; the 4 for γZ with linear polarisation do not |
| [2112.09361](sanc/arXiv_2112.09361_muon_electron.pdf) | μ⁻e⁻, μ⁺e⁻ | hard photons, lowest order and vacuum polarisation agree |
| [2203.10538](sanc/arXiv_2203.10538_moller.pdf) | e⁻e⁻, μ⁺μ⁺ | lowest order and hard photons agree; the sign of the μ⁺ polarisation needs a definition |
| [2206.09469](sanc/arXiv_2206.09469_tau_factory.pdf) | e⁺e⁻ → μ⁺μ⁻, τ⁺τ⁻ at 5 and 7 GeV | lowest order, vacuum polarisation and radiation logarithms agree; they were calculated with the coefficient −1/9 questioned in 2105.11708 |
| [2211.11467](sanc/arXiv_2211.11467_photon_pairs.pdf) | e⁺e⁻ → γγ | agrees without polarisation, except one QED value by 0.08 %; the polarised weak corrections differ, open |
| [2312.14766](sanc/arXiv_2312.14766_small_angle_Bhabha.pdf) | small-angle Bhabha scattering | agrees with BHLUMI; ReneSANCe up to 0.05 % lower; 0.65·10⁻⁴ of the events have a lepton below 10 mrad, as published; the lowest order at the Z pole differs by 0.015 % |
| [2506.09700](sanc/arXiv_2506.09700_prompt_photon.pdf) | charm pair → gγg | all 15 cross sections agree, for polarised and unpolarised quarks |
| [2401.13402](sanc/arXiv_2401.13402_ZZ.pdf) | e⁺e⁻ → ZZ | all parts agree; one misplaced decimal point |
| [2409.09640](sanc/arXiv_2409.09640_two_loop.pdf) | γγ → γγ, two loops | all 18 corrections agree in size and are opposite in sign |
| [2507.06791](sanc/arXiv_2507.06791_realistic_spectra.pdf) | realistic photon beams | analytic spectrum: 10 of 12 agree; simulated beams: 11 % rms |
| [hep-ph/0407203](sanc/arXiv_hep-ph_0407203_neutrino_dis.pdf) | neutrino deep inelastic scattering | the four final formulas agree with diagrams; one virtual part and one second-order logarithm are misprinted; sign of the α(0) shift in table 1 differs |
| [hep-ph/0506110](sanc/arXiv_hep-ph_0506110_drell_yan_cc.pdf) | charged-current Drell-Yan process, free quarks | agrees at six of seven energies; at 80 GeV 2.41 % instead of 2.48 %; α(0) results belong to 66 MeV quark masses |
| [hep-ph/0703043](sanc/arXiv_hep-ph_0703043_top_lnu.pdf) | t → b l ν | lowest order and single decays agree; complete correction 7.00 % instead of 7.47 %, as in the later 0903.1533; hard photons are for a tau lepton |
| [0711.0625](sanc/arXiv_0711.0625_drell_yan_nc.pdf) | q q̄ → μ⁻μ⁺ | all lowest orders agree with a Z of 91.1876 GeV; the corrections agree with a Higgs boson of about 80 GeV, not with the printed 150 GeV |
| [0710.3083](sanc/arXiv_0710.3083_z_gamma.pdf) | f f̄ → Zγ, Z → μ⁻μ⁺γ, e⁻γ → e⁻Z | the production of a Z boson and hard photons for muons agree; the paper's corrections of the annihilation are higher, by a hard photon within 1° of the beam |
| [hep-ph/0702115](sanc/arXiv_hep-ph_0702115_h_gamma.pdf) | e⁻e⁺ → γH, H → μ⁻μ⁺γ, e⁻γ → e⁻H | the printed form factors, the decay and the production agree; the paper's figure of the annihilation does not follow from its formulas, an independent calculation supports PQCF |
| [hep-ph/0207156](sanc/arXiv_hep-ph_0207156_eeff.pdf) | e⁻e⁺ → f f̄ with all masses | cross sections of top quark pairs agree to seven or eight digits, improved Born cross sections within the rounding; a few signs in the table of form factors are misprinted; a constant imaginary part at 400 GeV is not explained |
| [hep-ph/0506120](sanc/arXiv_hep-ph_0506120_ffbb.pdf) | e⁻e⁺ → ZH and H → f f̄ Z | one-loop corrections agree to five digits and hard photons within 7·10⁻⁵ or the Monte Carlo errors; two inputs inferred; two misprinted numbers and two slips in formulas; resonance curves below the ZZ threshold not reproduced |

## String theory

Each paper has its own folder in [strings](strings/README.md), with the report, the formulas, the output and the commands.

| paper | subject | result |
| --- | --- | --- |
| [hep-th/0008006](strings/arXiv_hep-th_0008006_exact_strings/arXiv_hep-th_0008006_exact_strings.pdf) ([files](strings/arXiv_hep-th_0008006_exact_strings)) | strings in backgrounds with Killing vectors | the equations and the exact solution agree; a factor in a constraint and a sign in the example are corrected |
| [hep-th/0103154](strings/arXiv_hep-th_0103154_strings_D_strings/arXiv_hep-th_0103154_strings_D_strings.pdf) ([files](strings/arXiv_hep-th_0103154_strings_D_strings)) | strings and D-strings in backgrounds with Killing vectors | the general solutions agree; details of the examples are corrected, among them the B field of a fundamental string; one example in AdS₅ is not a solution |
| [hep-th/0307113](strings/arXiv_hep-th_0307113_classical_strings_duality/arXiv_hep-th_0307113_classical_strings_duality.pdf) ([files](strings/arXiv_hep-th_0307113_classical_strings_duality)) | exact string solutions as functions of τ, pulsating strings | the general method agrees; with t = τ and a constant worldsheet metric, the energy is not conserved |
| [hep-th/0308087](strings/arXiv_hep-th_0308087_classical_strings_duality_II/arXiv_hep-th_0308087_classical_strings_duality_II.pdf) ([files](strings/arXiv_hep-th_0308087_classical_strings_duality_II)) | exact string solutions as functions of σ, strings in an AdS black hole | the general method agrees; two factors are corrected, and the last example has fewer charges |
| [hep-th/0108162](strings/arXiv_hep-th_0108162_exact_branes/arXiv_hep-th_0108162_exact_branes.pdf) ([files](strings/arXiv_hep-th_0108162_exact_branes)) | null branes and strings in Kasner and Kerr metrics | the solutions agree; an index, a factor and a sign are corrected |
| [hep-th/0111103](strings/arXiv_hep-th_0111103_open_string_fields/arXiv_hep-th_0111103_open_string_fields.pdf) ([files](strings/arXiv_hep-th_0111103_open_string_fields)) | open string on a D-brane in non-constant fields: solutions and brackets | the solutions and all brackets agree; one sign and a condition on the metric are corrected |
| [hep-th/0312093](strings/arXiv_hep-th_0312093_open_string_dbrane/arXiv_hep-th_0312093_open_string_dbrane.pdf) ([files](strings/arXiv_hep-th_0312093_open_string_dbrane)) | the same, with the Lagrangian of the extended constraints | the brackets agree; the effective 2-form is not antisymmetric, and we give the general formulas |
| [hep-th/0309215](strings/arXiv_hep-th_0309215_M2_AdS7_S4/arXiv_hep-th_0309215_M2_AdS7_S4.pdf) ([files](strings/arXiv_hep-th_0309215_M2_AdS7_S4)) | M2-branes on AdS₇ × S⁴ | the general formulas and the solutions in general gauges agree except for one sign; in linear gauges the energy is not constant |
| [hep-th/0503026](strings/arXiv_hep-th_0503026_strings_general_backgrounds/arXiv_hep-th_0503026_strings_general_backgrounds.pdf) ([files](strings/arXiv_hep-th_0503026_strings_general_backgrounds)) | strings in backgrounds with a 2-form field | 130 of 132 formulas agree; one sign in an equation of motion is corrected |
| [hep-th/0507149](strings/arXiv_hep-th_0507149_membrane_solutions/arXiv_hep-th_0507149_membrane_solutions.pdf) ([files](strings/arXiv_hep-th_0507149_membrane_solutions)) | membranes in a generic background and on AdS₄ × S⁷ | the method agrees except for one sign; two solutions need another modulus, one energy a factor 2 |
| [hep-th/0511253](strings/arXiv_hep-th_0511253_membranes_g2/arXiv_hep-th_0511253_membranes_g2.pdf) ([files](strings/arXiv_hep-th_0511253_membranes_g2)) | rotating membranes on a G₂ manifold | the exact solutions agree except for two misprints; two of the eight membranes do not solve the equations of motion; in one energy-charge relation the next term is positive, in another it is a logarithm |
| [hep-th/0605157](strings/arXiv_hep-th_0605157_strings_d2_branes_g2/arXiv_hep-th_0605157_strings_d2_branes_g2.pdf) ([files](strings/arXiv_hep-th_0605157_strings_d2_branes_g2)) | rotating strings and D2-branes from a G₂ manifold | the relations of the strings agree; a numerical factor in one type of relation of the D2-branes; the constant angles are not free, mostly multiples of π/2 |
| [hep-th/0607116](strings/arXiv_hep-th_0607116_magnon_M_theory/arXiv_hep-th_0607116_magnon_M_theory.pdf) ([files](strings/arXiv_hep-th_0607116_magnon_M_theory)) | a membrane with the dispersion relation of a giant magnon | the main result agrees; the energy-charge relation in the appendix has the wrong sign and coefficient, and the second solution there is not a solution |
| [hep-th/0612175](strings/arXiv_hep-th_0612175_two_spin_membranes/arXiv_hep-th_0612175_two_spin_membranes.pdf) ([files](strings/arXiv_hep-th_0612175_two_spin_membranes)) | membranes with two-spin magnon-like relations | everything agrees |
| [hep-th/9711136](strings/arXiv_hep-th_9711136_null_string_dimension/arXiv_hep-th_9711136_null_string_dimension.pdf) ([files](strings/arXiv_hep-th_9711136_null_string_dimension)) | tensionless branes and the critical dimension of the null string | the critical dimension and its absence for branes are confirmed; the signs of the central terms need the other vacuum |
| [hep-th/9806134](strings/arXiv_hep-th_9806134_superbranes_BRST/arXiv_hep-th_9806134_superbranes_BRST.pdf) ([files](strings/arXiv_hep-th_9806134_superbranes_BRST)) | constraints and BRST charge of tensionless superbranes | the charge is of first rank, after one product of σ-matrices is corrected |
| [hep-th/9901153](strings/arXiv_hep-th_9901153_superbranes_action/arXiv_hep-th_9901153_superbranes_action.pdf) ([files](strings/arXiv_hep-th_9901153_superbranes_action)) | action, κ-symmetry and solutions of tensionless superbranes | everything agrees |
| [hep-th/9901160](strings/arXiv_hep-th_9901160_chiral_superbranes/arXiv_hep-th_9901160_chiral_superbranes.pdf) ([files](strings/arXiv_hep-th_9901160_chiral_superbranes)) | tensionless superbranes with several supersymmetries | the action and the solutions agree; the BRST charge needs the same correction as for one supersymmetry |
| [hep-th/0211181](strings/arXiv_hep-th_0211181_probe_branes/arXiv_hep-th_0211181_probe_branes.pdf) ([files](strings/arXiv_hep-th_0211181_probe_branes)) | probe p-branes and D-branes in general backgrounds | all results for p-branes agree; the D-brane action without a square root needs another determinant |
| [hep-th/0206253](strings/arXiv_hep-th_0206253_mirage_branes/arXiv_hep-th_0206253_mirage_branes.pdf) ([files](strings/arXiv_hep-th_0206253_mirage_branes)) | probe branes and mirage cosmology | the same: right for p-branes, one determinant to correct for D-branes |
| [hep-th/0011032](strings/arXiv_hep-th_0011032_null_branes_review/arXiv_hep-th_0011032_null_branes_review.pdf) ([files](strings/arXiv_hep-th_0011032_null_branes_review)) | the review of null p-branes | Sections 4 to 6 as in the earlier papers; in the review of other work, 18 formulas to correct, conclusions unchanged |
| [1507.06762](strings/arXiv_1507.06762_thesis/arXiv_1507.06762_thesis.pdf) ([files](strings/arXiv_1507.06762_thesis)) | the thesis on p-branes, AdS/CFT and correlation functions | the formulas of 30 papers with the same mistakes; one is corrected, and this does not fit a formula next to it |
| [hep-th/9904208](strings/arXiv_hep-th_9904208_null_branes_curved/arXiv_hep-th_9904208_null_branes_curved.pdf) ([files](strings/arXiv_hep-th_9904208_null_branes_curved)) | null branes in curved backgrounds, with five examples | the theory and the first integrals agree; one relative sign is corrected, and a constant angle must have a special value |
| [hep-th/9909092](strings/arXiv_hep-th_9909092_demianski_newman/arXiv_hep-th_9909092_demianski_newman.pdf) ([files](strings/arXiv_hep-th_9909092_demianski_newman)) | null strings and membranes in the Demianski-Newman metric | the first integrals agree; a term of the metric and one relative sign are corrected |
| [hep-th/9911210](strings/arXiv_hep-th_9911210_null_branes_strings/arXiv_hep-th_9911210_null_branes_strings.pdf) ([files](strings/arXiv_hep-th_9911210_null_branes_strings)) | null branes in string theory backgrounds | the general solution agrees; a sign for one case and the constant in the time of a 5-brane solution are corrected |
| [0704.3082](strings/arXiv_0704.3082_Neumann_Rosochatius/arXiv_0704.3082_Neumann_Rosochatius.pdf) ([files](strings/arXiv_0704.3082_Neumann_Rosochatius)) | Neumann and Neumann-Rosochatius systems from membranes on AdS₄ × S⁷ | everything agrees except one general Lagrangian, which lacks the time derivatives |
| [0706.1443](strings/arXiv_0706.1443_spin_chain_membrane/arXiv_0706.1443_spin_chain_membrane.pdf) ([files](strings/arXiv_0706.1443_spin_chain_membrane)) | the SU(2) spin chain from a membrane on AdS₄ × S⁷ | everything agrees except a time derivative in one formula |
| [0708.0325](strings/arXiv_0708.0325_membrane_spikes/arXiv_0708.0325_membrane_spikes.pdf) ([files](strings/arXiv_0708.0325_membrane_spikes)) | membranes that behave like single spikes and giant magnons | the dispersion relations agree; factors are missing in the review of strings and in the summary |
| [0711.1524](strings/arXiv_0711.1524_integrable_membranes/arXiv_0711.1524_integrable_membranes.pdf) ([files](strings/arXiv_0711.1524_integrable_membranes)) | Neumann-Rosochatius system and SU(2) spin chain from membranes | everything agrees |
| [0806.1085](strings/arXiv_0806.1085_single_spike/arXiv_0806.1085_single_spike.pdf) ([files](strings/arXiv_0806.1085_single_spike)) | finite-size single spikes and giant magnons on R × S³ | the dispersion relations agree; the phases have a factor 2 too much and mixed sign conventions; a square is missing in the energy of the magnon |
| [0807.0566](strings/arXiv_0807.0566_membranes_S7/arXiv_0807.0566_membranes_S7.pdf) ([files](strings/arXiv_0807.0566_membranes_S7)) | finite-size membranes on AdS₄ × S⁷ | the dispersion relations agree; four expansion coefficients of the magnon are replaced; a factor 2 in the phases |
| [0807.3134](strings/arXiv_0807.3134_strings_CP3/arXiv_0807.3134_strings_CP3.pdf) ([files](strings/arXiv_0807.3134_strings_CP3)) | giant magnons and single spikes on R × CP³ | the dispersion relations agree; a factor 2 in the energy of the magnon and in the phase |
| [0810.2079](strings/arXiv_0810.2079_magnon_CP3/arXiv_0810.2079_magnon_CP3.pdf) ([files](strings/arXiv_0810.2079_magnon_CP3)) | dispersion relation of dyonic giant magnons, AdS₄ × CP³ | the string result agrees; a factor 2 in the energy (2.15); numerical factors and the length in the Lüscher forms on p. 11 |
| [0810.2171](strings/arXiv_0810.2171_membranes_level_k/arXiv_0810.2171_membranes_level_k.pdf) ([files](strings/arXiv_0810.2171_membranes_level_k)) | membranes on AdS₄ × S⁷/Z_k | the dispersion relations agree; a factor 2 in the phases |
| [1005.2508](strings/arXiv_1005.2508_magnon_twisted/arXiv_1005.2508_magnon_twisted.pdf) ([files](strings/arXiv_1005.2508_magnon_twisted)) | dispersion relation of dyonic giant magnons, TsT-transformed AdS₅ × S⁵ | agrees; the constant Λ is 1/2; three misprints corrected |
| [1010.5465](strings/arXiv_1010.5465_close_to_magnons/arXiv_1010.5465_close_to_magnons.pdf) ([files](strings/arXiv_1010.5465_close_to_magnons)) | finite-size strings on R × S³ to the subleading order | the leading correction agrees; the subleading one (5.3) is replaced, and agrees with Arutyunov, Frolov and Zamaklar for the ordinary giant magnon |
| [1105.3084](strings/arXiv_1105.3084_magnon_dilaton/arXiv_1105.3084_magnon_dilaton.pdf) ([files](strings/arXiv_1105.3084_magnon_dilaton)) | finite-size giant magnons and the dilaton, AdS₅ × S⁵ | agrees; one sign corrected in (3.6); the relation to the dimension also holds for dyonic magnons at finite size |
| [1106.3686](strings/arXiv_1106.3686_magnon_CP3_gamma/arXiv_1106.3686_magnon_CP3_gamma.pdf) ([files](strings/arXiv_1106.3686_magnon_CP3_gamma)) | dispersion relation of dyonic giant magnons, γ-deformed AdS₄ × CP³ | agrees; one factor in (3.4) |
| [1106.5656](strings/arXiv_1106.5656_magnon_LM/arXiv_1106.5656_magnon_LM.pdf) ([files](strings/arXiv_1106.5656_magnon_LM)) | finite-size giant magnons and the dilaton, Lunin-Maldacena background | agrees; one square root removed from (2.12) |
| [1107.2645](strings/arXiv_1107.2645_magnon_momentum/arXiv_1107.2645_magnon_momentum.pdf) ([files](strings/arXiv_1107.2645_magnon_momentum)) | dilatons and primary scalars of momentum j | agrees; an exact form for the primary scalar with j = 1 is added |
| [1108.3812](strings/arXiv_1108.3812_magnon_levels/arXiv_1108.3812_magnon_levels.pdf) ([files](strings/arXiv_1108.3812_magnon_levels)) | singlet scalars on higher string levels | agrees |
| [1204.1322](strings/arXiv_1204.1322_three_point_AdS3/arXiv_1204.1322_three_point_AdS3.pdf) ([files](strings/arXiv_1204.1322_three_point_AdS3)) | 3-point function in Euclidean AdS₃ from the KZ equation | the solutions, the action and the constant agree; four side formulas are corrected |
| [1212.3485](strings/arXiv_1212.3485_magnon_finite_size/arXiv_1212.3485_magnon_finite_size.pdf) ([files](strings/arXiv_1212.3485_magnon_finite_size)) | leading finite-size corrections, AdS₅ × S⁵ | agrees for primary scalars and dilatons, with one coefficient corrected; the coefficients for ten string levels are corrected and proved |
| [1304.2139](strings/arXiv_1304.2139_magnon_TsT_finite_size/arXiv_1304.2139_magnon_TsT_finite_size.pdf) ([files](strings/arXiv_1304.2139_magnon_TsT_finite_size)) | leading finite-size corrections, TsT-deformed | primary scalars agree; the dilaton formula, five string levels, (A.3) and (A.4) are corrected |
| [1404.7644](strings/arXiv_1404.7644_AdS3_S3_T4/arXiv_1404.7644_AdS3_S3_T4.pdf) ([files](strings/arXiv_1404.7644_AdS3_S3_T4)) | strings and dyonic giant magnons in AdS₃ × S³ × T⁴ with NS-NS flux | the dispersion relation agrees; five misprints, and the contribution of T⁴ is added to a Virasoro constraint |
| [1406.0628](strings/arXiv_1406.0628_magnon_eta/arXiv_1406.0628_magnon_eta.pdf) ([files](strings/arXiv_1406.0628_magnon_eta)) | finite-size giant magnons, η-deformed AdS₅ × S⁵ | agrees |
| [1412.6668](strings/arXiv_1412.6668_eta_dilaton/arXiv_1412.6668_eta_dilaton.pdf) ([files](strings/arXiv_1412.6668_eta_dilaton)) | the dilaton, η-deformed | agrees; the sign of the momentum in (2.17) |
| [1502.00610](strings/arXiv_1502.00610_eta_structure_constants/arXiv_1502.00610_eta_structure_constants.pdf) ([files](strings/arXiv_1502.00610_eta_structure_constants)) | dilatons, primary scalars and string levels, η-deformed | agrees; the undeformed limit of the primary scalar is corrected |
| [1601.00127](strings/arXiv_1601.00127_eta_finite_size/arXiv_1601.00127_eta_finite_size.pdf) ([files](strings/arXiv_1601.00127_eta_finite_size)) | leading finite-size corrections, η-deformed | the dilaton agrees, with a factor 4 removed for j = 1; a term counted twice in the primary scalar |
| [1611.00041](strings/arXiv_1611.00041_AdS3_S3_S3_S1/arXiv_1611.00041_AdS3_S3_S3_S1.pdf) ([files](strings/arXiv_1611.00041_AdS3_S3_S3_S1)) | strings in AdS₃ × S³ × S³ × S¹ with a B-field | AdS₃ agrees; seven formulas corrected; the B-field has a misprint taken from the literature, and with the right one the solutions are elliptic |
| [1711.09252](strings/arXiv_1711.09252_magnon_Schrodinger/arXiv_1711.09252_magnon_Schrodinger.pdf) ([files](strings/arXiv_1711.09252_magnon_Schrodinger)) | giant magnon-like string in Sch₅ × S⁵ | agrees at infinite size and for β = 0; for β ≠ 0 the leading finite-size correction is a power of 1/J, not exponential |
| [1712.04816](strings/arXiv_1712.04816_HHL/arXiv_1712.04816_HHL.pdf) ([files](strings/arXiv_1712.04816_HHL)) | structure constants of giant magnons in AdS₄ × CP³ | the dilaton formulas agree; primary scalars, CP¹ singlets, five finite-size expansions and three appendix coefficients need corrections, given there; Lean 4 certificates |

## Studies

A study compares several papers on one subject. Everything that belongs to it is in one folder.

| study | subject | what was found |
| --- | --- | --- |
| [AdS3_S3_S3_S1_mixed_flux](studies/AdS3_S3_S3_S1_mixed_flux/AdS3_S3_S3_S1_mixed_flux.pdf) ([files](studies/AdS3_S3_S3_S1_mixed_flux)) | strings in AdS₃ × S³ × S³ × S¹ with mixed flux: 1611.00041 and seven other papers | with the corrected B-field all papers give the same giant magnon, with the printed one there is none; corrections to 2209.07379 and 1405.6087; the finite-size correction on S³ × S³ |
| [spiky_strings_AdS3_S3_S3_S1](studies/spiky_strings_AdS3_S3_S3_S1/spiky_strings_AdS3_S3_S3_S1.pdf) ([files](studies/spiky_strings_AdS3_S3_S3_S1)) | spiky strings on S³ × S¹ with NS-NS flux: a new solution in place of section 4 of 2209.07379 | winding on S¹ rounds the spikes, momentum does not; the flux does not change the shape of a string; eleven closed strings |

## Build them

```sh
rebar3 compile
RSE_EBIN=/path/to/research_swarm_eagents/_build/default/lib/rse/ebin escript docs/reports/build.escript        # or with a report's name
```

The sources are the `.src` files. Tables are not typed in where a source for them exists: the builder recomputes the lowest-order values,
and takes the others from `sanc/data` (output of `comparison/ee/hard.escript` and `qed.escript`) and from the README files in [`comparison`](../../comparison).
`catalog.json` lists the reports in the form that the research swarm reads as its owner's own work (`OWN_CATALOG`).
