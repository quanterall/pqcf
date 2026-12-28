# The papers of P. Bozhilov, recalculated

Each formula is read from the paper's LaTeX source and compared with a calculation that does not use it: the worldsheet
integral, the conserved charges, or the exact value at a small ε. The integrals and formulas are computed in Rust (`pq_mpk`)
at 400 bits. Each paper has its own folder in [docs/reports/strings](../../docs/reports/strings/README.md), with the report, the formulas
that are compared, the output and the commands. Here are the programs, which serve several papers.

```sh
docker build -t pqcf-dev . && sh comparison/bozhilov/run.sh > out.txt               # all papers, about five minutes after the build
sh comparison/bozhilov/run.sh 1212.3485                                             # one paper
rebar3 compile && escript comparison/bozhilov/check.escript 1212.3485               # without Docker; needs Rust
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh magnon_algebra.lean magnon_primary1.lean magnon_levels.lean magnon_eta.lean magnon_dispersion.lean string_reductions.lean magnon_spikes.lean membranes.lean spin_chains.lean g2_branes.lean m2_branes.lean wzw_strings.lean bfield_strings.lean duality_strings.lean open_strings.lean null_branes.lean superbranes.lean probe_branes.lean review_branes.lean thesis.lean
```

| paper | comparisons | agree as printed | corrected |
| --- | --- | --- | --- |
| [1105.3084](https://arxiv.org/abs/1105.3084) | 43 | 42 | a sign in (3.6) |
| [1106.5656](https://arxiv.org/abs/1106.5656) | 16 | 15 | a square root in (2.12) |
| [1107.2645](https://arxiv.org/abs/1107.2645) | 23 | 23 | none; one new closed form |
| [1108.3812](https://arxiv.org/abs/1108.3812) | 21 | 21 | none |
| [1212.3485](https://arxiv.org/abs/1212.3485) | 59 | 37 | a coefficient for the dilaton with j = 1; the ε terms of (3.14) |
| [1304.2139](https://arxiv.org/abs/1304.2139) | 51 | 32 | the dilaton formula after (3.18); the ε terms for five string levels; (A.3); a bracket in (A.4) |
| [1406.0628](https://arxiv.org/abs/1406.0628) | 28 | 28 | none |
| [1412.6668](https://arxiv.org/abs/1412.6668) | 25 | 24 | the sign of p in (2.17) |
| [1502.00610](https://arxiv.org/abs/1502.00610) | 31 | 28 | the undeformed limit of the primary scalar, p. 8 |
| [1601.00127](https://arxiv.org/abs/1601.00127) | 61 | 51 | a factor 4 in (3.11); the terms with f in (4.3) and (4.4), counted twice; a new form for j = 2 |
| [0810.2079](https://arxiv.org/abs/0810.2079) | 16 | 11 | a factor 2 in the energy (2.15); factors and exponents of the Lüscher forms, p. 11 |
| [1005.2508](https://arxiv.org/abs/1005.2508) | 36 | 30 | u²j² in the cubic, p. 6; a factor 2 in δ, (4.1) and (4.5); sin³p in App. A |
| [1106.3686](https://arxiv.org/abs/1106.3686) | 47 | 45 | the prefactor of χp₁ in (3.4) |
| [1711.09252](https://arxiv.org/abs/1711.09252) | 27 | 23 | a factor 2 in (3.8); the finite-size correction (4.20) for β ≠ 0 |
| [1010.5465](https://arxiv.org/abs/1010.5465) | 154 | 138 | the subleading correction (5.3); terms ε² log²ε and ε² log³ε in App. A |
| [1404.7644](https://arxiv.org/abs/1404.7644) | 67 | 60 | a factor 2 in (4.9), (4.10); u₁ in (4.22); a sum of roots in (A.4); (A.16); T⁴ in the Virasoro constraint (A.23) |
| [1611.00041](https://arxiv.org/abs/1611.00041) | 36 | 27 | the B-field (2.7); U₄ in (4.7); (5.2); (5.9); (5.10); a₄, a₆, a₇ in the appendix |
| [0806.1085](https://arxiv.org/abs/0806.1085) | 136 | 126 | a factor 2 in f₁, f₂; the sign of the argument of Π and the prefactor for one spin; ω₁² in ℰ − 𝒥 |
| [0807.3134](https://arxiv.org/abs/0807.3134) | 37 | 32 | a factor 2 in the energy of the magnon and in f₁; κ/2 for κ in (A.5) |
| [0810.2171](https://arxiv.org/abs/0810.2171) | 41 | 37 | a factor 2 in μ₁, μ₂ |
| [0807.0566](https://arxiv.org/abs/0807.0566) | 114 | 98 | v₁, v₂, u₁, u₂ of the magnon; a factor 2 in μ₁, μ₂; the signs of K₁₁ and of n |
| [hep-th/0607116](https://arxiv.org/abs/hep-th/0607116) | 56 | 39 | a factor 2 in the charges (A.9), (A.10); the relation (A.11); the solutions of App. A.2 do not satisfy r₁² − r₂² = 1 |
| [hep-th/0612175](https://arxiv.org/abs/hep-th/0612175) | 19 | 19 | none |
| [0704.3082](https://arxiv.org/abs/0704.3082) | 35 | 34 | the terms with time derivatives in (3.26) |
| [0708.0325](https://arxiv.org/abs/0708.0325) | 33 | 28 | a square root in ū; the prefactor of an arccos; 1/cos γ in J₁; √(1 − a²) in two formulas of Section 4 |
| [0706.1443](https://arxiv.org/abs/0706.1443) | 47 | 46 | ∂/∂t for ∂/∂τ in (2.8) |
| [0711.1524](https://arxiv.org/abs/0711.1524) | 15 | 15 | none |
| [hep-th/0511253](https://arxiv.org/abs/hep-th/0511253) | 181 | 152 | the fifth and sixth membrane are not solutions; the energy-charge relations (4.34) and (4.40)–(4.43); limits of the eighth membrane; the prefactor in (2.5); a factor 2 between momenta and (3.14) |
| [hep-th/0605157](https://arxiv.org/abs/hep-th/0605157) | 128 | 101 | the constant angles are not free; 2³·3 for 2³/3⁵ in (5.8), (5.22); the next term (4.31); a square in (4.21); a sign in v₊, v₋; r₁ of the fourth D2-brane |
| [hep-th/0507149](https://arxiv.org/abs/hep-th/0507149) | 57 | 51 | a sign in (2.20); the moduli of two solutions; a factor 2 and an incomplete integral in the energy of the general solution |
| [hep-th/0309215](https://arxiv.org/abs/hep-th/0309215) | 103 | 98 | a sign in (3.24); 1/(2π)² with E in three relations; the energy in linear gauges is not constant |
| [1204.1322](https://arxiv.org/abs/1204.1322) | 53 | 49 | a term with log b in (2.12); an inverse factor in (2.10); the sign of the off-diagonal components in (3.19) |
| [hep-th/0008006](https://arxiv.org/abs/hep-th/0008006) | 44 | 38 | a factor 2 in the first constraint; a term for two isometries; a sign in the example for T = 0; the momenta of the reduced Lagrangian are not conserved |
| [hep-th/0103154](https://arxiv.org/abs/hep-th/0103154) | 134 | 118 | as in hep-th/0008006; a power in t(τ); the sign of a series; the B field of a fundamental string and a limit in it; a sign for the D-string in AdS₅; fixed angles must be π/2, and a D-string moving in θ cannot stay at fixed r |
| [hep-th/0503026](https://arxiv.org/abs/hep-th/0503026) | 132 | 130 | the sign of the term with H in one equation of motion |
| [hep-th/0307113](https://arxiv.org/abs/hep-th/0307113) | 88 | 83 | the sign of the term with H in one equation of motion; the energy in a tensionless limit; E is not constant for t = τ |
| [hep-th/0308087](https://arxiv.org/abs/hep-th/0308087) | 161 | 153 | AdS₅ black hole: a factor in E, S₁, S₂ and in Λ₀⁴; constants of the motion in AdS₅ × S⁵ that are not constant |
| [hep-th/0111103](https://arxiv.org/abs/hep-th/0111103) | 96 | 90 | the sign of one chiral derivative in an example; the boundary conditions hold for g(μa) = 0 |
| [hep-th/0312093](https://arxiv.org/abs/hep-th/0312093) | 131 | 116 | the same, and the effective 2-form is not antisymmetric, which changes the new Lagrangian and its equations |
| [hep-th/9904208](https://arxiv.org/abs/hep-th/9904208) | 95 | 84 | the sign of x⁰ and x³ relative to τ in (28) and four examples; a constant θ is possible only for special angles |
| [hep-th/9909092](https://arxiv.org/abs/hep-th/9909092) | 37 | 33 | l² for l in the metric (9); the sign of t and φ relative to τ in (13); a constant θ as in hep-th/9904208 |
| [hep-th/9911210](https://arxiv.org/abs/hep-th/9911210) | 40 | 36 | a sign in (25) for h < 0; the constant in τ of the 5-brane (27); the exponential for y(α) needs matrices that commute |
| [hep-th/0108162](https://arxiv.org/abs/hep-th/0108162) | 74 | 68 | the position of an index in the equation of motion of the string; a factor 2 in its first constraint; the sign of a Kasner series; a constant θ as in hep-th/9904208 |
| [hep-th/9711136](https://arxiv.org/abs/hep-th/9711136) | 58 | 54 | the signs of the central terms and of β for the vacuum as printed; the algebra (12) for more than one supersymmetry |
| [hep-th/9806134](https://arxiv.org/abs/hep-th/9806134) | 70 | 61 | σᵃσᵇ for σᵃᵇ in one bracket, in Ω and in two ghost parts; two signs that do not fit the Appendix |
| [hep-th/9901153](https://arxiv.org/abs/hep-th/9901153) | 39 | 39 | none |
| [hep-th/9901160](https://arxiv.org/abs/hep-th/9901160) | 104 | 95 | as in hep-th/9806134 |
| [hep-th/0211181](https://arxiv.org/abs/hep-th/0211181) | 116 | 112 | D-brane action: det(Gᵢⱼ + 𝓕ᵢⱼ) for det Gᵢⱼ (2.12), and in all formulas that follow; the sign of the term with κ and b in the energy and potential of the linear gauge |
| [hep-th/0206253](https://arxiv.org/abs/hep-th/0206253) | 45 | 43 | the same determinant |
| [hep-th/0011032](https://arxiv.org/abs/hep-th/0011032) | 323 | 282 | the review: Sections 4 to 6 as in hep-th/9711136, 9904208, 9901160; in Section 3 the conformal boost, the auxiliary metric, one BRST term, the scale factor, the membrane in a tensor field |
| [1507.06762](https://arxiv.org/abs/1507.06762) | 975 | 854 | the thesis: the formulas of 30 of the papers above, with the same differences; ½ in (4.5) of 1005.2508 is corrected, but A₂₁ then needs Λ = 1/2 |

- `check.escript` runs the program of each family of papers: `hhl_ads5.erl` for the first six, `eta_magnons.erl` for the next four,
  `magnons_fs.erl` for the four after them, `nr_strings.erl` for the three after them, `magnons_spikes.erl` for the four after them, `membranes.erl` for the four after them, `chains.erl` for the two after them, `g2_branes.erl` for the two after them, `m2_branes.erl` for the two after them, `wzw.erl` for 1204.1322, `probe_strings.erl` for hep-th/0008006, `strings_d.erl` for hep-th/0103154, `strings_b.erl` for hep-th/0503026, `duality.erl` for hep-th/0307113 and hep-th/0308087, `open_strings.erl` for hep-th/0111103 and hep-th/0312093, `null_branes.erl` for the four after them, `nullquant.erl` for hep-th/9711136 and `superbranes.erl` for the three after it, both with the exact algebra of `superalg.erl` (`pq_grass`), `probe_branes.erl` for the last two, `review_branes.erl` for hep-th/0011032 (it also runs `nullquant.erl`, `null_branes.erl` and `superbranes.erl` on the formulas of the review), `thesis.erl` for 1507.06762 (it runs the programs of 30 papers on the formulas of the thesis; `thesis_rows.config` lists the comparisons that concern the thesis, and `thesis_rows.escript` finds them); `bz.erl` has the shared parts.
- `formulas.config` in the folder of a paper: the formulas, as LaTeX and as `pq_mpk` trees. `extract.py` makes them from the sources with `rules/`,
  which names the place of each formula and the small changes made to read it; `einstein.py` writes out sums over repeated indices. `labels.config` has the printed equation numbers.
- `results.txt` in the folder of a paper: the output. `results/lean.txt`, here: lean-check's verdicts.
- `tools/levels_lean.py` writes `magnon_levels.lean`; `tools/folders.py` writes the README of each paper's folder and their index.

`pq_mpk` gives numbers, and `pq_grass` exact values for fixed fields; both are not proofs. What the certificates prove is written at the head of each file.
