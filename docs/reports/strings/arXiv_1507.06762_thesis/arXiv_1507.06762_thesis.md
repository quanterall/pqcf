# The thesis “P-Branes Dynamics, AdS/CFT and Correlation Functions”, recalculated and checked with Lean 4: the formulas of arXiv:1507.06762

Quanterall · 2026-12-28  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the formulas of the thesis of Bozhilov [1], which collects the results of 30 papers. Of its 1001 displayed equations, 947 stand word for word in the papers. For 811 formulas read from the thesis, we make 975 comparisons with reference values computed in PQCF: 854 agree as printed. For 101 of the other 121, a corrected form agrees. The differences are those of the papers, and the thesis repeats them. Many angles that are kept constant are not free, and one example, a D-string at a fixed radius of AdS₅, is not a solution. One misprint is corrected in the thesis: a factor 1/2 in the relation between the angles of a magnon in a TsT-transformed background. But the new form requires another value of a constant than a formula next to it. This is the only new difference. The step and the conditions for fixed coordinates are proved in Lean 4.

**Keywords:** p-branes, D-branes, AdS/CFT correspondence, giant magnons, finite-size corrections, three-point functions, G₂ holonomy, PQCF, Rust, Lean 4, reproduction

## 1. Introduction

The thesis [1] collects the work of its author on p-branes, on the AdS/CFT correspondence [2] [3] [4], and on correlation functions. Its results are those of 30 papers, listed at its beginning. Most sections repeat the text and the formulas of these papers:

- **Section 2** treats p-branes and D-branes in general backgrounds, with and without tension.
- **Section 3** treats strings and membranes on AdS spaces and on manifolds of G₂ holonomy. Many solutions are giant magnons [5] with their finite-size corrections [6].
- **Section 4** treats three-point functions of two giant magnons and one light operator, a method that began with [7], also for deformed backgrounds.

We have separate reports on all 30 papers. So the question here is a different one: which formulas of the papers does the thesis print, which of the known mistakes does it still contain, and does it have new ones?

## 2. What is compared

A program compared the text of the thesis with the text of the papers, without spaces, labels and brackets for grouping. Of the 1001 displayed equations between \bea and \eea, 947 stand word for word in one of the papers. The other 54 differ in names, normalisation or arrangement.

- **Compared**: 811 formulas of the thesis. 807 of them have the same LaTeX as in a paper, some after a change of names, for example ε for a. The other four belong to three equations that are printed differently: the equation (4.5) of [8], its coefficient A₂₁, and the primary scalar of [9].
- **The papers** are, in the order of the thesis: [10], [11], [12], [13], [14], [15], [16], [17], [18], [19], [20], [21], [22], [23], [24], [25], [26], [27], [8], [28], [29], [30], [9], [31], [32], [33], [34], [35], [36], [37].
- **Not compared**: the introduction in Section 1; definitions and embeddings; intermediate steps; formulas that our reports on the papers also leave out; and results of the 30 papers that the thesis does not repeat.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the paper’s reduced formulas. For each paper, the program of our earlier report runs again. It takes the formulas from the thesis wherever the thesis prints them. The reference values are computed from the actions, the metrics and the integrals, as described in those reports.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [38]. It evaluates the integrands and the printed formulas, with the elliptic and hypergeometric functions, at arbitrary precision. Erlang only organises the work.

**The choice of comparisons.** Each program also makes comparisons that do not concern the thesis. To find those that do, every formula of the thesis was changed by a small relative amount, a different one for each formula. A comparison is kept if its result changes. Then all other formulas were changed. A comparison that also depends on them is left out. With 41 rows added by hand, there are 975 comparisons. The 41 are formulas or conditions that the programs contain themselves: five for the Lüscher term, one for a polynomial in the D2-brane solution, and 35 for the equations of motion of coordinates that are kept fixed.

**Lean 4** [39] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [40] and were checked with lean-check [41].

## 4. Results

854 of the 975 comparisons agree with the thesis as printed. For 101 of the other 121, a corrected form agrees. The last 20 are the Ricci tensor for the metric of no. 1, 18 equations of motion of coordinates that are kept fixed, and one ratio of terms in (4.40) of no. 9, where the corrected relation is tested in the next rows.

- **Section 2**: 151 of 171 agree.
- **Section 3**: 548 of 622.
- **Section 4**: 155 of 182.

**The papers in the numbering of the thesis, with the comparisons made for its formulas.**

| no. | paper | subject | compared | agree | section |
|---|---|---|---|---|---|
| 1 | hep-th/9909092 | null branes in the Demianski-Newman background | 8 | 4 | 2 |
| 2 | hep-th/9911210 | null branes in curved backgrounds | 9 | 8 | 2 |
| 3 | hep-th/0103154 | strings and D-strings | 42 | 31 | 2 |
| 4 | hep-th/0211181 | probe p-branes and Dp-branes | 112 | 108 | 2 |
| 5 | hep-th/0307113 | string and brane solutions | 2 | 2 | 3 |
| 6 | hep-th/0308087 | membranes, general gauges | 2 | 2 | 3 |
| 7 | hep-th/0309215 | M2-branes on AdS₇ × S⁴ | 14 | 13 | 3 |
| 8 | hep-th/0507149 | membrane solutions | 11 | 8 | 3 |
| 9 | hep-th/0511253 | membranes on G₂ manifolds | 114 | 97 | 3 |
| 10 | hep-th/0605157 | strings and D2-branes on G₂ manifolds | 81 | 56 | 3 |
| 11 | hep-th/0612175 | membrane magnons on AdS₄ × S⁷ | 14 | 14 | 3 |
| 12 | 0704.3082 | membranes as an integrable system | 9 | 9 | 3 |
| 13 | 0706.1443 | membranes and spin chains | 3 | 3 | 3 |
| 14 | 0711.1524 | the SU(3) spin chain | 15 | 15 | 3 |
| 15 | 0806.1085 | giant magnons and single spikes | 94 | 87 | 3 |
| 16 | 0807.0566 | the same with two spins | 46 | 46 | 3 |
| 17 | 0810.2171 | membranes and Chern-Simons level k | 38 | 34 | 3 |
| 18 | 0810.2079 | magnons on CP³ | 16 | 11 | 3 |
| 19 | 1005.2508 | magnons with a TsT deformation | 23 | 20 | 3 |
| 20 | 1105.3084 | correlators with the dilaton | 41 | 40 | 4 |
| 21 | 1106.5656 | the same, deformed | 10 | 9 | 4 |
| 22 | 1106.3686 | magnons on deformed CP³ | 47 | 45 | 3 |
| 23 | 1107.2645 | more correlators | 16 | 16 | 4 |
| 24 | 1108.3812 | higher string levels | 19 | 19 | 4 |
| 25 | 1212.3485 | leading finite-size effects | 16 | 14 | 4 |
| 26 | 1304.2139 | the same, deformed | 39 | 20 | 4 |
| 27 | 1404.7644 | strings on AdS₃ × S³ × T⁴ | 67 | 60 | 3 |
| 28 | 1406.0628 | η-deformed magnons | 26 | 26 | 3 |
| 29 | 1412.6668 | the dilaton, η-deformed | 22 | 21 | 4 |
| 30 | 1502.00610 | more η-deformed correlators | 19 | 16 | 4 |

Papers without a difference: no. 5, no. 6, no. 11 to no. 14, no. 16, no. 23, no. 24 and no. 28. For some of them, only a few formulas are repeated in the thesis. The section is where most of the paper appears.

## 5. The mistakes that remain

All differences except one are in the papers too, and the thesis repeats them unchanged. Our reports on the papers explain each of them. The conditions for fixed coordinates in no. 3 and no. 10 were found during this work and are in the two reports. The tables count a mistake once, also if it causes several differences.

**Section 2. The place is the number of the paper in Table 1, and the equation there.**

| place | printed in the thesis | correct |
|---|---|---|
| no. 1 (9) | Mr + l in two components of the metric | Mr + l² |
| no. 1 (13) | sign of the integrals for t and φ | the opposite sign |
| no. 1 (13) | θ₀ is free | θ₀ is fixed by the equation of motion of θ |
| no. 2 (27) | constant terms of τ(r) for the 5-brane | such that τ = τ₀ at r = r₀ |
| no. 3 Kasner, T = 0 | sign of the first term in the bracket of I | the opposite sign |
| no. 3 Kasner, q₁ > q₂ | a minus sign in front of the sum | a plus sign |
| no. 3 string field, T → 0 | the limit J⁰ | exp(φ₀/2) J⁰ |
| no. 3 D-string in AdS₅ | sign of X⁰(θ) | the opposite sign |
| no. 3 field of a string; AdS₅, r varies | constant angles are free | they must be π/2 |
| no. 3 AdS₅, θ varies | r = r₀ is constant | not a solution, see below |
| no. 4 (2.12), (3.18) | det G(ij) in the D-brane action | det (G(ij) + F(ij)), with the total field F |
| no. 4 linear gauge | sign of the term with κ and b in the energy and the potential | the opposite sign |

**Section 3.**

| place | printed in the thesis | correct |
|---|---|---|
| no. 7 (3.24) | + 2(p₂² + p₃²)/sinh²ρ in F₁ | − 2(p₂² + p₃²)/sinh²ρ |
| no. 8 null membrane | J²-term in the relation of E, S and J | divided by the area (2π)² |
| no. 8 α = α₀, two solutions | k² = 1 − q; the same k inside and outside sn | k² = q; modulus 1/q inside sn |
| no. 9 (4.9), no. 10 (5.4) | energy with the factor π²l₁₁² or π | twice this, for periods 2π |
| no. 9 limit of P₊, (4.34) | 2^(5/2)/9; coefficient 9/(2l²); next term with a minus sign | 8/9; 9/(4l²); next term positive, with (3π²T₂l₁₁³Λ₁⁻)^(2/3) |
| no. 9 (4.35) | limits of σ(r) | the forms in our report on that paper |
| no. 9 (4.40) to (4.43) | (3/l)², and a next term without a logarithm | (3/2l)², and a logarithm of P₊ |
| no. 9 (4.45), and the limit after it | Δr in the prefactor; F with four parameters b | Δr₁; F with b = (−1/2, −1/2, 1/2) |
| no. 10 all solutions | constant angles are free | special values only, see below |
| no. 10 (4.21) | (1 + Δr₁/3l) | (1 + Δr₁/3l)² |
| no. 10 polynomial for v₊, v₋ | linear term −2l | +2l; enters (5.10), (5.11) and two integrals |
| no. 10 after (5.7), (5.8), (5.22) | 2/3 in the energy; 2³/3⁵ in three relations | 2√3; 2³·3 |
| no. 15 S.4.2, no. 17 App. A.1 | phases with the factor 2β/α or 2β/Ã | β/α, β/Ã |
| no. 15 S.4.2 | n | −n |
| no. 15 App. A.2 | arctan in the phase of the infinite magnon | −arctan |
| no. 18 (2.15) | 2κ in the energy | κ |
| no. 18 Lüscher term | second form: 32g and 2g in the exponent; third form: L | 8g and 4g; L − Q |
| no. 19 (4.1) | 2κv in front of δ (κ with a tilde) | 4κv |
| no. 19 A₂₁ | Λ = 1 | Λ = 1/2, see below |
| no. 22 (3.4) | (1 − u₀²) in the prefactor of χp₁ | (1 − u₀²)² |
| no. 27 (4.9), (4.10) | factor 2/√(…) | 1/√(…) |
| no. 27 (4.22) | 1 − u₀² in u₁ | 1 − v₀² |
| no. 27 (A.4) | sum of the three roots | two signs and a power of α, see our report on it |
| no. 27 (A.16) | C(φ₁)/χp | C(φ₂)/χp |
| no. 27 (A.23) | C(r) + C(θ) = 0 | − Σ (C² + α²Λ²)/(α² − β²), summed over T⁴ |

**Section 4.**

| place | printed in the thesis | correct |
|---|---|---|
| no. 20 (3.6) | − v²W² in χpχm | + v²W² |
| no. 21 (2.12) | √(χp − χn) E(1 − ε) | (χp − χn) E(1 − ε) |
| no. 25 p. 12, dilaton, j = 1 | (8 − 16𝒥₂²) cos 2p | (8 − 6𝒥₂²) cos 2p |
| no. 26 p. 13, dilaton | 𝒥 cos Φ multiplies the whole bracket | 𝒥 belongs to the last term only |
| no. 26 string levels 1 to 5 | coefficients of ε | shorter ones, see our report on it |
| no. 26 (A.3) | a term with ε² | 0 exactly |
| no. 26 (A.4) | a bracket closes at the end of the formula | it closes after K(1 − ε) |
| no. 29 (2.17) | K − Π in p | Π − K |
| no. 30 p. 8, primary scalar | bracket and prefactor of the dilaton | those of the primary scalar |

**The effect.** The energy-charge relations of no. 9 and no. 10 for membranes and D2-branes change, and so do the coefficients at order ε for no. 25 and no. 26. The determinant in the action of no. 4 enters every later formula for D-branes with a gauge field. Many of the others are misprints that affect nothing else.

## 6. Coordinates that are kept fixed

In many solutions, one coordinate varies, some depend linearly on time, and others are constant. A constant coordinate has an equation of motion too, and it is not always satisfied.

- **Null branes, no. 1.** The angle θ₀ is not free.
- **Strings and D-strings, no. 3.** In the field of a fundamental string, and in AdS₅ with varying r, the fixed angles must be π/2.
- **The D-string in AdS₅ that moves in θ at fixed r₀, no. 3.** The equation of motion of r cannot be satisfied while θ changes. The example satisfies the constraints, but it is not a solution.
- **Strings and D2-branes on a G₂ manifold, no. 10.** The thesis treats the constant angles as free. With rotation in θ₁ and θ₂, only ψ₁⁰ = 0 or π is allowed. With rotation in θ₁ and φ₂, it is θ₂⁰ = π/2 and ψ₁⁰ = ±π/2. With rotation in φ₁ and φ₂, both θ⁰ are π/2, or both are 0 or π. The energy-charge relations with other angles are right as integrals but do not belong to solutions. Our report on that paper has a table of all cases.
- **Membranes on a G₂ manifold, no. 9.** The four embeddings that the thesis repeats solve all equations of motion.

## 7. One formula corrected, and one new difference

The finite-size magnon in the TsT-transformed background [8] has an angle Φ and a constant Λ. The paper relates them by

2π(n₂ − γ₃J₁) + ½ 𝒥₂ (𝒥₁ + √(𝒥₂² + 4s²)) sin p/(𝒥₂² + 4s⁴) = ΛΦ, s = sin(p/2).

In the thesis, the factor ½ is gone, and a remark says that Λ can be set to 1. With this, the relation is right. It is the only mistake of the papers, among the formulas repeated, that we found corrected. The same correction was announced in a footnote of [30].

But the thesis gives one more formula with Λ, the coefficient

A₂₁ = −Λ (1 − v₀² − ν₀²)^(3/2) sin Φ/(v₀(1 − ν₀²)).

The exact solution requires Λ = 1/2 here. With Λ = 1, the value is twice the right one, for both momenta we tested. So no single value of Λ satisfies both formulas.

The reason is the factor in the angle δ, equation (4.1) of the paper. It starts with 2κv, where κ has a tilde, and must start with 4κv. With the printed factor, the term with Φ in δ is ΛΦ for this A₂₁. With the right factor, it is 2ΛΦ. Since it must be Φ, Λ is 1/2. Lean proves these steps. The dispersion relation does not contain Λ and is right.

## 8. What Lean 4 certifies

**The theorems of thesis.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| lambda_phi | The printed A₂₁, put into the leading term of δ, gives ΛΦ |
| lambda_half | The exact δ has 2ΛΦ, and this is Φ only for Λ = 1/2 |
| chi_n1_tangent | The argument of the arctangent in δ is tan²(Φ/2) |
| undeformed_modulus | Without deformation, 1 − χm/χp is 1 − ε |
| appell_equal_arguments | F₁ with two equal arguments: the integrand is that of Gauss’s function |
| ads5_force | The radial force on a D-string in AdS₅ that moves in θ |
| ads5_radius | This force cannot vanish at two different values of θ |
| fixed_angle | A fixed angle on a sphere must have cos y = 0 |
| g2_coefficients | A² − B² = lr/3 for the G₂ metric |
| g2_fixed_angle | The equation of ψ₁ requires sin ψ₁ = 0 |

**What is assumed.** The integrals and expansions are computed in PQCF and not in Lean. For the formulas of the papers, the certificates of the earlier reports apply.

## 9. Limitations

- Agreement shows that a formula follows from the action, the metric or the integral it belongs to. Formulas that the thesis changes in a way our text search does not recognise are not compared.
- The comparison uses fixed parameters. For all others it is strong evidence, not a proof. What is proved for all parameters is listed in the section on Lean.
- The differences, where there are any, have not been discussed with the author.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 10. How to reproduce the results

### What you need

A Linux machine, x86_64 or aarch64, with git and Docker. The numbers need about 3 GB of disk and 4 GB of memory. The Lean certificates need about 12 GB more disk and 8 GB of memory. No Mathematica, Maple or Python is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
git clone https://github.com/quanterall/erlang-lean4.git
cd pqcf
ls comparison/bozhilov/thesis.erl examples/lean/certificates/thesis.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh 1507.06762 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_1507.06762_thesis/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: about two minutes here, of which one is the calculation. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary 1507.06762: 975 comparisons; printed form agrees in 854,
         differs in 121; of 101 corrected forms 101 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript 1507.06762
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| all parameters | those of the programs of the 30 papers, listed in the reports on them |
| list of papers and programs | papers/0 |
| chosen comparisons | thesis_rows.config; made again with escript comparison/bozhilov/thesis_rows.escript |
| size of the changes for the choice | relative, between 5e-8 and 1e-7: select/2 |
| magnon with Λ | p = 1.3 and 2.1: points/0 in magnons_fs.erl; thesis: Λ = 1 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W), in bz.erl |
| agreement | relative difference below 1e-30 for closed forms, 1e-6 for coefficients of ε: row and erow in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. In this file, each line starts with the number of the paper in Table 1. For example (shortened, from paper 18):

```sh
(2.15) E
       11.29424814 5.647124071 DIFFERS
       corrected 5.647124071 agrees
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  thesis.lean
```

The image takes 15 to 30 minutes to build the first time. The check takes one to two minutes. LEAN_CHECK_SRC is the folder of erlang-lean4; LEAN_CHECK_MEMORY (8g) is the memory limit. Every theorem must be reported as valid, and the last line must say that all certificates are valid. The script writes the verdicts to examples/lean/results/certificates-DATE.txt and overwrites a file of that name. Our output is in comparison/bozhilov/results/lean.txt.

A valid verdict means that Lean accepts the proof of the statement in the file. Whether the statement is the formula of the paper has to be judged by reading it; the comment before each theorem names its equation.

### Versions

**What our run used.**

| program | version |
|---|---|
| PQCF | the change that adds this report, with the kernel pq_mpk |
| Erlang/OTP, Rust | 27, 1.90.0 |
| erlang-lean4 | commit 43fd20e |
| Lean, Mathlib | 4.36.0, commit fc4f59e of Mathlib |
| machine | aarch64, 20 cores, of which at most 6 were used |

The program is in the folder comparison/bozhilov [42]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

## 11. Conclusion

The thesis is a faithful collection of the 30 papers. Of the 975 comparisons, 854 agree as printed, and the differences are those of the papers, with one exception. One known misprint is corrected, and this correction does not fit another formula next to it. Readers of the thesis should apply the corrections in the tables above.

## References

[1] P. Bozhilov. P-Branes Dynamics, AdS/CFT and Correlation Functions (2015). <https://arxiv.org/abs/1507.06762>

[2] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[3] S. S. Gubser, I. R. Klebanov, A. M. Polyakov. Gauge Theory Correlators from Non-Critical String Theory. Phys. Lett. B428, 105 (1998). <https://arxiv.org/abs/hep-th/9802109>

[4] E. Witten. Anti De Sitter Space And Holography. Adv. Theor. Math. Phys. 2, 253 (1998). <https://arxiv.org/abs/hep-th/9802150>

[5] D. M. Hofman, J. Maldacena. Giant Magnons. J. Phys. A39, 13095 (2006). <https://arxiv.org/abs/hep-th/0604135>

[6] G. Arutyunov, S. Frolov, M. Zamaklar. Finite-size Effects from Giant Magnons. Nucl. Phys. B778, 1 (2007). <https://arxiv.org/abs/hep-th/0606126>

[7] M. S. Costa, R. Monteiro, J. E. Santos, D. Zoakos. On three-point correlation functions in the gauge/gravity duality. JHEP 1011, 141 (2010). <https://arxiv.org/abs/1008.1070>

[8] C. Ahn, P. Bozhilov. Finite-Size Dyonic Giant Magnons in TsT-transformed AdS₅ × S⁵. JHEP 1007, 048 (2010). <https://arxiv.org/abs/1005.2508>

[9] P. Bozhilov. More three-point correlators of giant magnons with finite size. JHEP 1108, 121 (2011). <https://arxiv.org/abs/1107.2645>

[10] P. Bozhilov, B. Dimitrov. Null Strings and Membranes in Demianski-Newman Background. Phys.Lett. B472 (2000) 54-58. <https://arxiv.org/abs/hep-th/9909092>

[11] P. Bozhilov. Null Branes in String Theory Backgrounds. Phys.Rev. D62 (2000) 105001. <https://arxiv.org/abs/hep-th/9911210>

[12] P. Bozhilov. Exact String Solutions in Nontrivial Backgrounds. Phys.Rev. D65 (2002) 026004. <https://arxiv.org/abs/hep-th/0103154>

[13] P. Bozhilov. Probe Branes Dynamics: Exact Solutions in General Backgrounds. Nucl.Phys. B656 (2003) 199-225. <https://arxiv.org/abs/hep-th/0211181>

[14] D. Aleksandrova, P. Bozhilov. On the Classical String Solutions and String/Field Theory Duality. JHEP 0308 (2003) 018. <https://arxiv.org/abs/hep-th/0307113>

[15] D. Aleksandrova, P. Bozhilov. On the Classical String Solutions and String/Field Theory Duality II. Int.J.Mod.Phys. A19 (2004) 4475-4502. <https://arxiv.org/abs/hep-th/0308087>

[16] P. Bozhilov. M2-brane Solutions in AdS₇ × S⁴. JHEP 0310 (2003) 032. <https://arxiv.org/abs/hep-th/0309215>

[17] P. Bozhilov. Membrane solutions in M-theory. JHEP 0508 (2005) 087. <https://arxiv.org/abs/hep-th/0507149>

[18] P. Bozhilov. Exact rotating membrane solutions on a G₂ manifold and their semiclassical limits. JHEP 0603, 001 (2006). <https://arxiv.org/abs/hep-th/0511253>

[19] P. Bozhilov. Rotating strings and D2-branes in type IIA reduction of M-theory on G₂ manifold and their semiclassical limits. JHEP 0608, 029 (2006). <https://arxiv.org/abs/hep-th/0605157>

[20] P. Bozhilov. A note on two-spin magnon-like energy-charge relations from M-theory viewpoint (2006). <https://arxiv.org/abs/hep-th/0612175>

[21] P. Bozhilov. Neumann and Neumann-Rosochatius integrable systems from membranes on AdS₄ × S⁷. JHEP 0708, 073 (2007). <https://arxiv.org/abs/0704.3082>

[22] P. Bozhilov. Spin chain from membrane and the Neumann-Rosochatius integrable system. Phys. Rev. D76, 106003 (2007). <https://arxiv.org/abs/0706.1443>

[23] P. Bozhilov. Integrable systems from membranes on AdS₄ × S⁷. Fortsch. Phys. 56, 373 (2008). <https://arxiv.org/abs/0711.1524>

[24] C. Ahn, P. Bozhilov. Finite-size Effects for Single Spike. JHEP 0807, 105 (2008). <https://arxiv.org/abs/0806.1085>

[25] C. Ahn, P. Bozhilov. Finite-size effects of Membranes on AdS₄ × S⁷. JHEP 0808, 054 (2008). <https://arxiv.org/abs/0807.0566>

[26] C. Ahn, P. Bozhilov. M2-brane Perspective on N=6 Super Chern-Simons Theory at Level k. JHEP 0812, 049 (2008). <https://arxiv.org/abs/0810.2171>

[27] C. Ahn, P. Bozhilov. Finite-size Effect of the Dyonic Giant Magnons in N=6 super Chern-Simons Theory. Phys. Rev. D79, 046008 (2009). <https://arxiv.org/abs/0810.2079>

[28] C. Ahn, P. Bozhilov. Three-point Correlation functions of Giant magnons with finite size. Phys. Lett. B702, 286 (2011). <https://arxiv.org/abs/1105.3084>

[29] C. Ahn, P. Bozhilov. Three-point Correlation Function of Giant Magnons in the Lunin-Maldacena background (2011). <https://arxiv.org/abs/1106.5656>

[30] C. Ahn, P. Bozhilov. Finite-size Giant Magnons on AdS₄ × CP³_γ (2011). <https://arxiv.org/abs/1106.3686>

[31] P. Bozhilov. Three-point correlators: finite-size giant magnons and singlet scalar operators on higher string levels (2011). <https://arxiv.org/abs/1108.3812>

[32] P. Bozhilov. Leading finite-size effects on some three-point correlators in AdS₅ × S⁵ (2012). <https://arxiv.org/abs/1212.3485>

[33] P. Bozhilov. Leading finite-size effects on some three-point correlators in TsT-deformed AdS₅ × S⁵ (2013). <https://arxiv.org/abs/1304.2139>

[34] C. Ahn, P. Bozhilov. String solutions in AdS₃ × S³ × T⁴ with NS-NS B-field (2014). <https://arxiv.org/abs/1404.7644>

[35] C. Ahn, P. Bozhilov. Finite-size giant magnons on η-deformed AdS₅ × S⁵ (2014). <https://arxiv.org/abs/1406.0628>

[36] C. Ahn, P. Bozhilov. A HHL 3-point correlation function in the η-deformed AdS₅ × S⁵ (2014). <https://arxiv.org/abs/1412.6668>

[37] P. Bozhilov. Some three-point correlation functions in the η-deformed AdS₅ × S⁵. Int. J. Mod. Phys. A30, 1550224 (2016). <https://arxiv.org/abs/1502.00610>

[38] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[39] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[40] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[41] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[42] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

