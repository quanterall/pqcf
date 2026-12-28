# Classical strings in AdS₃ × S³ × S³ × S¹ with mixed flux: a comparison of eight papers, recalculated and checked with Lean 4

Quanterall · 2026-12-28  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

Bozhilov's paper [1] solves the equations of classical strings in AdS₃ × S³ × S³ × S¹ with a B-field. We compare it with seven papers on the same or a closely related subject. Their formulas are read from the LaTeX sources and recomputed in PQCF from the metric, the B-field and the string action. Of 119 comparisons, 99 agree; the other 20 have a correction that agrees. The main result concerns the B-field. As printed in [1] and in its source [2], it has cos ϕ and sin ϕ where the squares belong. With the printed field, a string cannot approach the equator slowly, so there is no giant magnon. With the corrected field, the first integrals of [1] give exactly the magnon that the other papers find by different methods. We also correct a sign in the Neumann-Rosochatius model of [3], a sign in its spiky string, and the two parameters of the finite-size magnon in [4]. A scaling argument then gives the leading finite-size correction of the magnon on S³ × S³. Lean 4 certifies the algebra in 15 theorems.

**Keywords:** AdS/CFT, AdS3/CFT2, NS-NS flux, giant magnons, finite-size corrections, Neumann-Rosochatius system, PQCF, Rust, Lean 4, reproduction

## 1. Introduction

In the AdS/CFT correspondence [5], classical strings with large charges describe states of a dual field theory at strong coupling. For AdS₃ × S³ × S³ × S¹ the background can carry two kinds of three-form flux, R-R and NS-NS. The parameter q, between 0 and 1, gives the NS-NS part; the radii of the spheres depend on an angle ϕ [6]. String theory on this background is integrable for all q [7].

The paper [1] solves the classical string equations there. Our earlier report on it checked its formulas one by one and found a misprint in the B-field. This study asks a different question: do the papers on this subject agree with each other, and which form of the B-field do the others support?

## 2. The papers

**The papers that are compared, with the number of comparisons for each. Two more comparisons belong to the formula derived in this study.**

| paper | subject | number | agree | differ |
|---|---|---|---|---|
| 1611.00041 | strings on AdS₃ × S³ × S³ × S¹ with a B-field | 10 | 7 | 3 |
| 1506.00218 | the background and the exact dispersion relation from symmetry | 6 | 4 | 2 |
| 2209.07379 | Neumann-Rosochatius model and spiky strings on the same background | 20 | 11 | 9 |
| 1901.00530 | the magnon with mixed flux on S³ and on S³ × S³ | 29 | 29 | 0 |
| 1311.1794 | the magnon with mixed flux on S³; circular strings | 11 | 11 | 0 |
| 1405.6087 | finite-gap equations; finite-size magnon; circular strings | 17 | 11 | 6 |
| 1502.05203 | elliptic strings on S³ and AdS₃ with mixed flux | 19 | 19 | 0 |
| 1404.7644 | strings on AdS₃ × S³ × T⁴ with a B-field | 5 | 5 | 0 |

The last four treat AdS₃ × S³ × T⁴. They are relevant because each sphere of AdS₃ × S³ × S³ × S¹ has the same equations of motion, and only the constraints connect the two spheres.

**Related, but not compared.** Pulsating strings [8] [9], circular spinning strings [10], strings of infinite size in AdS₃ × S¹ and AdS₃ × S³ [11] [12], quantum corrections [13] [14] and the S-matrix [15]. Their ansatz or subject differs from that of [1].

## 3. Method

**One notation.** The radius of AdS₃ is 1, the radii of the spheres are 1/cos ϕ and 1/sin ϕ, and χ = cos²θ. On a sphere of radius R the component of the B-field along φ₁, φ₂ is −qR²χ, up to a constant. The papers differ in the sign of q (the orientation), in the tension, and in which angle comes first; we translate them. The tension is h; [4] uses half of it.

**The formulas** are read by a program from the LaTeX sources, so that a coefficient cannot be mistyped here. The rules are in extract.py.

**The reference values** do not use the closed forms of any paper. A solution is put into the equations of motion that follow from the action, with numerical derivatives at 400 bits. Charges and angles are integrals of the conserved densities. The finite-size corrections come from the exact solution with ε = 2⁻⁶⁰.

**The calculation runs in Rust**, in the kernel pq_mpk of PQCF [16]. It evaluates the formulas, the elliptic functions and the integrals, by tanh-sinh quadrature [17]. Erlang only organises the work.

**Lean 4** [18] is a proof assistant: its small kernel checks every step of a proof. The certificate uses the library Mathlib [19] and was checked with lean-check [20].

## 4. The B-field

The flux H = dB must be a constant times the volume form of each space. The constants are 2q on AdS₃, 2q cos ϕ on the first sphere and 2q sin ϕ on the second.

**Flux over volume form at one point. q = 1/5, sin ϕ = 3/5; for the last three lines R₃ = 3/2 and bᵢ = 2/Rᵢ.**

| paper | space | from the printed B | required | verdict |
|---|---|---|---|---|
| 1506.00218 (2.5) | AdS₃ | 0.4 | 0.4 | agrees |
| 1506.00218 (2.5) | S³₊ | 0.27529030 | 0.32 | differs |
| 1506.00218 (2.5) | S³₋ | 0.19088629 | 0.24 | differs |
| 1611.00041 (2.16) | S³₊ | 0.25339236 | 0.32 | differs |
| 1611.00041 (2.16) | S³₋ | 0.09792 | 0.24 | differs |
| 2209.07379 (2.11) | AdS₃ | 1.7777778 | 1.3333333 | differs |
| 2209.07379 (2.11) | S³₁ | 1.1377778 | 1.0666667 | differs |
| 2209.07379 (2.11) | S³₂ | 0.64 | 0.8 | differs |

**The first five lines.** In (2.5) of [2] the denominators of B contain cos ϕ and sin ϕ; the metric above it and the flux below it need cos²ϕ and sin²ϕ. In the second sphere the form x₆dx₇ − x₆dx₇ is also a misprint, for x₆dx₇ − x₇dx₆. The paper [1] took this B-field over. The papers that define the field through the action on each sphere, [21] and [22], have the correct one.

**The last three lines.** In [3], B is given as bᵢRᵢ² times a function of the angle, while H = bᵢ times the volume form needs bᵢRᵢ³/2. The two agree only for Rᵢ = 2. In the later formulas bᵢ plays the part of q, so there it must be read as bᵢRᵢ/2, which is 1 for pure NS-NS flux.

**What the misprint does to the solutions.** A magnon needs an infinite time to approach the equator θ = π/2, where the point-like string moves. This requires θ'² to vanish there like cos²θ. We take the first integrals of [1], with constants for which the motion is regular at the equator, and determine the power numerically. It is 2 for the corrected field and 1 for the printed field. With the printed field the string reaches the equator in finite time, and no giant magnon exists. The flux itself is infinite at the equator, relative to the volume form.

## 5. The giant magnon

With the corrected field, the energy equation of [1] on the first sphere becomes a cubic in χ with a double root at infinite size. We integrate its densities for J₂ = 6/5 and p = 13/10, with the string moving as a point on the other sphere.

**The magnon on S³₊ from the first integrals of 1611.00041 with the corrected B-field, for cos²ϕ = 16/25, q = 1/5, h = 1.**

| quantity | from 1611.00041 | expected | verdict |
|---|---|---|---|
| J₂ | 1.2 | 1.2 | agrees |
| Δφ₁ = p | 1.3 | 1.3 | agrees |
| E − J₁, against (2.36) of 1901.00530 | 1.2901419 | 1.2901419 | agrees |

The dispersion relation is

E − J₁ = √((cos²ϕ J₂ − hqp)² + 4h²(1 − q²) sin²(p/2)).

It is the same in all the papers, which reach it in different ways: from the solution on S³ [22], from the solution on S³ × S³ [21], from the algebraic curve [4], and from the symmetry algebra [2], where the mass is cos²ϕ.

**E − J₁ of one magnon, with ρ = 7/10, u = 3/10, q = 1/5. The integral of the densities gives 2.0248542.**

| paper | equation | form | value | verdict |
|---|---|---|---|---|
| 1901.00530 | (2.23) | on S³ | 2.0248542 | agrees |
| 1901.00530 | (2.36) | on S³ × S³, A = cos²ϕ | 2.0248542 | agrees |
| 1311.1794 | (3.39) | on S³ | 2.0248542 | agrees |
| 1405.6087 | (8.5) | algebraic curve, h → h/2 | 2.0248542 | agrees |
| 1506.00218 | (4.5) | symmetry, m = cos²ϕ J₂, k = −qh | 2.0248542 | agrees |

We also checked that the magnon of [21] solves the equations of motion and both constraints on S³ and on S³ × S³. At small p, (4.5) of [2] becomes its (3.3), √(m² ± 2mqp + p²), for both signs. All 46 comparisons in this group agree.

## 6. Finite-size corrections

Both [23] and [4] give the leading correction to the energy of a magnon of finite size. The second paper says that the results match. We confirm it: the coefficients of ε are the same and agree with the exact solution. The sign of χ in [4] is opposite to that of q.

**Two parameters need correction.** The energy (8.14) of [4] is right, but the parameters δ and φ, from which it is said to follow, are not.

**Formulas of 1405.6087. X = 2 sin²(p/2) √(M² + 16κ²h² sin²(p/2))/N, N = 16h² sin⁴(p/2) + (M − 2χh sin p)².**

| equation | printed | correct |
|---|---|---|
| (8.12), δ | 8 sin(p/2) exp(−XD) | 8 sin(p/2) exp(−XD/2) |
| (8.13), φ, last term | −(1/(8κh)) (M cot(p/2) − 4χh)/N | −D sin²(p/2) (M cot(p/2) − 4χh)/N |

With the printed δ, the energy (8.14) would have exp(−2XD) in place of exp(−XD). The printed last term of φ also has the wrong dimension. We solved the condition on the cut directly for two sets of parameters; the corrected forms agree with it. The normalisation follows from the paper's own charges.

**The magnon on S³ × S³.** The papers give the correction only for a single sphere. If a string on the first sphere is Z(Aτ, Aσ) and the string moves as a point on the second one, the constraints give

E − J₁ = (A/cos²ϕ)(E₊ − J₊), with E₊ = A E,

also at finite size (theorem two_spheres). For A = cos²ϕ and with R the square root in the dispersion relation, the leading correction is therefore

ΔE = −(16(1 − q²)h² sin⁴(p/2)/R) exp(−2 cos²ϕ E sin²(p/2) R/N₁),

N₁ = (cos²ϕ J₂ − hqp + hq sin p)² + 4h² sin⁴(p/2).

The new feature is cos²ϕ in the exponent: the mass of the magnon reduces the effective size. We have not found this formula in the papers above. It holds for the solution that corresponds to cos 2φ = 1. The two numerical comparisons use the scaling relation and the exact solution on one sphere.

## 7. Elliptic and circular strings

**On the sphere.** The cubics of [24] (3.4) and [23] (4.3) are the same after a change of variables; Lean proves it for all parameters. The windings and angular momenta of [24] agree with the integrals, for general q and for q = 1.

**On AdS₃.** The cubic (4.11) of [1], with q → −q, has the roots of (4.18) of [24]. Energy, spin and winding of [24] agree, also for q = 1. The formula (4.30) for the spin assumes that time has no winding, as the paper states; otherwise q times the time winding must be added.

**Circular strings.** The energies in [22] (2.49) and [4] (7.8) agree with each other and with the equations of motion.

So the solutions of [1] on the spheres, with the corrected B-field, are those of [24] and [23] with rescaled constants. Its Lauricella functions are not needed.

## 8. The Neumann-Rosochatius model of 2209.07379

The equations for the angles are correct for all three spaces, and so are the conserved quantities (3.25) and (3.26). Five other formulas are not.

**Formulas of 2209.07379 that differ, and what replaces them.**

| equation | printed | correct |
|---|---|---|
| (3.6), z₁'' | + 2α₁b₀(ω₀g₁' − ω₁g₀') | − 2α₁b₀(ω₀g₁' − ω₁g₀') |
| (3.6), z₁'' | multiplier term with − | with +, as in (3.5) |
| (3.27), I₄ | (v₃² + α₁b₂ω₅)² | (v₃ + α₁b₂ω₅)² |
| (4.22), (4.25), (4.27) | terms with v₁², v₂², v² | the opposite sign of these terms |

The two signs in (3.6) contradict the Lagrangian of the paper itself, and also (4.7) of [24].

**The spiky string.** The constraints (4.14) and (4.15) and their combination (4.16) are correct, but in the first integral that follows from them the terms with v₁², v₂² and v² must be negative. The later formulas inherit the sign: the polynomial P(y), and the relations (4.32) for v₁² and v₂². There is a second problem. The variable is y = 1/cos 2β₁, so |y| ≥ 1, while the roots are taken in 0 ≤ y₂ ≤ y₃ ≤ 1. No point of the sphere lies between them. The conclusion of the paper, that the spikes are rounded, rests on this choice of roots and should be derived again. This is done in a second study, spiky_strings_AdS3_S3_S3_S1 in the neighbouring folder.

## 9. What Lean 4 certifies

**The theorems of mixed_flux.lean. All 15 are valid.**

| theorem | content |
|---|---|
| field_plane | (2.5) of 1506.00218 with cos²ϕ in the denominator gives 2q cos ϕ times the volume form |
| field_plane_printed | The printed form does not: a point where the ratio differs |
| dilaton | The three flux constants satisfy −h₀² + h₊² + h₋² = 0 |
| field_radius | (2.11) of 2209.07379 fits its H only for R = 2 |
| plane_wave | Small oscillations on a sphere with 1/R² = k have w² = p² − 2kqp + k² |
| susy_vacuum | A = cos²ϕ, B = sin²ϕ satisfies (2.32) of 1901.00530 |
| two_spheres | The relation between a string on one sphere and on S³ × S³, at finite size |
| dispersion | The charges of the magnon give the dispersion relation |
| cut_denominator | The denominator N follows from the condition on the cut |
| delta_exponent | The energy (8.14) of 1405.6087 needs the corrected δ |
| one_cubic | (3.4) of 1502.05203 and (4.3) of 1404.7644 are the same cubic |
| flux_force | The sign of the flux term in (3.6) of 2209.07379 |
| range_of_y | y² ≥ 1 for all points of the sphere |
| spiky_integral | The first integral of the spiky string from the two constraints |
| circular | The circular strings of 1311.1794 and 1405.6087 agree |

**What is assumed.** The integrals, the elliptic functions and the finite-size expansion are checked numerically and not in Lean. The absence of a magnon for the printed B-field is also a numerical result.

## 10. Limitations

- The agreement is found at the parameters listed below. It is strong evidence for a formula, not a proof. What is proved for all parameters is listed in the section on Lean.
- Only the formulas that concern the common subject are compared. The eight papers contain many others.
- The literature was searched in December 2026 on arXiv and with a web search. We may have missed papers.
- The corrections have not been discussed with the authors. Later or published versions of the papers may already contain them; we used the arXiv sources as distributed in December 2026.
- The study concerns classical strings only.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 11. How to reproduce the results

Everything that belongs to this study is in one folder of PQCF, docs/reports/studies/AdS3_S3_S3_S1_mixed_flux.

### What you need

A Linux machine, x86_64 or aarch64, with git and Docker. The numbers need about 3 GB of disk and 4 GB of memory. The Lean certificate needs about 12 GB more disk and 8 GB of memory.

```sh
git clone https://github.com/quanterall/pqcf.git
git clone https://github.com/quanterall/erlang-lean4.git
cd pqcf
STUDY=docs/reports/studies/AdS3_S3_S3_S1_mixed_flux
ls $STUDY/study.erl $STUDY/mixed_flux.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh $STUDY/run.sh > out.txt
diff out.txt $STUDY/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the comparison: under a minute here, of which about two seconds are the calculation. There are no random numbers, so only the last line, the time, may differ. The five summary lines must be:

```sh
flux:     10 comparisons, 2 agree,  8 of 8 corrected forms agree
motion:   18 comparisons, 12 agree, 6 of 6 corrected forms agree
magnon:   46 comparisons, 46 agree
finite:   16 comparisons, 10 agree, 6 of 6 corrected forms agree
elliptic: 29 comparisons, 29 agree
```

(shortened). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript $STUDY/check.escript
```

### Input parameters

**The parameters, and where they are set in study.erl.**

| quantity | value and place |
|---|---|
| flux, radii | q = 1/5, sin ϕ = 3/5: Q and flux/2 |
| magnon | (ρ, u, q) = (7/10, 3/10, 1/5) and (2/5, −1/10, 3/5): magnon/1; A = cos²ϕ and 1/2: magnon2/1 |
| magnon from 1611.00041 | J₂ = 6/5, p = 13/10: integrals/2 |
| finite size | (p, cos²ϕ J₂) = (13/10, 7/10) and (21/10, 8/5), ε = 2⁻⁶⁰: run/1 and finite/4 |
| condition on the cut | the list at the end of phase/1 |
| Neumann-Rosochatius model | α₁ = 6/5, α₂ = 3/10: par/0; constants in nr_ads/1, nr_sphere/1, spiky/1 |
| elliptic and circular strings | first lines of sphere/2, pure/1, ads/2, circular/1 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W): comparison/bozhilov/bz.erl |
| agreement | relative difference below 1e-30, and 1e-6 for coefficients of ε: row and erow in bz.erl |

Other values can be put in; they must be exact, for example {3, 10} for 3/10.

### Reading the output

Each line has the paper, the equation and quantity, the printed form's value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow.

### The formulas

The file formulas.config is in the folder. To make it again from the sources, put the LaTeX files of each paper, as arXiv distributes them, into SOURCES/ID, for example SOURCES/1901.00530. Python 3 is needed.

```sh
python3 $STUDY/extract.py SOURCES
git diff --stat $STUDY/formulas.config
```

The first command prints the number of formulas, 74, and the equation number of each. The second must print nothing.

### The Lean 4 certificate

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh $STUDY/lean.sh
```

The image takes 15 to 30 minutes to build the first time. The check takes one to two minutes. LEAN_CHECK_SRC is the folder of erlang-lean4; LEAN_CHECK_MEMORY (8g) is the memory limit. All 15 theorems must be reported as valid. The script writes its output to lean.txt in the folder of the study.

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

## 12. Conclusion

The eight papers describe one consistent picture once a few formulas are corrected. For [1] the correction of the B-field decides the matter: with it, the paper's equations give the known magnon and the known elliptic solutions; without it, there is no magnon at all. The correction should be made at the source, in (2.5) of [2], because [1] copied the field from there. The spiky strings of [3] need a new analysis, which is in a second study.

## References

[1] P. Bozhilov. String solutions in AdS₃ × S³ × S³ × S¹ with B-field. Int. J. Mod. Phys. A32, 1750007 (2017). <https://arxiv.org/abs/1611.00041>

[2] R. Borsato, O. O. Sax, A. Sfondrini, B. Stefański. The AdS₃ × S³ × S³ × S¹ worldsheet S matrix (2015). <https://arxiv.org/abs/1506.00218>

[3] A. Chakraborty, R. R. Nayak, P. Pandit, K. L. Panigrahi. Neumann-Rosochatius system for rotating strings in AdS₃ × S³ × S³ × S¹ with flux (2022). <https://arxiv.org/abs/2209.07379>

[4] A. Babichenko, A. Dekel, O. Ohlsson Sax. Finite-gap equations for strings on AdS₃ × S³ × T⁴ with mixed 3-form flux (2014). <https://arxiv.org/abs/1405.6087>

[5] J. M. Maldacena. The Large N Limit of Superconformal Field Theories and Supergravity. Adv. Theor. Math. Phys. 2, 231 (1998). <https://arxiv.org/abs/hep-th/9711200>

[6] J. P. Gauntlett, R. C. Myers, P. K. Townsend. Supersymmetry of Rotating Branes. Phys. Rev. D 59, 025001 (1998). <https://arxiv.org/abs/hep-th/9809065>

[7] A. Cagnazzo, K. Zarembo. B-field in AdS(3)/CFT(2) Correspondence and Integrability. JHEP 1211, 133 (2012). <https://arxiv.org/abs/1209.4049>

[8] R. Hernández, J. M. Nieto, R. Ruiz. Pulsating strings with mixed three-form flux (2018). <https://arxiv.org/abs/1803.03078>

[9] A. Banerjee, K. L. Panigrahi, M. Samal. A note on oscillating strings in AdS₃ × S³ with mixed three-form fluxes (2015). <https://arxiv.org/abs/1508.03430>

[10] R. Hernández, J. M. Nieto. Spinning strings in AdS₃ × S³ with NS-NS flux (2014). <https://arxiv.org/abs/1407.7475>

[11] A. Banerjee, S. Biswas, K. L. Panigrahi. On multi-spin classical strings with NS-NS flux (2018). <https://arxiv.org/abs/1806.10934>

[12] A. Banerjee, K. L. Panigrahi, P. M. Pradhan. Spiky strings on AdS₃ × S³ with NS-NS flux. Phys. Rev. D 90, 106006 (2014). <https://arxiv.org/abs/1405.5497>

[13] M. C. Abbott. Comment on strings in AdS₃ × S³ × S³ × S¹ at one loop. JHEP 1302, 102 (2013). <https://arxiv.org/abs/1211.5587>

[14] A. Varga. Semiclassical quantization of the mixed-flux AdS₃ giant magnon (2020). <https://arxiv.org/abs/2006.12080>

[15] B. Hoare, A. A. Tseytlin. Massive S-matrix of AdS₃ × S³ × T⁴ superstring theory with mixed 3-form flux (2013). <https://arxiv.org/abs/1304.4099>

[16] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[17] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[18] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[19] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[20] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[21] A. Varga. Fermion zero modes for the mixed-flux AdS₃ giant magnon (2019). <https://arxiv.org/abs/1901.00530>

[22] B. Hoare, A. Stepanchuk, A. A. Tseytlin. Giant magnon solution and dispersion relation in string theory in AdS₃ × S³ × T⁴ with mixed flux (2013). <https://arxiv.org/abs/1311.1794>

[23] C. Ahn, P. Bozhilov. String solutions in AdS₃ × S³ × T⁴ with NS-NS B-field (2014). <https://arxiv.org/abs/1404.7644>

[24] R. Hernández, J. M. Nieto. Elliptic solutions in the Neumann-Rosochatius system with mixed flux. Phys. Rev. D 91, 126006 (2015). <https://arxiv.org/abs/1502.05203>

