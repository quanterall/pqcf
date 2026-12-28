# Spiky strings on S³ × S¹ in AdS₃ × S³ × S³ × S¹ with NS-NS flux: the closed solutions, and a correction of arXiv:2209.07379

Quanterall · 2026-12-28  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

The paper [1] constructs rigid strings with N spikes on S³ × S¹ in AdS₃ × S³ × S³ × S¹ without NS-NS flux, and concludes that an angular momentum on S¹ rounds the spikes. In a first integral, the terms with the constants of motion have the wrong sign, and the roots are chosen where the variable has no value on the sphere. We solve the problem again, for any NS-NS flux q. The string moves between two roots of a cubic inside the sphere. For given roots and winding numbers all other constants follow in closed form. Three results follow. First, a sharp spike needs zero winding on S¹, while momentum on S¹ does not matter: we give a closed string with J ≠ 0 and sharp spikes. Second, the shape of the string at fixed time does not depend on the flux; only its motion does, with 1 − α₂² = (1 − q²)(1 − a₀²). Third, without winding of φ₃, sharp spikes require J₂ = 0 if q = 0, but not if q ≠ 0. We compute eleven closed strings in PQCF and check them against the string equations. Of 199 comparisons, 191 agree; the other eight are formulas of the paper, whose corrected forms agree. Lean 4 certifies the algebra in 15 theorems.

**Keywords:** AdS/CFT, AdS3/CFT2, spiky strings, Neumann-Rosochatius system, NS-NS flux, PQCF, Rust, Lean 4, reproduction

## 1. Introduction

Strings with spikes are classical solutions that describe operators of the dual gauge theory with many fields [2]. On spheres they were found in [3], and [4] showed that they belong to the Neumann-Rosochatius system, together with the giant magnons [5]. The same method was applied to AdS₃ × S³ × S³ × S¹ in [1].

Our comparison of papers on this background found that a sign in the spiky solution of [1] is wrong, and that its roots lie outside the sphere. It left open what replaces the solution, and whether the spikes are round. This report answers both questions. It also includes NS-NS flux, which the paper leaves for later work. The background with both kinds of flux is integrable [6].

## 2. The solution

**The ansatz** is that of [1] with α₁ = 1. We write a for α₂, x = r₂² = sin²β₁, and

ξ = σ + aτ, φ₂ = ω₂τ + f₁(ξ), φ₃ = ω₃τ + f₂(ξ), S¹ angle = ντ + ψ(ξ), t = ω₀τ.

The B-field on the sphere is qx in units of the squared radius. We set D = 1 − a², g = α/(1 − α), e = αω₀², and

A₁ = aω₂ + qω₃, A₂ = aω₃ + qω₂.

**The angles.** Their equations of motion give, with constants w, v₂ and v,

D f₁' = w/(1 − x) + A₁, D f₂' = v₂/x + A₂, D ψ' = v + aν.

The flux only changes A₁, A₂ and the meaning of w = v₁ − qω₃.

**The cubic.** The two Virasoro constraints give

x'² = 4k (x₊ − x)(x − x₋)(x − x₃), k = (1 − q²)(ω₂² − ω₃²)/D².

The right side is −4w²/D² at x = 1 and −4v₂²/D² at x = 0. It cannot be positive there. For ω₂² > ω₃² the roots are therefore ordered as

x₃ ≤ 0 ≤ x₋ ≤ x ≤ x₊ ≤ 1,

and for ω₂² &lt; ω₃² the two planes change their roles. The solution is

x = x₊ − (x₊ − x₋) sn²(√(k(x₊ − x₃)) ξ), with the modulus κ² = (x₊ − x₋)/(x₊ − x₃).

In the variable of the paper, y = 1/(1 − 2x), this means 0 &lt; y₁ ≤ 1 ≤ y₂ ≤ y ≤ y₃ if x₊ &lt; 1/2. If x passes 1/2, y goes through infinity, so x is the better variable.

**Closed strings.** Choose the three roots, the number N of arcs, and the windings m₁, m₂, m of φ₂, φ₃ and S¹. Then everything else follows without solving an equation:

- The length 2π gives k = (N K(κ)/π)²/(x₊ − x₃).
- The roots give w²/D² = k(1 − x₊)(1 − x₋)(1 − x₃) and v₂²/D² = −k x₊x₋x₃.
- The windings give p₁ = A₁/D = m₁ − (w/D)·av(1/(1 − x)) and p₂ = A₂/D = m₂ − (v₂/D)·av(1/x). Here av is the average over ξ; the averages are complete elliptic integrals of the third kind.
- Then a² = q² + (1 − q²)a₀², with a₀² = (p₁² − p₂²)/k, ω₂ = D(ap₁ − qp₂)/(a² − q²) and ω₃ = D(ap₂ − qp₁)/(a² − q²).
- For m ≠ 0, the second Virasoro constraint is linear in ν and gives it. For m = 0, ν is free, and the constraint is one condition on the roots.

A real solution needs a² > 0, and we assume a₀ ≠ 0.

## 3. The flux does not change the shape

In the list above, k, w/D, v₂/D, p₁, p₂ and m do not depend on q. These numbers fix x(ξ) and the derivatives of all angles, that is, the string at a fixed time. So every closed string without flux has a partner with the same shape for each q with 0 &lt; q &lt; 1. The partner moves differently:

1 − a² = (1 − q²)(1 − a₀²).

In particular, the flux can neither round a spike nor produce one, if the roots and windings are kept. The paper [1] expected the spikes to be rounded in a similar way when flux is present; flux has no such effect of its own.

**A known map is different.** The paper [7], (2.5), constructs solutions with flux from those without flux by the rescaling σ± → (1 ± q)σ± of the worldsheet coordinates in the SU(2) currents. It turns a₀ into a = (a₀ + q)/(1 + a₀q). The value above differs from this unless a₀q(2 + a₀q) = 0 (theorem known_map). So this map does not keep the shape, and it need not keep the string closed. The partner described here is another string with flux.

**Spiky strings in AdS₃ with flux** were studied in [8] and, in conformal gauge, in [9], where the strings become “fatter” when q grows. This does not contradict our statement: that comparison keeps a constant of motion ρ₀ and the position of the spikes fixed, not both turning points and the windings. On the sphere, too, the roots change with q if other constants are held fixed. We have not examined whether an analogous statement holds in AdS₃, where the time has a phase.

## 4. When are the spikes sharp?

The string has a sharp spike where its tangent vanishes, ∂X/∂σ = 0. All of x', f₁', f₂' and ψ' must then be zero at a turning point x₀. This means

w = −A₁(1 − x₀), v₂ = −A₂x₀, v = −aν.

**Winding on S¹ rounds the spikes, momentum does not.** Since ψ' = m is constant, m ≠ 0 excludes sharp spikes. For m = 0 the momentum ν drops out of the first integral and of all conditions on the shape. It only adds gν² to e = ω₂²(1 − x₀) + ω₃²x₀ + gν², which says that the spike moves with the speed of light. String C below has J ≠ 0 and sharp spikes. The statement of [1] that a non-zero J rounds the spikes is therefore not correct in general.

**Without winding of φ₃**, the condition (4.11) of the paper, the average of 1/x must equal 1/x₀ unless A₂ = 0. The first is impossible, because x₀ is an end of the interval. So A₂ = aω₃ + qω₂ = 0:

- For q = 0 this gives ω₃ = 0 (or a = 0), and J₂ = 0. The string then moves on S² × S¹.
- For q ≠ 0 it gives a = −qω₂/ω₃, and J₂ ≠ 0 is possible.

**Under the conditions of the paper**, with m ≠ 0, the spikes are indeed round. The reason is the winding, or J₂ if m = 0.

**The projection.** The paper examines dβ₁/dφ₂, which describes only the projection to the plane of β₁ and φ₂. In this projection a sharp spike needs only f₁' = 0 at x₀, which is y₂ = −aω₂/(2v₁ + aω₂). The paper excludes this value because it would be negative. For a zero x₀ &lt; 1/2 it is 1/(1 − 2x₀) > 1, as the corrected range requires. String E is an example: winding m = 1, sharp in the projection, and round in the full space.

**Direction.** If |a| &lt; 1, the spikes are at the lower end of x for ω₂² > ω₃²; if |a| > 1, at the upper end. The second type resembles the single-spike strings of [10].

Near a sharp spike β₁ − β₀ grows like (φ₂ − φ₀)^(2/3), near a round end like (φ₂ − φ₀)². The program confirms both exponents.

For strings with spikes in AdS₃ × S¹, [11] finds that J or the winding rounds the spikes. The same is found in [12] with flux, which does not change the rounding there. That is a different space, which we have not examined.

## 5. Eleven closed strings

**Roots, windings (φ₂, φ₃, S¹) and spikes, for α = 16/25. Strings B, C and D exist with the same roots for q = 0 and q = 1/5, string A also for q = 3/5, string E for q = 0 and 1/5.**

| type | N | windings | x₋ | x₊ | x₃ | a₀ | a, q = 1/5 | spikes |
|---|---|---|---|---|---|---|---|---|
| A | 3 | 1, 0, 1 | 0.1 | 0.3 | −0.05 | −0.646662 | −0.664413 | round |
| B | 5 | 1, 1, 0 | 0.1 | 0.507121 | −0.037801 | −0.613716 | −0.633704 | sharp, at x₋ |
| C | 3 | 1, 0, 0 | 0.1 | 0.812947 | 0 | −0.455891 | −0.489411 | sharp, at x₋ |
| D | 5 | 1, 1, 0 | 0.052686 | 0.3 | −0.073492 | −1.199940 | −1.192586 | sharp, at x₊ |
| E | 3 | 1, 0, 1 | 0.1 | 0.822732 | −0.05 | −0.360159 | −0.405618 | see text |

**Frequencies and charges. E = ω₀, J₁, J₂ and J are in the units 2πTR² of the paper. For B, C and D we chose ν = 2/5.**

| type | q | ω₂ | ω₃ | E | J₁ | J₂ | J |
|---|---|---|---|---|---|---|---|
| A | 0 | 1.920027 | 0.660060 | 2.702245 | 1.632474 | 0.214649 | −1.421663 |
| A | 1/5 | 2.176876 | 1.272005 | 2.973933 | 1.929873 | 0.331004 | −1.695302 |
| A | 3/5 | 2.964671 | 2.590125 | 3.835278 | 2.757719 | 0.594355 | −2.445531 |
| B | 0 | 3.551756 | −2.062745 | 4.341553 | 3.486462 | −1.198214 | 1.111111 |
| B | 1/5 | 2.995221 | −0.972468 | 3.634304 | 2.940158 | −0.877391 | 1.111111 |
| C | 0 | 2.081593 | 0 | 2.556906 | 1.826933 | 0 | 1.111111 |
| C | 1/5 | 2.234646 | 0.913199 | 2.756275 | 1.961261 | 0.312894 | 1.111111 |
| D | 0 | 2.327770 | −0.219408 | 2.528539 | 1.386860 | −0.212104 | 1.111111 |
| D | 1/5 | 2.276934 | 0.169918 | 2.475570 | 1.356573 | −0.148239 | 1.111111 |
| E | 0 | 2.613172 | 1.595519 | 3.572944 | 2.338425 | 1.016559 | −0.173524 |
| E | 1/5 | 3.829012 | 3.248025 | 4.987874 | 3.453460 | 1.801194 | −0.391533 |

For given shape the energy can rise or fall with the flux: it rises for A, C and E, and falls for B and D.

**Checks.** For each string the program puts the solution into the Lagrangian of the string and tests the equations of motion of β₁, φ₂ and φ₃ and both Virasoro constraints, at one point and with 400 bits. The length and the windings are computed again by numerical integration. The momenta J₁ and J₂ agree with integrals of the densities that follow from the action.

## 6. Comparison with other papers

- **[4]**: the equation of the angles, both constraints, the relation between κ² and the conserved quantities F_a, and the relation between E and J_a/ω_a hold for string B. These formulas contain the constants of motion with the sign that we find.
- **[7]**: for x₃ = x₋ = 0 an arc becomes infinitely long. It is then the giant magnon with mixed flux. For three sets of parameters, with q = 0, 1/5 and 3/5, E − J₁ of the arc agrees with its dispersion relation √((J₂ + qp)² + 4(1 − q²) sin²(p/2)), in units of the tension. The sign of q is the opposite orientation.
- **[1]**: we computed the constants of string A, q = 0, which satisfies the conditions of the paper (m₂ = 0, m = 1), and put them into its formulas.

**Formulas of 2209.07379 that differ. (4.22) and (4.25), corrected in our earlier study, have the same sign error.**

| equation | printed | correct |
|---|---|---|
| (4.27), (4.29) | + 4v₁² + 4v₂² and ν² − v² | − 4v₁² − 4v₂² and ν² + v²; (4.27) also in the term with y² |
| (4.31), y₁ | ν² − v² | ν² + v² |
| (4.32) | v₁² and v₂² | the opposite sign of both |
| range of the roots | −1 ≤ y₁ ≤ 0 ≤ y₂ ≤ y₃ ≤ 1 | 0 &lt; y₁ ≤ 1 ≤ y₂ ≤ y₃ for x₊ &lt; 1/2 |
| (4.37), J₂ | first term without F₁ | v₂α₂F₁/√(−2a) |
| (4.42) | P(y) and y^(3/2) | √P(y) and √y |
| (4.43), m | √((1 − y₁)(1 − y₂)(y₃ − 1)) | y₂ − 1 in place of 1 − y₂, and the added term v n F₁/(π√(−2a)) |

**The origin of the sign.** In (4.12) the paper inserts the solution (4.8) for the angles into the Lagrangian. This is not allowed when a conserved momentum is fixed: one has to use the Routhian, in which the terms v₁²/r₁², v₂²/r₂² and v² have the opposite sign. The corresponding Lagrangian of [4] has the correct sign. The error then passes through (4.13) and (4.21) to the polynomial.

In this section a is, as in the paper, the coefficient of y³ in P(y), and not α₂. The other formulas agree with the corrected roots: the length (4.33), the winding (4.34), the constraint (4.35), the condition (4.36), E, J and J₁ in (4.37), the angle (4.39), and all six integrals of the appendix. So the elliptic integrals of the paper can be used further.

The printed relations contradict each other: √(−2a) needs a &lt; 0, but with a &lt; 0 and roots that are at most 1, the printed (4.32) gives v₂² ≤ 0 (theorem printed_roots).

## 7. What Lean 4 certifies

**The theorems of spiky_strings.lean. All 15 are valid.**

| theorem | content |
|---|---|
| phases | The derivatives of φ₂ and φ₃ solve their equations of motion, with flux |
| virasoro | The combination of the two Virasoro constraints |
| first_integral | The first integral with flux, and the sign of the constants of motion |
| leading | The leading coefficient (1 − q²)(ω₂² − ω₃²) of the cubic |
| same_shape | For each q the string with the given a and frequencies has the same p₁, p₂ and k |
| known_map | The map of 1311.1794 changes a in a different way |
| spike_conditions | A sharp spike needs f₁' = f₂' = ψ' = 0 |
| spike_virasoro | At a spike the second Virasoro constraint holds for every ν |
| spike_integral | The first integral of a string with spikes at x₀ |
| spike_side | At which end of x the spikes are |
| spike_no_winding | Without winding of φ₃ a spike needs A₂ = 0 and v₂ = 0 |
| y_not_on_sphere | For 0 &lt; y &lt; 1 there is no point on the sphere |
| printed_roots | The contradiction between the printed relations |
| slope | The square of the corrected (4.42) |
| excluded_value | The value of y₂ that the paper excludes is allowed |

**What is assumed.** The solution by elliptic functions, the elliptic integrals, the averages and the exponents at the spikes are checked numerically, not in Lean. That the average of 1/x differs from 1/x₀ is a hypothesis of spike_no_winding.

## 8. Limitations

- The strings are checked at the parameters of the tables. This is strong evidence for the general solution, not a proof. What is proved for all parameters is listed in the section on Lean.
- The solutions are classical. We have not studied their stability or quantum corrections, and we have not derived the energy as an explicit function of the charges.
- The case a₀ = 0 is excluded.
- The strings move on one of the two spheres and on S¹, at the centre of AdS₃. Strings that move on both spheres are not covered.
- The corrections have not been discussed with the authors of [1]. We used the arXiv source as distributed in December 2026.
- We searched arXiv and the web in December 2026 for spiky strings with flux. We found solutions in AdS₃ [8] [9] [13] [12], and on the sphere the infinite arcs of [14], but not the closed strings on S³ × S¹ given here. We may have missed papers.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 9. How to reproduce the results

Everything that belongs to this study is in one folder of PQCF [15], docs/reports/studies/spiky_strings_AdS3_S3_S3_S1.

### What you need

A Linux machine, x86_64 or aarch64, with git and Docker. The numbers need about 3 GB of disk and 4 GB of memory. The Lean certificate needs about 12 GB more disk and 8 GB of memory.

```sh
git clone https://github.com/quanterall/pqcf.git
git clone https://github.com/quanterall/erlang-lean4.git
cd pqcf
STUDY=docs/reports/studies/spiky_strings_AdS3_S3_S3_S1
ls $STUDY/spiky.erl $STUDY/spiky_strings.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh $STUDY/run.sh > out.txt
diff out.txt $STUDY/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the calculation: about a minute here, of which about two seconds are the calculation. There are no random numbers, so only the last line, the time, may differ. The five summary lines must be:

```sh
motion:   99 comparisons, 99 agree
charges:  33 comparisons, 33 agree
spikes:   37 comparisons, 37 agree
paper:    22 comparisons, 14 agree, 8 of 8 corrected forms agree
krt:       8 comparisons,  8 agree
```

(shortened). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript $STUDY/check.escript
```

The mathematics runs in Rust, in the kernel pq_mpk of PQCF: elliptic integrals, formulas and quadrature by the tanh-sinh method [16].

### Input parameters

**The parameters, and where they are set in spiky.erl.**

| quantity | value and place |
|---|---|
| α, g | 16/25, 16/9: AL and G at the top |
| strings A to E | the list All in run/1; roots, windings, signs and ν. The values given for B to D are starting points of Newton's method |
| string E | projected/1 |
| infinite arcs | (q, ω₃) = (0, 3/10), (1/5, 3/10), (3/5, −1/5) with ω₂ = 1, a = −1/2: run/1 and magnon/2 |
| point for the equations of motion | ξ = 3/20: motion/2 |
| precision | 150 bits for the integrals (P), 400 bits for the formulas (W): comparison/bozhilov/bz.erl |
| agreement | relative difference below 1e-30, and 1e-6 for the exponents: row and erow in bz.erl |

Other values can be put in; they must be exact, for example {3, 10} for 3/10. A string of type A is given by general(Q, {N, M1, M2, M}, {X-, X+, X3}, {S1, S2}, Sa, solve), with the signs of w, v₂ and a.

### Reading the output

First come the constants and charges of the eleven strings. Then each line has the paper (empty for our own checks), the quantity, two values and the verdict, with the relative difference in brackets. In the section on 2209.07379 the first value is the printed form, the second the reference. If they differ, the value of the corrected form and its verdict follow.

### The formulas

The file formulas.config is in the folder. To make it again, put the LaTeX files of the two papers, as arXiv distributes them, into SOURCES/2209.07379 and SOURCES/hep-th_0607044. Python 3 is needed.

```sh
python3 $STUDY/extract.py SOURCES
git diff --stat $STUDY/formulas.config
```

The first command prints the number of formulas, 27, and the second must print nothing. The equation numbers that it prints for hep-th/0607044 are not reliable. The elliptic functions of the appendix are put in by the program, because their modulus is imaginary here. The relations of hep-th/0607044 that contain sums were copied by hand.

### The Lean 4 certificate

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 sh $STUDY/lean.sh
```

The image takes 15 to 30 minutes to build the first time. The check takes one to two minutes. Lean 4 [17] with the library Mathlib [18] is called through lean-check [19]. LEAN_CHECK_SRC is the folder of erlang-lean4; LEAN_CHECK_MEMORY (8g) is the memory limit. All 15 theorems must be reported as valid. The script writes its output to lean.txt in the folder of the study.

A valid verdict means that Lean accepts the proof of the statement in the file. Whether the statement is what this report says has to be judged by reading it; a comment before each theorem explains it.

### Versions

**What our run used.**

| program | version |
|---|---|
| PQCF | the change that adds this report, with the kernel pq_mpk |
| Erlang/OTP, Rust | 27, 1.90.0 |
| erlang-lean4 | commit 43fd20e |
| Lean, Mathlib | 4.36.0, commit fc4f59e of Mathlib |
| machine | aarch64, 20 cores, of which at most 6 were used |

## 10. Conclusion

With the corrected sign the spiky strings of [1] exist, and most of its elliptic integrals remain valid. Its conclusion needs a different reason: the winding on S¹ rounds the spikes, not the angular momentum. NS-NS flux changes how fast the string moves, but not its shape.

## References

[1] A. Chakraborty, R. R. Nayak, P. Pandit, K. L. Panigrahi. Neumann-Rosochatius system for rotating strings in AdS₃ × S³ × S³ × S¹ with flux (2022). <https://arxiv.org/abs/2209.07379>

[2] M. Kruczenski. Spiky strings and single trace operators in gauge theories. JHEP 0508, 014 (2005). <https://arxiv.org/abs/hep-th/0410226>

[3] S. Ryang. Wound and rotating strings in AdS₅ × S⁵. JHEP 0508, 047 (2005). <https://arxiv.org/abs/hep-th/0503239>

[4] M. Kruczenski, J. Russo, A. A. Tseytlin. Spiky strings and giant magnons on S⁵. JHEP 0610, 002 (2006). <https://arxiv.org/abs/hep-th/0607044>

[5] D. M. Hofman, J. Maldacena. Giant Magnons. J. Phys. A39, 13095 (2006). <https://arxiv.org/abs/hep-th/0604135>

[6] A. Cagnazzo, K. Zarembo. B-field in AdS(3)/CFT(2) Correspondence and Integrability. JHEP 1211, 133 (2012). <https://arxiv.org/abs/1209.4049>

[7] B. Hoare, A. Stepanchuk, A. A. Tseytlin. Giant magnon solution and dispersion relation in string theory in AdS₃ × S³ × T⁴ with mixed flux (2013). <https://arxiv.org/abs/1311.1794>

[8] A. Banerjee, A. Sadhukhan. Multi-spike strings in AdS₃ with mixed three-form fluxes (2015). <https://arxiv.org/abs/1512.01816>

[9] A. Banerjee, S. Biswas, P. Pandit, K. L. Panigrahi. On N-spike strings in conformal gauge with NS-NS fluxes (2019). <https://arxiv.org/abs/1906.06879>

[10] R. Ishizeki, M. Kruczenski. Single spike solutions for strings on S² and S³. Phys. Rev. D76, 126006 (2007). <https://arxiv.org/abs/0705.2429>

[11] R. Ishizeki, M. Kruczenski, A. Tirziu, A. A. Tseytlin. Spiky strings in AdS₃ × S¹ and their AdS-pp-wave limits. Phys. Rev. D 79, 026006 (2009). <https://arxiv.org/abs/0812.2431>

[12] R. R. Nayak, P. Pandit, K. L. Panigrahi. N-spike string in AdS₃ × S¹ with mixed flux (2021). <https://arxiv.org/abs/2108.01577>

[13] S. P. Barik, R. R. Nayak, K. L. Panigrahi. On finite-size spiky strings in AdS₃ × S³ × T⁴ with mixed fluxes (2019). <https://arxiv.org/abs/1911.09306>

[14] A. Banerjee, K. L. Panigrahi, P. M. Pradhan. Spiky strings on AdS₃ × S³ with NS-NS flux. Phys. Rev. D 90, 106006 (2014). <https://arxiv.org/abs/1405.5497>

[15] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[16] H. Takahasi, M. Mori. Double exponential formulas for numerical integration. Publ. Res. Inst. Math. Sci. 9, 721 (1973). <https://doi.org/10.2977/prims/1195192451>

[17] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[18] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[19] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

