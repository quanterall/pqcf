# The review “Null p-branes”, recalculated and checked with Lean 4: the formulas of hep-th/0011032

Quanterall · 2026-12-28  
*Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist*

## Abstract

We recalculate the formulas of the review of null p-branes by Bozhilov [1]. The reference values are computed in PQCF, exactly for the brackets and the BRST charges, and at 400 bits for the rest. Of 323 formulas compared, 282 agree with the paper. Sections 4 to 6 repeat earlier papers of the author, with the same formulas and the same few mistakes. New is the check of Section 3, which reviews the work of others: 61 of 79 formulas there and in Section 2 agree, and the other 18 agree after a correction. Among these are the sign in the conformal boost, two signs in the action with an auxiliary metric, one term of a BRST charge, a factor D in the expansion of a universe filled with null branes, and the solution for a membrane in a tensor field. The conclusions of the review are not affected. The central steps are also proved in Lean 4.

**Keywords:** null branes, tensionless strings, critical dimension, BRST charge, conformal invariance, Friedmann universe, antisymmetric tensor field, PQCF, Rust, Lean 4, reproduction

## 1. Introduction

When the tension of a string or brane goes to zero, it becomes a null brane [2] [3] [4]. Every point of it moves along a null geodesic. Such objects appear in string theory where branes meet [5] [6], for D-branes [7] at strong coupling, and in the matrix model of M-theory [8].

The paper [1] is a long review of null p-branes, written as a thesis. It has two parts:

- **Sections 1 to 3** report the work of others: classically equivalent actions [4], critical dimensions and conformal invariance [9], null branes as a source of the cosmic expansion [10], null super p-branes in four dimensions, and a membrane in an antisymmetric tensor field.
- **Sections 4 to 6** contain the author’s own results. They repeat four earlier papers: [11] on quantisation, [12] on curved backgrounds, and [13] [14] [15] on superbranes. Solutions of this kind for strings were known before in black hole spacetimes [16] [17].

We have separate reports on these earlier papers. The new part here is Section 3.

## 2. What is compared

- **Sections 4 to 6 and the appendices**: all formulas that were compared for the three papers [11], [12] and [15], as far as they are printed here. A program found that these formulas are the same as in the papers. We computed all of them again from the text of the review.
- **Section 2**: the tension of the D-branes, with the rule of Dirac type.
- **Section 3**: the actions and the elimination of their auxiliary fields; the conformal transformations; the constraint algebras; the ghosts and their equations of motion; the light-cone gauge; the modes, central terms and critical dimensions; the null brane in an expanding universe; the membrane in the tensor field.
- **Not compared**: Section 1, which describes the results of string theory in words; the propagators; the BRST charge of the spinning brane; and the null super p-brane in four dimensions, where the review itself notes mistakes in the formulas and an undefined quantity.

## 3. Method

**The formulas** are read by a program from the LaTeX source of the paper, so that a printed coefficient cannot be mistyped here. The few changes needed to read them are listed in the file of rules.

**The reference values** do not use the printed results. The actions are evaluated for a membrane in a generic background. Momenta and equations of motion are derivatives of these actions, and auxiliary fields are eliminated by their own equations. The Poisson brackets are computed from their definition, with the signs for odd variables.

**The calculation runs in Rust**, in two kernels of PQCF [18]. The brackets and the BRST charges are computed exactly in pq_grass, with polynomials whose coefficients are elements of a Grassmann algebra (anticommuting numbers) over the complex rational numbers. The other formulas are evaluated at 400 bits with pq_mpk. Erlang organises the work.

**The generic background.** It has five coordinates, and three of them are isometries. All components of the metric are nonzero polynomials in the other two, with rational coefficients. A few statements hold only in flat space, and there we use the flat metric.

**The universe.** We take a scale factor R(t) that is a polynomial and does not solve any equation. The Ricci tensor is computed from its definition. In this way, each formula is tested as an identity.

**Formulas typed in by hand.** Most formulas are read from the LaTeX source. The determinants with index contractions in (3.22) to (3.24), the metrics (3.53) and (3.57), and the force in (3.100) are typed in by hand.

**Lean 4** [19] is a proof assistant: its small kernel checks every step of a proof. The certificates use its library Mathlib [20] and were checked with lean-check [21].

## 4. Results

282 of the 323 comparisons agree with the paper as printed. For 40 of the others, a corrected form agrees. The last one is a condition that is missing. By part:

- **Sections 2 and 3**: 61 of 79 agree as printed.
- **Section 4 and Appendix A**: 50 of 53.
- **Section 5**: 76 of 87.
- **Section 6 and Appendix B**: 95 of 104.

The first table shows all comparisons for Sections 2 and 3.

**S.: section without equation numbers. For zeros, the printed side is the claim. **

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| S.2.2 | tension of the D3-brane, from its definition | 0.054872402 | 0.054872402 | agrees |
| S.2.2 | Dirac rule with n = 1 for the D2- and D4-brane | 3.1415927 | 3.1415927 | agrees |
| S.3 | E is stationary: derivative of the action (3.16) | 0 | 0 | agrees |
| 3.17 | tensile Lagrangian: the value of (3.16) at this E | −4.6013954 | 4.6013954 | differs |
| 3.20 | VEV: derivative of the potential of (3.18) | 0 | 0 | agrees |
| S.3 | dilatation: change of the action (3.15) | 0 | 0 | agrees |
| S.3 | conformal boost: change of the action (3.15) | −3.0786529 | 0 | differs |
| 3.22 | determinant of the induced metric | −195.84586 | −195.84586 | agrees |
| 3.23 | Π is a projector: ΠΠV | 0.5773352 | 0.5773352 | agrees |
| S.3 | determinant of a block matrix, all blocks 2 x 2 | 14.420833 | 13.3 | differs |
| 3.24 | momentum p(τ) | −42.03504 | −42.03504 | agrees |
| 3.24 | momentum p(l), l = 1 | −53.541827 | −53.541827 | agrees |
| 3.39 | c = p₀⁺/γ | 3.36 | 3.36 | agrees |
| S.3 | x⁻ at τ = 4/3, from the constraint | 0.6504451 | 0.79318606 | differs |
| S.3 | p₀⁻ | 0.18352409 | 0.18352409 | agrees |
| S.3 | mass operator of the null p-brane | 0.20486337 | 0.20486337 | agrees |
| 3.40 | Hamiltonian by p₀⁻ | 1.4433533 | 1.4433533 | agrees |
| 3.40 | Hamiltonian by M², p₀(σ) at a point | 0.68451857 | 1.4433533 | differs |
| 3.49 | constraint on the momenta of the Nambu-Goto action | 0 | 0 | agrees |
| 3.49 | P·∂₁X | 0 | 0 | agrees |
| 3.52 | action without the momenta | −8.0538855 | −8.0538855 | agrees |
| 3.54 | string action with the metric (3.53), p = 1 | −6.9716031 | −6.9716031 | agrees |
| 3.55 | auxiliary metric G(ab) = γ(ab), p = 2, gives (3.52) | −3.3243649 | −8.0538855 | differs |
| 3.58 | (3.58) with (3.57) is (3.55), any G(ab) | −3.7917862 | −7.5864642 | differs |
| S.3 | T = 0: Lagrangian by V(J)V(K) | −25.520503 | −5.6891252 | differs |
| S.3 | Δ² = determinant of the induced metric | −4.9033865 | −4.9033865 | agrees |
| 3.68 | sum of the central terms, D = 31, p = 3, m = 4 | 14 | 14 | agrees |
| 3.69 | critical dimension, p = 3 | 28 | 28 | agrees |
| 3.70 | null spinning brane, p = 2, N = 3 | 6 | 6 | agrees |
| S.3 | conformal spinning brane, N = 3: anomaly of φ⁰ | −4 | −4 | agrees |
| S.3 | central extension by a shift of L(0) | 3.9166667 | 3.9166667 | agrees |
| S.3 | the same in the conformal algebra, n = -m | 3.9166667 | 3.9166667 | agrees |
| 3.65 | coefficient of c⁻¹ c(L) b⁻¹ from the algebra | 2 | 2 | agrees |
| 3.65 | coefficient of c(α) c(β) b(α) from the algebra | 1 | 1 | agrees |
| 3.65 | coefficient of c(α) c(β) b(β) from the algebra | 2.5 | 2.5 | agrees |
| 3.81 | coefficient of c¹ c(L) b¹ from (3.78) | 2 | −8 | differs |
| 3.81 | coefficient of c⁻¹ c(L) b⁻¹ from (3.76) | 2 | 2 | agrees |
| 3.81 | coefficient of c⁰ c(L) b⁰ from (3.79) | −3 | −3 | agrees |
| 3.86 | conformal factor of the metric, from (3.84) and (3.85) | 1.5 | 2.25 | differs |
| 3.87 | Christoffel symbol Γ(0,00) of C²η | 0.4 | 0.4 | agrees |
| 3.87 | Christoffel symbol Γ(1,01) of C²η | 0.4 | 0.4 | agrees |
| 3.88 | the first integrals solve the geodesic equation | 0 | 0 | agrees |
| 3.89 | τ as an integral over t | 1.6666667 | 1.6666667 | agrees |
| 3.89 | x(i) as an integral over τ | 0.11428571 | 0.11428571 | agrees |
| S.3 | energy-momentum tensor T⁰⁰ | 0.084882636 | 0.084882636 | agrees |
| S.3 | energy-momentum tensor T(ik) | 0.037725616 | 0.037725616 | agrees |
| S.3 | trace of the energy-momentum tensor | 0 | 0 | agrees |
| 3.96 | Ricci tensor R(0,0) | −1.3333333 | −1.3333333 | agrees |
| 3.96 | Ricci tensor R(i,k) | −0.58666667 | −0.58666667 | agrees |
| S.3 | derivative of ρ times the volume factor for any R(t) | 0.58155216 | 0.58155216 | agrees |
| 3.97 | Friedmann equation from the 00 component | 0.071111111 | 0.071111111 | agrees |
| S.3 | the power law of R(t): H² times the volume factor | 0.37399913 | 5.983986 | differs |
| S.3 | momentum of the action (3.82) | −84.07008 | −84.07008 | agrees |
| S.3 | Hamiltonian density of the action (3.82) | −111.91192 | −111.91192 | agrees |
| 3.100 | force of the field T on the membrane | −40.044008 | −40.044008 | agrees |
| S.3 | f(R): derivative against the equation of R | −3.4135714 | −10.240714 | differs |
| 3.110 | the special case: derivative against the equation of R | −7.5314286 | −18.205714 | differs |
| 3.103 | dx/dτ for an exponential r(τ) | 1.4344887 | 3.4809243 | differs |
| S.3 | bosonic brane: bracket of T₀ and T₁ | 19.125 | 19.125 | agrees |
| S.3 | bosonic brane: bracket of T₁ and T₂ | 0.4375 | 0.4375 | agrees |
| S.3 | spinning brane: bracket of T₀ and T₁ | 19.125 | 19.125 | agrees |
| S.3 | spinning brane: bracket of T₁ and T₂ | −16.817911 | 16.817911 | differs |
| S.3 | spinning brane: bracket of S₁ and T₁ | 56.064619 | −56.064619 | differs |
| S.3 | spinning brane: bracket of S₁ and S₁ | −1.3875 | −0.69375 | differs |
| S.3 | spinning brane: bracket of S₁ and S₂ | 0 | 0 | agrees |
| 3.34 | {Ω, {Ω, z}} = 0 for all variables z | 0 | 0 | agrees |
| S.3 | dx/dτ = {x, H} | −0.15 | −0.15 | agrees |
| S.3 | dη⁰/dτ | 0.095238095 | 0.095238095 | agrees |
| S.3 | dP₁/dτ | −0.23777056 | −0.23777056 | agrees |
| S.3 | η¹ and P₀ are constant | 0 | 0 | agrees |
| 3.63 | commutator of φ⁻¹(m) and L¹(n) | 1 | 1 | agrees |
| 3.64 | commutator of L¹(m) and L²(n) | 0.125 | 0.125 | agrees |
| 3.74 | commutator of φ⁻¹(m) and φ¹(n) | −0.275 | −0.275 | agrees |
| 3.75 | commutator of φ⁻¹(m) and φ⁰(n) | −0.25 | −0.25 | agrees |
| 3.77 | commutator of φ¹(m) and φ⁰(n) | 0.25 | 0.25 | agrees |
| 3.78 | commutator of φ¹(m) and L¹(n) | 0 | 0 | agrees |
| 3.78 | commutator of φ¹(m) and L²(n) | 0.5 | 0.5 | agrees |
| 3.79 | commutator of φ⁰(m) and L¹(n) | 0.275 | 0.275 | agrees |
| 3.109 | Ω with A, B, D as printed | 171.42411 | 571.92076 | differs |

The second table shows the comparisons for Sections 4 to 6 that differ. The full list is in the file of results.

**S.: section without equation numbers. For zeros, the printed side is the claim. App.: appendix.**

| eq. | quantity | printed form | reference value | verdict |
|---|---|---|---|---|
| S.4.2 | central term of the matter part, D = 7, n = 5 | 140 | −140 | differs |
| S.4.2 | central term of the ghost part, n = 5 | −540 | 540 | differs |
| S.4.2 | β for D = 26, / 0> as printed | 2 | −2 | differs |
| 5.144 | dx⁰/dr | −0.89246424 | 0.89246424 | differs |
| 5.144 | dx³/dr | −0.21355309 | 0.21355309 | differs |
| S.5 | Minkowski: dx⁰/dr | −1.0081325 | 1.0081325 | differs |
| S.5 | Minkowski: dx³/dr | −0.030373723 | 0.030373723 | differs |
| S.5 | de Sitter: dx⁰/dr | −2.0080831 | 2.0080831 | differs |
| S.5 | de Sitter: dx³/dr | −0.030250468 | 0.030250468 | differs |
| 5.145 | Schwarzschild: dx⁰/dr | −1.6747596 | 1.6747596 | differs |
| 5.145 | Schwarzschild: dx³/dr | −0.030274999 | 0.030274999 | differs |
| 5.144 | Schwarzschild: equation of θ at θ₀ = 1 | 0 | −0.016121181 | differs |
| 5.146 | Kerr: dx⁰/dr | −1.653978 | 1.653978 | differs |
| 5.146 | Kerr: dx³/dr | −0.045190614 | 0.045190614 | differs |
| S.6 | bracket of T(α) and T(β) | 120367.37 | −120367.37 | differs |
| S.6 | dependence of T(α) and T₀ | −2204672.1 | 0 | differs |
| S.6 | new constraints: I(−a) and T(α) | 1575.6631 | −5143.7591 | differs |
| 6.160 | ghost part of T(α), α = 4 | −7.0570323 | −7.0691714 | differs |
| 6.160 | ghost part of I(−1) | 34.955646 | 26.621613 | differs |
| 6.160 | {Ω, {Ω, z}} = 0, z = x, p | −2718.7078 | 0 | differs |
| 6.160 | {Ω, {Ω, z}} = 0, z = θ, p(θ), Ψ | −7265.0614 | 0 | differs |
| 6.160 | {Ω, {Ω, z}} = 0, z = η(0), η(j) | −6503.6792 | 0 | differs |
| 6.160 | {Ω, {Ω, z}} = 0, z = P(α) | 390.23205 | 0 | differs |

## 5. The corrections in Section 3

The formulas of this section come from other papers. We did not compare them with the originals, so we cannot say where a mistake arose.

**Signs and factors in the actions**

- **Conformal boost.** The change of x is printed as −c x² − 2(cx)x. The action (3.15) is invariant only for +c x² − 2(cx)x. The change of E is right.
- **Tensile action.** Putting E into (3.16) gives +α′^(−(p+1)/2) times the square root. In (3.17), the sign is minus. One of the two actions needs the opposite sign.
- **Auxiliary metric (3.55).** The last two terms must have the opposite signs: +2λT²G(p − 1) − 2λT²G G(ab)γ(ab). Then G(ab) can be eliminated, and the result is (3.52). The action (3.58) with the metric (3.57) also gives this form.
- **Limit T = 0.** The density V is printed as (1, ρ)/(√2 λ). To obtain the action (3.52) for T = 0, it must be (1, −ρ)/(2√λ).
- **Block matrix.** For the blocks as they are printed, A and C in the first row, the determinant is det(A − C D⁻¹ B) det D. The paper has B and C exchanged. The result (3.22) is right.

**Light-cone gauge**

- In x⁻, the second term needs the factor τ.
- In the last form of (3.40), the square must be that of the total momentum P₀, and not that of the density p₀(σ).

**Algebras**

- **Spinning brane.** The bracket of T₀ and T₁ and the relation for the Γ fix the convention. Then the brackets of two T(j), and of S with T(j), must have the opposite sign. The bracket of two S must be iT₀ and not 2iT₀. With the other convention for x and p, the constraints do not close at all.
- **BRST charge (3.81).** The coefficient of c¹c(L)b¹ is printed with k − l. The paper’s own commutator (3.78) requires k + l.

**Null branes in the universe**

- **Metric (3.86).** The conformal factor must be C² and not C. The Christoffel symbols (3.87) are those of C²η, so this is a misprint.
- **Scale factor.** For R(t) = (q(t − t₀))^(2/D), the constant q must be D times the printed one. With the printed q, the expansion rate is too small by the factor D. The time dependence t^(2/D) is right, and also the statement that the fluid behaves like radiation.

**Membrane in the tensor field**

- **(3.103).** The velocity is printed with R. It must be dR/dτ.
- **(3.109).** The coefficients A and D are exchanged, and the second product in B must have a plus sign. So R² is multiplied by the term with the derivatives of α, and the constant term is the one with β and γ.
- **The integral f(R).** The equation for R has the factor 3λ, but the integral has only λ. The factor 3 is missing.
- **The special case (3.110).** The denominator must be A R³ + (3/2)B R² + 3D R + C₁. The printed one, with ½A R³ + ½B R² + D R, does not follow from the equation for R, and also not from the printed f(R).

The conclusion of that part stays: the field can be removed by a new choice of the time coordinate, because the force is parallel to a light-like vector.

## 6. The corrections in Sections 4 to 6

These are the same as in the earlier papers, and our reports on them explain them:

- **Section 4** [11]: the printed vacuum gives the central terms with the opposite sign. The two vacuum states must be exchanged.
- **Section 5** [12]: in the solution (5.144) and its examples, x⁰ and x³ have the wrong sign relative to τ. The Taub-NUT solution has the right one. The angle θ₀ is not free: the equation of motion for θ restricts it.
- **Section 6** [15]: two signs do not fit the σ-matrices of the appendix. In the bracket of I(−a) with T(α), and in the BRST charge, the product σ(a)σ(b) must stand in place of σ(ab).

The review prints these formulas unchanged.

## 7. What Lean 4 certifies

**The theorems of review_branes.lean that concern this paper. All are valid.**

| theorem | content |
|---|---|
| boost_scales_metric | Conformal boost with the corrected sign: the metric is multiplied by −4(cx) |
| boost_printed_sign | With the printed sign, one more term stays |
| block_determinant | det of the matrix with rows (A, B), (C, D) is det D · det(A − B D⁻¹ C) |
| elimination_of_E | E eliminated from the tensile action |
| auxiliary_metric | The auxiliary metric with corrected signs, for every p |
| scale_factor | The Friedmann equation requires q² = K D²/4 |
| printed_scale_factor | The printed q² = K/4 is right only for D² = 1 |
| volume_coefficients | The coefficients of R², R and 1 in the volume element |
| special_integral | The integral of the equation for R |
| spinning_dimension | The critical dimension of the spinning brane, all p and N |
| vacuum | The vacuum of the potential, all p |

**What is assumed.** The brackets, the central terms and the Ricci tensor are computed in PQCF and not in Lean. For Sections 4 to 6, the certificates of the earlier reports apply.

## 8. Limitations

- Agreement shows that a formula follows from the action or the algebra it belongs to. We do not ask if the null branes describe a limit of string theory.
- The comparison uses fixed fields and parameters. For all others it is strong evidence, not a proof. What is proved for all parameters is listed in the section on Lean.
- The differences, where there are any, have not been discussed with the author.
- The text was written by an AI system from the calculations and has not been reviewed by a specialist.

## 9. How to reproduce the results

### What you need

A Linux machine, x86_64 or aarch64, with git and Docker. The numbers need about 3 GB of disk and 4 GB of memory. The Lean certificates need about 12 GB more disk and 8 GB of memory. No Mathematica, Maple or Python is needed.

```sh
git clone https://github.com/quanterall/pqcf.git
git clone https://github.com/quanterall/erlang-lean4.git
cd pqcf
ls comparison/bozhilov/review_branes.erl examples/lean/certificates/review_branes.lean
```

The last command must list both files. If it does not, the copy is older than this report. All further commands are run in the folder pqcf.

### The numbers

```sh
docker build -t pqcf-dev .
sh comparison/bozhilov/run.sh hep-th/0011032 > out.txt
diff out.txt \
  docs/reports/strings/arXiv_hep-th_0011032_null_branes_review/results.txt
```

The first command takes a few minutes, once. The second builds PQCF with its Rust library in a container without network, on a copy of the source, and runs the check: about two minutes here. There are no random numbers, so only the last line, the time, may differ. The line before it must be:

```sh
summary hep-th/0011032: 323 comparisons; printed form agrees in 282,
         differs in 41; of 51 corrected forms 51 agree
```

(on one line). CPUS (6), MEMORY (4g) and PQCF_IMAGE (pqcf-dev) are environment variables that change the limits and the image; the defaults are in brackets. Without Docker, Erlang/OTP 27, rebar3 and Rust are needed:

```sh
rebar3 compile
escript comparison/bozhilov/check.escript hep-th/0011032
```

The check stops with an error if the Rust library is missing. It does not fall back to slower code.

### Input parameters

**The parameters, and where they are set.**

| quantity | value and place |
|---|---|
| generic background | gmn/1 in m2_branes.erl, at x¹, x² = 2/3, 3/5: y/0 |
| tangent vectors | xs/0 |
| actions | T = 3/5, λ = 4/7, ρ¹, ρ² = 2/5, −1/3: multipliers/1 |
| light-cone gauge | two transverse momenta, linear in σ; N(p) = 5/4, γ = 3/7, P₀⁺ = 9/5: lightcone/1 |
| universe | D = 4; R(t) = 3/2 + 2t/5 + t²/3 + t³/7 at t = 0: rt/1; H* = 5/3, γ* = 4/9: universe/1 |
| tensor field | A, B, D = 2/3, 5/4, −1/6; λ = 3/7; R = 8/5: field/1 |
| central terms | D = 31, p = 3, m = 4: central/1 |
| modes | m = (1, 0), n = (−1, 1): modes/1 |
| x, p | polynomials of second degree: even/1 and even3/1 in superalg.erl |
| odd fields | first degree, with four generators: odd/2 and odd3/2 in superalg.erl |
| coefficients | integers from −6 to 7, some divided by 2, from the name of the field: rn/1 in superalg.erl |
| arithmetic | exact in pq_grass for the brackets and the BRST charges; 400 bits for the rest, in bz.erl |
| agreement | relative difference below 1e-30: row in bz.erl |

Files without a folder are in comparison/bozhilov. Other values can be put in; they must be exact.

### Reading the output

Each line has the equation, the quantity, the printed form’s value, the reference value and the verdict, with the relative difference in brackets. If the printed form differs, the value of the corrected form and its verdict follow. For example (shortened):

```sh
(3.86) conformal factor of the metric, from (rz9) and (rz10)
       1.500000000 2.250000000 DIFFERS
       corrected 2.250000000 agrees
```

### The Lean 4 certificates

```sh
docker build -t lean-check ../erlang-lean4/docker
LEAN_CHECK_SRC=../erlang-lean4 \
  sh examples/lean/certify_all.sh \
  review_branes.lean
```

The image takes 15 to 30 minutes to build the first time. The check takes one to two minutes. LEAN_CHECK_SRC is the folder of erlang-lean4; LEAN_CHECK_MEMORY (8g) is the memory limit. Every theorem must be reported as valid, and the last line must say that all certificates are valid. The script writes the verdicts to examples/lean/results/certificates-DATE.txt and overwrites a file of that name. Our output is in comparison/bozhilov/results/lean.txt.

A valid verdict means that Lean accepts the proof of the statement in the file. Whether the statement is the formula of the paper has to be judged by reading it; the comment before each theorem names its equation.

### Versions

**What our run used.**

| program | version |
|---|---|
| PQCF | the change that adds this report, with the kernels pq_grass and pq_mpk |
| Erlang/OTP, Rust | 27, 1.90.0 |
| erlang-lean4 | commit 43fd20e |
| Lean, Mathlib | 4.36.0, commit fc4f59e of Mathlib |
| machine | aarch64, 20 cores, of which at most 10 were used |

The program is in the folder comparison/bozhilov [22]. The formulas (formulas.config) and the full output (results.txt) are in the folder of this report.

## 10. Conclusion

The author’s own results in the review are those of the earlier papers, with the same few mistakes. The review of other work in Section 3 is right in its conclusions: null branes have no critical dimension in the preferred ordering, a gas of them behaves like radiation, and the tensor field in four dimensions does not change the shape of a null membrane. But 18 of its 79 formulas need a correction before they can be used.

## References

[1] P. Bozhilov. Null p-Branes (2000). <https://arxiv.org/abs/hep-th/0011032>

[2] A. Schild. Classical null strings. Phys. Rev. D 16, 1722 (1977). <https://doi.org/10.1103/PhysRevD.16.1722>

[3] A. Karlhede, U. Lindström. The classical bosonic string in the zero tension limit. Class. Quant. Grav. 3, L73 (1986). <https://doi.org/10.1088/0264-9381/3/4/002>

[4] J. Isberg, U. Lindström, B. Sundborg, G. Theodoridis. Classical and Quantized Tensionless Strings. Nucl.Phys. B411 (1994) 122-156. <https://arxiv.org/abs/hep-th/9307108>

[5] E. Witten. Some Comments On String Dynamics (1995). <https://arxiv.org/abs/hep-th/9507121>

[6] A. Strominger. Open P-Branes. Phys. Lett. B383, 44 (1996). <https://arxiv.org/abs/hep-th/9512059>

[7] J. Polchinski. Dirichlet-Branes and Ramond-Ramond Charges. Phys. Rev. Lett. 75, 4724 (1995). <https://arxiv.org/abs/hep-th/9510017>

[8] T. Banks, W. Fischler, S. H. Shenker, L. Susskind. M Theory As A Matrix Model: A Conjecture. Phys. Rev. D55, 5112 (1997). <https://arxiv.org/abs/hep-th/9610043>

[9] P. Saltsidis. Tensionless p-branes with manifest conformal invariance. Phys.Lett. B401 (1997) 21-29. <https://arxiv.org/abs/hep-th/9702081>

[10] S. N. Roshchupkin, A. A. Zheltukhin. On a Possibility of Membrane Cosmology (1996). <https://arxiv.org/abs/hep-th/9607119>

[11] P. Bozhilov. Tensionless branes and the null string critical dimension. Mod. Phys. Lett. A13, 2571 (1998). <https://arxiv.org/abs/hep-th/9711136>

[12] P. Bozhilov. Null Branes in Curved Backgrounds. Phys.Rev. D60 (1999) 125011. <https://arxiv.org/abs/hep-th/9904208>

[13] P. Bozhilov. N=1, D=10 Tensionless Superbranes I. Phys.Lett. B440 (1998) 35-42. <https://arxiv.org/abs/hep-th/9806134>

[14] P. Bozhilov. N=1, D=10 Tensionless Superbranes II. Phys.Lett. B454 (1999) 27-30. <https://arxiv.org/abs/hep-th/9901153>

[15] P. Bozhilov. D=10 Chiral Tensionless Super p-Branes. Mod.Phys.Lett. A14 (1999) 1335-1347. <https://arxiv.org/abs/hep-th/9901160>

[16] M. P. Dabrowski, A. L. Larsen. Null Strings in Schwarzschild Spacetime. Phys. Rev. D55, 6409 (1997). <https://arxiv.org/abs/hep-th/9610243>

[17] P. I. Porfyriadis, D. Papadopoulos. Null Strings in Kerr Spacetime. Phys.Lett. B417 (1998) 27-32. <https://arxiv.org/abs/hep-th/9707183>

[18] Quanterall. PQCF, exact and numerical calculation in Erlang and Rust. <https://github.com/quanterall/pqcf>

[19] L. de Moura, S. Ullrich. The Lean 4 theorem prover and programming language. Automated Deduction, CADE 28, 625 (2021). <https://doi.org/10.1007/978-3-030-79876-5_37>

[20] The mathlib Community. The Lean mathematical library. Proc. 9th ACM SIGPLAN Int. Conf. on Certified Programs and Proofs, 367 (2020). <https://doi.org/10.1145/3372885.3373824>

[21] Quanterall. lean-check: Lean 4 proof checking for Erlang/OTP. <https://github.com/quanterall/erlang-lean4>

[22] Quanterall. PQCF's checks of P. Bozhilov's papers: programs, formulas and output. <https://github.com/quanterall/pqcf/blob/main/comparison/bozhilov/README.md>

